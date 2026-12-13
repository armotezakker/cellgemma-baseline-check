"""Rebuild the CellGemma predictions file from the per-gene outputs saved by the Kaggle notebook, and check the lists.

Usage: python scripts/rebuild_cellgemma_predictions.py data/kaggle_output/cellgemma_outputs/vcc_bf16 \
           --prompt global [--out data/processed] [--checks results]

With several outputs per gene (N_SAMPLES > 1 in the notebook), the predicted expression is the average over the outputs,
as the report scores "averaged predicted profiles"; the first output alone is kept as pred_expr_sample1 for comparison.

Decoding is the notebook's decode step (itself the model card's code), written in numpy so no GPU or torch
is needed: the gene list is parsed as written (repeats kept, as in the model card), the shipped VCC decoder
turns it into residuals, and genes not listed stay at the prompt's mean shift. Cut-off outputs are kept.

Also writes one row per output of simple checks on the full output, to see whether long lists loop or repeat:
  repeated_share     share of listed genes that were already listed earlier in the same output
  first_repeat_at    position (in listed genes) of the first repeat
  repeated_share_q1..q4  repeated_share in each quarter of the list
  top_10gram_count   how often the most common run of 10 consecutive words occurs (1 = no copied stretch)
  alternation        share of neighbouring genes with opposite signs (the format alternates until one side runs out)
  same_sign_tail     length of the final run of one sign
  both_signs         genes listed once with + and once with -
  not_gene_words     words that are not +GENE/-GENE with a known gene
  wrong_sign_share   share of listed genes whose decoded change has the opposite sign to the + or -
"""
import argparse
import collections
import glob
import json
import pathlib
import struct
import zlib

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
SLOT = {"global": 7, "cell": 2}   # decoder task slot for each prompt wording (same as the notebook)


def read_safetensors(path):
    raw = pathlib.Path(path).read_bytes()
    n = struct.unpack("<Q", raw[:8])[0]
    head = json.loads(raw[8:8 + n])
    out = {}
    for k, v in head.items():
        if k == "__metadata__" or v["dtype"] != "F32":
            continue
        a, b = v["data_offsets"]
        out[k] = np.frombuffer(raw[8 + n + a:8 + n + b], dtype="<f4").reshape(v["shape"]).astype(np.float64)
    return out


class Decoder:
    """numpy copy of the model card's ExpressionDecoder (eval mode)."""

    def __init__(self, folder):
        cfg = json.load(open(pathlib.Path(folder) / "config.json"))
        self.w = read_safetensors(pathlib.Path(folder) / "model.safetensors")
        self.n_hidden = len(cfg["hidden_dims"])

    def __call__(self, feats, ctrl, max_exp_arg=88.0, eps=1e-6):
        w = self.w
        ctrl = np.asarray(ctrl, np.float64).reshape(-1, 1)
        x = np.concatenate([np.asarray(feats, np.float64), ctrl], axis=1)
        x = (x - w["bn0.running_mean"]) / np.sqrt(w["bn0.running_var"] + 1e-5) * w["bn0.weight"] + w["bn0.bias"]
        for j in range(self.n_hidden):
            i = 1 + 2 * j
            x = np.maximum(x @ w[f"mlp.{i}.weight"].T + w[f"mlp.{i}.bias"], 0.0)
        i = 1 + 2 * self.n_hidden
        x = x @ w[f"mlp.{i}.weight"].T + w[f"mlp.{i}.bias"]
        ctrl_safe = ctrl - np.where(x >= 0, eps, -eps)
        with np.errstate(over="ignore"):
            neg = ctrl_safe * (np.exp(np.minimum(x / ctrl_safe, max_exp_arg)) - 1.0)
        return (np.where(x > 0, x, neg) + eps).ravel()


def signed_words(text, known):
    return [(w[0], w[1:].upper()) for w in text.split() if w[:1] in ("+", "-") and w[1:].upper() in known]


def reconstruct(text, baseline, decoder, slot, gene_to_idx):
    words = signed_words(text, gene_to_idx)
    up = [g for s, g in words if s == "+"]
    down = [g for s, g in words if s == "-"]
    residual = np.zeros_like(baseline, dtype=np.float64)
    deltas = np.zeros(0)
    if up or down:
        task = [float(i == slot) for i in range(8)]
        feats, ctrl_vals, idxs = [], [], []
        for is_up, lst in ((1.0, up), (0.0, down)):
            for rank, g in enumerate(lst):
                feats.append([is_up, float(rank), float(len(up)), float(len(down))] + task)
                ctrl_vals.append(float(baseline[gene_to_idx[g]]))
                idxs.append(gene_to_idx[g])
        deltas = decoder(np.array(feats, np.float32), np.array(ctrl_vals, np.float32))
        residual[idxs] = deltas          # a repeated gene keeps its last value, as in the model card
    wrong = float(np.mean(np.r_[deltas[:len(up)] < 0, deltas[len(up):] > 0])) if len(deltas) else np.nan
    return (baseline + residual).astype(np.float32), len(up), len(down), wrong


def checks(text, gene_to_idx):
    raw = text.split()
    words = signed_words(text, gene_to_idx)
    genes = [g for _, g in words]
    seen, rep = set(), []
    for g in genes:
        rep.append(g in seen)
        seen.add(g)
    rep = np.array(rep, bool)
    q = np.array_split(rep, 4) if len(rep) >= 4 else [rep] * 4
    signs = [s for s, _ in words]
    tail = 0
    while tail < len(signs) and signs[-1 - tail] == signs[-1]:
        tail += 1
    grams = collections.Counter(tuple(raw[i:i + 10]) for i in range(max(len(raw) - 9, 0)))
    by_sign = collections.defaultdict(set)
    for s, g in words:
        by_sign[g].add(s)
    return {
        "n_words": len(raw), "n_genes_listed": len(genes), "n_distinct": len(seen),
        "repeated_share": round(float(rep.mean()) if len(rep) else 0.0, 4),
        "first_repeat_at": int(np.argmax(rep)) + 1 if rep.any() else None,
        **{f"repeated_share_q{k + 1}": round(float(x.mean()) if len(x) else 0.0, 4) for k, x in enumerate(q)},
        "top_10gram_count": max(grams.values()) if grams else 0,
        "alternation": round(float(np.mean([a != b for a, b in zip(signs, signs[1:])])) if len(signs) > 1 else np.nan, 4),
        "same_sign_tail": tail,
        "both_signs": sum(len(v) == 2 for v in by_sign.values()),
        "not_gene_words": len(raw) - len(words),
        "last_words": " ".join(raw[-12:]),
    }


def merge_extra(recs, folder):
    """Join output 1 (a single-output run) with extra single outputs of the same prompt into one record per gene.
    Every output must have the same prompt, controls and settings, and a seed of its own."""
    extra = {}
    for f in folder.glob("*__s*.json"):
        r = json.loads(f.read_text())
        extra.setdefault(r["name"], []).append(r)
    want = max(len(v) for v in extra.values()) if extra else 0
    out = []
    for r in recs:
        ex = sorted(extra.get(r["name"], []), key=lambda e: e["sample_index"])
        if len(ex) < want:
            print(f"{r['name']}: {len(ex)} of {want} extra outputs, left out")
            continue
        assert r.get("n_samples", 1) == 1 and "texts" not in r, f"{r['name']}: output 1 must be a single output"
        assert [e["sample_index"] for e in ex] == list(range(2, 2 + want)), f"{r['name']}: sample numbers"
        for e in ex:
            for k in ("prompt_sha256", "ctrl_idx", "prior", "settings", "stage"):
                assert e[k] == r.get(k, "global" if k == "prior" else None), f"{r['name']} output {e['sample_index']}: {k} differs"
        seeds = [zlib.crc32(r["name"].encode())] + [e["seed"] for e in ex]
        assert len(set(seeds)) == len(seeds), f"{r['name']}: repeated seed"
        all_ = [r] + ex
        out.append({**r, "n_samples": len(all_), "texts": [x["text"] for x in all_],
                    "n_new_tokens_each": [x["n_new_tokens"] for x in all_],
                    "stopped_each": [x["stopped_by_itself"] for x in all_],
                    "n_new_tokens": max(x["n_new_tokens"] for x in all_),
                    "stopped_by_itself": all(x["stopped_by_itself"] for x in all_), "seeds": seeds})
    assert out, "no gene has all its extra outputs"
    print(f"merged: {len(out)} genes x {1 + want} outputs (output 1 from the single-output run)")
    return out


def find_decoder():
    hits = glob.glob(str(pathlib.Path.home() / ".cache/huggingface/hub/models--google--cellgemma-e4b/snapshots/*/decoders/vcc"))
    if not hits:
        raise SystemExit("VCC decoder not found: download google/cellgemma-e4b decoders/vcc/* or pass --decoder")
    return hits[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outputs", help="folder of per-gene .json outputs from the notebook")
    ap.add_argument("--prompt", required=True, choices=sorted(SLOT), help="prompt wording the run used")
    ap.add_argument("--decoder", default=None, help="folder with the VCC decoder's config.json and model.safetensors")
    ap.add_argument("--out", default=str(ROOT / "data/processed"))
    ap.add_argument("--checks", default=str(ROOT / "results"))
    ap.add_argument("--status", default="preliminary", help="added to the checks file name until the setup is settled")
    ap.add_argument("--extra", default=None,
                    help="folder of extra single outputs (GENE__s2.json, ...) from the notebook's EXTRA_SAMPLES mode: "
                         "they join output 1 from OUTPUTS, and only genes with every extra output are kept")
    a = ap.parse_args()

    inputs = np.load(ROOT / "data/processed/cellgemma_vcc_inputs.npz")
    genes = [str(g).upper() for g in inputs["genes"]]
    gene_to_idx = {g: i for i, g in enumerate(genes)}
    dec_dir = pathlib.Path(a.decoder or find_decoder())
    md = {k.upper(): float(v) for k, v in json.load(open(dec_dir / "mean_delta_global.json")).items()}
    mean_vec = np.array([md[g] for g in genes], np.float32)
    decoder = Decoder(dec_dir)
    row_in = {str(n): i for i, n in enumerate(inputs["names"])}

    recs = sorted((json.loads(p.read_text()) for p in pathlib.Path(a.outputs).glob("*.json")),
                  key=lambda r: (r["stage"] != "pilot", r["name"]))
    if a.extra:
        recs = merge_extra(recs, pathlib.Path(a.extra))
    modes = {r["mode"] for r in recs}
    assert len(modes) == 1, f"mixed precision modes: {modes}"
    mode = modes.pop()
    ns = {r.get("n_samples", 1) for r in recs}
    assert len(ns) == 1, f"mixed numbers of outputs per gene: {ns}"
    n_samples = ns.pop()
    for r in recs:
        assert r.get("prior", "global") == a.prompt, f"{r['name']} was run with prompt {r.get('prior')}, not {a.prompt}"
        assert r["ctrl_idx"] == int(inputs["ctrl_idx"][row_in[r["name"]]]), f"control differs for {r['name']}"

    pred, first, ctrl, prior, n_up, n_down, rows = [], [], [], [], [], [], []
    for r in recs:
        c = inputs["ctrl"][row_in[r["name"]]].astype(np.float32)
        b = np.maximum(0.0, c + mean_vec)
        texts = r.get("texts", [r["text"]])
        lengths = r.get("n_new_tokens_each", [r["n_new_tokens"]])
        stopped = r.get("stopped_each", [r["stopped_by_itself"]])
        assert len(texts) == n_samples, f"{r['name']}: {len(texts)} outputs, expected {n_samples}"
        each = [reconstruct(t, b, decoder, SLOT[a.prompt], gene_to_idx) for t in texts]
        pred.append(np.mean([e[0] for e in each], axis=0)), first.append(each[0][0])
        ctrl.append(c), prior.append(b), n_up.append(each[0][1]), n_down.append(each[0][2])
        for k, (t, e) in enumerate(zip(texts, each)):
            rows.append({"stage": r["stage"], "gene": r["name"], "sample": k + 1,
                         "output": "complete" if stopped[k] else "cut_off", "n_new_tokens": lengths[k],
                         "minutes_for_gene": round(r["seconds"] / 60, 1), "n_up": e[1], "n_down": e[2],
                         "wrong_sign_share": round(e[3], 4), **checks(t, gene_to_idx)})

    base = mode.removesuffix(f"_x{n_samples}").removesuffix("_cellprompt")
    label = f"{base}_{a.prompt}_prompt_{n_samples}sample{'s' if n_samples > 1 else ''}"
    pathlib.Path(a.out).mkdir(parents=True, exist_ok=True)
    out = pathlib.Path(a.out) / f"cellgemma_vcc_{label}_predictions.npz"
    np.savez_compressed(out, genes=np.array(genes), names=np.array([r["name"] for r in recs]),
                        stage=np.array([r["stage"] for r in recs]),
                        stopped_by_itself=np.array([r["stopped_by_itself"] for r in recs]),
                        n_new_tokens=np.array([r["n_new_tokens"] for r in recs]),
                        mode=base, prompt_prior_wording=a.prompt, n_samples=n_samples,
                        pred_expr_sample1=np.array(first, "f4"), pred_expr=np.array(pred, "f4"),
                        ctrl=np.array(ctrl, "f4"), prior=np.array(prior, "f4"),
                        n_up=np.array(n_up), n_down=np.array(n_down))
    df = pd.DataFrame(rows)
    pathlib.Path(a.checks).mkdir(parents=True, exist_ok=True)
    chk = pathlib.Path(a.checks) / f"cellgemma_vcc_{label}{'_' + a.status if a.status else ''}_output_checks.csv"
    df.to_csv(chk, index=False)
    print(f"wrote {out} ({len(recs)} genes) and {chk}")
    t = df[df.stage == "test"]
    print(f"test outputs: {len(t)} ({n_samples} per gene); cut off at the token cap: {(t.output == 'cut_off').sum()}")
    cols = ["n_new_tokens", "n_genes_listed", "repeated_share", "repeated_share_q1", "repeated_share_q4",
            "top_10gram_count", "alternation", "same_sign_tail", "both_signs", "not_gene_words", "wrong_sign_share"]
    print(t.groupby("output")[cols].median().T.round(3).to_string())


if __name__ == "__main__":
    main()
