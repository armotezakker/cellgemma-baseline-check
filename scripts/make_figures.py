"""Release figures for the CellGemma VCC check. All labelled preliminary until the setup is settled.

    python scripts/make_figures.py all            # or: main | quality | animation
    python scripts/make_figures.py animation --run side_by_side --gene TSFM

Writes to figures/:
  fig1_pearson_delta.{pdf,svg,png} + _data.csv   dot chart, 95% intervals, every method
  fig2_list_quality.{pdf,svg,png}  + _data.csv   list quality vs position in the generated list
  fig3_list_animation_{global,cell,side_by_side}.{mp4,gif} + _data.csv
                                                 one generated list appearing gene by gene (15 s)

Inputs are the results/*.csv files and the raw notebook outputs under data/kaggle_output*/. The 4-sample
averaging run is picked up as soon as its per-gene results exist; until then its rows say "pending".
"""
import argparse
import json
import pathlib
import shutil
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from baselinefirst.stats import bootstrap_mean

ROOT = pathlib.Path(__file__).resolve().parents[1]
RES, FIG = ROOT / "results", ROOT / "figures"

# Same fixed lists as the notebook (crc32-seeded, chosen before any output existed).

# Colours: one accent for CellGemma, greys for everything else (validated blue/orange pair, CVD-safe).
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
BASE, CG, WRONG, NEUTRAL = "#4d4d4d", "#257de0", "#f47230", "#d4d4d4"

plt.rcParams.update({
    "font.family": ["Liberation Sans", "DejaVu Sans"], "font.size": 8, "axes.titlesize": 8.5,
    "axes.labelsize": 8, "xtick.labelsize": 7.5, "ytick.labelsize": 8, "axes.edgecolor": INK2,
    "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK, "text.color": INK,
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0, "svg.fonttype": "none", "pdf.fonttype": 42,
})


XLABEL = "Correlation with measured change (Pearson Δ)"


def preliminary(fig, size=7):
    """The only text kept inside a figure besides its labels: full captions are in the README."""
    fig.text(0.995, 0.995, "Preliminary", ha="right", va="top", fontsize=size, color=INK2, style="italic")


def save(fig, stem, tight=True):
    FIG.mkdir(exist_ok=True)
    for ext in ("pdf", "svg", "png"):
        fig.savefig(FIG / f"{stem}.{ext}", dpi=300, bbox_inches="tight" if tight else None, facecolor="white")
    plt.close(fig)
    print(f"wrote figures/{stem}.{{pdf,svg,png}}")


# ---------------------------------------------------------------- figure 1
# Both scoring conventions, side by side. The difference is only which control cells the
# measured change is counted from; see results/NOTES.md and the README caption.
CONVENTIONS = [("independent controls", "All genes, separate\ncontrol cells (ours)"),
               ("shared control", "All genes, shared control\n(report, Section M.3.3.2)"),
               ("DEGs, shared control", "Changed genes, shared control\n(report, Section 2.2)")]
SHORT_TITLE = {"independent controls": "All genes, separate controls",
               "shared control": "All genes, shared control",
               "DEGs, shared control": "Changed genes, shared control"}
ROWS = [  # (key in the reconciliation file, label, kind)
    ("no_change", "No change", "base"),
    ("training_mean", "Training mean", "base"),
    ("prompt_prior", "Mean shift in CellGemma's prompt", "base"),
    ("linear", "Linear model", "base"),
    ("cellgemma_global", "CellGemma, global prompt, 1 sample", "cg"),
    ("cellgemma_cell", "CellGemma, cell prompt, 1 sample", "cg"),
    ("cellgemma_cell_4", "CellGemma, cell prompt, 4 samples\n(30 knockdowns)", "cg"),
    ("split_half", "Split-half agreement (noise ceiling)", "ceiling"),
]
RECON = RES / "reconcile_report_scoring_per_gene.csv"
# The 4-output run covers 30 knockdowns and was pre-registered under the changed-gene reading only,
# so that row is drawn in the right-hand panel and left blank in the other two rather than re-scored
# under readings its decision rule never named.
AVG4 = RES / "averaging_test_v2_per_gene.csv"
AVG4_PANEL = "DEGs, shared control"


def fig1_values():
    assert RECON.exists(), f"missing {RECON}: run scripts/reconcile_report_scoring.py first"
    G = pd.read_csv(RECON)
    rows = []
    for convention, _ in CONVENTIONS:
        d = G[G.convention == convention]
        for key, label, kind in ROWS:
            if key == "cellgemma_cell_4":
                if convention != AVG4_PANEL or not AVG4.exists():
                    rows.append(dict(panel=convention, method=key, label=label, kind=kind, mean=np.nan,
                                     ci_low=np.nan, ci_high=np.nan, n_genes=0,
                                     note="not scored under this reading"))
                    continue
                v = pd.read_csv(AVG4)["cellgemma_4"].values
            else:
                v = d[d.method == key].value.values
            v = v[~np.isnan(v)] if len(v) else v
            if len(v) == 0:
                rows.append(dict(panel=convention, method=key, label=label, kind=kind, mean=np.nan,
                                 ci_low=np.nan, ci_high=np.nan, n_genes=0,
                                 note="not defined (predicts zero change)"))
                continue
            m, lo, hi, n = bootstrap_mean(v)
            rows.append(dict(panel=convention, method=key, label=label, kind=kind, mean=m, ci_low=lo,
                             ci_high=hi, n_genes=n, note=""))
    return pd.DataFrame(rows)


def _dots(ax, d, y, size=5.5, lw=1.4, fs=7, gap=0.02):
    ax.axvline(0, color=INK2, lw=0.6, zorder=1)
    ax.grid(axis="x", color=GRID, lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    for yi, (_, r) in zip(y, d.iterrows()):
        ax.axhline(yi, color="#f3f3f3", lw=0.5, zorder=0)
        if np.isnan(r["mean"]):
            ax.text(0.01, yi, r.note, va="center", ha="left", fontsize=fs, color=INK2, style="italic")
            continue
        col = CG if r.kind == "cg" else BASE
        ax.plot([r.ci_low, r.ci_high], [yi, yi], color=col, lw=lw, solid_capstyle="round", zorder=2)
        ax.plot(r["mean"], yi, "o", ms=size, mfc="white" if r.kind == "ceiling" else col, mec=col,
                mew=1.2 if size < 8 else 2.2, zorder=3)
        ax.text(r.ci_high + gap, yi, f"{r['mean']:.2f}", va="center", fontsize=fs, color=INK2)


def figure1():
    D = fig1_values()
    FIG.mkdir(exist_ok=True)
    D.to_csv(FIG / "fig1_pearson_delta_data.csv", index=False)
    fig, axes = plt.subplots(1, 3, figsize=(9.6, 2.9), sharey=True, gridspec_kw=dict(wspace=0.07))
    fig.subplots_adjust(left=0.225, right=0.985, top=0.84, bottom=0.17)
    preliminary(fig)
    y = np.arange(len(ROWS))[::-1]
    for ax, (convention, title) in zip(axes, CONVENTIONS):
        _dots(ax, D[D.panel == convention], y)
        ax.set_xlim(-0.05, 1.22)
        ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
        ax.set_title(title, loc="left", fontweight="bold", fontsize=7.5)
    fig.supxlabel(XLABEL + ", VCC test knockdowns", x=0.6, y=0.02, fontsize=8)
    axes[0].set_yticks(y, [lab for _, lab, _ in ROWS])
    for t, (_, _, kind) in zip(axes[0].get_yticklabels(), ROWS):
        t.set_color(CG if kind == "cg" else INK)
    axes[0].set_ylim(-0.6, len(ROWS) - 0.4)
    save(fig, "fig1_pearson_delta", tight=False)
    print(D[["panel", "label", "mean", "ci_low", "ci_high", "n_genes", "note"]].round(3).to_string(index=False))


LINKEDIN_LABELS = {"prompt_prior": "Average change given\nto CellGemma", "training_mean": "Training mean",
                   "linear": "Linear model", "cellgemma_global": "CellGemma (global prompt)",
                   "cellgemma_cell": "CellGemma (cell prompt)",
                   "split_half": "Split-half agreement\n(noise ceiling)"}


def figure1_linkedin(out=None):
    """Both conventions stacked, 4:5, phone-readable. Only rows with a score in both panels."""
    D = fig1_values()
    D = D[D["mean"].notna() & D.method.isin(LINKEDIN_LABELS)]
    order = [k for k, _, _ in ROWS if k in set(D.method)]
    fig, axes = plt.subplots(3, 1, figsize=(5.4, 6.75), dpi=200, sharex=True,
                             gridspec_kw=dict(hspace=0.30))
    fig.subplots_adjust(left=0.40, right=0.93, top=0.82, bottom=0.095)
    fig.text(0.035, 0.985, "One model, one set of\npredictions, three scores", fontsize=16, fontweight="bold", va="top")
    fig.text(0.035, 0.895, "Virtual Cell Challenge test knockdowns, one output each. The\n"
             "metric's definition moves scores more than the methods differ.",
             fontsize=9.5, color=INK2, va="top")
    preliminary(fig, size=11)
    y = np.arange(len(order))[::-1]
    for ax, (convention, title) in zip(axes, CONVENTIONS):
        d = D[D.panel == convention].set_index("method").loc[order].reset_index()
        _dots(ax, d, y, size=7, lw=2.0, fs=8.5, gap=0.035)
        ax.set_yticks(y, [LINKEDIN_LABELS[k] for k in order], fontsize=8.5)
        for t, kind in zip(ax.get_yticklabels(), d.kind):
            t.set_color(CG if kind == "cg" else INK)
        ax.set_ylim(-0.6, len(order) - 0.4)
        ax.set_xlim(-0.05, 1.18)
        ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
        ax.set_title(SHORT_TITLE[convention], loc="left", fontsize=9.5, fontweight="bold")
    axes[-1].tick_params(axis="x", labelsize=9.5)
    axes[-1].set_xlabel(XLABEL.replace(" (", "\n("), fontsize=10)
    out = pathlib.Path(out) if out else FIG
    out.mkdir(exist_ok=True)
    fig.savefig(out / "fig1_pearson_delta_linkedin.png", dpi=200, facecolor="white")
    plt.close(fig)
    print(f"wrote {out}/fig1_pearson_delta_linkedin.png (1080 x 1350)")


# ---------------------------------------------------------------- figure 4
# The pre-registered averaging test. Two panels on purpose: the left shows each method's score with its
# own interval, the right shows the paired difference that the decision rule was written about. Overlapping
# intervals on the left are NOT the test -- the methods are compared on the same knockdowns, so the paired
# interval on the right is the one that decides, and it is drawn with the per-knockdown differences behind it.
AVG_RESULT = RES / "averaging_test_v2.csv"
AVG_PER_GENE = RES / "averaging_test_v2_per_gene.csv"
FIG4_ROWS = [("linear", "Linear model", "base"),
             ("cellgemma_1", "CellGemma, 1 output", "cg"),
             ("cellgemma_4", "CellGemma, 4 outputs averaged", "cg")]
FIG4_GROUP = "primary: fresh 20"


def figure4():
    assert AVG_RESULT.exists(), f"missing {AVG_RESULT}: run scripts/averaging_test_v2.py first"
    R = pd.read_csv(AVG_RESULT)
    R = R[R.group == FIG4_GROUP]
    S = R[R.kind == "score"].set_index("method")
    d = R[(R.kind == "paired") & (R.method == "cellgemma_4 - linear")].iloc[0]
    G = pd.read_csv(AVG_PER_GENE)
    diffs = (G.cellgemma_4 - G.linear).values
    n = int(d["n"])

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.4, 2.35),
                                 gridspec_kw=dict(width_ratios=[1.25, 1], wspace=0.42))
    fig.subplots_adjust(left=0.245, right=0.985, top=0.80, bottom=0.26)
    preliminary(fig)

    y = np.arange(len(FIG4_ROWS))[::-1]
    ax.axvline(0, color=INK2, lw=0.6, zorder=1)
    ax.grid(axis="x", color=GRID, lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    for yi, (key, _, kind) in zip(y, FIG4_ROWS):
        r = S.loc[key]
        col = CG if kind == "cg" else BASE
        ax.plot([r.ci_low, r.ci_high], [yi, yi], color=col, lw=1.6, solid_capstyle="round", zorder=2)
        ax.plot(r["mean"], yi, "o", ms=6, color=col, zorder=3)
        ax.text(r.ci_high + 0.012, yi, f"{r['mean']:.2f}", va="center", fontsize=7.5, color=INK2)
    ax.set_yticks(y, [lab for _, lab, _ in FIG4_ROWS])
    for t, (_, _, kind) in zip(ax.get_yticklabels(), FIG4_ROWS):
        t.set_color(CG if kind == "cg" else INK)
    ax.set_ylim(-0.6, len(FIG4_ROWS) - 0.4)
    ax.set_xlim(-0.08, 0.30)
    ax.set_xticks([0, 0.1, 0.2])
    ax.set_title(f"Score on the same {n} knockdowns", loc="left", fontweight="bold", fontsize=8)
    ax.set_xlabel(XLABEL.replace("Correlation with", "Correlation with\n"), fontsize=7.5)

    # the paired difference: every knockdown's own difference, then the mean and its interval
    bx.axvline(0, color=INK2, lw=0.9, zorder=1)
    bx.grid(axis="x", color=GRID, lw=0.5, zorder=0)
    bx.set_axisbelow(True)
    rng = np.random.default_rng(0)
    bx.scatter(diffs, 0.42 + rng.uniform(-0.1, 0.1, len(diffs)), s=11, facecolor=NEUTRAL,
               edgecolor="white", linewidth=0.4, zorder=2)
    bx.plot([d.ci_low, d.ci_high], [0, 0], color=CG, lw=2.0, solid_capstyle="round", zorder=3)
    bx.plot(d["mean"], 0, "o", ms=7, color=CG, zorder=4)
    bx.text(-0.315, -0.34, f"{d['mean']:+.3f}  [{d.ci_low:+.3f}, {d.ci_high:+.3f}]",
            ha="left", va="top", fontsize=7.5, color=INK)
    bx.text(-0.315, -0.58, f"spans zero: higher on {int(d.higher)} of {n} knockdowns", ha="left",
            va="top", fontsize=7.5, color=INK2, style="italic")
    bx.set_yticks([])
    bx.set_ylim(-0.95, 0.75)
    bx.set_xlim(-0.33, 0.33)
    bx.set_title("CellGemma (4) \u2212 linear, paired", loc="left", fontweight="bold", fontsize=8)
    bx.set_xlabel("Difference per knockdown", fontsize=7.5)
    bx.spines["left"].set_visible(False)

    save(fig, "fig4_averaging_test", tight=False)
    pd.concat([S.reset_index(), R[R.kind == "paired"]]).to_csv(FIG / "fig4_averaging_test_data.csv", index=False)
    print(R.round(3).to_string(index=False))


# ---------------------------------------------------------------- list parsing (shared by figures 2 and 3)
def output_dir(folder):
    hits = sorted(ROOT.glob(f"data/kaggle_output*/cellgemma_outputs/{folder}"))
    assert hits, f"no outputs folder {folder} under data/kaggle_output*/"
    # The most complete download wins. Folder names sort badly ("v9" after "v12"), and each run
    # carries every earlier gene forward, so the largest folder is the newest one.
    return max(hits, key=lambda d: (len(list(d.glob("*.json"))), d.name))


class Truth:
    def __init__(self):
        z = np.load(ROOT / "data/processed/vcc.npz", allow_pickle=True)
        i = np.load(ROOT / "data/processed/cellgemma_vcc_inputs.npz", allow_pickle=True)
        assert (z["genes"] == i["genes"]).all()
        self.genes = [str(g).upper() for g in z["genes"]]
        self.idx = {g: k for k, g in enumerate(self.genes)}
        self.test = {str(t): k for k, t in enumerate(z["test"])}
        self.D, self.fdr = z["D_test"], z["fdr"]
        self.ctrl = {str(n): i["ctrl"][k] for k, n in enumerate(i["names"])}

    def entries(self, name, text):
        """One row per listed +/-GENE: position, gene, sign, repeat, unexpressed, truly changed, sign right."""
        t, kd = self.test[name], self.idx.get(name.upper(), -1)
        seen, rows = set(), []
        for w in text.split():
            s, g = w[:1], w[1:].upper()
            if s not in "+-" or not s or g not in self.idx:
                continue
            j = self.idx[g]
            changed = bool(self.fdr[t, j] < 0.05 and j != kd)
            true_up = self.D[t, j] > 0
            rows.append(dict(pos=len(rows) + 1, gene=g, sign=s, repeat=g in seen,
                             unexpressed=bool(self.ctrl[name][j] == 0), changed=changed,
                             right=bool((s == "+") == true_up) if changed else np.nan))
            seen.add(g)
        return pd.DataFrame(rows)


def load_run(truth, folder):
    out = {}
    for p in sorted(output_dir(folder).glob("*.json")):
        r = json.loads(p.read_text())
        if r["stage"] != "test":
            continue
        out[r["name"]] = (truth.entries(r["name"], r.get("text") or r["texts"][0]), r["stopped_by_itself"])
    return out


# ---------------------------------------------------------------- figure 2
# Position is measured as a share of each list's own length (tenths). With absolute positions, short lists drop
# out further along, so later bins hold only the knockdowns with long lists (survivorship), which changed the
# picture on the 20-gene cell-prompt run. With tenths, every list counts in every bin.
NBIN = 10


def bin_stats(run, rng, n_boot=2000):
    names = list(run)
    C = np.zeros((len(names), NBIN, 5))
    for a, n in enumerate(names):
        e = run[n][0]
        e = e.assign(bin=((e.pos - 1) * NBIN // len(e)).clip(0, NBIN - 1))
        g = e.groupby("bin")
        c = pd.DataFrame({"n": g.size(), "rep": g.repeat.sum(), "unexp": g.unexpressed.sum(),
                          "chg": g.changed.sum(), "right": g.right.sum(min_count=0)}).reindex(range(NBIN), fill_value=0)
        C[a] = c.values
    B = rng.integers(0, len(names), (n_boot, len(names)))  # resample whole lists, not single genes
    rows = []
    for b in range(NBIN):
        x, xb = C[:, b, :], C[B][:, :, b, :]
        r = dict(bin=b + 1, from_pct=10 * b, to_pct=10 * (b + 1), n_lists=len(names), n_entries=int(x[:, 0].sum()),
                 n_changed_entries=int(x[:, 3].sum()))
        for key, num, den in (("sign_right", 4, 3), ("repeated", 1, 0), ("unexpressed", 2, 0)):
            r[key] = x[:, num].sum() / x[:, den].sum()
            bs = xb[:, :, num].sum(1) / np.maximum(xb[:, :, den].sum(1), 1e-9)
            r[f"{key}_low"], r[f"{key}_high"] = np.percentile(bs, [2.5, 97.5])
        rows.append(r)
    return pd.DataFrame(rows)


def change_first_to_last(run, rng, n_boot=4000):
    """Change from the first to the last tenth of each list (pooled over lists), 95% interval resampling lists."""
    rows = []
    for measure, col, den in (("sign_right", "right", "changed"), ("repeated", "repeat", None),
                              ("unexpressed", "unexpressed", None)):
        A = []
        for e, _ in run.values():
            b = ((e.pos - 1) * NBIN // len(e)).clip(0, NBIN - 1)
            f, l = e[b == 0], e[b == NBIN - 1]
            nf, nl = (f[den].sum(), l[den].sum()) if den else (len(f), len(l))
            A.append([np.nansum(f[col].astype(float)), nf, np.nansum(l[col].astype(float)), nl])
        A = np.array(A, float)
        est = lambda X: X[:, 2].sum() / X[:, 3].sum() - X[:, 0].sum() / X[:, 1].sum()
        bs = [est(A[rng.integers(0, len(A), len(A))]) for _ in range(n_boot)]
        rows.append(dict(measure=measure, first_tenth=A[:, 0].sum() / A[:, 1].sum(), last_tenth=A[:, 2].sum() / A[:, 3].sum(),
                         change=est(A), ci_low=np.percentile(bs, 2.5), ci_high=np.percentile(bs, 97.5), n_lists=len(A)))
    return pd.DataFrame(rows)


def figure2():
    truth, rng = Truth(), np.random.default_rng(0)
    g, c = load_run(truth, "vcc_bf16"), load_run(truth, "vcc_bf16_cellprompt")
    runs = {"Global prompt": g, "Cell prompt": c}
    if set(c) < set(g):   # while the cell run covers fewer genes, add global on that subset (data only)
        runs[f"Global prompt, same {len(c)} genes"] = {k: g[k] for k in c}
    S = pd.concat([bin_stats(r, rng).assign(run=k, median_length=int(np.median([len(e) for e, _ in r.values()])),
                                            n_cut_off=int(sum(not st for _, st in r.values())))
                   for k, r in runs.items()], ignore_index=True)
    FIG.mkdir(exist_ok=True)
    S.to_csv(FIG / "fig2_list_quality_data.csv", index=False)
    colours = {"Global prompt": CG, "Cell prompt": WRONG}
    panels = [("sign_right", "Sign right\n(truly changed genes)", (0.3, 0.85)),
              ("repeated", "Already listed\nearlier", (0, 0.35)),
              ("unexpressed", "Not expressed in the\nprompt's control cells", (0, 0.35))]
    fig, axes = plt.subplots(3, 1, figsize=(3.6, 4.6), sharex=True, gridspec_kw=dict(hspace=0.16))
    fig.subplots_adjust(left=0.2, right=0.96, top=0.875, bottom=0.1)
    preliminary(fig)
    x = np.arange(NBIN) * 10 + 5
    handles = []
    for run, d in S[S.run.isin(colours)].groupby("run", sort=False):
        col = colours[run]
        for ax, (k, lab, lim) in zip(axes, panels):
            ax.fill_between(x, d[f"{k}_low"], d[f"{k}_high"], color=col, alpha=0.15, lw=0)
            ax.plot(x, d[k], color=col, lw=1.5, marker="o", ms=2.5)
        n, med, cut = len(runs[run]), d.median_length.iloc[0], d.n_cut_off.iloc[0]
        handles.append(Line2D([], [], color=col, lw=1.5, marker="o", ms=2.5,
                              label=f"{run}: {n} lists, median {med:,} genes, {cut} cut off"))
    axes[0].legend(handles=handles, loc="lower left", bbox_to_anchor=(-0.02, 1.02), frameon=False, fontsize=6.8,
                   handlelength=1.8, borderaxespad=0)
    axes[0].axhline(0.5, color=INK2, lw=0.6, ls=(0, (3, 2)))
    axes[0].text(1, 0.5, "chance", color=INK2, fontsize=6.5, va="bottom")
    for ax, (k, lab, lim) in zip(axes, panels):
        ax.set_ylim(*lim)
        ax.set_ylabel(lab)
        ax.grid(axis="y", color=GRID, lw=0.5)
        ax.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1, decimals=0))
        ax.tick_params(axis="y", labelsize=7)
    axes[2].set_xlim(0, 100)
    axes[2].set_xticks(range(0, 101, 20))
    axes[2].xaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(100, decimals=0))
    axes[2].set_xlabel("Position in the generated list (share of the list's length)")
    fig.align_ylabels(axes)
    C = pd.concat([change_first_to_last(r, rng).assign(run=k) for k, r in runs.items()], ignore_index=True)
    C.to_csv(FIG / "fig2_list_quality_change.csv", index=False)
    save(fig, "fig2_list_quality", tight=False)
    print(S.groupby("run", sort=False)[["sign_right", "repeated", "unexpressed"]].agg(["first", "last"]).round(3))


# ---------------------------------------------------------------- figure 3 (animation)
def pick_representative(run):
    """Most typical list: closest to the run's medians in length, number of truly changed genes listed and
    overall sign accuracy (sum of rank distances)."""
    d = pd.DataFrame({n: dict(length=len(e), changed=e.changed.sum(), acc=e.right.mean())
                      for n, (e, _) in run.items()}).T.astype(float)
    r = d.rank()
    score = sum((r[c] - r[c].median()).abs() for c in r)
    return score.idxmin(), d, score


RUN_FOLDER = {"global": "vcc_bf16", "cell": "vcc_bf16_cellprompt"}


def figure3(variant="global", gene=None, seconds=15, fps=20, hold=2.0):
    """variant: 'global' or 'cell' (one list), or 'side_by_side' (same knockdown, both prompts)."""
    truth = Truth()
    runs = {k: load_run(truth, f) for k, f in RUN_FOLDER.items()}
    shown = ["global", "cell"] if variant == "side_by_side" else [variant]
    if gene is None:
        if variant == "side_by_side":
            # the gene each single-prompt rule picks, if they agree; otherwise most typical in both runs together
            picks = {pick_representative(runs[k])[0] for k in shown}
            common = sorted(set(runs["global"]) & set(runs["cell"]))
            if len(picks) == 1 and picks <= set(common):
                gene = picks.pop()
            else:
                gene = sum(pick_representative({g: runs[k][g] for g in common})[2] for k in shown).idxmin()
        else:
            gene = pick_representative(runs[variant])[0]
    cols_data = []
    for k in shown:
        E, stopped = runs[k][gene]
        cols_data.append((k, E, stopped))
        print(f"{variant}: {gene}, {k} prompt: {len(E)} genes listed, {int(E.changed.sum())} truly changed, "
              f"sign right {E.right.mean():.3f}, {'stopped by itself' if stopped else 'cut off'}")
    FIG.mkdir(exist_ok=True)
    stem = f"fig3_list_animation_{variant}"
    pd.concat([E.assign(prompt=k) for k, E, _ in cols_data]).to_csv(FIG / f"{stem}_data.csv", index=False)
    n_max = max(len(E) for _, E, _ in cols_data)
    ncol = len(cols_data)

    W, H, dpi = (8.0, 5.8, 100) if ncol == 1 else (12.8, 6.4, 100)
    fig = plt.figure(figsize=(W, H), dpi=dpi, facecolor="white")
    fig.text(0.03, 0.965, f"CellGemma's generated list for knockdown of {gene} (VCC test gene)", fontsize=12,
             fontweight="bold", va="top")
    what = "global prompt vs cell prompt" if ncol == 2 else f"{shown[0]} prompt"
    fig.text(0.03, 0.925, f"Preliminary · {what} · 1 sample",
             fontsize=8.5, color=INK2, va="top")
    fig.legend(handles=[Patch(color=CG, label="Sign right"), Patch(color=WRONG, label="Sign wrong"),
                        Patch(color=NEUTRAL, label="Gene not truly changed (FDR ≥ 0.05)")],
               loc="upper left", bbox_to_anchor=(0.025, 0.905), frameon=False, fontsize=8.5, ncol=3,
               handlelength=1.1, columnspacing=1.5)
    cols = 80 if ncol == 1 else 100
    rgb = {0: NEUTRAL, 1: CG, 2: WRONG}
    rgb = {k: np.array(matplotlib.colors.to_rgb(v)) for k, v in rgb.items()}
    rows_max = int(np.ceil(n_max / cols))
    colw = 0.94 / ncol
    # same square size in both columns, so list lengths compare directly
    px = int(min((colw - 0.03) * W * dpi / cols, 0.36 * H * dpi / rows_max))
    gap = 1
    panels = []
    for j, (k, E, stopped) in enumerate(cols_data):
        x0 = 0.03 + j * colw
        n = len(E)
        state = np.where(E.changed, np.where(E.right == 1, 1, 2), 0)
        rows = int(np.ceil(n / cols))
        img = np.ones((rows_max * px, cols * px, 3))
        gw, gh = cols * px / (W * dpi), rows_max * px / (H * dpi)
        top = 0.785
        fig.text(x0, top + 0.035, f"{k.capitalize()} prompt · 1 sample · "
                 f"{'stopped by itself' if stopped else 'cut off at the 8,192-token cap'}",
                 fontsize=10, fontweight="bold", va="bottom")
        axg = fig.add_axes([x0, top - gh, gw, gh])
        axg.set_axis_off()
        im = axg.imshow(img, interpolation="nearest", aspect="auto")
        counter = fig.text(x0, top - gh - 0.012, "", fontsize=9, va="top", family="DejaVu Sans Mono")
        axl = fig.add_axes([x0 + 0.06, 0.09, colw - 0.09, 0.2])
        axl.set_xlim(0, n_max * 1.02)
        axl.set_ylim(0.3, 1.0)
        axl.axhline(0.5, color=INK2, lw=0.7, ls=(0, (3, 2)))
        axl.text(n_max * 1.01, 0.5, "chance", color=INK2, fontsize=7.5, va="bottom", ha="right")
        axl.grid(axis="y", color=GRID, lw=0.5)
        axl.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1, decimals=0))
        axl.set_xlabel("Position in the list (gene number)", fontsize=8)
        axl.set_ylabel("Sign right", fontsize=8)
        axl.tick_params(labelsize=7.5)
        (l_cum,) = axl.plot([], [], color=BASE, lw=1.0)
        (l_roll,) = axl.plot([], [], color=CG, lw=1.8)
        axl.legend(handles=[Line2D([], [], color=CG, lw=1.8, label="Last 100 truly changed genes"),
                            Line2D([], [], color=BASE, lw=1.0, label="All so far")],
                   loc="upper right", frameon=False, fontsize=7.5, ncol=2)
        chg = E.changed.values
        right = np.nan_to_num(E.right.values.astype(float))
        ci = np.flatnonzero(chg)
        panels.append(dict(E=E, n=n, state=state, img=img, im=im, counter=counter, l_cum=l_cum, l_roll=l_roll,
                           chg=chg, nchg=np.cumsum(chg), cum=np.cumsum(right) / np.maximum(np.cumsum(chg), 1),
                           roll_pos=E.pos.values[ci],
                           roll=pd.Series(right[ci]).rolling(100, min_periods=100).mean().values, shown=0))

    n_draw = int(round((seconds - hold) * fps))
    n_frames = int(round(seconds * fps))
    frames = []
    for f in range(n_frames):
        # same speed (genes per second) in every column, so a shorter list finishes earlier
        upto_all = n_max if f >= n_draw - 1 else int(np.ceil(n_max * (f + 1) / n_draw))
        for P in panels:
            upto = min(upto_all, P["n"])
            for k in range(P["shown"], upto):
                r, c = divmod(k, cols)
                P["img"][r * px:(r + 1) * px - gap, c * px:(c + 1) * px - gap] = rgb[P["state"][k]]
            P["shown"] = upto
            P["im"].set_data(P["img"])
            ok = P["chg"][:upto] & (P["nchg"][:upto] >= 20)  # start once 20 truly changed genes are in
            P["l_cum"].set_data(P["E"].pos.values[:upto][ok], P["cum"][:upto][ok])
            kk = np.searchsorted(P["roll_pos"], upto, side="right")
            P["l_roll"].set_data(P["roll_pos"][:kk], P["roll"][:kk])
            last = P["E"].iloc[upto - 1]
            acc = P["cum"][upto - 1] if P["chg"][:upto].any() else np.nan
            end = "   (end of list)" if upto == P["n"] and upto_all > P["n"] else ""
            P["counter"].set_text(f"gene {upto:>5,} of {P['n']:,}{end}\nlatest {'+' if last.sign == '+' else '−'}"
                                  f"{last.gene:<9}  right so far {acc:5.1%}")
        fig.canvas.draw()
        frames.append(np.asarray(fig.canvas.buffer_rgba())[:, :, :3].copy())
    plt.close(fig)
    write_video(frames, fps, stem)


def write_video(frames, fps, stem):
    h, w = frames[0].shape[:2]
    h2, w2 = h - h % 2, w - w % 2
    ff = shutil.which("ffmpeg")
    assert ff, "ffmpeg is needed for the MP4"
    p = subprocess.Popen([ff, "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", f"{w2}x{h2}",
                          "-r", str(fps), "-i", "-", "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "18",
                          "-movflags", "+faststart", str(FIG / f"{stem}.mp4")], stdin=subprocess.PIPE)
    for fr in frames:
        p.stdin.write(fr[:h2, :w2].tobytes())
    p.stdin.close()
    assert p.wait() == 0
    from PIL import Image
    step = 2  # GIF at half the frame rate, same length, to keep the file small
    gif = [Image.fromarray(fr).convert("P", palette=Image.Palette.ADAPTIVE, colors=32) for fr in frames[::step]]
    gif[0].save(FIG / f"{stem}.gif", save_all=True, append_images=gif[1:], loop=0,
                duration=int(1000 * step / fps), optimize=True)
    Image.fromarray(frames[-1]).save(FIG / f"{stem}_last_frame.png")
    print(f"wrote figures/{stem}.{{mp4,gif}} ({len(frames)} frames, {len(frames) / fps:.1f} s) and the last frame")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("which", choices=["all", "main", "quality", "animation", "linkedin", "averaging"])

    ap.add_argument("--run", default=None, choices=["global", "cell", "side_by_side"],
                    help="animation to make (default with 'all' or 'animation': all three)")
    ap.add_argument("--gene", default=None, help="gene for the animation (default: the most typical list)")
    a = ap.parse_args()
    if a.which in ("all", "main"):
        figure1()
    if a.which in ("averaging", "all"):
        figure4()
    if a.which in ("linkedin", "all"):
        figure1_linkedin()
    if a.which in ("all", "quality"):
        figure2()
    if a.which in ("all", "animation"):
        for v in ([a.run] if a.run else ["global", "cell", "side_by_side"]):
            figure3(v, a.gene)


if __name__ == "__main__":
    main()
