# Results notes: CellGemma on VCC

**Status: preliminary.** Every CellGemma number here comes from one setup: the "global" prompt wording, **1 sampled
output per gene**, bf16 on free Kaggle T4 GPUs. That setup differs from the report's in ways that may lower CellGemma's
scores (see "Open questions"). These numbers are not a verdict on CellGemma.

Files: `cellgemma_vcc_bf16_global_prompt_1sample_preliminary_{summary,per_gene,by_cutoff,output_checks}.csv`.

## Global prompt, 1 sample, preliminary (100 VCC test genes)
Mean over genes, 95% bootstrap interval. "Mean shift in prompt" is the prior CellGemma is given in its own prompt.

| Measure | CellGemma (global prompt, 1 sample, preliminary) | Mean shift in prompt | Training mean | Linear |
|---|---|---|---|---|
| Pearson Δ, all genes | 0.084 [0.063, 0.107] | 0.172 [0.139, 0.206] | 0.163 [0.129, 0.198] | 0.225 [0.171, 0.282] |
| Pearson Δ, changed genes | 0.135 [0.102, 0.170] | 0.263 [0.215, 0.310] | 0.255 [0.207, 0.303] | 0.311 [0.248, 0.376] |
| Top-50 overlap | 0.057 [0.045, 0.071] | 0.113 [0.095, 0.132] | 0.109 [0.091, 0.128] | 0.184 [0.144, 0.229] |
| MAE, all genes (lower is better) | 0.049 [0.046, 0.051] | 0.025 [0.022, 0.028] | 0.025 [0.022, 0.029] | 0.024 [0.021, 0.027] |

**Cut-off status:** 74 of 100 outputs hit the 8,192-token cap (kept and decoded as written, as in the model card's code).
Split by status (descriptive only; the groups are different genes), Pearson Δ all genes:

| | Cut off (74) | Complete (26) |
|---|---|---|
| CellGemma (global prompt, 1 sample, preliminary) | 0.089 | 0.071 |
| Mean shift in prompt | 0.171 | 0.173 |
| Linear | 0.233 | 0.203 |

## List quality falls with length
Checks on the full text of each output (`..._output_checks.csv`, made by `scripts/rebuild_cellgemma_predictions.py`):
- **No loops.** No run of 10 consecutive words appears twice in any output.
- **More repeats later in the list.** In cut-off outputs, the share of genes already listed earlier rises from 5% in the
  first quarter of the list to 26% in the last quarter (complete outputs: 4% to 11%).
- **More genes the cell does not express.** In cut-off outputs, the share of listed genes with zero expression in the
  prompt's control profile rises from 9% in the first quarter to 28% in the last.
- **Signs drift towards chance.** Among listed genes that truly changed (FDR < 0.05), the + or − is right 65% of the time in
  the first quarter of cut-off outputs and 53% in the last.
- **Decoder sign flips.** About 42% of listed genes get a decoded change of the opposite sign to their + or −, in both
  cut-off and complete outputs. A community rerun reports 41.7% on VCC, so this comes from the released decoder.
- Cut-off outputs list a median of about 3,900 genes; complete ones about 2,200.

## Open questions before any conclusion
1. **Prompt wording.** The report does not say which wording it used for VCC. Its Table M.2 links the "cell line" wording to
   unseen perturbations, and a community rerun used it with a "Cell name: H1" line. A 20-gene rerun with that prompt is next.
2. **One output vs an average.** The report scores averaged predictions; the community averages 16 outputs per gene. A single
   sampled output is noisier. A 10-gene test with 4 outputs per gene is planned.
3. **Cut-offs.** 74% here against 19.5% in the community rerun. Cause not known.

See `LIMITATIONS.md` for the full list.
