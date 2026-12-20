# Results notes: CellGemma on VCC

**Status: preliminary.** CellGemma was run twice over all 100 VCC test genes, **1 sampled output per gene**, bf16 on
free Kaggle T4 GPUs: once with the "global" prompt wording and once with the "cell line" wording. A 10-gene averaging
test (cell prompt, 4 outputs per gene) is also below. The setup still differs from the report's in ways that may lower
CellGemma's scores (see "Open questions"). These numbers are not a verdict on CellGemma.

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

## List quality along the list (1 sample, preliminary): declines with both prompts
This section describes the lists CellGemma wrote in **our** runs (1 sampled list per knockdown). With 100 lists per
prompt, sign accuracy declines along the list with **both** wordings, the global prompt more steeply. An earlier
20-gene cell-prompt run could not show this; the full run can.

**Global prompt, 1 sample (100 test genes).** From the full text of each output (`..._output_checks.csv`, made by
`scripts/rebuild_cellgemma_predictions.py`):
- **No loops.** No run of 10 consecutive words appears twice in any output.
- **More repeats later in the list.** In cut-off outputs, the share of genes already listed earlier rises from 5% in the
  first quarter of the list to 26% in the last quarter (complete outputs: 4% to 11%).
- **More genes the cell does not express.** In cut-off outputs, the share of listed genes with zero expression in the
  prompt's control profile rises from 9% in the first quarter to 28% in the last.
- **Signs drift towards chance.** Among listed genes that truly changed (FDR < 0.05), the + or − is right 65% of the time in
  the first quarter of cut-off outputs and 53% in the last.
- Cut-off outputs list a median of about 3,900 genes; complete ones about 2,200.
- In the most typical global-prompt list (CYFIP1, picked by rule), sign accuracy over the last 100 truly changed genes
  falls from about 90% at the start to chance by gene 2,500 (`figures/fig3_list_animation_global`).

**Both prompts, first to last tenth of each list** (`figures/fig2_list_quality`, numbers in
`figures/fig2_list_quality_change.csv`; 95% intervals resample whole lists):

| Change, first to last tenth | Global, 100 lists | Cell, 100 lists |
|---|---|---|
| Sign right (truly changed genes) | **−14 points [−19, −8]** | **−10 points [−16, −4]** |
| Already listed earlier | +24 [+23, +26] | +18 [+15, +21] |
| Not expressed in the control cells | +23 [+21, +25] | +12 [+10, +14] |

- **Sign accuracy falls with both prompts:** 72% to 59% (global) and 72% to 62% (cell). Both intervals exclude zero.
  The two declines overlap, so the global prompt's steeper fall is a trend, not a clear difference.
- **Repeats and unexpressed genes:** these rise clearly with **both** prompts, less steeply with the cell prompt.
  Cell-prompt lists are also shorter (median 2,603 genes against 3,913) and are cut off far less often (16 against 74).
- The most typical cell-prompt list is now RBPJ (2,526 genes, stopped by itself, 53% sign right over its truly changed
  genes; `figures/fig3_list_animation_cell`). CYFIP1 is still the side-by-side gene, where the cell list stops by itself
  at 2,372 genes against 3,908 cut off under global (`figures/fig3_list_animation_side_by_side`). One gene and one
  sample: an illustration, not evidence.

**Decoder sign flips (both prompts).** About 42% of listed genes get a decoded change of the opposite sign to their + or −,
in cut-off and complete outputs alike. A community rerun reports 41.7% on VCC, so this comes from the released decoder.

**Method note: measure position as a share of each list.** Binning by absolute position (gene 1–250, 251–500, ...) is
misleading: short lists drop out, so later bins hold only the knockdowns with long lists. On an earlier 20-gene
cell-prompt run this made sign accuracy seem to *rise* along the list (from 58% to 72%), only because the long lists came
from easy knockdowns (MED15, TSFM). Figure 2 uses tenths of each list, so every list counts in every bin.

## Cell prompt vs global prompt, 1 sample, preliminary (all 100 test genes)
The full test set was run a second time with the "cell line" wording plus `Cell name: H1`. The mean-shift numbers in the
prompt are the same in both runs: the model ships only `mean_delta_global.json`, and VCC is all one cell line. So this
changes the prompt text only, not the prior. Files: `cellgemma_vcc_bf16_cell_prompt_1sample_preliminary_*.csv`, and the
paired comparison `cellgemma_vcc_bf16_cell_prompt_1sample_preliminary_vs_bf16_global_prompt_1sample_preliminary_{summary,per_gene}.csv`
(made by `scripts/compare_cellgemma_prompts.py`). The run took four Kaggle sessions (versions 10-12 plus the first 20
genes), resuming each time; every finished gene is carried forward unchanged.

**Cut-offs drop a lot:** 16 of 100 cut off with the cell prompt, 74 of 100 with the global prompt. Of the 74 cut off
under global, 62 finished by themselves under cell; 4 genes went the other way.

Mean over the 100 genes; differences are paired, 95% bootstrap interval.

| Measure | Cell prompt | Global prompt | Cell minus global | Mean shift in prompt | Linear |
|---|---|---|---|---|---|
| Pearson Δ, all genes | 0.081 [0.061, 0.103] | 0.084 [0.063, 0.107] | −0.003 [−0.013, +0.007] | 0.172 | 0.225 |
| Pearson Δ, changed genes (97) | 0.124 [0.086, 0.162] | 0.135 [0.102, 0.170] | −0.011 [−0.035, +0.013] | 0.263 | 0.311 |
| Top-50 overlap (97) | 0.073 [0.059, 0.089] | 0.057 [0.045, 0.071] | +0.016 [+0.007, +0.026] | 0.113 | 0.184 |
| MAE, all genes (lower is better) | 0.042 [0.040, 0.046] | 0.049 [0.046, 0.051] | −0.006 [−0.008, −0.004] | 0.025 | 0.024 |

- **Fewer cut-offs did not raise the correlation.** The two prompts are the same within noise on Pearson Δ, and the cell
  prompt is higher on exactly 50 of 100 genes.
- The cell prompt is slightly better on top-50 overlap and on error, both small but with intervals clear of zero.
- Both prompts stay below the mean shift they are given in their own prompt (cell −0.091 [−0.114, −0.068];
  global −0.088 [−0.110, −0.066], Pearson Δ all genes).
- Error (MAE) is smaller with the cell prompt but still about 1.7 times the baselines'.
- This replaces an earlier 20-gene comparison, whose point estimates were noisier but pointed the same way.

## Averaging test: cell prompt, 4 samples vs 1 sample, preliminary (same 10 test genes)
Ten genes from the cell-prompt rerun (ADNP, CD276, FIBP, LBR, MED15, RRM2, SCCPDH, SETDB1, TOR1A, ZNF32). Output 1 is
the existing cell-prompt output; outputs 2–4 were generated one after another with the same prompt, control profile and
settings, and their own seeds (crc32 of `"<gene>|sample<k>"`). Each output is decoded, and the 4 decoded profiles are
averaged. Files: `cellgemma_vcc_bf16_cell_prompt_4samples_preliminary_{summary,per_gene,by_cutoff,output_checks}.csv` and
`cellgemma_vcc_bf16_cell_prompt_4samples_preliminary_vs_bf16_global_prompt_1sample_preliminary_{summary,per_gene}.csv`.

**Cut-off status:** 10 of 40 outputs hit the 8,192-token cap (MED15 4 of 4, TOR1A 3, SCCPDH 2, CD276 1); 4 of the 10
genes have at least one cut-off output. All were kept and decoded as written.

Mean over the 10 genes, 95% bootstrap interval. Pearson Δ, all genes:

| Method | Pearson Δ |
|---|---|
| Training mean | 0.153 [0.061, 0.259] |
| Mean shift in prompt | 0.165 [0.076, 0.268] |
| Linear | 0.231 [0.106, 0.403] |
| CellGemma, global prompt, 1 sample | 0.072 [0.019, 0.134] |
| CellGemma, cell prompt, 1 sample (output 1) | 0.074 [0.022, 0.137] |
| **CellGemma, cell prompt, average of 4** | **0.106 [0.027, 0.202]** |
| Split-half agreement | 0.614 [0.432, 0.790] |

Paired differences, same genes (average of 4 minus each):

| Average of 4 minus | Pearson Δ, all genes | Pearson Δ, changed genes | MAE, all genes |
|---|---|---|---|
| Output 1 alone | +0.032 [−0.002, +0.069] | +0.073 [+0.009, +0.158] | −0.004 [−0.007, −0.002] |
| Training mean | −0.047 [−0.090, −0.008] | −0.072 [−0.203, +0.103] | +0.014 [+0.011, +0.018] |
| Mean shift in prompt | −0.059 [−0.101, −0.020] | −0.078 [−0.206, +0.098] | +0.014 [+0.011, +0.018] |
| Linear | −0.125 [−0.218, −0.050] | −0.191 [−0.296, −0.089] | +0.015 [+0.010, +0.019] |
| Global prompt, 1 sample | +0.034 [+0.002, +0.071] | +0.053 [−0.034, +0.168] | −0.012 [−0.015, −0.007] |

**Conclusion (preliminary): averaging 4 outputs gives +0.03, small and not clearly above zero, still below all baselines.**
- The average is higher than output 1 on 6 of 10 genes.
- On changed genes the gain is larger (+0.07) and its interval excludes zero, but that interval is wide.
- Averaging lowers the error a little, but the error stays clearly above every baseline's.
- 10 genes is a small sample. We did not test 16 outputs (the community rerun's number); the gain from 4 to 16 is unknown.

## Reconciliation with the report's own VCC number (separate from our main scoring)
The report gives CellGemma 0.156 ± 0.016 Pearson Δ on VCC ("Unseen gene KD", Table A.5), with mean shift 0.108 ± 0.008,
split-half upper bound 0.923 ± 0.004 and control cell −0.004 ± 0.003. We get 0.081. `scripts/reconcile_report_scoring.py`
re-scores our existing outputs under the report's definition and writes `results/reconcile_report_scoring.csv`. Our main
scoring is unchanged.

**How the report defines it** (Section M.3.3.2): Pearson Δ is the correlation between the predicted effect
`d_hat = y_pred − x_ctrl` and the measured effect `d = y_real − x_ctrl` over all G measured genes, per perturbation,
then averaged over perturbations. The **same `x_ctrl` is on both sides**. Our main scoring instead measures the truth
from the mean of all test control groups, so the prompt control's noise is not shared by prediction and truth.
Preprocessing (Table M.4) is what we already use for VCC: groups of 3 cells, depth 52,343, log1p.

| | Ours (truth vs mean control) | Report's convention (same control both sides) | Report |
|---|---|---|---|
| CellGemma, cell prompt, 1 sample | 0.081 | 0.071 | **0.156** |
| Mean shift | 0.172 | 0.056 | **0.108** |
| Split-half ceiling | 0.639 | 0.655 | **0.923** |
| Control cell (no change) | not defined | −0.002 | **−0.004** |

**What this settles.**
- The **convention explains the ordering**, not the level. Under the report's convention CellGemma (0.071) is above the
  mean shift (0.056), as in the report, because the mean shift is scored against a truth that carries the prompt
  control's noise. Under ours the mean shift is well ahead. Neither convention gets CellGemma near 0.156.
- The **no-change baseline matches** (−0.002 against −0.004). That number depends only on the data and the metric, not on
  the model, so our preprocessing and metric code are not the problem.
- The **ceiling does not match**: 0.655 against 0.923. The same cells, grouped the same way, give us a much noisier
  ground truth than the report's. This is the largest single unexplained difference, and it caps everything we score.
- Gene set is not the cause: restricting to expressed genes changes nothing (0.071), and to the top 5,000 expressed
  moves CellGemma to 0.083 and the mean shift to 0.048.
- Our spread over genes is much smaller than theirs (SEM 0.004 against 0.016), i.e. nearly every gene scores near 0.07
  for us, while their per-gene scores vary widely.

**Possible reasons for the rest of the gap, most likely first.**
1. **Outputs per perturbation.** The report reconstructs profiles per control cell and evaluates condition means; we use
   1 output and 1 control profile per gene. Averaging 4 outputs raised 10 genes from 0.068 to 0.097 under the report's
   convention. Test: generate 16 outputs per gene, each with its own control profile, on a subset.
2. **Ground-truth construction.** Their ceiling of 0.923 implies much less noise in the measured effect. The report adds
   OT control pairing and clustering-based pseudobulks, where ours are random groups. Test: rebuild the truth with
   k-means pseudobulks and OT-paired controls and recompute the ceiling.
3. **Which perturbations.** The report does not list the VCC held-out genes. If its split is not the official 100 test
   genes (for example genes held out of the training file, which have more cells), both the ceiling and the scores would
   differ. Test: ask, or recompute our ceiling on held-out training genes.
4. **Decoder input and prompt.** The report pairs each prompt with the decoder slot for that wording; a mismatch would
   lower our scores. Test: score both decoder slots for the same outputs.
5. **Our run itself** (bf16 on T4, cut-offs). Cut-off and complete genes score about the same here, so this is unlikely
   to be the main cause.

## Open questions before any conclusion
1. **Prompt wording.** The report does not say which wording it used for VCC. Its Table M.2 links the "cell line" wording to
   unseen perturbations, and a community rerun used it with a "Cell name: H1" line. Running all 100 test genes with that
   prompt (above) cut cut-offs from 74 to 16 but left the scores the same within noise, so the wording is no longer an
   open question for the scores. Which wording the report used is still unknown.
2. **One output vs an average.** The report scores averaged predictions; the community averages 16 outputs per gene. A single
   sampled output is noisier. The 10-gene test with 4 outputs per gene (above) gave +0.03 Pearson Δ [−0.002, +0.069]:
   small and not clearly above zero, still below all baselines. Both 100-gene runs use 1 output per gene, so their
   scores may be slightly lower than an averaged run would give. 16 outputs per gene was not tested.
3. **Cut-offs.** 74% with the global prompt against 19.5% in the community rerun. With the cell prompt, 16 of 100 (16%),
   in line with the community. The prompt wording is the main cause. Cut-off and complete outputs score about the same
   (0.079 against 0.082 Pearson Δ with the cell prompt), so cut-offs do not explain CellGemma's scores.

See `LIMITATIONS.md` for the full list.
