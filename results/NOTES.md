# Results notes: CellGemma on VCC

**Status: preliminary.** CellGemma was run twice over all 100 VCC test genes, **1 sampled output per gene**, bf16 on
free Kaggle T4 GPUs: once with the "global" prompt wording and once with the "cell line" wording. A 10-gene averaging
test (cell prompt, 4 outputs per gene) is also below.

**What survives both scoring conventions:** CellGemma does not beat the linear model either way — −0.144
[−0.188, −0.102] paired when the measured change is counted from separate control cells, and −0.010 [−0.028, +0.008]
when the same control is subtracted from prediction and truth.

**Everything else about the ranking depends on the convention.** Our way, CellGemma scores 0.08 and every baseline is
higher (0.16 to 0.23). The report's way, CellGemma scores 0.07, above the two mean baselines (0.055, 0.056) and level
with the linear model (0.08). Neither convention reaches the report's 0.156, and our noise ceiling (0.655) is far below
its 0.923, which we have not been able to account for. See "Reconciliation" below; it is the section to read first.

Files: `cellgemma_vcc_bf16_global_prompt_1sample_preliminary_{summary,per_gene,by_cutoff,output_checks}.csv`.

## Global prompt, 1 sample, preliminary (100 VCC test genes)
Scored our way, with the measured change counted from separate control cells; for the report's convention see
"Reconciliation". Mean over genes, 95% bootstrap interval. "Mean shift in prompt" is the prior CellGemma is given in its own prompt.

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

Scored our way (separate control cells). The conclusion does not depend on the convention: the paired cell-minus-global
difference is −0.003 [−0.013, +0.007] our way and +0.004 [−0.001, +0.010] under the report's, both within noise of zero.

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

## Reconciliation: the two scoring conventions (read this first)
The report gives CellGemma 0.156 ± 0.016 Pearson Δ on VCC ("Unseen gene KD", Table A.5), with mean shift 0.108 ± 0.008,
split-half upper bound 0.923 ± 0.004 and control cell −0.004 ± 0.003. Our main scoring gives CellGemma 0.081.
`scripts/reconcile_report_scoring.py` re-scores the same outputs both ways and writes
`results/reconcile_report_scoring{,_per_gene}.csv`. The main scoring is unchanged.

**What differs.** The report (Section M.3.3.2) defines Pearson Δ as the correlation between the predicted change
`y_pred − x_ctrl` and the measured change `y_real − x_ctrl` over all measured genes, per knockdown, averaged over
knockdowns. The **same `x_ctrl` sits on both sides**. We instead count the measured change from control cells that the
prompt never saw: the prompt control profiles come from one set of control cells, the truth from a disjoint set.
Preprocessing is the same in both (Table M.4: groups of 3 cells, depth 52,343, log1p).

**Why sharing a control changes the ranking.** The control profile is an average of a few noisy cells. Put it on both
sides and its noise lands in the prediction and in the truth at once, so the two move together even where the
prediction carries no information about the perturbation. Karl Pearson described this in 1897 for quantities sharing a
term. For this exact metric in perturbation prediction, Nicol, Shivakumar and Irizarry (2026) show that two groups of
*untreated* cells, with no perturbation at all, can correlate above 0.75, and that the inflation is largest for methods
whose predictions sit close to the control cells. Their recommended fix is two independent groups of control cells,
which is what our main scoring does.

**The asymmetry is structural.** The shared-control metric is not neutral between the methods compared here, for a
reason that follows from how each one uses the control:
- A baseline predicts `control + shift`, so its predicted change is exactly the shift and the control cancels out of
  its prediction. Only its truth carries the control's noise, and its score falls by 0.11 to 0.14.
- CellGemma predicts an absolute profile conditioned on that same control profile, so the control's noise is present on
  both sides and partly cancels. Its score falls by about 0.01.

So the metric rewards conditioning on the control profile, which CellGemma does and the baselines do not. This is a
property of the metric and the methods, not a claim about either one's intent.

**Scores under both conventions, all 100 test genes** (`figures/fig1_pearson_delta.png`):

| Method | Separate control cells (ours) | Shared control (the report's) | Report |
|---|---|---|---|
| No change | not defined | not defined | — |
| Control cell (another control profile) | — | −0.002 | **−0.004** |
| Training mean | 0.163 [0.129, 0.198] | 0.055 [0.040, 0.070] | — |
| Mean shift in the prompt | 0.172 [0.139, 0.206] | 0.056 [0.041, 0.071] | **0.108** |
| Linear model | 0.225 [0.171, 0.282] | 0.081 [0.060, 0.105] | — |
| CellGemma, global prompt, 1 sample | 0.084 [0.063, 0.107] | 0.067 [0.059, 0.077] | **0.156** |
| CellGemma, cell prompt, 1 sample | 0.081 [0.061, 0.103] | 0.071 [0.063, 0.080] | **0.156** |
| Split-half ceiling | 0.639 [0.583, 0.693] | 0.655 [0.601, 0.706] | **0.923** |

**What this settles.**
- **The convention decides the ranking.** Sharing the control costs the baselines 0.11 to 0.14 and CellGemma only 0.01.
  The reason is mechanical: a baseline's predicted change is the shift it was given, so the control cancels exactly out
  of its prediction and only its truth gains noise. CellGemma predicts an absolute profile from that same control
  profile, so part of the control sits on both sides and cancels. Under the report's convention CellGemma therefore
  passes the two mean baselines and draws level with the linear model.
- **The convention does not explain the level.** Neither way gets near 0.156.
- **Our data and metric code check out** on the one number that depends on neither the model nor the shift: the control
  cell baseline, −0.002 against the report's −0.004.
- **The ceiling does not match**: 0.655 against 0.923, so the report's measured changes are far less noisy than ours.
  This caps everything we score and is the largest unexplained difference.
- **Gene set is not the cause:** expressed genes only changes nothing (0.071); the top 5,000 expressed gives 0.083.
- **Spread differs:** our per-gene SEM is 0.004 against the report's 0.016, so nearly every gene scores near 0.07 for us
  while their per-gene scores vary widely.

**Possible reasons for the rest of the gap, most likely first.**
1. **Outputs per knockdown.** The report reconstructs a profile per control cell and evaluates condition means; we use
   1 output and 1 control profile per gene. Averaging 4 outputs raised 10 genes from 0.068 to 0.097 under the report's
   convention. Test: 16 outputs per gene, each with its own control profile, on a subset.
2. **Ground-truth construction: tested, and it does not explain the gap.** The report builds pseudobulks by k-means
   in PCA space and pairs controls by optimal transport; ours are random groups with an unpaired control mean.
   Rebuilding the truth the report's way (`scripts/truth_construction_test.py`,
   `results/truth_construction_test.csv`) leaves the ceiling where it was and OT pairing moves it further from 0.923:

   | Grouping | Control for each condition | Split-half ceiling |
   |---|---|---|
   | random groups of 3 (ours) | global control mean | 0.659 |
   | k-means in PCA space (report's) | global control mean | 0.666 |
   | random groups of 3 | OT-paired controls | 0.555 |
   | k-means in PCA space (report's) | OT-paired controls (report's) | 0.559 |

   Paired over the 100 knockdowns, k-means grouping adds +0.008 [+0.003, +0.012] and OT pairing subtracts
   0.107 [0.098, 0.116]. Doing both, as the report describes, gives 0.559 against its 0.923. So the difference lies
   somewhere the report does not describe, and the 0.923 ceiling remains unaccounted for. This is the first question in
   the issue draft.
3. **Which knockdowns.** The report does not list the VCC held-out genes. If its split is not the official 100 test
   genes, both the ceiling and the scores would differ. Test: ask.
4. **Decoder input and prompt.** A mismatch between prompt wording and decoder slot would lower our scores. Test: score
   both decoder slots on the same outputs.
5. **Our run itself** (bf16 on T4, cut-offs). Cut-off and complete genes score about the same, so this is unlikely.

**Reference.** Nicol PB, Shivakumar S, Irizarry RA. *Spurious correlation inflates performance in single-cell
perturbation prediction.* bioRxiv 2026, doi:10.64898/2026.05.07.723486 (preprint, not peer reviewed). Pearson K. *On a
form of spurious correlation which may arise when indices are used in the measurement of organs.* Proc. R. Soc. Lond.
1897.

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
