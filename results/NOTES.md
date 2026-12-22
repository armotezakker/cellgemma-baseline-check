# Results notes: CellGemma on VCC

**Status: preliminary.** CellGemma was run twice over all 100 VCC test genes, **1 sampled output per gene**, bf16 on
free Kaggle T4 GPUs: once with the "global" prompt wording and once with the "cell line" wording. A 30-gene averaging
test (cell prompt, 4 outputs per gene) is also below: 10 exploratory, then 20 pre-registered.

**Read this first: how the metric is defined moves the scores more than the methods differ from each other.** The
report defines Pearson Δ twice — over changed genes (Section 2.2) and over all measured genes (Section M.3.3.2) — and
there is a third choice, whether the measured change is counted from the same control cells the prompt showed or from
a disjoint set. Across those three readings, the split-half noise ceiling moves by 0.32 (0.64 → 0.96), the linear
model by 0.14 (0.08 → 0.23), the training mean by 0.11, and CellGemma by only 0.05 (0.07 → 0.12). The gaps between
methods are 0.01 to 0.14, so the definition is the larger effect — and because it does not move every method equally,
**a ranking can reverse.** It does here: paired per knockdown, CellGemma scores −0.081 [−0.105, −0.057] against the
training mean under our reading and +0.016 [+0.004, +0.030] against the same baseline under the report's all-genes
reading — both clear of zero, opposite signs. The linear model stays ahead of CellGemma in all three readings, so that
ordering does not reverse, but its margin goes from 0.144 to 0.010. No number from this repo or from the report means
anything without saying which reading produced it. See "Reconciliation" below.

**Why CellGemma moves least.** A baseline predicts `control + shift`, so the control cancels out of its prediction
exactly and only its truth carries that control's noise. CellGemma predicts an absolute profile conditioned on the
same control profile, so the noise sits on both sides and partly cancels. A metric that subtracts one noisy control
from prediction and truth therefore rewards conditioning on the control profile, which CellGemma does and the
baselines do not. Structural, not a statement about the model's biology.

**With one output per knockdown, CellGemma scores below the linear model in all three readings, clearly in one.**
Paired over the same knockdowns: −0.144 [−0.188, −0.102] over all genes with separate control cells,
−0.010 [−0.028, +0.008] over all genes with a shared control, and −0.038 [−0.083, +0.014] over changed genes with a
shared control. Only the first is clear of zero; under the report's two readings the two methods are **not
distinguishable** with one output each, which is a weaker statement than "CellGemma is behind" and the one we make.

**Averaging several outputs helps.** Under the changed-gene reading, 4 outputs beat 1 output by +0.036 [+0.001, +0.072]
on the 20 pre-registered knockdowns and +0.045 [+0.015, +0.078] on all 30 averaged. The 20-knockdown interval only just
clears zero; the 30-knockdown one is firmer but includes the knockdowns that motivated the test.

**Whether averaged CellGemma beats the linear model is unresolved, and the test was underpowered.** The pre-registered
primary comparison gives +0.022 [−0.032, +0.081], higher on 10 of 20; the pooled 30 give +0.025 [−0.012, +0.064]. Both
span zero. The spread came in at more than twice what the pre-registration assumed, so 20 knockdowns could not decide
it. See "Result: averaging run 2" below.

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

## Averaging test round 1: cell prompt, 4 samples vs 1 sample, preliminary (10 test genes)
**This round generated the hypothesis that averaging might close the gap to the linear model; it does not test it.**
The test is "Pre-registered: averaging run 2" and "Result: averaging run 2" below, on 20 fresh knockdowns.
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

## Reconciliation: which reading of Pearson Δ produced the report's VCC numbers? (read this first)
The report gives CellGemma 0.156 ± 0.016 Pearson Δ on VCC ("Unseen gene KD", Table A.5), with mean shift 0.108 ± 0.008,
split-half upper bound 0.923 ± 0.004 and control cell −0.004 ± 0.003. `scripts/reconcile_report_scoring.py` re-scores
our own outputs under each reading and writes `results/reconcile_report_scoring{,_per_gene}.csv`. Our main scoring is
unchanged.

**The report defines Pearson Δ twice.**
- **Section 2.2:** "Pearson correlation on differentially expressed genes (DEGs; Pearson Δ)".
- **Section M.3.3.2:** the correlation between `y_pred − x_ctrl` and `y_real − x_ctrl` "across all G measured genes.
  We refer to this metric as Pearson Δ throughout the paper."

Both subtract the **same `x_ctrl`** from prediction and truth. Our main scoring differs on a third axis: it counts the
measured change from control cells the prompt never saw.

**All three readings, same outputs, same 100 knockdowns** (`figures/fig1_pearson_delta.png`):

| Method | All genes, separate controls (ours) | All genes, shared control (M.3.3.2) | Changed genes, shared control (2.2) | Report |
|---|---|---|---|---|
| No change | not defined | not defined | not defined | — |
| Control cell | — | −0.002 | — | **−0.004** |
| Training mean | 0.163 | 0.055 | 0.127 | — |
| Mean shift in the prompt | 0.172 | 0.056 | 0.133 | **0.108** |
| Linear model | 0.225 | 0.081 | 0.156 | — |
| CellGemma, global prompt | 0.084 | 0.067 | 0.109 | **0.156** |
| CellGemma, cell prompt | 0.081 | 0.071 | 0.118 | **0.156** |
| Split-half ceiling | 0.639 | 0.655 | **0.960** | **0.923** |

**The changed-gene reading nearly reproduces the report's scale.** Our ceiling goes from 0.655 to 0.960 against its
0.923, and the mean shift from 0.056 to 0.133 against its 0.108. Under the all-genes reading the ceiling is 0.655, a
gap we could not explain by any change to how the ground truth is built. So the gene set, not the control, is what
separated us from the report's numbers.

**Which DEG rule.** Restricting by FDR < 0.05 fits best. Top-K by Wilcoxon statistic overshoots on every row:

| Genes scored | Ceiling | Mean shift | CellGemma |
|---|---|---|---|
| all | 0.655 | 0.056 | 0.071 |
| **FDR < 0.05** | **0.960** | **0.133** | **0.118** |
| top 100 | 0.983 | 0.231 | 0.190 |
| top 50 | 0.988 | 0.231 | 0.179 |
| top 20 | 0.978 | 0.247 | 0.158 |
| report | 0.923 | 0.108 | 0.156 |

**What is still unexplained: CellGemma's own score.** Under the changed-gene reading our ceiling and mean shift sit
slightly *above* the report's (0.960 vs 0.923, 0.133 vs 0.108), while CellGemma sits *below* it (0.118 vs 0.156). The
gap is specific to the model's predictions, not a uniform scale difference, which points at how the outputs are
generated rather than at the data or the metric. The leading candidate is **outputs per perturbation**: the report
reconstructs a profile per control cell and evaluates condition means, while we use 1 output and 1 control profile per
gene. On the 10 averaging genes, under this reading, averaging 4 outputs raises the score from 0.113 to 0.174,
+0.061 [+0.011, +0.132] — more than the +0.038 that separates us from 0.156. Ten genes and a wide interval, so this is
a candidate, not a conclusion.

**Why the control matters too.** The control profile is an average of a few noisy cells. Put it on both sides and its
noise lands in prediction and truth at once, so the two move together even where the prediction carries no information.
Pearson described this in 1897 for quantities sharing a term; Nicol, Shivakumar and Irizarry (2026) show it for this
exact metric, with two groups of *untreated* cells correlating above 0.75, the inflation largest for predictions close
to the control cells. Their fix is two independent control groups, which our main scoring uses.

**The asymmetry is structural.** The shared-control readings are not neutral between the methods compared here:
- A baseline predicts `control + shift`, so its predicted change is exactly the shift and the control cancels out of
  its prediction. Only its truth carries the control's noise, and over all genes its score falls by 0.11 to 0.14.
- CellGemma predicts an absolute profile conditioned on that same control profile, so the control's noise is on both
  sides and partly cancels. Its score falls by about 0.01.

So the metric rewards conditioning on the control profile, which CellGemma does and the baselines do not. This is a
property of the metric and the methods, not a claim about either one's intent.

**Also checked.** The ground-truth construction is not the explanation: rebuilding the truth with k-means pseudobulks
and OT-paired controls (`scripts/truth_construction_test.py`, `results/truth_construction_test.csv`) gives 0.666 and
0.559 against our 0.659, moving the all-genes ceiling away from 0.923, not towards it. Paired over 100 knockdowns,
k-means adds +0.008 [+0.003, +0.012] and OT pairing subtracts 0.107 [0.098, 0.116].

**Still open.** Which reading produced Table A.5; whether the VCC split is the official 100 test knockdowns; how many
generations per perturbation are averaged; and whether the DEG set, if used, is selected on the same cells that form
the truth (which would inflate the ceiling further, as Nicol et al. note for top-k variants).

**References.** Nicol PB, Shivakumar S, Irizarry RA. *Spurious correlation inflates performance in single-cell
perturbation prediction.* bioRxiv 2026, doi:10.64898/2026.05.07.723486 (preprint, not peer reviewed; DOI prefix
10.64898 is openRxiv's). Pearson K. *On a form of spurious correlation which may arise when indices are used in the
measurement of organs.* Proc. R. Soc. Lond. 1897.

## Pre-registered: averaging run 2 (cell prompt, 4 outputs per knockdown, 20 more knockdowns)
Written before the run, so the decision rule cannot follow the result.

**Question.** Under the changed-gene reading of Pearson Δ (shared control, FDR < 0.05), does CellGemma averaged over 4
outputs beat the linear model? On the first 10 knockdowns it scores 0.174 against the linear model's 0.144 on the same
knockdowns: +0.030 [−0.004, +0.064], higher on 7 of 10. Ten knockdowns cannot decide it.

**Why 4 outputs per knockdown rather than more knockdowns with fewer.** The quantity being measured grows with the
number of outputs averaged, because averaging raises CellGemma's score; with fewer outputs there is less to detect.
Fitting score against 1/sqrt(outputs) on the 10 knockdowns we already have, and spending the same ~58 extra outputs:

| Design | New knockdowns | Total n | Expected gap vs linear | sd | Chance of a conclusive interval |
|---|---|---|---|---|---|
| 2 outputs each | 58 | 68 | +0.005 | 0.073 | 9% |
| 3 outputs each | 29 | 39 | +0.021 | 0.060 | 59% |
| **4 outputs each** | **19-20** | **29-30** | **+0.030** | **0.058** | **80%** |
| 8 outputs each | 2 (after upgrading the 10) | 12 | +0.048 | 0.067 | 70% |

If the spread on new knockdowns is twice as wide as on these 10, which the 97-knockdown 1-output data allows, the
chance falls to about 27% for the chosen design. The run may therefore end inconclusive, and that outcome is reported.

**Knockdowns.** 20 drawn without replacement from the 90 cell-prompt test knockdowns that are not already averaged,
with `numpy.random.default_rng(zlib.crc32(b"averaging_test_v2"))`, seed 3634105808, chosen before the run:
APOE, ASF1A, COASY, CTNNB1, DCK, HSP90B1, INO80B, MED25, MFSD10, NCKAP1, NDUFB9, NFX1, NGRN, NUDT9, OSTC, PGAM1,
TRAFD1, UGDH, ZFP62, ZNF850. Output 1 for each comes from the finished cell-prompt run; outputs 2-4 are generated with
their own seeds, `crc32("<gene>|sample<k>")`, as in the first averaging run.

**Decision rule, fixed now (written before the run).**
- **Primary analysis: the fresh 20 knockdowns only.** The first 10 are where the +0.030 was observed, so they
  generated the hypothesis and cannot also test it. The primary comparison is CellGemma averaged over 4 outputs minus
  the linear model, paired per knockdown, under the changed-gene reading, over the fresh knockdowns that finish with 4
  outputs.
- **Secondary: the pooled 30**, reported alongside and labelled as including the knockdowns that generated the
  hypothesis.
- 95% bootstrap interval over knockdowns, 10,000 resamples, seed 0, as everywhere else in this repo.
- **Above zero:** we report that averaging 4 outputs puts CellGemma above the linear model under that reading, while
  stating that it is below it under the other two readings and with one output.
- **Below zero:** we report that it does not beat the linear model under any reading.
- **Interval spanning zero:** we report no clear difference, give the interval, and say the question is unresolved.
- All three outcomes are published, in the README, the notes and the figures, whichever way it falls. The other
  readings are reported unchanged alongside, and the result does not change our main scoring.
- Knockdowns that do not finish 4 outputs are left out and counted in the report of what ran.

**Power of the primary analysis is lower than the pooled, and that is the price of a clean test.** If the spread holds
at the sd of 0.058 seen on the first 10, the fresh 20 give about a 64% chance of an interval clear of zero, against
81% for the pooled 30; if the spread is twice as wide, 20% against 28%. The interval half-width would be about ±0.025
on the fresh 20. An inconclusive primary result is a likely outcome and will be reported as such.

## Result: averaging run 2 (the pre-registered test above)
Run on Kaggle versions 13 and 14, 20 December 2026, cell prompt, bf16 on 2x T4, no 4-bit anywhere. **All 20
pre-registered knockdowns finished 4 outputs each, so none was excluded.** Reading, groups, interval and decision rule
are exactly as pre-registered in the section above; nothing here was chosen after seeing the numbers.
Scored by `scripts/averaging_test_v2.py`, written to `results/averaging_test_v2.csv` and `..._per_gene.csv`.

**Primary: the fresh 20 knockdowns.** 14 of their 80 outputs ran to the 8,192-token cap.

| | Pearson Δ, changed genes, shared control |
|---|---|
| CellGemma, 4 outputs | **0.133 [0.066, 0.191]** |
| CellGemma, 1 output | 0.097 [0.015, 0.159] |
| Linear model | 0.111 [0.005, 0.202] |
| Training mean | 0.086 [−0.006, 0.163] |

| Paired difference | | | Outcome |
|---|---|---|---|
| **CellGemma-4 − linear** | **+0.022 [−0.032, +0.081]** | higher on 10/20, sd 0.130 | **spans zero** |
| CellGemma-4 − CellGemma-1 | +0.036 [+0.001, +0.072] | 15/20, sd 0.081 | above zero |
| CellGemma-4 − training mean | +0.047 [+0.007, +0.088] | 12/20, sd 0.094 | above zero |

**The pre-registered outcome is the third one: no clear difference, the question unresolved.** By the rule fixed
before the run we report the interval and say so; we do not call it a win and we do not call it a loss.

**The test was underpowered, and that is a result too.** The point estimate landed close to the pilot's +0.030, but
the spread came in at sd 0.130 where the pre-registration assumed 0.058 — more than double, which is the pessimistic
case the plan named as giving about 20% power. At the observed effect (+0.022) and spread (sd 0.130), 80% power
would need about 260 knockdowns with 4 outputs each, roughly 230 GPU hours — more knockdowns than the VCC test set
contains. **This question cannot be settled on the VCC test set at this effect size**; it needs a larger held-out set.
(The pooled 30's effect and spread give about 150 knockdowns, which is still more than the 100 available.) The pilot's sd was estimated from 10 knockdowns and was too
optimistic; that is the lesson for the next design, not a reason to reinterpret this one.

**Secondary: the pooled 30**, which contains the 10 knockdowns that generated the hypothesis and therefore cannot
confirm it. 24 of 120 outputs cut off. CellGemma-4 0.147 [0.100, 0.190]; linear 0.122 [0.049, 0.185]; CellGemma-1
0.102 [0.045, 0.146]; training mean 0.084 [0.021, 0.139]. **CellGemma-4 − linear = +0.025 [−0.012, +0.064]**, higher
on 17 of 30, sd 0.110 — also spans zero. Adding the hypothesis-generating knockdowns back does not push it clear.

**Exploratory, post-hoc: dropping the degenerate outputs.** Requested after the result was known, and labelled
exploratory because both the definition and its threshold were chosen with the numbers in view. A "degenerate" output
is one that hit the token cap *and* repeated more than 12% of its list; 21 such outputs span 11 of the 30 knockdowns,
leaving 13 of the fresh 20 clean. On those 13: CellGemma-4 0.103, linear 0.050, **difference +0.053 [−0.014, +0.124]**,
higher on 7 of 13. So the estimate roughly doubles without the degenerate outputs, but the interval still spans zero
and is wider than the primary's. **The primary result does not depend on them.** Two cautions: every baseline drops on
that subset as well, so those 13 knockdowns are easier for CellGemma *and* harder for everything else, which is a
selection effect rather than a correction; and the sign of the shift is a hint that the 8,192-token cap costs CellGemma
real performance, which belongs in the open questions below, not in the conclusion.

## Open questions before any conclusion
1. **Prompt wording.** The report does not say which wording it used for VCC. Its Table M.2 links the "cell line" wording to
   unseen perturbations, and a community rerun used it with a "Cell name: H1" line. Running all 100 test genes with that
   prompt (above) cut cut-offs from 74 to 16 but left the scores the same within noise, so the wording is no longer an
   open question for the scores. Which wording the report used is still unknown.
2. **One output vs an average.** The report scores averaged predictions; the community averages 16 outputs per gene. A
   single sampled output is noisier. Averaging 4 outputs gains +0.036 [+0.001, +0.072] under the changed-gene reading
   on the 20 pre-registered knockdowns, so both 100-gene runs, at 1 output per gene, score below what an averaged run
   would give — plausibly by about the size of the remaining gap to the report's 0.156, though that is not confirmed.
   Whether the averaged model passes the linear model is **unresolved** (see "Result: averaging run 2"). 16 outputs per
   gene was not tested.
3. **Cut-offs.** 74% with the global prompt against 19.5% in the community rerun. With the cell prompt, 16 of 100 (16%),
   in line with the community. The prompt wording is the main cause. Cut-off and complete outputs score about the same
   (0.079 against 0.082 Pearson Δ with the cell prompt), so cut-offs do not explain CellGemma's scores.
4. **Degenerate long outputs, new and unresolved.** In the 4-output runs, outputs that hit the cap often also repeat
   themselves heavily (21 of 120 outputs are cut off with a repeated share above 0.12). Dropping the knockdowns that
   have one roughly doubles the averaged model's lead over the linear model, +0.053 [−0.014, +0.124] on the 13 clean
   knockdowns of the fresh 20 — still spanning zero, and confounded because every baseline drops on that subset too.
   This is exploratory and post-hoc (see "Result: averaging run 2"). It raises a question worth asking: whether the
   token cap, not the model, is holding the 4-output average down. A run with a larger cap would test it.

See `LIMITATIONS.md` for the full list.
