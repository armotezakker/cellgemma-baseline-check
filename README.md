# CellGemma baseline check

An independent test of whether CellGemma beats simple baselines at predicting how gene expression changes after a
perturbation.

**Main findings so far (preliminary).**

**1. How the metric is defined moves the scores more than the methods differ from each other.** The report's Pearson Δ
can be read three ways, and the same CellGemma outputs and the same baselines score very differently in each. Across
the three readings, each method's score moves by:

| | moves by | from → to |
|---|---|---|
| Split-half noise ceiling | **0.32** | 0.64 → 0.96 |
| Linear model | **0.14** | 0.08 → 0.23 |
| Mean shift given to CellGemma | 0.12 | 0.06 → 0.17 |
| Training mean | 0.11 | 0.06 → 0.16 |
| CellGemma, 1 output | **0.05** | 0.07 → 0.12 |

The gaps between methods are 0.01 to 0.14, so the choice of definition is the larger effect, **and it does not move
every method by the same amount, so a ranking can reverse.** It does here: paired per knockdown, CellGemma scores
−0.081 [−0.105, −0.057] against the training mean under our reading and **+0.016 [+0.004, +0.030] against the same
baseline** under the report's all-genes reading. Both intervals are clear of zero and they point opposite ways, so
which of the two methods is "better" is decided by the metric, not by the predictions. (The linear model stays ahead of
CellGemma in all three readings, so that particular ordering does not reverse — the margin does, from 0.14 to 0.01.)
CellGemma moves least of all, which is the mechanism: a
baseline predicts `control + shift`, so the control cancels out of its prediction exactly and only its truth carries
that control's noise. CellGemma predicts an absolute profile conditioned on the same control profile, so the noise sits
on both sides and partly cancels. A metric that subtracts one noisy control from prediction and truth therefore rewards
conditioning on the control profile, which CellGemma does and the baselines do not. This is a structural property of the
comparison, not a claim about the model's biology. Before quoting any number from this repo or from the report, say
which reading it comes from.

**2. With one output per knockdown, CellGemma scores below the linear model in all three readings, clearly in one of
them.** Paired over the same knockdowns:

| Reading | CellGemma (1 output) − linear |
|---|---|
| All genes, separate control cells (ours) | −0.144 [−0.188, −0.102] |
| All genes, shared control (report, Section M.3.3.2) | −0.010 [−0.028, +0.008] |
| Changed genes, shared control (report, Section 2.2) | −0.038 [−0.083, +0.014] |

Only the first interval is clear of zero. The other two have a negative point estimate but include zero, so under the
report's two readings the honest statement is that CellGemma and the linear model are **not distinguishable** with one
output per knockdown, not that CellGemma is behind.

**3. Averaging several outputs helps, and that is now measured on fresh knockdowns.** CellGemma samples its gene list
at temperature 0.7, so each run differs. Averaging 4 outputs per knockdown, under the changed-gene reading, gains
**+0.036 [+0.001, +0.072]** over a single output on 20 knockdowns held back for the purpose (**+0.045 [+0.015, +0.078]**
over all 30 knockdowns we have averaged). Averaged CellGemma is also above the training-mean baseline on those 20,
+0.047 [+0.007, +0.088], though that interval comes close to zero.

**4. Whether averaged CellGemma beats the linear model is unresolved, and our test was underpowered.** This was
[pre-registered](results/NOTES.md) before the run: 20 fresh knockdowns, 4 outputs each, the decision rule and the three
possible outcomes all fixed in advance.

| | CellGemma-4 − linear | | |
|---|---|---|---|
| **Primary: fresh 20** | **+0.022 [−0.032, +0.081]** | higher on 10/20 | **spans zero** |
| Secondary: pooled 30 (contains the 10 that generated the hypothesis) | +0.025 [−0.012, +0.064] | 17/30 | spans zero |

The point estimate came out somewhat below the pilot's projection (+0.022 against +0.030), and the spread came in at
sd 0.130 where the pre-registration assumed 0.058 — more than double, the pessimistic case the plan flagged as giving
only about 20% power. So **20 knockdowns could not settle it**, and we report that rather than reading a direction into
an interval that spans zero. At the observed effect and spread, 80% power would need about 260 knockdowns at 4
outputs each (~230 GPU hours) — **more knockdowns than the VCC test set has**, so this question cannot be settled on
this test set at this effect size. It would take a larger held-out set, or an effect that turns out to be bigger than
+0.022.

**5. The report defines Pearson Δ twice, and only one reading comes close to its published scale.** Section 2.2 calls it "Pearson
correlation on differentially expressed genes"; Section M.3.3.2 defines it "across all G measured genes". Scoring
changed genes only takes our noise ceiling from 0.655 to 0.960, against the report's 0.923, and the mean shift from
0.056 to 0.133 against its 0.108. The gene set, not the control, is what separated us from the report's scale. What
remains unexplained is CellGemma's own score, 0.118 against the report's 0.156 under the matching reading, while our
ceiling and mean shift sit slightly *above* the report's. Outputs per perturbation is the leading candidate and is
roughly the right size, but it is not confirmed. Read [results/NOTES.md](results/NOTES.md) before quoting anything.

**Same CellGemma outputs, three readings.** Every row is all 100 VCC test knockdowns (97 in the changed-gene column,
where three knockdowns have fewer than 10 changed genes) except the 4-output row, which is the 30 knockdowns we
averaged and so is **not comparable by eye to the rows above it**; the linear model on those same 30 scores 0.122.

| | All genes, separate controls | All genes, shared control | Changed genes, shared control | Report |
|---|---|---|---|---|
| Training mean | 0.163 | 0.055 | 0.127 | — |
| Mean shift given to CellGemma | 0.172 | 0.056 | 0.133 | **0.108** |
| Linear model | 0.225 | 0.081 | 0.156 | — |
| CellGemma, cell prompt, 1 output | 0.081 | 0.071 | 0.118 | **0.156** |
| CellGemma, cell prompt, 4 outputs (30 knockdowns) | — | — | 0.147 | — |
| Split-half ceiling | 0.639 | 0.655 | **0.960** | **0.923** |

**Status:** baselines done on CPU; CellGemma runs on Kaggle (2×T4) complete for both prompt wordings on all 100 VCC
test genes, 1 output per gene, plus a 4-output averaging test on 30 genes (10 exploratory, then 20 pre-registered).
All of it preliminary.

`baselinefirst` (in `src/`) is the small reusable part: baselines, metrics and pseudobulk tools.

**Nothing here depends on a private dataset.** The Kaggle notebook reads one input file,
`cellgemma_vcc_inputs.npz` (2 MB: the control profile, prompt prior and gene list for each knockdown). Rebuild it from
the public VCC data with `python scripts/make_cellgemma_inputs.py`, then upload it as a Kaggle dataset of your own and
attach it to the notebook. The raw VCC files (about 29 GB) and every downloaded Kaggle output stay out of this repo.

| Role | Dataset |
|---|---|
| Main test | Virtual Cell Challenge 2025, 100 test genes (CC0) |
| Second test | Primary human CD4+ T cells, per donor (MIT) |
| Supporting, *estimated* held-out split | Norman, Replogle |
| Supporting, partly clean | Adamson |

## Reproduce the CPU part
```bash
pip install -e ".[data,dev]" && pytest
python scripts/download.py vcc norman extras   # about 29 GB
python scripts/shrink_vcc.py && python scripts/run_vcc.py
python scripts/shrink_norman.py && python scripts/run_norman.py
python scripts/shrink_tcells.py && python scripts/run_tcells.py   # holds 45 GB in memory while running
```

## Why all-genes Pearson can mislead
Most genes barely change, and many knockdowns share the same general response. Predicting the training average for
every gene therefore gets a positive score while saying nothing about the gene that was perturbed. Always read it next
to the training-mean baseline, the changed-genes scores, and `discrimination` (0.5 = cannot tell perturbations apart).

## Run CellGemma (Kaggle, free 2×T4)
```bash
python scripts/make_cellgemma_inputs.py      # writes data/processed/cellgemma_vcc_inputs.npz (2 MB); upload it as a private Kaggle dataset
# run notebooks/cellgemma_vcc_kaggle.ipynb on Kaggle (instructions inside); it saves after every gene and resumes
kaggle kernels output <user>/<notebook> -p data/kaggle_output   # download the per-gene outputs
python scripts/rebuild_cellgemma_predictions.py data/kaggle_output/cellgemma_outputs/vcc_bf16 --prompt global
python scripts/score_cellgemma_vcc.py data/processed/cellgemma_vcc_bf16_global_prompt_1sample_predictions.npz
```
Every CellGemma result is labelled with its prompt wording, the number of outputs per gene, and its status
(`preliminary` until the setup questions in `results/NOTES.md` are settled). Read `results/NOTES.md` before the numbers.
CellGemma downloads without a Hugging Face token at present. If one is ever needed, the notebook reads it from Kaggle
Secrets (`HF_TOKEN`); never write it in the notebook.

## Figures
All figures are **preliminary**: the CellGemma setup is not settled yet (see `results/NOTES.md`). Make them with
`python scripts/make_figures.py all`. Each writes to `figures/` with a `_data.csv` of the plotted numbers.

![Figure 1](figures/fig1_pearson_delta.png)

**Figure 1. The same outputs under three readings of Pearson Δ (preliminary).** VCC test knockdowns, identical
CellGemma outputs in every panel. For each knockdown the score is the Pearson correlation between predicted and
measured expression change; dots are the mean over knockdowns and lines the 95% bootstrap interval. The panels differ
in two choices: which genes are scored, and which control cells the **measured** change is counted from.
*Left (ours):* all measured genes, with the truth counted from control cells the prompt never saw.
*Middle:* all measured genes, with the same control profile subtracted from prediction and truth (the report's
Section M.3.3.2). *Right:* the same shared control, restricted to genes called changed for that knockdown (FDR < 0.05),
which is the report's Section 2.2 wording and the only reading that reproduces its published VCC scale (our ceiling
0.96 against its 0.923, mean shift 0.13 against its 0.108).

**Read the figure across the panels first, not down them.** The same method moves by up to 0.32 between panels, more
than any two methods differ within one. The noise ceiling goes 0.64 → 0.65 → 0.96, the linear model 0.22 → 0.08 → 0.16,
CellGemma 0.08 → 0.07 → 0.12. Because the panels do not move every method by the same amount, the ranking itself
changes: the linear model is nearly three times CellGemma on the left and the two nearly meet in the middle.

**With one output per knockdown, CellGemma is below the linear model in all three panels** (−0.144 [−0.188, −0.102],
−0.010 [−0.028, +0.008], −0.038 [−0.083, +0.014], paired per knockdown).

**The 4-sample row (right panel only) is the pre-registered averaging test.** It is drawn only there because the
decision rule, fixed before the run, named that reading; re-scoring it under readings the rule never mentioned would
undo the point of writing the rule down. It covers 30 knockdowns, not 100, so it is not comparable by eye to the rows
above it — the linear model on those same 30 scores 0.122. The paired difference is **+0.022 [−0.032, +0.081]** on the
20 pre-registered knockdowns and +0.025 [−0.012, +0.064] on all 30: both span zero, so **whether averaged CellGemma
beats the linear model is unresolved.** Averaging does clearly help CellGemma against itself, +0.036 [+0.001, +0.072].

**What changes, and why.** Moving from the left panel to the middle costs the baselines 0.11 to 0.14 and CellGemma
about 0.01. A baseline's predicted change *is* the shift it was handed, so the control cancels out of its prediction
exactly and only its truth carries that control's noise; CellGemma predicts an absolute profile conditioned on the same
control profile, so the noise sits on both sides and partly cancels. The metric therefore rewards conditioning on the
control profile, which CellGemma does and the baselines do not — a structural property of the comparison, not a claim
about the model. Putting one noisy control on both sides inflates correlations in general: Pearson showed this in 1897
for quantities sharing a term, and [Nicol, Shivakumar and Irizarry
(2026)](https://doi.org/10.64898/2026.05.07.723486) show it for this exact metric, with two groups of *untreated* cells
correlating above 0.75 and the inflation largest for predictions close to the control cells. Their recommended fix, two
independent groups of control cells, is what the left panel does.

CellGemma (google/cellgemma-e4b) ran in bf16 on Kaggle T4 GPUs, sampled at temperature 0.7, one output per knockdown
except the 4-sample row.
"Mean shift in CellGemma's prompt" is the average change it is handed in its own prompt. "No change" has no score in
any panel, because a prediction of zero change everywhere has no correlation. Split-half agreement compares two halves
of each knockdown's cells. The right-hand panel scores 97 knockdowns; the other two score all 100. Numbers in
`figures/fig1_pearson_delta_data.csv`, full reconciliation in [results/NOTES.md](results/NOTES.md).

`figures/fig1_pearson_delta_linkedin.png`: 4:5 version for social media, the same three panels stacked.

![Figure 2](figures/fig2_list_quality.png)

**Figure 2. Quality along CellGemma's generated lists, global and cell prompts, 1 sample per knockdown (preliminary).**
CellGemma writes a ranked list of +GENE and −GENE words. Each list is cut into tenths of its own length, so every list
counts in every bin. *Top:* the share of listed genes that truly changed (FDR < 0.05 for that knockdown) whose + or −
matches the measured direction. *Middle:* the share of listed genes already listed earlier in the same list. *Bottom:*
the share of listed genes with zero expression in the control cells shown in the prompt. Bands are 95% intervals,
resampling whole lists. Both prompts cover the same 100 knockdowns, one list each: 74 of the global-prompt lists were
cut off at the 8,192-token cap, against 16 of the cell-prompt lists. From the first to the last tenth, sign accuracy
falls by 14 points [−19, −8] with the global prompt and 10 points [−16, −4] with the cell prompt: a decline with
**both** wordings, steeper with the global prompt, though the two intervals overlap. Repeats and unexpressed genes rise
with both prompts, by 12 to 24 points (`figures/fig2_list_quality_change.csv`).

![Figure 3](figures/fig3_list_animation_side_by_side.gif)

**Figure 3. One generated list per prompt for the knockdown of CYFIP1, 1 sample each (preliminary).** Each square is
one +GENE or −GENE word, in the order CellGemma wrote them (left to right, then down): blue if the gene truly changed
and the sign is right, orange if it truly changed and the sign is wrong, grey if the gene did not truly change
(FDR ≥ 0.05). Both lists fill in at the same speed, so the shorter one ends first. *Below:* sign accuracy over the last
100 truly changed genes (blue) and over all so far (grey); the dashed line is chance. CYFIP1 was picked by a fixed rule:
the list closest to the run's median in length, number of truly changed genes and overall sign accuracy. The rule
picks CYFIP1 for the global run, and CYFIP1 is the knockdown both runs share for the side-by-side version. Global
prompt: 3,908 genes, cut off at the token cap, 64% of signs right.
Cell prompt: 2,372 genes, stopped by itself, 74% of signs right. This is one knockdown and one sampled list per prompt:
an illustration, not a comparison of the prompts (see Figures 1 and 2). Single-prompt versions:
`figures/fig3_list_animation_global` (CYFIP1) and `figures/fig3_list_animation_cell` (RBPJ, the most typical
cell-prompt list) (MP4 and GIF, 15 s each).

![Figure 4](figures/fig4_averaging_test.png)

**Figure 4. The pre-registered averaging test, cell prompt, 4 outputs per knockdown (preliminary).** The 20 knockdowns
drawn and written down *before* any of their outputs existed, scored under the changed-gene, shared-control reading
that the decision rule named. *Left:* each method's score on those same 20 knockdowns, with 95% bootstrap intervals.
*Right:* the quantity the rule was written about — CellGemma-4 minus the linear model **paired per knockdown**, with
every knockdown's own difference as a grey dot above it. The two panels answer different questions, and the right one
is the test: overlapping intervals on the left would not settle anything either way, because the methods are scored on
the same knockdowns and their errors move together. The paired interval is +0.022 [−0.032, +0.081] and spans zero, so
**the pre-registered outcome is "no clear difference, unresolved"**. The spread came in at sd 0.130 against the 0.058
the pre-registration assumed, so the test was underpowered; settling it at this effect size needs roughly 100
knockdowns at 4 outputs each. Averaging does clearly help CellGemma against itself (+0.036 [+0.001, +0.072]) and beat
the training mean (+0.047 [+0.007, +0.088]). 14 of these 80 outputs ran to the 8,192-token cap. The rule, the power
calculation and the pooled-30 secondary analysis are in [results/NOTES.md](results/NOTES.md); numbers in
`figures/fig4_averaging_test_data.csv`.

## Is the comparison fair?
On VCC, every method is scored on the same genes, against the same truth, from the same control cells:
- **Same starting profile.** Each test gene has one control profile (an average of 3 control cells). It is in CellGemma's
  prompt, and every baseline's shift is applied to that same profile, floored at zero expression, then measured from it.
  The scoring script stops if the profiles differ.
- **Same truth.** Knockdown cells minus the average of all test control groups. The prompt's own control profile is
  **not** used for the truth: its cells are a disjoint set. Putting the same control on both sides lets its noise
  inflate the correlation, which is the difference between the two panels of Figure 1 and is measured in
  `results/reconcile_report_scoring.csv`. The report's Pearson Δ does share the control, so we report both.
- **Not identical:** CellGemma sees the control profile and can react to it, while the baselines' shifts are learned from
  the training genes only. CellGemma is also given its own shipped training mean, not ours (r = 0.979), so that mean is
  scored separately as `prompt_prior`.

Use `results/vcc_baselines_matched_controls_summary.csv` for the comparison with CellGemma
(`python scripts/score_cellgemma_vcc.py --baselines-only`). `results/vcc_summary.csv` holds the same baselines without
this step; direction-correct is 0.013 to 0.018 lower with it, and all other scores differ by less than 0.002.

See [LIMITATIONS.md](LIMITATIONS.md) before quoting any number.
