# CellGemma baseline check

An independent test of whether CellGemma beats simple baselines at predicting how gene expression changes after a
perturbation.

**Main findings so far (preliminary).**

**1. With one output per knockdown, CellGemma does not beat the linear model under any reading of the metric.** The
report's Pearson Δ can be read three ways, and that holds in all of them. Paired over the same knockdowns:

| Reading | CellGemma (1 output) − linear |
|---|---|
| All genes, separate control cells (ours) | −0.144 [−0.188, −0.102] |
| All genes, shared control (report, Section M.3.3.2) | −0.010 [−0.028, +0.008] |
| Changed genes, shared control (report, Section 2.2) | −0.038 [−0.083, +0.014] |

**This does not settle the averaged model.** On the 10 knockdowns where we have 4 outputs per gene, under the
changed-gene reading, averaging puts CellGemma at 0.174 against the linear model's 0.144 on those same knockdowns:
**+0.030 [−0.004, +0.064]**, higher on 7 of 10. The interval touches zero, and 10 knockdowns cannot decide it. Until a
larger averaging run is done, we do not claim either way for averaged CellGemma under that reading.

**2. Everything else about the ranking depends on the reading.** Same 100 VCC test knockdowns, same CellGemma outputs:

| | All genes, separate controls | All genes, shared control | Changed genes, shared control | Report |
|---|---|---|---|---|
| Training mean | 0.163 | 0.055 | 0.127 | — |
| Mean shift given to CellGemma | 0.172 | 0.056 | 0.133 | **0.108** |
| Linear model | 0.225 | 0.081 | 0.156 | — |
| CellGemma, cell prompt, 1 output | 0.081 | 0.071 | 0.118 | **0.156** |
| Split-half ceiling | 0.639 | 0.655 | **0.960** | **0.923** |

**3. The report defines Pearson Δ twice, and only one reading reproduces its numbers.** Section 2.2 calls it "Pearson
correlation on differentially expressed genes"; Section M.3.3.2 defines it "across all G measured genes". Scoring
changed genes only takes our noise ceiling from 0.655 to 0.960, against the report's 0.923, and the mean shift from
0.056 to 0.133 against its 0.108. The gene set, not the control, is what separated us from the report's scale.

**4. The shared-control readings are not neutral between these methods.** A baseline predicts `control + shift`, so the
control cancels out of its prediction and only its truth carries that control's noise. CellGemma predicts an absolute
profile conditioned on the same control profile, so the noise is on both sides and partly cancels. The asymmetry
follows from how each method uses the control, not from anything about the model's biology.

**5. What is still unexplained is CellGemma's own score**, 0.118 against the report's 0.156 under the matching reading,
while our ceiling and mean shift sit slightly *above* the report's. The leading candidate is outputs per perturbation:
averaging 4 outputs on 10 knockdowns gives +0.061 [+0.011, +0.132], more than the gap. Read
[results/NOTES.md](results/NOTES.md) before quoting anything.

**Status:** baselines done on CPU; CellGemma runs on Kaggle (2×T4) complete for both prompt wordings on all 100 VCC
test genes, 1 output per gene, plus a 4-output averaging test on 10 genes. All of it preliminary.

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

**What survives all three, for one output per knockdown:** CellGemma does not beat the linear model in any panel
(−0.144 [−0.188, −0.102], −0.010 [−0.028, +0.008], −0.038 [−0.083, +0.014]). Every CellGemma row in this figure is a
single output. With 4 outputs averaged, measured on 10 knockdowns only, the right-hand panel's comparison reverses to
+0.030 [−0.004, +0.064] and is unsettled.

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

CellGemma (google/cellgemma-e4b) ran in bf16 on Kaggle T4 GPUs, sampled at temperature 0.7, one output per knockdown.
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
