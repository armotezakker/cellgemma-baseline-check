# CellGemma baseline check

An independent test of whether CellGemma beats simple baselines at predicting how gene expression changes after a
perturbation.

**Main findings so far (preliminary).**

**1. CellGemma does not beat the linear model under either scoring convention.** That is the result that survives the
choice of metric: clearly below it when the measured change is counted from separate control cells
(−0.144 [−0.188, −0.102], paired over 100 knockdowns), and no better than it when the same control is subtracted from
prediction and truth (−0.010 [−0.028, +0.008]).

**2. Everything else about the ranking depends on the convention.** On the same 100 VCC test knockdowns, with the same
CellGemma outputs:

| | Separate control cells (ours) | Shared control (the report's metric) |
|---|---|---|
| Training mean | 0.163 | 0.055 |
| Mean shift given in CellGemma's prompt | 0.172 | 0.056 |
| Linear model | 0.225 | 0.081 |
| CellGemma, cell prompt, 1 output | 0.081 | 0.071 |
| Split-half ceiling | 0.639 | 0.655 |

Counting the measured change from control cells the prompt never saw, CellGemma is below every baseline. Subtracting
the same control from prediction and truth costs the baselines 0.11 to 0.14 and CellGemma about 0.01, so CellGemma
moves above the two mean baselines (+0.016 [+0.003, +0.028]) and level with the linear model.

**3. The shared-control metric is not neutral between these methods.** It rewards predictions that stay close to the
control profile they were given. A baseline's predicted change *is* the shift it was handed, so the control cancels out
of its prediction exactly and only its truth carries that control's noise. CellGemma predicts an absolute profile
conditioned on the same control profile, so that noise appears on both sides and partly cancels. The asymmetry is
structural: it follows from how each method uses the control, not from anything about the model's biology.

**4. We cannot account for the report's noise ceiling, and that is a result in itself.** The report gives a split-half
upper bound of 0.923 on VCC; we get 0.655. Rebuilding the ground truth the way the report describes moves it the wrong
way: k-means pseudobulks add +0.008 [+0.003, +0.012] and optimal-transport control pairing subtracts
0.107 [0.098, 0.116], giving 0.559 with both. Since the ceiling compares two halves of the same measured cells with no
model involved, the difference is in how the ground truth is built, somewhere the report does not describe. The
report's own VCC number of 0.156 is likewise not reproduced here. Read [results/NOTES.md](results/NOTES.md) before quoting anything.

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

**Figure 1. The ranking depends on the scoring convention (preliminary).** All 100 VCC test knockdowns, both panels,
same CellGemma outputs. For each knockdown the score is the Pearson correlation between predicted and measured
expression change over all measured genes (Pearson Δ); dots are the mean over knockdowns and lines the 95% bootstrap
interval. The panels differ in one thing: which control cells the **measured** change is counted from.
*Left (ours):* the truth is measured from control cells the prompt never saw, so no control cells are shared between
prediction and truth. *Right (the report's):* the same control profile is subtracted from the prediction and from the
truth, as in the report's definition of Pearson Δ (Section M.3.3.2).

**What survives both panels:** CellGemma does not beat the linear model either way — clearly below it on the left
(−0.144 [−0.188, −0.102], paired) and no better than it on the right (−0.010 [−0.028, +0.008]).

**What changes, and why.** Sharing the control costs the baselines 0.11 to 0.14 and CellGemma about 0.01, so on the
right CellGemma passes the two mean baselines (+0.016 [+0.003, +0.028]). The asymmetry is structural rather than
biological: the right-hand metric rewards a prediction that stays close to the control profile it was given. A
baseline's predicted change *is* the shift it was handed, so the control cancels out of its prediction exactly and only
its truth carries that control's noise; CellGemma predicts an absolute profile conditioned on the same control profile,
so that noise sits on both sides and partly cancels. The metric is therefore not neutral between methods that condition
on the control and methods that do not. Putting one noisy control on both sides of a correlation inflates it in general
— Pearson showed this in 1897 for quantities sharing a term, and
[Nicol, Shivakumar and Irizarry (2026)](https://doi.org/10.64898/2026.05.07.723486) show it for this exact metric in
perturbation prediction: two groups of *untreated* cells, with no perturbation at all, can correlate above 0.75, with
the inflation largest for predictions that sit close to the control cells. Their recommended fix, two independent
groups of control cells, is what the left panel does.

CellGemma (google/cellgemma-e4b) ran in bf16 on Kaggle T4 GPUs, sampled at temperature 0.7, one output per knockdown,
with the prompt wording given per row. "Mean shift in CellGemma's prompt" is the average change CellGemma is handed in
its own prompt. "No change" has no score in either panel, because a prediction of zero change everywhere has no
correlation. Split-half agreement compares two halves of each knockdown's cells, a rough noise ceiling. Numbers in
`figures/fig1_pearson_delta_data.csv`; the full reconciliation with the report's own VCC numbers, including what we
could and could not reproduce, is in [results/NOTES.md](results/NOTES.md).

`figures/fig1_pearson_delta_linkedin.png`: 4:5 version for social media, same two panels stacked, all 100 knockdowns.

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
