# CellGemma baseline check

An independent test of whether CellGemma beats simple baselines at predicting how gene expression changes after a
perturbation. **Status: baselines done on CPU. CellGemma runs on Kaggle (2×T4) are preliminary and complete: both prompt wordings on
all 100 VCC test genes, 1 output per gene, plus a 4-output averaging test on 10 genes.**

`baselinefirst` (in `src/`) is the small reusable part: baselines, metrics and pseudobulk tools.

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

**Figure 1. CellGemma and simple baselines on the Virtual Cell Challenge (VCC) test knockdowns (preliminary).**
For each test knockdown, the score is the Pearson correlation between predicted and measured expression change over all
measured genes (Pearson Δ). Dots show the mean over knockdowns, and lines the 95% bootstrap interval over knockdowns.
*Left:* all 100 test knockdowns. *Right:* the 10 knockdowns of the averaging test, with the same knockdowns in every row,
so rows can be compared directly. CellGemma rows give the prompt wording (global or cell line) and the samples per
knockdown: one sampled output, or the average of 4 sampled outputs. CellGemma (google/cellgemma-e4b) ran in bf16 on
Kaggle T4 GPUs and was sampled at temperature 0.7. "Mean shift in CellGemma's prompt" is the average change CellGemma
is given in its own prompt. "No change" has no score, because a prediction of zero change everywhere has no
correlation. Split-half agreement compares two halves of each knockdown's cells with each other, a rough noise
ceiling. Rows marked "run on N of these genes only" have no score on that panel's knockdowns. On the 10 knockdowns,
averaging 4 outputs raised CellGemma's mean from 0.074 to 0.106 (paired difference +0.032 [−0.002, +0.069]): small,
not clearly above zero, and still below every baseline.

`figures/fig1_pearson_delta_linkedin.png`: one-panel 4:5 version for social media, all 100 knockdowns, rows measured on
all 100 only (so the average-of-4 row is not in it).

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
- **Same truth.** Knockdown cells minus the average of all test control groups. The single prompt profile is not used for
  the truth, because noise shared by prediction and truth would inflate every score.
- **Not identical:** CellGemma sees the control profile and can react to it, while the baselines' shifts are learned from
  the training genes only. CellGemma is also given its own shipped training mean, not ours (r = 0.979), so that mean is
  scored separately as `prompt_prior`.

Use `results/vcc_baselines_matched_controls_summary.csv` for the comparison with CellGemma
(`python scripts/score_cellgemma_vcc.py --baselines-only`). `results/vcc_summary.csv` holds the same baselines without
this step; direction-correct is 0.013 to 0.018 lower with it, and all other scores differ by less than 0.002.

See [LIMITATIONS.md](LIMITATIONS.md) before quoting any number.
