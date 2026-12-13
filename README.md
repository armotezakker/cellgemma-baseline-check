# CellGemma baseline check

An independent test of whether CellGemma beats simple baselines at predicting how gene expression changes after a
perturbation. **Status: baselines done on CPU. CellGemma notebook ready for Kaggle (2×T4); not run yet.**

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
`python scripts/make_figures.py all` writes to `figures/` (each with a `_data.csv` of the plotted numbers):
1. `fig1_pearson_delta`: Pearson Δ (all genes) with 95% intervals for every method, on all 100 test genes and on the
   10 averaging-test genes (same genes in every row). The 4-output average fills in once its results are scored.
2. `fig2_list_quality`: sign accuracy, repeats and unexpressed genes along the generated list (tenths of each list).
3. `fig3_list_animation_{global,cell,side_by_side}` (MP4 and GIF, 15 s): one generated list appearing gene by gene,
   coloured by right or wrong sign. The gene is picked by rule (the most typical list); both prompts pick CYFIP1.

All figures are labelled preliminary, with the prompt wording and samples per knockdown in the caption. The clear
decline along the list is a global-prompt finding; see `results/NOTES.md`.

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
