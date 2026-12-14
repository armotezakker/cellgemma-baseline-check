# Results notes: CellGemma on VCC

**Status: preliminary.** The main CellGemma numbers come from one setup: the "global" prompt wording, **1 sampled
output per gene**, bf16 on free Kaggle T4 GPUs. That setup differs from the report's in ways that may lower CellGemma's
scores (see "Open questions"). A 20-gene rerun with the "cell" prompt and a 10-gene averaging test (cell prompt,
4 outputs per gene) are below. These numbers are not a verdict on CellGemma.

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

## List quality along the list (1 sample, preliminary): clear with the global prompt, not shown with the cell prompt
This section describes the lists CellGemma wrote in **our** runs (1 sampled list per knockdown). The clear decline in
sign accuracy is a finding about the **global prompt**. It is not shown for the cell prompt, so it should not be read as
how CellGemma behaves in general.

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

| Change, first to last tenth | Global, 100 lists | Global, same 20 genes | Cell, 20 lists |
|---|---|---|---|
| Sign right (truly changed genes) | **−14 points [−19, −8]** | −8 [−28, +9] | −2 [−19, +17] |
| Already listed earlier | +24 [+23, +26] | +23 [+21, +26] | +18 [+11, +28] |
| Not expressed in the control cells | +23 [+21, +25] | +24 [+20, +28] | +15 [+9, +20] |

- **Sign accuracy:** a clear decline with the global prompt over 100 lists. With the cell prompt it changes little
  (65% to 63%). But with only 20 lists the intervals are wide: on the same 20 genes the global decline is not clear
  either, so we cannot yet say the prompts differ here.
- **Repeats and unexpressed genes:** these rise clearly with **both** prompts, a little less with the cell prompt.
  Cell-prompt lists are also shorter (median 2,525 genes against 3,913).
- In CYFIP1 with the cell prompt, the list stops by itself at 2,372 genes, and the last 100 truly changed genes are about
  65% right at the end (`figures/fig3_list_animation_cell`; side by side with the global list in
  `figures/fig3_list_animation_side_by_side`). One gene and one sample: an illustration, not evidence.

**Decoder sign flips (both prompts).** About 42% of listed genes get a decoded change of the opposite sign to their + or −,
in cut-off and complete outputs alike. A community rerun reports 41.7% on VCC, so this comes from the released decoder.

**Method note: measure position as a share of each list.** Binning by absolute position (gene 1–250, 251–500, ...) is
misleading: short lists drop out, so later bins hold only the knockdowns with long lists. On the 20-gene cell-prompt run
this made sign accuracy seem to *rise* along the list (from 58% to 72%), only because the long lists came from easy
knockdowns (MED15, TSFM). Figure 2 uses tenths of each list, so every list counts in every bin.

## Cell prompt vs global prompt, 1 sample, preliminary (same 20 test genes)
Rerun of 20 test genes (fixed list, crc32 seed "cell_prompt_rerun_v1") with the "cell line" wording plus
`Cell name: H1`. The mean-shift numbers in the prompt are the same in both runs: the model ships only
`mean_delta_global.json`, and VCC is all one cell line. So this changes the prompt text only, not the prior.
Files: `cellgemma_vcc_bf16_cell_prompt_1sample_preliminary_*.csv`, and the paired comparison
`cellgemma_vcc_bf16_cell_prompt_1sample_preliminary_vs_bf16_global_prompt_1sample_preliminary_{summary,per_gene}.csv`
(made by `scripts/compare_cellgemma_prompts.py`).

**Cut-offs drop a lot:** 4 of 20 cut off with the cell prompt, 16 of 20 with the global prompt. Of the 16 cut off under
global, 13 finished by themselves under cell; 1 gene went the other way (TOR1A).

Mean over the 20 genes; differences are paired, 95% bootstrap interval.

| Measure | Cell prompt | Global prompt | Cell minus global | Mean shift in prompt | Linear |
|---|---|---|---|---|---|
| Pearson Δ, all genes | 0.046 | 0.061 | −0.016 [−0.044, +0.008] | 0.118 | 0.162 |
| Pearson Δ, changed genes (19) | 0.034 | 0.091 | −0.057 [−0.127, −0.003] | 0.153 | 0.237 |
| Top-50 overlap (19) | 0.084 | 0.061 | +0.023 [+0.003, +0.047] | 0.103 | 0.146 |
| MAE, all genes (lower is better) | 0.039 | 0.046 | −0.007 [−0.011, −0.003] | 0.020 | 0.020 |

- Fewer cut-offs did **not** bring higher correlation on these 20 genes. Cell is higher than global on 9 of 20 genes.
- Both prompts stay below the mean shift they were given (cell −0.072 [−0.127, −0.024]; global −0.057 [−0.096, −0.020],
  Pearson Δ all genes).
- Error (MAE) is smaller with the cell prompt but still about twice the baselines'.
- List checks: complete cell-prompt outputs repeat 3% of genes in the first quarter and 10% in the last, much like
  complete global-prompt outputs.
- 20 genes is a small sample: the intervals are wide, and the two prompts mostly differ by less than the noise.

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

## Open questions before any conclusion
1. **Prompt wording.** The report does not say which wording it used for VCC. Its Table M.2 links the "cell line" wording to
   unseen perturbations, and a community rerun used it with a "Cell name: H1" line. The 20-gene rerun with that prompt
   (above) cut cut-offs from 16 to 4 but did not clearly change the scores.
2. **One output vs an average.** The report scores averaged predictions; the community averages 16 outputs per gene. A single
   sampled output is noisier. The 10-gene test with 4 outputs per gene (above) gave +0.03 Pearson Δ [−0.002, +0.069]:
   small and not clearly above zero, still below all baselines. The final run uses 1 output per gene (cell prompt) on
   all 100 test genes, so its scores may be slightly lower than an averaged run would give.
3. **Cut-offs.** 74% with the global prompt against 19.5% in the community rerun. With the cell prompt, 4 of 20 (20%),
   in line with the community. The prompt wording seems to be the main cause.

See `LIMITATIONS.md` for the full list.
