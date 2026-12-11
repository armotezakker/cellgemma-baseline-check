# Limitations

A running list. Add to it whenever something could change how a result should be read.

## Leakage (could CellGemma have seen the answers?)
1. **scBaseCount contains Perturb-seq cells.** It is one of CellGemma's pretraining sources. Its January 2026
   release includes thousands of CRISPR samples, among them K562, RPE1, Jurkat and HepG2. The model card says
   only non-perturbation data was used. We cannot tell which release or filter was used.
2. **VCC is not ruled out.** We have not checked whether VCC cells are in scBaseCount or the other pretraining
   sources. The report says the VCC test genes were held out of fine-tuning; it does not describe a check of
   the pretraining cells.
3. **Norman, Replogle and Nadig were used for fine-tuning**, and the held-out lists are not published. Any result
   on them uses a community *estimate* of the held-out part and is supporting evidence only.
4. **Adamson** has the same cell type and method as Replogle K562, so many of its genes may have been seen.
5. **CD4+ T cells** are not on the fine-tuning list, but Jurkat (a T cell leukaemia line) is.

## Data and scoring
6. **Shared control cells in VCC.** The training and test files contain the same 38,176 control cells. We split
   them so training shifts and test shifts never use the same controls. Scores made without this split can be
   too high.
7. **Uneven cell numbers in VCC.** Test genes have 67 to 4,074 cells. Genes with few cells have noisier truth and
   fewer detected changes.
8. **Changed genes are picked from the same cells used as truth.** This favours large, lucky changes. It affects
   every method in the same way, but "changed genes only" scores look better than they would on fresh cells.
9. **Pseudobulk groups are random here.** The CellGemma report builds them by clustering. Our VCC training mean
   still matches the one shipped with CellGemma (r = 0.979).
10. **The replicate check is not a true upper limit.** It compares two halves of the cells, so each half is noisier
    than the full data. A good method can score above it on all-genes Pearson.
11. **Intervals cover the choice of test genes only**, not variation between labs or repeated experiments.
12. **T cells: changed genes come from the authors' test, which pools all four donors.** The list is therefore not
    independent of any single donor. Donors are also noisy: each gene has few cells per donor.

## Baselines
13. **The additive baseline cannot be used on VCC or the T cells**, which have single-gene knockdowns only. It is
    reported on Norman.
14. **The linear model uses STRING protein links**, the same source given to CellGemma in its prompt. STRING is partly
    built from published papers, so it may carry indirect knowledge about well-studied genes.
15. **The linear model's gain on VCC is concentrated.** Most of it comes from a few genes whose complex partners
    were in the training set (for example MED and TAF genes). The typical gene gains almost nothing.

## Comparing with published CellGemma numbers
16. **Numbers in the CellGemma report are not directly comparable with ours** until we run the model through the same
    scoring code. The report gives two definitions of Pearson delta (all genes, or changed genes only).
17. **T cell gene filter.** We keep test genes with a working knockdown, no off-target flag and at least 20 cells in
    every donor. The cutoff was lowered from 50 after seeing that 50 left only 28-32 genes per condition. This was
    decided before any CellGemma run.

## Running CellGemma
18. **One output per gene, scored against its own prompt control.** The report averages 16 outputs per gene, each with a
    different control group. With one output, subtracting the average control lets the single prompt control's noise
    dominate (in a dry run with a fake model, all-genes Pearson fell from 0.17 to 0.01), so our main CellGemma score
    subtracts the control that was in its prompt. The other version is reported too, labelled. This differs from the
    report's main definition.
19. **Prompt controls are our own groups.** CellGemma ships no VCC control cells, so the 'Source:' profile is one of our
    random 3-cell control groups from the test pool, normalised like the report's, but not clustered.
20. **Free Kaggle T4 GPUs have no native bfloat16 units.** The notebook checks that the model gives finite numbers and a
    proper gene list, but small numerical differences from the hardware Google used are possible. Any 4-bit run is
    labelled as such and is not the official precision.
