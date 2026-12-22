# Limitations

A running list. Add to it whenever something could change how a result should be read.

## Leakage (could CellGemma have seen the answers?)
1. **scBaseCount contains Perturb-seq cells.** It is one of CellGemma's pretraining sources. Its January 2026
   release includes thousands of CRISPR samples, among them K562, RPE1, Jurkat and HepG2. The model card says
   only non-perturbation data was used. We cannot tell which release or filter was used.
2. **VCC is not ruled out.** We have not checked whether VCC cells are in scBaseCount or the other pretraining
   sources. The report says the VCC test genes were held out of fine-tuning; it does not describe a check of
   the pretraining cells. Its overlap section argues from dates and text matching against
   the base Gemma 4 corpus; it does not mention checking scBaseCount, HCA or CellxGene for VCC cells.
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
16. **The report defines Pearson Δ twice, and our headline number depends on which reading is used.** Section 2.2
    calls it "Pearson correlation on differentially expressed genes"; Section M.3.3.2 defines it over all G measured
    genes. Both subtract the same control from prediction and truth, while our main scoring counts the truth from
    control cells the prompt never saw. Scoring the same outputs all three ways on 100 knockdowns: CellGemma 0.081,
    0.071, 0.118; the baselines 0.16-0.23, 0.055-0.081, 0.127-0.156; the split-half ceiling 0.639, 0.655, 0.960. Only
    the changed-gene reading approaches the report's published VCC scale (its ceiling 0.923, mean shift 0.108), so we
    report all three and keep the independent-control version as the main one, since sharing a control inflates such
    correlations (Pearson 1897; Nicol, Shivakumar & Irizarry 2026, doi:10.64898/2026.05.07.723486, who report above
    0.75 between two groups of untreated cells). The choice of reading moves a
    method's score by up to 0.32 (the ceiling) and the baselines by 0.11-0.14, against 0.05 for CellGemma and gaps
    between methods of 0.01-0.14, so the definition matters more than the methods do, and one ranking does reverse:
    CellGemma is -0.081 [-0.105, -0.057] against the training mean under our reading and +0.016 [+0.004, +0.030]
    against it under the report's all-genes reading.
    With one output per knockdown CellGemma's point estimate is below the linear model in all three readings, but only
    the separate-control interval is clear of zero; under the report's two readings the two are not distinguishable. With 4 outputs
    averaged, under the changed-gene reading, this is **unresolved**: the pre-registered test on 20 fresh knockdowns
    gives +0.022 [−0.032, +0.081] against linear, and the pooled 30 give +0.025 [−0.012, +0.064]. Both span zero and
    the test was underpowered (observed sd 0.130 against the 0.058 assumed).
    What remains unexplained is CellGemma's own 0.118 against the report's 0.156; outputs per perturbation is the
    leading candidate (averaging 4 gives +0.036 [+0.001, +0.072] on the 20 pre-registered knockdowns, about the size of
    the gap, but not confirmed). Rebuilding the truth the report's
    way (k-means pseudobulks, OT-paired controls) does not explain anything: it moves the all-genes ceiling to 0.559
    (`scripts/truth_construction_test.py`). See the reconciliation section in `results/NOTES.md`.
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
21. **Outputs cut off at 8,192 tokens.** The report does not say how it handled them or how many there were. The model card
    gives 8,192 as the evaluation setting, and its code decodes whatever was written; genes that were never listed stay at
    the mean shift. We do the same, keep every cut-off gene, report the count, and split the scores by cut-off and complete.
    Cut-off lists also change the list-length inputs of the decoder, so their predicted sizes are less certain.
22. **Cut-offs are far more common here than in a community rerun**: 74 of 100 VCC test genes with the "global" prompt,
    against 19.5% reported by the community rerun, which used the "cell line" prompt, vLLM on H100 GPUs, and 16 outputs per
    gene. A full rerun of all 100 test genes with the community's prompt ("cell line" wording plus a "Cell name: H1"
    line) cut off 16 of 100, so the prompt text is the main cause. That rerun changes the wording and the Cell name line
    at once, so the drop cannot be put down to one of the two. Its scores did not clearly differ from the global
    prompt's: Pearson Δ −0.003 [−0.013, +0.007], paired over all 100 genes (see `results/NOTES.md`).
    With the global prompt, the long lists do not loop (no run of 10 words appears twice in any output), but they get worse
    as they go on: in cut-off lists, repeated genes rise from 5% of the first quarter to 26% of the last, genes not expressed in the cell become more
    common, and the sign is right for truly changed genes about 65% of the time at the start and 53% at the end. With the
    cell prompt (100 lists), the same three things happen, less steeply: over the full lists, sign accuracy falls by 10
    points [−16, −4] from the first tenth to the last, against 14 points [−19, −8] with the global prompt. The two
    intervals overlap, so the decline is shown for both wordings and the difference between them is not
    (`results/NOTES.md`).
23. **Prompt wording for VCC is not stated in the report.** The model card's knockdown example uses the "global mean" wording.
    The report's Table M.2 assigns the "cell line mean" wording to unseen perturbations, which is what VCC tests, and the
    community rerun used that. VCC has one cell line, so the mean is the same, but the wording and one decoder input differ.
24. **One output per gene, not an average.** The report scores "averaged predicted profiles", and the community rerun averages
    16 outputs per gene. We generate one sampled output per gene (to fit free GPU time), and every baseline gives one fixed
    answer. Sampling noise in a single output lowers CellGemma's correlation scores, so our scores may understate what
    averaging would give. Measured with 4 outputs per gene (cell prompt, same control profile for all 4) on 30
    knockdowns, 20 of them pre-registered: averaging gains +0.036 [+0.001, +0.072] over one output under the
    changed-gene reading, so the gain is real but small. Whether it carries the average past the linear model is
    unresolved (item 16). We did not test 16 outputs, so the gain from 4 to 16 is unknown.
25. **Other differences from the community rerun's VCC setup.** It adds a "Cell name: H1" line to the prompt (the report's
    Table M.3 has such lines; the model card's example does not; our "cell" prompt now adds it, our "global" run did not), builds its own cell line mean from the 150 training genes
    (ours is the mean shipped with the decoder, which matches the training-gene mean at r = 0.98 and the test-gene mean at
    r = 0.87, so we see no sign that it contains test genes), and runs on different software and GPUs. The sampling settings,
    stop tokens, length limit, chat format, knockdown text and expression scaling are the same.
