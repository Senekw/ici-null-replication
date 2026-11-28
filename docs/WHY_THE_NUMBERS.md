# Why the numbers are the numbers

> **Note, 2026-11-28.** A log of the original analysis session (185 numbered cells,
> run on 5 July 2026) has since been located and deposited with the OSF project
> (https://doi.org/10.17605/OSF.IO/EPM8Y, `code/as_run/`). It has since been compared
> with the as-published reconstruction (29 November 2026): the log confirms that random sets were
> scored without the signature's direction and that gene symbols were not harmonized; it shows 16
> negative-direction sets, where the reconstruction inferred 15 (the sixteenth is
> `TGFb_Family_Member_Receptor_Li_et_al`). Statements here and in the
> configuration files that the original code was lost, or that the hand-encoded `MHC_I`
> and `Roh_immune` gene lists were not recovered, describe what was known when the
> reconstruction was done. The corrected pipeline, which the manuscript reports, does not
> depend on them.

When this document was written, the code that produced the first posted manuscript was believed lost (see the note above). This document
explains how the original analysis was recovered from the manuscript itself,
what it turned out to have done, and where each published number comes from.

The line-by-line comparison is in
[`reconciliation_table.md`](reconciliation_table.md) (machine-readable:
`results/reconciliation_full.csv`). Of 55 manuscript numbers:

| Status | Count | Meaning |
|---|---|---|
| exact | 30 | The rerun equals the published value at printed precision. |
| monte-carlo | 6 | Depends on random draws whose original stream cannot be recovered; the published value lies inside the spread across seeds. |
| near | 18 | Close, not equal at printed precision. The remaining cause is named in each row. |
| unresolved | 1 | Not reproduced (PC1 variance under ssGSEA, 0.40 against 0.43). |

Regenerate everything with `make as-published reconcile`.

## Two pipelines, and why

This repository holds two analyses of the same data.

**The corrected pipeline** (`scripts/01`-`10`, `config/analysis_config.yaml`,
output in `results/`) is the August 2026 rebuild written from the Methods
section. It makes defensible choices and is the one to cite or build on. It
reproduces 26 of the 37 numbers it tracks.

**The as-published reconstruction** (`scripts/11`, `src/icinull/aspublished.py`,
`config/as_published.yaml`, output in `results/as_published/`) reruns the
analysis the way the manuscript's own figures show it was run, including
choices that are mistakes. It exists to explain the published numbers, not to
recommend them.

The two disagree because the rebuild had to guess at things the Methods do
not state, and because it fixed several things the original got wrong. Both
kinds of difference moved numbers.

## How the original was recovered

No original table or script survives (the OSF registration holds only the
PDF). The figures, however, print more than the text does:

* **Figure 3A** names the top 34 signatures and draws each one's mean AUROC
  and null mean as a bar and a dot. Bar ends were measured in pixels; the top
  bar reads 0.6490 against the text's 0.649.
* **Figure 4C** plots every signature as (alignment to the axis, mean AUROC),
  canonical ones in blue.
* **Figure 5C** plots, per cohort, the correlation of the signature axis with
  ESTIMATE immune score and with purity.
* **Figure 6** tabulates per-cohort AUROCs for two signatures.
* **Figures 3C and 8B** give null-beating rates per cohort and per cancer
  type, with the number of tests printed for each type.
* **Figure 8A** plots every signature as (mean-z AUROC, ssGSEA AUROC).

Each candidate analysis choice was scored by recomputing these values from
the raw cohorts and comparing. Where a figure contains overlapping dots, the
test was whether the figure has ink at the predicted position. The digitized
readouts and comparison tables are in `forensics/`.

The data layer needed no recovery: the IFN-gamma 6-gene AUROC matches
Figure 6 in all 14 cohorts, so cohorts, labels, mean-z scoring and AUROC are
the same as the original.

## What the original analysis did

### The signature library

| Finding | Evidence |
|---|---|
| IOBR sets were used with IOBR's own gene lists, positive direction unless listed below, and no gene-symbol updating. | All 23 IOBR names in Figure 3A reproduce within 0.0004. |
| The 90 IOBR sets are the union of 12 IOBR `sig_group` categories. | Every IOBR name in the figures is in that union. Adding the `NK` group (as the rebuild did) adds two sets; those are the only two candidates with no ink at their predicted position in Figure 4C. |
| 15 sets were scored with negative direction. | Each point with negative alignment in Figure 4C is matched by flipping exactly one of 14 sets; `WNT_target` has no ink at its positive position and accounts for the one otherwise-unexplained blob at its negative position. The rebuild flipped 33. |
| The headline "T-cell-inflamed profile" is IOBR's `T_cell_inflamed_GEP_Ayers_et_al`. | Mean 0.6490; all 15 cohorts match Figure 6 to two decimals. Its 18 genes are not the 18-gene TIS of Ayers 2017, which is in the library separately as `TIS_18gene_Ayers_GEP` and ranks 13th at 0.629. |
| Seven canonical lists are the primary-publication lists. | TIS, IFN-gamma 6-gene, cytolytic activity, 12-chemokine, PD-1, PD-L1, CTLA-4, each within 0.0003. |
| Both TLS signatures come from Cabrita 2020. | `TLS_Cabrita` is the 7-gene TLS-hallmark list: (0.817, 0.6153) against the figure's (0.817, 0.6155). The twelfth canonical entry is the 9-gene list: (0.636, 0.5552) against (0.637, 0.5551). |
| `MHC_II` is HLA-DRA, -DRB1, -DPA1, -DPB1, -DQA1, -DQB1 plus CIITA. | Best fit on both coordinates; two other lists are nearly as close. |

Two lists were **not** recovered. `MHC_I` and `Roh_immune` were hand-encoded,
and the figures do not identify them: 33 of 6,885 plausible MHC class I lists
fit Figure 4C, and none is confirmed by the other figures. The curated
SignatureSets lists are used instead, unfitted. They are 0.0035 and 0.0020
low. This is the stated cause of several "near" rows (median AUROC, fraction
below 0.55, Venet R-squared).

### Gene symbols were not harmonized

The cohorts were processed against different GENCODE vintages. Four carry
pre-2020 histone symbols and eleven carry current ones, so `Histones` is
scorable in 4 cohorts. That gives 1,530 - 57 (VanDenEnde) - 10 = **1,463**
tests, and reproduces the per-cancer-type counts printed in Figure 8B
(101, 709, 303, 45, 204, 101). The rebuild harmonized symbols, which is
correct, and got 1,470.

### The random-signature null

* Random sets were drawn from all measured genes.
* **Random sets were never flipped.** A negative-direction signature's score
  is the negative of its mean z, but its random sets were scored unflipped.
  Random sets track average expression, which runs lower in responders in most
  cohorts, so the null sits below 0.5 there. The 15 flipped signatures are then
  compared against a null on the other side of 0.5 and beat it easily in those
  cohorts, and almost never in Mariathasan, where the relationship reverses.
  This single choice explains the per-cohort pattern (Braun 34, Mariathasan
  15) and the overall null mean of 0.489.

With these two choices every cohort's beat count is within 3 of the figure,
the total is 434-446 across ten seeds (paper: 446), and 66-70 signatures are
FDR-positive (paper: 68). With the null flipped correctly, the same library
gives about 28%.

### ssGSEA

The original ssGSEA was not the rank-weighted form. It:

* ran over all measured genes;
* weighted hits by `|log2-TPM|^0.25`, not by rank;
* ordered genes within a sample with a reversed ascending sort, so genes tied
  at the detection floor fall in row order;
* inherited a row order that differed by cohort: mean-descending where
  duplicate symbols had been collapsed, native order in the four cohorts with
  no duplicates (Braun, Liu, Mariathasan, Puch);
* propagated missing values, so **Nathanson, which has missing values in
  every sample, has no ssGSEA score at all**.

Evidence: the 14 per-cohort immune correlations in Figure 5C are reproduced
to a mean of 0.0008, and 20 identifiable signatures in Figure 8A to a mean of
0.002. Nathanson is absent from Figure 5C.

Consequences: the ESTIMATE correlations (0.63, -0.68), the best-10 mean
(0.640), and the partialled mean (0.503) are all averages over 14 cohorts,
not 15.

Tie order within samples is reconstructed from the de-duplicated matrices and
is approximate. It is the stated cause of the remaining ssGSEA rows
(ESTIMATE AUROC 0.624 against 0.630; PC1 variance 0.40 against 0.43).

### ESTIMATE and purity

The 2013 gene symbols were used (WISP1, GPR124, LPPR4, TXNDC3, ODZ4, FYB).
Purity as the negative of immune plus stromal reproduces 13 of 14 cohorts in
Figure 5C within about 0.01. **VanDenEnde is not explained**: only one
stromal gene is measured there, and the rerun gives -0.58 against the
figure's -0.72.

### Meta-analysis

Exact. 100 signatures are meta-analyzable because the REML fit does not
converge for `DDR` and `Molecular_Cancer_m6A`. The best pooled signature is
0.628 (0.563-0.689), 32 intervals exclude 0.5, median I-squared is 15.2%,
and both forest plots match Figure 6 row for row.

### The transferable ceiling

L2-logistic (C = 0.3) on features standardized on the training cohorts,
missing signatures set to the training mean, ESTIMATE z-scored within cohort.
All five predictors land within 0.004 of the paper.

**The random panel's 0.441 is a single-seed value.** With gene sets redrawn
independently in each cohort, the held-out AUROC across 20 seeds has mean
0.482, standard deviation 0.034 and range 0.406-0.535. With the same gene
sets in every cohort it never falls below 0.50. "Collapsed out of cohort"
overstates it; the expected value is slightly below chance and the reported
figure is one draw.

## What to fix in the manuscript

These follow from the above and are for the author to decide.

1. **Null flipping.** 30.5% includes 15 signatures tested against an
   unflipped null. The corrected figure for the same library is about 28%.
2. **"T-cell-inflamed profile."** The headline signature is IOBR's list, not
   the Ayers TIS. Either name it accurately or switch the reference.
3. **Prabhakaran 2017.** No Prabhakaran gene list is in the library; both TLS
   signatures are from Cabrita 2020.
4. **"Median gene coverage 92%"** is the mean. The median is 100%.
5. **Canonical null-beating rate.** The abstract says 44.5%; the Robustness
   section says 0.47-0.48. Reruns give 45-47%.
6. **Random panel.** Report the seed distribution, not 0.441.
7. **14 cohorts, not 15,** for every ESTIMATE-based number; Nathanson drops
   out silently.
8. **"Mariathasan n=348, Braun n=181"** are total samples. The labeled counts
   are 235 and 142.
9. **Symbol harmonization** changes the test count to 1,470.

## What remains open

* `MHC_I` and `Roh_immune` gene lists.
* VanDenEnde purity correlation.
* ssGSEA tie order within samples (needs the uncollapsed matrices;
  `R/01c_export_native_matrix.R` exports them but has not been run).
* The original random number streams, which bound how closely any Monte Carlo
  number can be matched.
