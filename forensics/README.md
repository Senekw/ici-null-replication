# Evidence behind the as-published reconstruction

These tables were produced while recovering the original analysis from the
manuscript's figures. They are evidence, not pipeline output: nothing in
`scripts/` reads them. The argument they support is in
[`docs/WHY_THE_NUMBERS.md`](../docs/WHY_THE_NUMBERS.md).

Values read off figures were measured from a 450-dpi render of the manuscript
PDF, with pixel positions converted using the printed axis ticks. Accuracy is
roughly 0.0005 for bar ends and 0.002 for scatter points.

## Figure readouts

| File | Contents |
|---|---|
| `fig3A_readout.csv` | The 34 signature names in Figure 3A with each bar end (mean AUROC), null dot (null mean), and whether the bar is grey. |
| `fig3C_readout.csv` | Per-cohort null-beating rate and the beat count it implies. Nathanson and Miao1 overlap in the figure and were read as one point. |
| `fig4C_points.csv` | Every point in Figure 4C as (alignment, mean AUROC), canonical or IOBR. |
| `fig5C_readout.csv` | Per-cohort correlation of the signature axis with ESTIMATE immune score and with purity (14 cohorts). |
| `fig8A_points.csv`, `fig8A_assigned.csv` | Points in Figure 8A, and the 20 that can be assigned to a named signature unambiguously. |
| `fig8B_readout.csv` | Per-cancer-type null-beating rate, tests, and implied beat count (sums to 446 of 1,463). |

## Comparisons

| File | Question it answers |
|---|---|
| `fig3A_iobr_match.csv` | Do IOBR's raw gene lists reproduce the IOBR bars in Figure 3A? (23 of 23 within 0.0004.) |
| `fig3A_canonical_candidates.csv` | Which candidate gene lists reproduce the canonical bars? |
| `fig3A_full_match.csv` | Figure 3A against the full recovered library (computed with an earlier MHC_I candidate; 32 of 34 within 0.001). |
| `fig6_forest_gep_match.csv` | Does IOBR's 18-gene list reproduce the Figure 6 forest plot? (15 of 15 cohorts.) |
| `fig4C_iobr_fingerprints.csv`, `fingerprints_104.csv` | Predicted Figure 4C position of every candidate signature in both directions; basis for the direction and roster calls. |
| `roster_pair_search.csv` | Which pairs of sets could be absent given 1,463 tests. All 406 qualifying pairs fit, so summary statistics do not identify the roster; the figure-ink test does. |
| `mhc1_variants.csv`, `mhc1_fp4.csv`, `mhc1_fp4_ink.csv` | Search over MHC class I lists. No candidate is confirmed in all three figures. |
| `roh_variants.csv`, `roh_fp4.csv`, `roh_fp4_ink.csv` | Single-gene deletions from the 41-gene Roh list. Not identified. |
| `ssgsea_variants_persig.csv`, `ssgsea_variants2_persig.csv`, `ssgsea_recovered_persig.csv` | Per-signature ssGSEA AUROC under the implementations tried, and under the recovered one. |
| `library_fp4.csv` | Four coordinates per signature (alignment, mean-z AUROC, ssGSEA AUROC, partialled AUROC) under the recovered specification. |
| `as_published_auroc_per_test.csv`, `as_published_partialled.csv` | Intermediate per-test tables from the interactive recovery (an earlier MHC_I candidate; superseded by `results/as_published/`). |

## What was searched, and how to read that

Some choices were found by trying alternatives and keeping the one that
matched the figures. That is appropriate for recovering what was done, and it
is not independent confirmation that what was done was right. Where the
figures could not separate the alternatives (`MHC_I`, `Roh_immune`, the
purity transform in VanDenEnde), no alternative was adopted and the item is
recorded as unresolved.
