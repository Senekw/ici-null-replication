# Pre-specified analysis plan

> **Provenance of this plan (added 2026-11-28).** The inclusion criteria G1-G3 were written
> down in the original analysis session on 5 July 2026 at 19:18 UTC, before the first AUROC
> was computed at 19:34 UTC; the timestamped session log is public in the OSF project
> (https://doi.org/10.17605/OSF.IO/EPM8Y, `code/as_run/`, cells 025 and 052). This document
> itself was written later the same day, and nothing was registered publicly in advance: the
> OSF project and its registration date from 7 July 2026. "Pre-specified" below therefore
> means fixed before performance was computed within that session, not pre-registered.
> Two rules were added after results existed and are recorded as deviations D5 and D6.

This document records the analysis decisions that were fixed **before any
performance metric was computed**, and every deviation from them. It is
the audit trail for the claim that the null result is not the product of
analytic choices made after seeing the answers.

The machine-readable form of everything below is
[`config/analysis_config.yaml`](../config/analysis_config.yaml). Where a
value appears in both, the config file is authoritative and this document
explains it.

---

## 1. Why a pre-specification is needed here

The paper's central claim is negative: most published ICI-response
signatures do not beat size-matched random gene sets. A negative result
from a benchmark is only as credible as the benchmark's resistance to
tuning. Almost every knob in this pipeline — which cohorts count, how
response is dichotomized, how a signature is scored, what "the same size"
means, which universe random sets are drawn from — could be turned to
make the published signatures look better or worse.

So each knob was set once, from a stated principle, and recorded here.

---

## 2. Cohort inclusion (the gate)

Cohorts come from the PredictioR/ORCESTRA ICB compendium
(`config/orcestra_manifest.json` pins name, DOI and download URL for all
21 cohorts as retrieved). Three criteria, applied before any signature was
scored:

| ID | Criterion | Threshold | Rationale |
|----|-----------|-----------|-----------|
| G1 | Response-labeled samples | ≥ 20 | Below this, an AUROC's standard error exceeds the effect sizes under test; a cohort contributes noise, not evidence. |
| G2 | Minority response class | ≥ 5 | An AUROC with < 5 in either class is determined by a handful of pairs. |
| G3 | Measured genes | ≥ 10,000 | Published signatures and random gene sets must be drawn from a comparable universe. A targeted panel measures the signature's genes but cannot supply a fair random draw. |

Both `n_response_labeled` and the gene count are computed from the
harmonized matrix, not from the publication's reported N, so a sample
dropped in processing is dropped from the gate too.

Every cohort's criterion values — pass or fail — are written to
`results/cohort_gate.csv`. Exclusions are reported with their failing
criterion rather than omitted.

**A note on G3 in practice (superseded 2026-11-28 by deviation D5, which
excludes this cohort through gate criterion G4).** At least one compendium cohort
(`ICB_VanDenEnde`) is distributed as a sparse assay: ~31,000 rows of which
1,365 are protein-coding, so most signature gene sets have near-zero
coverage. It passes G1/G2 and is retained for the per-signature and null
analyses (each test stands alone, and the coverage guard in §5 handles
low-coverage tests), but it is reported and excluded from the multi-
signature **panel** analysis, where a shared feature set across cohorts is
required and a sparse cohort would silently redefine the predictor. That
exclusion is printed by `scripts/06_transferable_ceiling.py` on every run.

---

## 3. Response definition

Primary endpoint: the compendium's own binary `response` field (R / NR),
which encodes the RECIST dichotomy CR+PR versus SD+PD as curated
per-cohort by the compendium authors.

Using the compendium's field rather than re-deriving from raw RECIST
strings is deliberate: it keeps the labels identical to what any other
user of the same compendium would obtain, and avoids this analysis
inventing a private response definition.

Two sensitivity definitions are supported by the code
(`response_definitions` in the config):

* `strict` — CR+PR versus PD only, dropping SD;
* `recist` — re-derived from the raw `recist` column.

Overall survival is a secondary endpoint, reported as a Cox
log-hazard-ratio per standard deviation of score
(`os_loghr_per_sd` in `results/perf_per_sig_cohort.csv`), for the cohorts
that carry OS.

---

## 4. Expression harmonization

* **Assay**: `expr_gene_tpm` (log2-TPM) where present, else the cohort's
  single expression assay.
* **Gene identity**: HUGO symbol from `rowData$gene_name`. Rows with no
  symbol are dropped.
* **Duplicate symbols**: collapsed to the row with the highest mean
  expression across samples. (Fixed a priori; the alternative — averaging
  — was not tried after the fact.)
* **Expressed universe**: genes detected above the matrix floor in ≥ 20%
  of samples in that cohort. The universe is cohort-specific, because the
  random null must be drawn from the genes that cohort actually measured.

---

## 5. Signature library

102 signatures: 12 canonical named ICI predictors + 90 immune/immuno-
oncology gene sets, disjoint by construction.

Membership is **assembled from upstream sources at build time**, never
transcribed into this repository:

* canonical sets from the curated CSVs in `bhklab/SignatureSets`
  (the signature companion of the PredictioR compendium), plus three
  single-gene checkpoint markers (CD274, PDCD1, CTLA4);
* the 90 from IOBR's `signature_collection`, restricted to the roster in
  `config/signature_roster_iobr.txt` — the union of 13 named `sig_group`
  categories, minus the canonical names.

`scripts/verify_roster.py` re-derives that union from the current upstream
release and fails loudly on drift. The roster is part of the
pre-specification: it is not to be edited to match a newer upstream
without recording the change in §9.

**Direction** is assigned a priori per signature (+1 = higher predicts
response, −1 = higher predicts resistance) by a fixed name rule
(`NEGATIVE_PATTERNS` in `scripts/01_build_signatures.py`; see D7), and applied as a sign
on the score. Direction is **never** chosen to
maximize AUROC — that would guarantee AUROC ≥ 0.5 and destroy the test.

**Coverage guard**: a signature × cohort test requires at least
`scoring.min_genes_covered` of the signature's genes to be present in that
cohort's matrix — **1** in `config/analysis_config.yaml` (see D1), with at least half of
the signature's genes measured (see D6). The table below describes the earlier floor of 2. Failing combinations are written to
`results/perf_per_sig_cohort.csv` with `excluded_reason`, not silently
dropped, and each row carries `n_genes_published`, `n_genes_covered` and
`coverage` so the guard's effect is auditable rather than implicit.

The threshold sets the denominator of the headline "N of M tests beat the
null" claim, so it is worth stating what it excludes and what a different
choice would do. On the 15 cohorts passing G1-G3 (a 15 × 102 = 1,530 grid;
see D5 and D6 for the rules now in force):

| rule | evaluable mean-z tests |
|------|------------------------|
| ≥ 1 gene covered | 1,462 |
| ≥ 2 genes covered (floor described in the first draft of this document) | 1,396 |
| ≥ 3 genes, single-gene markers excepted | 1,424 |

Nearly all of the difference is one cohort: `ICB_VanDenEnde`'s sparse assay
contributes 58 signatures with zero genes covered and 82 excluded tests in
total (see §2). A one-gene "signature" is a single-gene marker whether or
not it was published as a set, which is why the floor is 2 rather than 1 —
but the choice is a choice, and a reader who prefers ≥ 1 can recompute the
denominator from the committed table without re-running anything.

---

## 6. Scoring

* **Primary**: mean of per-gene z-scores across samples within a cohort
  (`mean_z`). Deterministic, invariant to monotone per-gene transforms,
  and the method most signature papers use.
* **Sensitivity**: single-sample GSEA (Barbie et al.), α = 0.25.

Both are computed for every signature × cohort. The manuscript's
conclusions are reported for the primary method with the sensitivity
method as a robustness check (Figure 8A); neither was selected after
comparing outcomes.

---

## 7. The random-signature null

For each signature × cohort:

1. Take the signature's **realized** size — the number of its genes
   actually present in that cohort — not its published size. Matching on
   published size would compare a 15-gene score against 18-gene random
   sets.
2. Draw `n_draws = 1000` gene sets of that size, uniformly without
   replacement, from that cohort's expressed universe.
3. Score each by `mean_z` and compute its response AUROC.
4. One-sided empirical p-value: `(#{null AUROC ≥ observed} + 1) / (n + 1)`.
   The +1 keeps p bounded away from zero and makes the smallest reportable
   p-value explicit (1/1001).

The alternative is one-sided by design. A signature that predicts
response *worse* than random is not evidence for the signature.

Per-signature pooling across cohorts is Stouffer's method on the
per-cohort z-versus-null statistics, with Benjamini-Hochberg FDR control
across signatures.

**Seed**: 20260705, fixed before the first null run. Seed stability is
checked at 1 and 42 (`seed_stability_check`); the reported conclusions do
not depend on the seed, and the check is part of the pipeline rather than
a post-hoc reassurance.

---

## 8. Downstream analyses

* **Single-axis collapse**: PCA on the standardized samples × signature-
  score matrix per cohort. PC1 sign is arbitrary in PCA, so PC1 is
  oriented to correlate positively with the T-cell-inflamed GEP before
  any correlation is reported — an orientation convention, not a
  sign-flip to improve a number.
* **The Venet test**: regression of each signature's mean AUROC on its
  mean correlation with the reference axis. The R² is the fraction of
  between-signature performance variance explained by axis alignment
  alone.
* **Infiltration confound**: ESTIMATE's fixed 141-gene immune and stromal
  signatures (`config/estimate_gene_sets.csv`, provenance in that file's
  header), scored by ssGSEA on the cohort's expressed universe. Each
  signature's AUROC is recomputed after linearly partialling the immune
  score out of its score.
* **Meta-analysis**: random-effects REML on the logit-AUROC scale with
  Hartung-Knapp-Sidik-Jonkman adjustment (conservative for a small number
  of cohorts), AUROC standard errors by Hanley-McNeil, plus I², τ²,
  prediction intervals and leave-one-cohort-out estimates.
* **Transferable ceiling**: leave-one-cohort-out validation. Train on all
  cohorts but one, predict the held-out cohort, pool held-out predictions,
  compute one AUROC. L2-logistic, C = 0.3, standardization fitted on
  training cohorts only. Compared predictors: the single GEP axis, a
  single ESTIMATE immune score, the panel of the signatures scored in every cohort (99 of 102), the panel
  plus infiltration, and a size-matched random-gene-set panel. CI by
  cohort-level (cluster) bootstrap, 2000 resamples.
* **In-cohort optimism**: the best signature *selected within* each
  cohort, and a within-cohort cross-validated panel, reported alongside
  what transfers — the gap is the quantity discovery papers report.

---

## 9. Deviations from the pre-specification

Eight. D1-D4 are corrections of implementation defects rather than changes of
analytic intent; D5 and D6 are rules added after results existed; D7 and D8 are changes to the signature library made in the re-implementation, also after the earlier results existed. Each was found by a failing check and is covered by a test;
`docs/reproduction_report.md` gives the effect of each on the headline
numbers.

**D1 — `scoring.min_genes_covered` lowered from 2 to 1.**
A floor of 2 excluded the three single-gene checkpoint markers (PD-L1, PD-1,
CTLA-4) from every cohort, although §4 of this document and the manuscript's
Methods both name them among the 12 canonical predictors. The floor
contradicted the pre-specified signature library, so the library governs.
Effect: +45 canonical tests; the canonical null-beating rate and the
alignment-regression signature count both change.

**D2 — gene symbols harmonized to current NCBI official symbols
(`expression.harmonize_symbols`, new).**
Not a change of method but the removal of a silent one. The cohorts were
processed against different GENCODE vintages, so a gene set written with
retired symbols matched in some cohorts and vanished in others — meaning a
signature's realized size, its size-matched null, and its meta-analysis
weight depended on annotation vintage. §5's size-matching rule cannot be
honoured without this. Mapping is applied only where an alias resolves
unambiguously; ambiguous and unresolvable identifiers are left as-is and
reported (`signatures/unmapped_genes.csv`). Effect: +8 evaluable tests.

**D3 — random panel drawn once from the shared expressed universe rather
than per cohort.**
Per-cohort redrawing made the same panel column a different gene set in each
cohort, so the leave-one-cohort-out model was applied to features unrelated
to those it was fitted on. That measures nothing. Effect: the random-panel
ceiling changes (see the reproduction report, which flags that neither
construction reproduces the published value).

**D4 — ESTIMATE purity mapped by within-cohort rank.**
The purity transform is monotone only over a bounded argument range; the
previous min–max mapping let one outlying sample push it outside that range,
where the relationship between infiltration and purity inverts. Only the
ranking is used by §7, and the rank mapping preserves it exactly. Effect:
`corr(axis, tumor purity)` changes slightly; its sign and interpretation do
not.

**D5 -- gate criterion G4 added (2026-11-28): at least 10,000 measured protein-coding
genes.** G3 counts every measured gene. The deposited `ICB_VanDenEnde` object (Zenodo
10.5281/zenodo.7332295, md5-verified) passes it with 17,177 expressed genes, but only
1,364 of its 29,148 gene symbols are protein-coding; the rest are pseudogenes and
non-coding RNAs, and ACTB, GAPDH, PTPRC and CD8A are absent by Ensembl identifier as well
as by symbol, so no symbol mapping can recover them. G3's stated purpose, a full or
near-full transcriptome so that signatures and random sets are comparable, is not met.
The other 14 gate-passing cohorts hold 16,737 to 20,237 protein-coding genes
(`results/cohort_gate.csv`, column `n_protein_coding_genes`). Effect: 14 cohorts instead
of 15; tests beating the null 27.3% of 1,470 -> 27.6% of 1,424;
signatures FDR-positive when pooled 57 -> 56. The 15-cohort tables are in
git history (commit 89e623b).

**D6 -- coverage rule tightened (2026-11-28): at least half of a signature's genes must
be measured (`scoring.min_coverage_fraction: 0.5`).** Under D1 a multi-gene signature
could be scored from a single gene. Single-gene markers are unaffected. With 15 cohorts
the rule would have removed 46 tests, 44 of them in VanDenEnde; in the 14 cohorts it
removes 2 (`Tgd_Bindea_et_al` in Mariathasan, 2 of 6 genes; `Interferons_Li_et_al`
in Liu, 5 of 17).

**D7 -- direction rule widened (re-implementation).** The original session (5 July 2026)
assigned a negative direction to 16 IOBR sets (`results/as_published_2026-07-05/signature_provenance.csv`
in the OSF project). The name rule in `scripts/01_build_signatures.py` assigns it to 33. The 17 added
sets are `CellCycle_Reg`, `Cell_cycle`, `DDR`, `Exhausted_CD8_Danaher_et_al`, `GPAGs`, `Histones`,
`Homologous_recombination`, `Lymph_vessels_Bindea_et_al`, `Macrophages_Bindea_et_al`,
`Macrophages_Rooney_et_al`, `Mast_cells_Bindea_et_al`, `Mismatch_Repair`,
`Normal_mucosa_Bindea_et_al`, `PPAGs`, `SW480_cancer_cells_Bindea_et_al`,
`T_cell_exhaustion_Peng_et_al` and `Treg_Rooney_et_al`. The change was made after the earlier
results existed. Its effect was not isolated by a rerun; in the as-published reconstruction
(15 negative sets), correcting the null alone gives about 28% of 1,463 tests.

**D8 -- signature library rebuilt from upstream sources (re-implementation).** The original
session hand-encoded the 12 canonical sets. This pipeline takes them from `bhklab/SignatureSets`.
Consequences: `MHC_I` 7 -> 8 genes, `MHC_II` 7 -> 13, `Roh_immune` 33 -> 41; the 7-gene
tertiary-lymphoid-structure list is dropped, the 9-gene list is kept as `TLS_Cabrita`, and the
12-chemokine genes enter a second time as `TLS_12chemokine_Prabhakaran`; the T-cell-inflamed
profile is the 18-gene list of Ayers 2017, where the original headline used the IOBR list of the
same name. The IOBR roster is the union of 13 `sig_group` categories instead of 12, which adds
two natural-killer-cell sets. See `docs/WHY_THE_NUMBERS.md`.

No parameter was changed in order to move a number toward the manuscript.
Where the pipeline and the paper disagree after these fixes, the
disagreement is reported in `docs/reproduction_report.md`.

Any change to §2–§8 after results existed belongs here, with the date, the
change, the reason, and the effect on the headline numbers. An empty
section is a claim; it is checkable, because every number in the
manuscript is regenerated into `results/headline_numbers.json` from the
committed tables by `scripts/08_headline_numbers.py`.

---

## 10. What this design cannot rule out

Stated plainly, because a pre-specification that only lists strengths is
not useful:

* **Cohort-level confounding.** These are observational cohorts of
  different tumor types, agents, lines of therapy and sequencing
  platforms. Pooling by meta-analysis handles between-cohort heterogeneity
  statistically but cannot make the cohorts exchangeable.
* **The null tests discrimination, not biology.** A signature can be
  mechanistically correct and still fail this test — the test asks whether
  the signature discriminates responders better than random genes do, in
  these cohorts, at these sample sizes.
* **Power.** With 20–300 labeled samples per cohort, an AUROC difference
  of 0.05 is not reliably detectable in a single cohort. That is why the
  central claim is about the *distribution* across 102 signatures × the
  passing cohorts, and why per-signature conclusions are pooled before
  FDR control.
* **Bulk RNA only.** The ceiling reported here is a ceiling for bulk tumor
  transcriptomes with these labels. It says nothing about multimodal,
  single-cell, or spatial predictors.
* **Reimplementation, not re-run of the original code.** See the README
  note on provenance: this harness was written to the Methods
  specification. Numbers regenerate from the committed pipeline; they are
  not byte-identical to a historical run of different code.
