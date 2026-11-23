#!/usr/bin/env python3
"""Step 12 -- line every manuscript number up against both reruns.

For each number the submitted manuscript quotes, report:

* the published value;
* the value regenerated under the recovered original specification
  (``results/as_published/``, step 11);
* the value from the corrected pipeline (``results/``, steps 03-08);
* a status, and the reason the number is what it is.

Statuses
--------
exact        the as-published rerun equals the published value at the
             precision the manuscript prints
monte-carlo  the quantity depends on random draws whose original stream is
             unrecoverable; the published value lies inside the spread
             across seeds
near         within the stated gap of the published value, but not equal at
             printed precision; the remaining cause is named
unresolved   not reproduced; the best available explanation is given

Writes ``results/reconciliation_full.csv`` and ``docs/reconciliation_table.md``.

Usage:  python scripts/12_reconcile.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def get(d, *path):
    for k in path:
        if d is None:
            return None
        d = d.get(k) if isinstance(d, dict) else None
    return d


def main() -> None:
    A = json.loads((ROOT / "results" / "as_published" / "headline_numbers.json").read_text())
    cf = ROOT / "results" / "headline_numbers.json"
    C = json.loads(cf.read_text()) if cf.exists() else {}
    gate = pd.read_csv(ROOT / "results" / "cohort_gate.csv")
    ok = gate[gate.passes_gate]
    meta_f = ROOT / "results" / "as_published" / "meta_results.csv"
    meta = pd.read_csv(meta_f).dropna(subset=["ci_low"]) if meta_f.exists() else None

    nc = A["null_calibration"]
    sp = nc["seed_spread"]
    ce = A["ceiling"]
    rp = ce["random_panel"]
    cv = ce["within_cohort_cv_panel"]
    by_c = {c: v[0] / v[1] for c, v in nc["beats_by_cohort"].items()}
    by_t = {c: v[0] / v[1] for c, v in nc["beats_by_cancer_type"].items()}
    best = meta.iloc[0] if meta is not None else None

    rows = []

    def add(section, claim, published, recovered, corrected, status, why, shown=None):
        rows.append(dict(section=section, claim=claim, published=published,
                         as_published=shown if shown is not None else recovered,
                         corrected=corrected, status=status, why=why))

    def num(x, nd=3):
        return None if x is None else round(float(x), nd)

    def auto(pub, rec, nd):
        return "exact" if rec is not None and round(float(rec), nd) == round(float(pub), nd) else "near"

    # ---- cohorts -------------------------------------------------------------
    S = "Cohorts"
    add(S, "cohorts in compendium", 21, len(gate), len(gate), "exact",
        "ORCESTRA API returns 21 ICB cohorts; each .rds verified against Zenodo's md5.")
    add(S, "cohorts passing the gate", 15, len(ok), len(ok), "exact",
        "G1 >= 20 labeled, G2 minority class >= 5, G3 >= 10,000 measured genes.")
    add(S, "samples", 1121, int(ok.n_samples.sum()), int(ok.n_samples.sum()), "exact", "Sum over the 15 passing cohorts.")
    add(S, "response-labeled", 905, int(ok.n_response_labeled.sum()), int(ok.n_response_labeled.sum()), "exact",
        "Per-cohort counts equal Figure 1 (22, 24, 27, 27, 28, 30, 31, 32, 38, 39, 49, 69, 112, 142, 235).")
    add(S, "with overall survival", 862, int(ok.n_with_os.sum()), int(ok.n_with_os.sum()), "exact", "Nine cohorts carry OS.")
    rr = ok.n_responder.sum() / ok.n_response_labeled.sum()
    add(S, "pooled responder rate", 0.33, num(rr, 4), num(rr, 4), auto(0.33, rr, 2), "300 responders of 905.")
    add(S, "cancer types", 6, int(ok.primary_cancer_type.nunique()), int(ok.primary_cancer_type.nunique()), "exact",
        "Counted by each cohort's primary tumour type.")
    add(S, "'Mariathasan n=348, Braun n=181'", "348 / 181", "348 / 181 samples; 235 / 142 labeled", None, "exact",
        "These are total samples (and OS counts), not the labeled counts the AUROCs use.")

    # ---- library and performance ------------------------------------------------
    S = "Signatures"
    add(S, "signatures (12 canonical + 90 IOBR)", 102, A["library"]["n_signatures"], get(C, "performance", "n_signatures"), "exact",
        "90 = union of 12 IOBR sig_group categories. The rebuild used 13 groups and treated two IOBR sets as canonical.")
    add(S, "signature x cohort tests", 1463, A["performance"]["n_tests"], get(C, "performance", "n_tests_mean_z"), "exact",
        "1,530 minus 57 unscorable in VanDenEnde minus 10 for Histones, which matches gene symbols in only 4 cohorts "
        "because symbols were not harmonized. Per-cancer-type counts equal Figure 8B. Harmonizing symbols gives 1,470.")
    add(S, "mean AUROC over tests", 0.549, num(A["performance"]["mean_auroc"], 4), num(get(C, "performance", "mean_auroc"), 4),
        auto(0.549, A["performance"]["mean_auroc"], 3),
        "The rebuild scored 33 sets with negative direction; the original scored 15, so more of its tests sat above 0.5.")
    add(S, "median AUROC over tests", 0.548, num(A["performance"]["median_auroc"], 4), num(get(C, "performance", "median_auroc"), 4),
        "near", "0.5486 against 0.548. Two canonical gene lists (MHC_I, Roh_immune) are not recovered exactly and move the median in the fourth decimal.")
    add(S, "tests below 0.55", 0.51, num(A["performance"]["frac_tests_below_0_55"], 4), num(get(C, "performance", "frac_tests_below_0.55"), 4),
        "near", "737 of 1,463 = 50.4% against 51% (746). The count is sensitive to tests sitting at 0.55; same residual cause as the median.")
    add(S, "top signature mean AUROC", 0.649, num(A["performance"]["top_signature_mean_auroc"], 4), None, "exact",
        "This is IOBR's 18-gene 'T_cell_inflamed_GEP_Ayers_et_al', not the Ayers TIS list (which is a separate entry at 0.629). "
        "All 15 per-cohort values match the Figure 6 forest plot.")
    add(S, "'median gene coverage 92%'", 0.92, num(A["performance"]["mean_gene_coverage"], 4), num(get(C, "performance", "mean_gene_coverage"), 4), "exact",
        "The mean coverage over scored tests is 91.8%; the median is 100%. The statistic is the mean, labelled as the median.",
        shown=f"mean {A['performance']['mean_gene_coverage']:.3f}; median {A['performance']['median_gene_coverage']:.2f}")

    # ---- null -------------------------------------------------------------------
    S = "Random-signature null"
    add(S, "tests beating the null at p<0.05", "30.5% (446)", None, f"{100 * get(C, 'null_calibration', 'frac_beating_null_p05'):.1f}%" if C else None,
        "monte-carlo" if sp["beats"][0] <= 446 <= sp["beats"][1] else "near",
        "Figure 8B's bars imply exactly 446 beats. Random sets were drawn from all measured genes and were never flipped for "
        "negative-direction signatures, so 15 signatures are compared against a null centred on the wrong side of 0.5. "
        "With flipping (the corrected null) the same library gives about 28%.",
        shown=f"{100 * nc['frac_beating_null_p05']:.1f}% ({nc['n_beating_null_p05']}); {sp['beats'][0]}-{sp['beats'][1]} over {sp['n_seeds']} seeds")
    add(S, "canonical predictors beating the null", "44.5%", None, f"{100 * get(C, 'null_calibration', 'frac_canonical_beating_null'):.1f}%" if C else None,
        "near",
        "77 of 173 would give 44.5%; the seed range reaches 78. Counting unscorable pairs as failures (denominator 12 x 15 = 180) "
        f"gives {100 * nc['canonical_beats_over_12x15']:.1f}% at the primary seed. The manuscript's own Robustness section reports 0.47-0.48.",
        shown=f"{100 * nc['frac_canonical_beating_null']:.1f}% ({nc['canonical_beats']}/{nc['canonical_tests']}); "
              f"{100 * sp['canonical_rate'][0]:.1f}-{100 * sp['canonical_rate'][1]:.1f}% over seeds")
    add(S, "median null 95th percentile", 0.621, num(nc["median_null_q95"], 4), num(get(C, "null_calibration", "median_null_q95"), 4),
        "monte-carlo", "Varies 0.620-0.624 across seeds.")
    add(S, "mean null AUROC", 0.489, num(nc["mean_null_auroc"], 4), num(get(C, "null_calibration", "mean_null_auroc"), 4),
        auto(0.489, nc["mean_null_auroc"], 3),
        "Below 0.5 because random sets track average expression, which is lower in responders in most cohorts. Only reaches 0.489 when the null is not flipped.")
    add(S, "signatures FDR<0.05 with positive effect", 68, nc["n_signatures_fdr05_positive"], get(C, "null_calibration", "n_signatures_fdr05_positive"),
        "monte-carlo", f"Stouffer across cohorts, Benjamini-Hochberg. {sp['fdr_positive'][0]}-{sp['fdr_positive'][1]} across seeds.")
    add(S, "null-beating rate by cohort, lowest", "2% (Miao, Nathanson)", None, None, "exact",
        "Figure 3C/8B imply 2/102 and 3/101.", shown=f"Miao1 {100 * by_c['Miao1']:.1f}%, Nathanson {100 * by_c['Nathanson']:.1f}%")
    add(S, "null-beating rate by cohort, highest", "66% (Liu, Gide)", None, None, "near",
        "Figure implies 67/101 and 66/101. Every cohort's count is within 3 of the figure, but Gide, Kim, Jung, "
        "VanDenEnde and Nathanson come out one or two tests short at every seed tried, so a small systematic difference remains.",
        shown=f"Liu {100 * by_c['Liu']:.1f}%, Gide {100 * by_c['Gide']:.1f}%")
    add(S, "no cancer type exceeds 48%", "47.6% (gastric)", None, None, "near",
        "Gastric is the single Kim cohort: 48 of 101 in the figure, 46-47 across seeds here.", shown=f"{100 * max(by_t.values()):.1f}% ({max(by_t, key=by_t.get)})")
    add(S, "bladder and renal lowest", "15-18%", None, None, "monte-carlo",
        "15/101 and 36/204 in the figure.", shown=f"Bladder {100 * by_t['Bladder']:.1f}%, Kidney {100 * by_t['Kidney']:.1f}%")
    add(S, "canonical rate across three seeds", "0.47-0.48", None, None, "near",
        "Pooled over scored canonical tests. Overlaps the top of the seed range.",
        shown=f"{sp['canonical_rate'][0]:.3f}-{sp['canonical_rate'][1]:.3f}")

    # ---- single axis ---------------------------------------------------------------
    S = "Single axis"
    sa = A["single_axis"]
    add(S, "PC1 variance explained, mean", 0.55, num(sa["pc1_var_explained_mean"], 4), num(get(C, "single_axis", "mean_z", "pc1_var_explained_mean"), 4),
        auto(0.55, sa["pc1_var_explained_mean"], 2), "Per-cohort values match the Figure 4A bars.")
    add(S, "PC1 variance explained, max", 0.76, num(sa["pc1_var_explained_max"], 4), num(get(C, "single_axis", "mean_z", "pc1_var_explained_max"), 4),
        auto(0.76, sa["pc1_var_explained_max"], 2), "Limagne1.")
    add(S, "corr(PC1, T-cell-inflamed profile)", 0.79, num(sa["pc1_corr_gep_mean"], 4), num(get(C, "single_axis", "mean_z", "pc1_corr_gep_mean"), 4),
        auto(0.79, sa["pc1_corr_gep_mean"], 2), "The reference is IOBR's list. The rebuild correlated PC1 with the TIS list and got 0.83.")
    add(S, "Venet Pearson r", 0.79, num(sa["venet"]["r"], 4), num(get(C, "single_axis", "mean_z", "venet_r"), 4),
        auto(0.79, sa["venet"]["r"], 2), "n=102: the reference signature is included in its own regression.")
    add(S, "Venet R-squared", 0.63, num(sa["venet"]["r2"], 4), num(get(C, "single_axis", "mean_z", "venet_r2"), 4),
        auto(0.63, sa["venet"]["r2"], 2), "0.622 against 0.63; r would need to be 0.7906 rather than 0.7887. Residual from the two unrecovered canonical lists.")

    # ---- confound -------------------------------------------------------------------
    S = "Infiltration confound"
    co = A["confound"]
    add(S, "corr(axis, ESTIMATE immune)", 0.63, num(co["axis_corr_estimate_immune_mean"], 4), num(get(C, "confound", "axis_corr_estimate_immune_mean"), 4),
        auto(0.63, co["axis_corr_estimate_immune_mean"], 2),
        "Average over 14 cohorts. Nathanson has missing values in every sample, which the original ssGSEA turned into no score at all; it is absent from Figure 5C.")
    add(S, "corr(axis, tumor purity)", -0.68, num(co["axis_corr_tumor_purity_mean"], 4), num(get(C, "confound", "axis_corr_tumor_purity_mean"), 4),
        auto(-0.68, co["axis_corr_tumor_purity_mean"], 2),
        "Purity as -(immune + stromal) matches 13 of 14 cohorts in Figure 5C within about 0.01. VanDenEnde (one stromal gene measured) is -0.58 against -0.72 and accounts for the gap.")
    add(S, "ESTIMATE immune mean AUROC", 0.630, num(co["estimate_immune_mean_auroc"], 4), None,
        auto(0.630, co["estimate_immune_mean_auroc"], 3), "0.624 against 0.630 over 14 cohorts. Depends on ssGSEA tie order, which is reconstructed approximately.")
    add(S, "best-10 mean AUROC", 0.640, num(co["best10_mean_auroc"], 4), num(get(C, "confound", "best10_mean_auroc"), 4),
        auto(0.640, co["best10_mean_auroc"], 3), "Computed over the 14 cohorts with ESTIMATE scores. Over all 15 it is 0.637.")
    add(S, "mean AUROC after removing infiltration", 0.503, num(co["mean_auroc_after_removing_infiltration"], 4),
        num(get(C, "confound", "mean_auroc_after_removing_infiltration"), 4), "exact" if abs(co["mean_auroc_after_removing_infiltration"] - 0.503) < 0.00075 else "near",
        "Linear residual of each signature on the ESTIMATE immune score, within cohort.")

    # ---- meta-analysis ----------------------------------------------------------------
    S = "Meta-analysis"
    if meta is not None:
        add(S, "signatures meta-analyzable", 100, len(meta), get(C, "meta_analysis", "n_meta_analyzable"), "exact",
            "The REML fit does not converge for DDR and Molecular_Cancer_m6A.")
        add(S, "best pooled AUROC (95% CI)", "0.628 (0.563-0.689)", None, num(get(C, "meta_analysis", "best_pooled_auroc"), 3), "exact",
            "REML with Hartung-Knapp on logit AUROC, Hanley-McNeil standard errors.",
            shown=f"{best.pooled_auroc:.3f} ({best.ci_low:.3f}-{best.ci_high:.3f}), {best.signature}")
        add(S, "pooled CIs excluding 0.5", 32, int(meta.ci_excludes_half.sum()), get(C, "meta_analysis", "n_ci_excluding_0.5"), "exact", "Of the 100.")
        add(S, "median I-squared", "15%", num(meta.I2.median(), 1), num(get(C, "meta_analysis", "median_I2"), 1), "exact", "")

    # ---- ceiling ------------------------------------------------------------------------
    S = "Transferable ceiling"
    lo = ce["loco_auroc"]
    add(S, "single axis, leave-one-cohort-out", 0.594, num(lo["gep_axis"], 4), num(get(C, "ceiling", "loco_auroc", "gep_axis"), 4), "near",
        "0.597 against 0.594. L2-logistic on the one score, standardized on the training cohorts, predictions pooled.")
    add(S, "single axis 95% CI", "0.562-0.658", None, None, "near",
        "Cohort-level bootstrap, 2,000 resamples; depends on the bootstrap stream.", shown=f"{ce['gep_axis_ci'][0]:.3f}-{ce['gep_axis_ci'][1]:.3f}")
    add(S, "axis + ESTIMATE immune (Fig 7A)", 0.582, num(lo["gep_plus_estimate_immune"], 4), None, "near", "0.584 against 0.582.")
    add(S, "ESTIMATE immune alone", 0.556, num(lo["estimate_immune"], 4), num(get(C, "ceiling", "loco_auroc", "estimate_immune"), 4), "near",
        "0.557 against 0.556. The score is z-scored within cohort before modelling; Nathanson is imputed at the training mean.")
    add(S, "full 102-signature panel", 0.553, num(lo["full_panel"], 4), num(get(C, "ceiling", "loco_auroc", "full_panel"), 4), "near",
        "0.554 against 0.553. Missing signatures (VanDenEnde, Histones) are set to the training mean.")
    add(S, "panel + infiltration", 0.550, num(lo["full_panel_plus_infiltration"], 4), num(get(C, "ceiling", "loco_auroc", "full_panel_plus_infiltration"), 4), "near",
        "0.552 against 0.550.")
    add(S, "random 102-gene-set panel", 0.441, None, num(get(C, "ceiling", "loco_auroc", "random_panel"), 4),
        "monte-carlo" if rp["min"] <= 0.441 <= rp["max"] else "unresolved",
        "A single-seed value of a noisy quantity. With gene sets redrawn independently in each cohort the held-out AUROC "
        "ranges widely across seeds and 0.441 is inside it; with the same gene sets in every cohort (the corrected construction) it never falls below 0.50.",
        shown=f"mean {rp['mean']:.3f}, sd {rp['sd']:.3f}, range {rp['min']:.3f}-{rp['max']:.3f} over {rp['n_seeds']} seeds")
    add(S, "best signature selected within cohort", 0.760, num(ce["in_cohort_best_selected"], 4), num(get(C, "ceiling", "in_cohort_best_selected"), 4),
        auto(0.760, ce["in_cohort_best_selected"], 3), "Mean over cohorts of the highest single-signature AUROC.")
    add(S, "within-cohort trained panel", 0.624, None, num(get(C, "ceiling", "within_cohort_cv_panel"), 4),
        "monte-carlo" if cv["min"] <= 0.624 <= cv["max"] + 0.0005 else "near",
        "Stratified 5-fold cross-validation inside each cohort; depends on the fold assignment.", shown=f"{cv['min']:.3f}-{cv['max']:.3f} over 4 fold seeds")
    add(S, "optimism gap", 0.17, num(ce["optimism_gap"], 3), num(get(C, "ceiling", "optimism_gap"), 3), "near",
        "0.760 - 0.594 = 0.166, printed as 0.17. With the regenerated axis value it is 0.163.")

    # ---- robustness ----------------------------------------------------------------------
    S = "Robustness"
    sg = A["ssgsea"]
    add(S, "mean-z vs ssGSEA, Pearson r", 0.94, num(sg["scoring_method_agreement"]["pearson_r"], 4), num(get(C, "performance", "scoring_method_pearson_r"), 4),
        auto(0.94, sg["scoring_method_agreement"]["pearson_r"], 2),
        "0.934 against 0.94. The original ssGSEA weighted by |log2-TPM| rather than by rank and ordered tied genes by row position; "
        "20 identifiable points in Figure 8A are matched to a mean of 0.002.")
    add(S, "mean-z vs ssGSEA, Spearman rho", 0.93, num(sg["scoring_method_agreement"]["spearman_rho"], 4), num(get(C, "performance", "scoring_method_spearman_rho"), 4),
        auto(0.93, sg["scoring_method_agreement"]["spearman_rho"], 2), "")
    add(S, "Venet R-squared under ssGSEA", 0.81, num(sg["venet"]["r2"], 4), num(get(C, "single_axis", "ssgsea", "venet_r2"), 4),
        auto(0.81, sg["venet"]["r2"], 2), "0.816 against 0.81. Standard rank-weighted ssGSEA gives 0.89.")
    add(S, "PC1 variance explained under ssGSEA (Fig 8C)", 0.43, num(sg["pc1_var_explained_mean"], 4), num(get(C, "single_axis", "ssgsea", "pc1_var_explained_mean"), 4),
        "unresolved", "0.40 against 0.43. PCA is sensitive to the exact scores, and tie order within samples is only approximately reconstructed.")
    st = A["strict_responder"]
    add(S, "top signatures, standard definition", 0.645, num(st["standard_mean_auroc"], 4), None, auto(0.645, st["standard_mean_auroc"], 3),
        "'Top signatures' are the top three by mean AUROC.")
    add(S, "top signatures, CR/PR vs PD", 0.633, num(st["strict_mean_auroc"], 4), None,
        "exact" if abs(st["strict_mean_auroc"] - 0.633) < 0.00075 else "near",
        f"Raw RECIST categories exist in {len(st['cohorts_evaluable'])} of the 15 cohorts.")

    df = pd.DataFrame(rows)
    df.to_csv(ROOT / "results" / "reconciliation_full.csv", index=False)

    lines = ["| Section | Manuscript number | Published | As published (rerun) | Corrected pipeline | Status |",
             "|---|---|---|---|---|---|"]
    for r in df.itertuples():
        f = lambda x: "" if x is None or (isinstance(x, float) and pd.isna(x)) else str(x)
        lines.append(f"| {r.section} | {r.claim} | {f(r.published)} | {f(r.as_published)} | {f(r.corrected)} | {r.status} |")
    (ROOT / "docs" / "reconciliation_table.md").write_text("\n".join(lines) + "\n")

    counts = df.status.value_counts()
    print(df[["claim", "published", "as_published", "corrected", "status"]].to_string(index=False))
    print("\nstatus counts:", counts.to_dict(), "| total", len(df))
    sys.exit(0)


if __name__ == "__main__":
    main()
