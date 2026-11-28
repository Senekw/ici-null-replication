#!/usr/bin/env python3
"""Step 14 -- every number quoted in the PLOS ONE manuscript.

``results/headline_numbers.json`` (step 08) holds the headline quantities.
The manuscript also quotes numbers that are simple summaries of the committed
tables but are not in that file: per-cancer-type and per-cohort null-beating
rates, counts behind percentages, per-cohort AUROCs named in the text, and
the difference between the two "observed AUROC" columns. This script computes
all of them from ``results/*.csv`` and writes ``results/manuscript_values.csv``
(key, value, source table) so that each number in the text can be traced.

Usage:  python scripts/14_manuscript_values.py
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"


def main() -> None:
    rd = lambda n: pd.read_csv(RES / f"{n}.csv")
    perf, null, gate = rd("perf_per_sig_cohort"), rd("null_results"), rd("cohort_gate")
    pool, meta = rd("null_pooled"), rd("meta_results")
    axm, axs = rd("axis_pca_mean_z"), rd("axis_pca_ssgsea")
    ven, vens = rd("venet_alignment_mean_z"), rd("venet_alignment_ssgsea")
    part, ceil, opt = rd("partialled_auroc_mean_z"), rd("ceiling_loco"), rd("optimism")
    prov = pd.read_csv(ROOT / "signatures" / "signature_provenance.csv")
    head = json.loads((RES / "headline_numbers.json").read_text())

    g = gate[gate.passes_gate]
    mz = perf[(perf.method == "mean_z") & perf.auroc.notna()]
    ss = perf[(perf.method == "ssgsea") & perf.auroc.notna()]
    top = mz.groupby("signature").auroc.mean().sort_values(ascending=False)
    canon = null[null.collection == "canonical"]
    by_cohort = null.groupby("cohort").beats_null_p05.mean()
    ct = gate.set_index("cohort").primary_cancer_type
    by_type = null.assign(ct=null.cohort.map(ct)).groupby("ct").beats_null_p05.mean()
    pm = part.groupby("signature").agg(raw=("auroc_raw", "mean"),
                                       part=("auroc_partialled", "mean"))
    v = ven[~ven.is_reference].dropna()
    r, p = stats.pearsonr(v.mean_corr_with_gep, v.mean_auroc)
    vs = vens[~vens.is_reference].dropna()
    rs, _ = stats.pearsonr(vs.mean_corr_with_gep, vs.mean_auroc)
    j = (mz.groupby("signature").auroc.mean().to_frame("mz")
         .join(ss.groupby("signature").auroc.mean().rename("ss")).dropna())
    d = mz.merge(null[["cohort", "signature", "observed_auroc"]],
                 on=["cohort", "signature"])
    d = (d.auroc - d.observed_auroc).abs()
    cl, op = ceil.set_index("predictor"), opt.set_index("quantity")
    m = meta.set_index("signature")
    gep, ifn = "T_cell_inflamed_GEP_Ayers_et_al", "IFNG_6gene_Ayers"
    auc = lambda s, c: float(mz[(mz.signature == s) & (mz.cohort == c)].auroc.iloc[0])

    rows = []
    add = lambda k, val, src: rows.append({"key": k, "value": val, "source": src})

    add("cohorts_in_compendium", len(gate), "cohort_gate")
    add("cohorts_passing_gate", len(g), "cohort_gate")
    add("samples", int(g.n_samples.sum()), "cohort_gate")
    add("response_labeled", int(g.n_response_labeled.sum()), "cohort_gate")
    add("with_overall_survival", int(g.n_with_os.sum()), "cohort_gate")
    add("cohorts_with_overall_survival", int((g.n_with_os > 0).sum()), "cohort_gate")
    add("pooled_responder_rate", g.n_responder.sum() / g.n_response_labeled.sum(), "cohort_gate")
    add("cohorts_with_fewer_than_40_labeled", int((g.n_response_labeled < 40).sum()), "cohort_gate")
    add("tests_mean_z", len(mz), "perf_per_sig_cohort")
    add("tests_ssgsea", len(ss), "perf_per_sig_cohort")
    add("tests_grid", len(g) * len(prov), "cohort_gate + signature_provenance")
    allg = gate.set_index("cohort")
    add("cohorts_passing_G1_to_G3", int((allg.G1_min_labeled & allg.G2_min_minority
                                         & allg.G3_min_genes).sum()), "cohort_gate")
    add("VanDenEnde_protein_coding_genes", int(allg.loc["VanDenEnde", "n_protein_coding_genes"]), "cohort_gate")
    add("VanDenEnde_gene_symbols",
        int(pd.read_csv(RES / "cohort_inventory.csv").set_index("cohort").loc["VanDenEnde", "n_genes"]),
        "cohort_inventory")
    add("protein_coding_genes_min_passing", int(g.n_protein_coding_genes.min()), "cohort_gate")
    add("protein_coding_genes_max_passing", int(g.n_protein_coding_genes.max()), "cohort_gate")
    add("mean_auroc", mz.auroc.mean(), "perf_per_sig_cohort")
    add("median_auroc", mz.auroc.median(), "perf_per_sig_cohort")
    add("frac_tests_below_0.55", (mz.auroc < 0.55).mean(), "perf_per_sig_cohort")
    add("gene_coverage_median", mz.coverage.median(), "perf_per_sig_cohort")
    add("gene_coverage_mean", mz.coverage.mean(), "perf_per_sig_cohort")
    for i, (s, a) in enumerate(top.head(10).items(), 1):
        add(f"mean_auroc_rank{i:02d}:{s}", a, "perf_per_sig_cohort")
    add(f"mean_auroc:{gep}", top[gep], "perf_per_sig_cohort")
    add(f"rank_by_mean_auroc:{gep}", list(top.index).index(gep) + 1, "perf_per_sig_cohort")
    add("auroc:CD_8_T_effector:Mariathasan", auc("CD_8_T_effector", "Mariathasan"), "perf_per_sig_cohort")
    for c in ("Gide", "Kim", "Jung", "Mariathasan", "Braun", "Liu"):
        add(f"auroc:{gep}:{c}", auc(gep, c), "perf_per_sig_cohort")
    add("named_signatures", len(prov), "signature_provenance")
    add("distinct_gene_sets", head["performance"]["n_distinct_gene_sets"], "headline_numbers")
    add("signatures_direction_minus1", int((prov.direction == -1).sum()), "signature_provenance")

    add("tests_beating_null_p05", int(null.beats_null_p05.sum()), "null_results")
    add("frac_tests_beating_null_p05", null.beats_null_p05.mean(), "null_results")
    add("canonical_tests", len(canon), "null_results")
    add("canonical_tests_beating_null", int(canon.beats_null_p05.sum()), "null_results")
    add("frac_canonical_beating_null", canon.beats_null_p05.mean(), "null_results")
    add("median_observed_auroc_null_table", null.observed_auroc.median(), "null_results")
    add("median_null_q95", null.null_q95.median(), "null_results")
    add("frac_tests_below_own_null_q95", (null.observed_auroc < null.null_q95).mean(), "null_results")
    add("mean_observed_auroc_null_table", null.observed_auroc.mean(), "null_results")
    add("mean_null_auroc", null.null_mean.mean(), "null_results")
    add("mean_advantage_over_null", null.observed_auroc.mean() - null.null_mean.mean(), "null_results")
    for c, f in by_cohort.sort_values().items():
        add(f"frac_beating_null:cohort:{c}", f, "null_results")
    for t, f in by_type.sort_values().items():
        add(f"frac_beating_null:cancer_type:{t}", f, "null_results + cohort_gate")
    add("signatures_fdr05_vs_null", int(pool.beats_null_fdr05.sum()), "null_pooled")
    add("canonical_signatures_fdr05_vs_null",
        int(pool[pool.collection == "canonical"].beats_null_fdr05.sum()), "null_pooled")
    for tag in ("seed1", "seed42", "strict"):
        f = RES / f"null_results_{tag}.csv"
        if not f.exists():
            continue
        x = pd.read_csv(f)
        add(f"{tag}:tests", len(x), f.name)
        add(f"{tag}:cohorts", x.cohort.nunique(), f.name)
        add(f"{tag}:labeled_patients",
            int((x.groupby("cohort").n_pos.max() + x.groupby("cohort").n_neg.max()).sum()), f.name)
        add(f"{tag}:frac_tests_beating_null_p05", x.beats_null_p05.mean(), f.name)
        add(f"{tag}:frac_canonical_beating_null",
            x[x.collection == "canonical"].beats_null_p05.mean(), f.name)
    add("observed_auroc_differs_perf_vs_null_n", int((d > 1e-9).sum()), "perf + null_results")
    add("observed_auroc_differs_mean_abs", d.mean(), "perf + null_results")
    add("observed_auroc_differs_max_abs", d.max(), "perf + null_results")

    add("pc1_var_explained_mean", axm.pc1_var_explained.mean(), "axis_pca_mean_z")
    add("pc1_var_explained_min", axm.pc1_var_explained.min(), "axis_pca_mean_z")
    add("pc1_var_explained_max", axm.pc1_var_explained.max(), "axis_pca_mean_z")
    add("pc1_corr_gep_mean", axm.pc1_corr_gep.mean(), "axis_pca_mean_z")
    add("pc1_corr_estimate_immune_mean", axm.pc1_corr_estimate_immune.mean(), "axis_pca_mean_z")
    add("pc1_corr_tumor_purity_mean", axm.pc1_corr_tumor_purity.mean(), "axis_pca_mean_z")
    add("alignment_r", r, "venet_alignment_mean_z")
    add("alignment_r2", r ** 2, "venet_alignment_mean_z")
    add("alignment_p", p, "venet_alignment_mean_z")
    add("alignment_n_signatures", len(v), "venet_alignment_mean_z")
    add("ssgsea_pc1_var_explained_mean", axs.pc1_var_explained.mean(), "axis_pca_ssgsea")
    add("ssgsea_alignment_r2", rs ** 2, "venet_alignment_ssgsea")
    add("scoring_method_pearson_r", j.mz.corr(j.ss), "perf_per_sig_cohort")
    add("scoring_method_spearman_rho", j.mz.corr(j.ss, method="spearman"), "perf_per_sig_cohort")

    add("best10_mean_auroc", pm.raw.nlargest(10).mean(), "partialled_auroc_mean_z")
    add("mean_auroc_raw", pm.raw.mean(), "partialled_auroc_mean_z")
    add("mean_auroc_infiltration_removed", pm.part.mean(), "partialled_auroc_mean_z")
    add("signatures_mean_auroc_above_0.55_raw", int((pm.raw > 0.55).sum()), "partialled_auroc_mean_z")
    add("signatures_mean_auroc_above_0.55_removed", int((pm.part > 0.55).sum()), "partialled_auroc_mean_z")

    add("signatures_meta_analyzed", len(meta), "meta_results")
    add("pooled_ci_excluding_0.5", int(meta.ci_excludes_half.sum()), "meta_results")
    add("median_I2", meta.I2.median(), "meta_results")
    for s in (ifn, gep):
        for col in ("k", "pooled_auroc", "ci_low", "ci_high", "I2"):
            add(f"meta:{s}:{col}", m.loc[s, col], "meta_results")

    for pred in cl.index:
        add(f"loco_auroc:{pred}", cl.loc[pred, "loco_auroc"], "ceiling_loco")
    for pred in ("gep_axis", "gep_axis_train_standardized"):
        add(f"loco_ci_low:{pred}", cl.loc[pred, "ci_low"], "ceiling_loco")
        add(f"loco_ci_high:{pred}", cl.loc[pred, "ci_high"], "ceiling_loco")
    add("panel_n_signatures", int(cl.loc["full_panel", "n_features"]), "ceiling_loco")
    add("best_signature_selected_in_cohort", op.loc["best_signature_selected_in_cohort", "auroc"], "optimism")
    add("within_cohort_cv_panel", op.loc["within_cohort_cv_panel", "auroc"], "optimism")
    add("optimism_gap", op.loc["best_signature_selected_in_cohort", "optimism_gap_vs_transferable"], "optimism")

    out = pd.DataFrame(rows)
    out.to_csv(RES / "manuscript_values.csv", index=False)
    print(f"{len(out)} values -> results/manuscript_values.csv")


if __name__ == "__main__":
    main()
