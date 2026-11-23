#!/usr/bin/env python3
"""Step 11 -- rerun the analysis as the submitted manuscript ran it.

Regenerates every manuscript number under the specification recovered in
``config/as_published.yaml`` and writes the tables to ``results/as_published/``.
The meta-analysis is then run on those tables by ``R/07_meta_analysis.R``
(``make as-published`` does both), and ``scripts/12_reconcile.py`` lines the
results up against the manuscript and against the corrected pipeline.

Requires steps 00-02 (cohorts downloaded, harmonized and gated) plus
``R/00b_export_iobr.R`` and ``R/01b_export_row_order.R``.

Usage:
  python scripts/11_as_published.py
  python scripts/11_as_published.py --seeds 10      # seed spread for Monte Carlo numbers
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from icinull.aspublished import Context, scoring_method_agreement  # noqa: E402
from icinull.scoring import auroc  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds", type=int, default=10,
                    help="number of seeds for the Monte Carlo spread (default 10)")
    args = ap.parse_args()

    out = ROOT / "results" / "as_published"
    out.mkdir(parents=True, exist_ok=True)
    ctx = Context()
    H: dict = {"spec": "config/as_published.yaml"}

    # ---- library and performance ------------------------------------------
    lib = ctx.lib
    (ROOT / "signatures" / "signatures_as_published.json").write_text(
        json.dumps(lib, indent=1) + "\n")
    S = ctx.score_matrices()
    perf = ctx.performance(S)
    perf.to_csv(out / "perf_per_sig_cohort.csv", index=False)
    sig_mean = perf.groupby("signature").auroc.mean().sort_values(ascending=False)
    by_type = perf.assign(t=perf.cohort.map(ctx.cancer_type)).groupby("t").size()
    H["library"] = dict(
        n_signatures=len(lib),
        n_canonical=len(ctx.canonical),
        n_iobr=len(lib) - len(ctx.canonical),
        n_negative_direction=int(sum(e["direction"] < 0 for e in lib.values())))
    H["performance"] = dict(
        n_tests=int(len(perf)),
        tests_per_cancer_type={k: int(v) for k, v in by_type.items()},
        mean_auroc=float(perf.auroc.mean()),
        median_auroc=float(perf.auroc.median()),
        frac_tests_below_0_55=float((perf.auroc < 0.55).mean()),
        top_signature=sig_mean.index[0],
        top_signature_mean_auroc=float(sig_mean.iloc[0]),
        top3_mean_auroc=float(sig_mean.head(3).mean()),
        top34_mean_auroc={k: float(v) for k, v in sig_mean.head(34).items()},
        mean_gene_coverage=float(perf.coverage.mean()),
        median_gene_coverage=float(perf.coverage.median()))
    print(f"library {len(lib)} signatures | {len(perf)} tests | mean AUROC "
          f"{perf.auroc.mean():.4f} | median {perf.auroc.median():.4f}")

    # ---- single axis ---------------------------------------------------------
    pca, pc1 = ctx.pca(S)
    pca.to_csv(out / "axis_pca_mean_z.csv", index=False)
    venet, vstat = ctx.venet(S, perf)
    venet.to_csv(out / "venet_alignment_mean_z.csv", index=False)
    H["single_axis"] = dict(
        pc1_var_explained_mean=float(pca.pc1_var_explained.mean()),
        pc1_var_explained_max=float(pca.pc1_var_explained.max()),
        pc1_corr_gep_mean=float(pca.pc1_corr_gep.mean()),
        venet=vstat)
    print(f"PC1 var {pca.pc1_var_explained.mean():.4f} | r(PC1,GEP) "
          f"{pca.pc1_corr_gep.mean():.4f} | Venet r {vstat['r']:.4f} R2 {vstat['r2']:.4f}")

    # ---- ssGSEA sensitivity ----------------------------------------------------
    SS = ctx.ssgsea_matrices()
    ss_perf = ctx.ssgsea_performance(SS)
    ss_perf.to_csv(out / "perf_per_sig_cohort_ssgsea.csv", index=False)
    pca_s, _ = ctx.pca(SS)
    pca_s.to_csv(out / "axis_pca_ssgsea.csv", index=False)
    venet_s, vstat_s = ctx.venet(SS, ss_perf)
    venet_s.to_csv(out / "venet_alignment_ssgsea.csv", index=False)
    H["ssgsea"] = dict(
        cohorts_with_scores=sorted(ss_perf.cohort.unique()),
        cohorts_without_scores=sorted(set(ctx.cohorts) - set(ss_perf.cohort)),
        scoring_method_agreement=scoring_method_agreement(perf, ss_perf),
        pc1_var_explained_mean=float(pca_s.pc1_var_explained.mean()),
        venet=vstat_s)

    # ---- ESTIMATE confound ------------------------------------------------------
    est = ctx.estimate()
    pd.concat([e.assign(cohort=c).rename_axis("sample_id").reset_index()
               for c, e in est.items()]).to_csv(out / "estimate_scores.csv", index=False)
    axis_c, part, est_auc = ctx.confound(S, est, pc1)
    axis_c.to_csv(out / "axis_confound.csv", index=False)
    part.to_csv(out / "partialled_auroc_mean_z.csv", index=False)
    pm = part.groupby("signature")[["auroc_raw", "auroc_partialled"]].mean()
    H["confound"] = dict(
        cohorts=sorted(est),
        axis_corr_estimate_immune_mean=float(axis_c.pc1_corr_estimate_immune.mean()),
        axis_corr_tumor_purity_mean=float(axis_c.pc1_corr_tumor_purity.mean()),
        estimate_immune_mean_auroc=float(est_auc.mean()),
        mean_auroc_raw=float(pm.auroc_raw.mean()),
        mean_auroc_after_removing_infiltration=float(pm.auroc_partialled.mean()),
        best10_mean_auroc=float(pm.auroc_raw.sort_values(ascending=False).head(10).mean()))

    # ---- random-signature null ---------------------------------------------------
    null = ctx.null(perf)
    null.to_csv(out / "null_results.csv", index=False)
    pooled = ctx.pool_null(null)
    pooled.to_csv(out / "null_pooled.csv", index=False)
    canon = null.collection == "canonical"
    spread = []
    for sd in range(args.seeds):
        n = ctx.null(perf, seed=sd)
        spread.append(dict(
            seed=sd, beats=int(n.beats_null_p05.sum()),
            canonical_beats=int(n.beats_null_p05[n.collection == "canonical"].sum()),
            canonical_tests=int((n.collection == "canonical").sum()),
            fdr_positive=int(ctx.pool_null(n).beats_null_fdr05.sum()),
            median_null_q95=float(n.null_q95.median()),
            **{f"beats_{c}": int(v) for c, v in n.groupby("cohort").beats_null_p05.sum().items()}))
    spread = pd.DataFrame(spread)
    spread.to_csv(out / "null_seed_spread.csv", index=False)
    by_cohort = null.groupby("cohort").beats_null_p05.agg(["sum", "size"])
    by_ct = null.assign(t=null.cohort.map(ctx.cancer_type)).groupby("t").beats_null_p05.agg(["sum", "size"])
    H["null_calibration"] = dict(
        n_tests=int(len(null)), seed=ctx.spec["seed"],
        n_beating_null_p05=int(null.beats_null_p05.sum()),
        frac_beating_null_p05=float(null.beats_null_p05.mean()),
        canonical_beats=int(null.beats_null_p05[canon].sum()),
        canonical_tests=int(canon.sum()),
        frac_canonical_beating_null=float(null.beats_null_p05[canon].mean()),
        canonical_beats_over_12x15=float(null.beats_null_p05[canon].sum() / (12 * len(ctx.cohorts))),
        median_observed_auroc=float(null.observed_auroc.median()),
        median_null_q95=float(null.null_q95.median()),
        mean_observed_auroc=float(null.observed_auroc.mean()),
        mean_null_auroc=float(null.null_mean.mean()),
        n_signatures_fdr05_positive=int(pooled.beats_null_fdr05.sum()),
        beats_by_cohort={c: [int(r["sum"]), int(r["size"])] for c, r in by_cohort.iterrows()},
        beats_by_cancer_type={c: [int(r["sum"]), int(r["size"])] for c, r in by_ct.iterrows()},
        seed_spread=dict(
            n_seeds=int(len(spread)),
            beats=[int(spread.beats.min()), int(spread.beats.max())],
            canonical_rate=[float((spread.canonical_beats / spread.canonical_tests).min()),
                            float((spread.canonical_beats / spread.canonical_tests).max())],
            fdr_positive=[int(spread.fdr_positive.min()), int(spread.fdr_positive.max())]))
    print(f"null: {int(null.beats_null_p05.sum())}/{len(null)} beat p<0.05 | canonical "
          f"{null.beats_null_p05[canon].mean():.4f} | FDR+ {int(pooled.beats_null_fdr05.sum())}")

    # ---- leave-one-cohort-out ceiling ------------------------------------------------
    D = ctx.panel_frame(S, est)
    panel = list(lib)
    rows = []
    a_gep, P_gep = ctx.loco(D, [ctx.ref])
    lo, hi = ctx.cluster_bootstrap(P_gep)
    rows.append(dict(predictor="gep_axis", loco_auroc=a_gep, ci_low=lo, ci_high=hi))
    for name, feats in (("gep_plus_estimate_immune", [ctx.ref, "ESTIMATE_immune"]),
                        ("full_panel_plus_infiltration", panel + ["ESTIMATE_immune"]),
                        ("full_panel", panel), ("estimate_immune", ["ESTIMATE_immune"])):
        rows.append(dict(predictor=name, loco_auroc=ctx.loco(D, feats)[0]))
    rp = []
    for sd in range(max(args.seeds, 2) * 2):
        R = ctx.random_panel(sd)
        rp.append(ctx.loco(R, [c for c in R.columns if c.startswith("random_")])[0])
    rows.append(dict(predictor="random_panel_mean_over_seeds", loco_auroc=float(np.mean(rp)),
                     ci_low=float(np.min(rp)), ci_high=float(np.max(rp))))
    ceiling = pd.DataFrame(rows)
    ceiling.to_csv(out / "ceiling_loco.csv", index=False)
    pd.DataFrame({"seed": range(len(rp)), "random_panel_loco_auroc": rp}).to_csv(
        out / "random_panel_seed_spread.csv", index=False)
    best_in = float(perf.groupby("cohort").auroc.max().mean())
    cv = [ctx.within_cohort_cv(D, panel, sd) for sd in (ctx.spec["seed"], 0, 1, 42)]
    loco = ceiling.set_index("predictor").loco_auroc
    H["ceiling"] = dict(
        loco_auroc={k: float(v) for k, v in loco.items()},
        gep_axis_ci=[lo, hi],
        random_panel=dict(n_seeds=len(rp), mean=float(np.mean(rp)), sd=float(np.std(rp)),
                          min=float(np.min(rp)), max=float(np.max(rp))),
        in_cohort_best_selected=best_in,
        within_cohort_cv_panel=dict(by_seed=cv, min=float(min(cv)), max=float(max(cv))),
        optimism_gap=best_in - a_gep)

    # ---- strict responder definition ---------------------------------------------------
    strict = {c: ctx.raw[c].labels("strict", ctx.cfg) for c in ctx.cohorts}
    perf_s = ctx.performance(S, labels=strict)
    perf_s.to_csv(out / "perf_per_sig_cohort_strict.csv", index=False)
    k = ctx.spec["robustness"]["top_k_for_strict_responder"]
    top = list(sig_mean.index[:k])
    H["strict_responder"] = dict(
        cohorts_evaluable=sorted(perf_s.cohort.unique()), top_k=k, top_signatures=top,
        standard_mean_auroc=float(sig_mean[top].mean()),
        strict_mean_auroc=float(perf_s[perf_s.signature.isin(top)].groupby("signature").auroc.mean().mean()))

    (out / "headline_numbers.json").write_text(json.dumps(H, indent=2) + "\n")
    print(f"-> {out}/headline_numbers.json")


if __name__ == "__main__":
    main()
