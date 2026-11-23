"""The analysis as the submitted manuscript ran it, recovered from its figures.

The original code was lost. ``config/as_published.yaml`` records every choice
that could be inferred from the manuscript, with the evidence for each, and
this module implements those choices so the manuscript's numbers can be
regenerated from the raw ORCESTRA cohorts.

Several of these choices are defects that the corrected pipeline (the
numbered scripts 01-10 and ``config/analysis_config.yaml``) fixes:

* gene symbols are not harmonized across GENCODE vintages;
* random gene sets are never flipped for negative-direction signatures;
* the random-panel baseline draws different gene sets in every cohort;
* ssGSEA weights by ``|expression|`` and breaks ties by row position.

They are reproduced deliberately. Do not use this module for new analyses;
use the corrected pipeline.
"""

from __future__ import annotations

import copy
import json
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy.stats import norm, pearsonr, rankdata, spearmanr

from .estimate import estimate_gene_sets
from .io import load_cohort, load_config, repo_root
from .scoring import (auroc, auroc_se_hanley_mcneil, logit, logit_se,
                      mean_z_score)

__all__ = ["Context", "load_spec", "build_library"]

# Symbols the 2013 ESTIMATE release used, keyed by their current replacement.
_ESTIMATE_2013 = {"CCN4": "WISP1", "ADGRA2": "GPR124", "PLPPR4": "LPPR4",
                  "NME8": "TXNDC3", "TENM4": "ODZ4", "FYB1": "FYB"}


def load_spec(path: str | Path | None = None) -> dict:
    p = Path(path) if path else repo_root() / "config" / "as_published.yaml"
    return yaml.safe_load(p.read_text())


def _load_iobr() -> tuple:
    cache = repo_root() / "signatures" / ".cache"
    coll, grp = cache / "iobr_signature_collection.json", cache / "iobr_sig_group.json"
    if not (coll.exists() and grp.exists()):
        raise FileNotFoundError(
            "IOBR export not found -- run `Rscript R/00b_export_iobr.R` first.")
    return json.loads(coll.read_text()), json.loads(grp.read_text())


def build_library(spec: dict | None = None) -> dict:
    """name -> {genes, direction, collection}: 12 canonical + 90 IOBR sets."""
    spec = spec or load_spec()
    iobr, groups = _load_iobr()
    roster = sorted({n for g in spec["library"]["iobr_groups"]
                     for n in groups[g] if n in iobr})
    neg = set(spec["library"]["negative_direction"])
    lib = {n: {"genes": list(dict.fromkeys(iobr[n])),
               "direction": -1 if n in neg else 1, "collection": "iobr"}
           for n in roster}
    for n, e in spec["library"]["canonical"].items():
        lib[n] = {"genes": list(dict.fromkeys(e["genes"])), "direction": 1,
                  "collection": "canonical"}
    return lib


def _auroc_rows(S: np.ndarray, y: np.ndarray) -> np.ndarray:
    """AUROC of every row of S (draws x samples) against binary y."""
    r = rankdata(S, axis=1)
    n_pos = int(y.sum())
    n_neg = len(y) - n_pos
    return (r[:, y == 1].sum(1) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)


def _partial_out(v: np.ndarray, x: np.ndarray) -> np.ndarray:
    ok = np.isfinite(v) & np.isfinite(x)
    out = np.full_like(v, np.nan, dtype=float)
    if ok.sum() >= 3:
        b = np.polyfit(x[ok], v[ok], 1)
        out[ok] = v[ok] - np.polyval(b, x[ok])
    return out


class Context:
    """Loaded cohorts plus the as-published library and derived score tables."""

    def __init__(self, spec: dict | None = None):
        self.spec = spec or load_spec()
        self.root = repo_root()
        cfg = copy.deepcopy(load_config())
        cfg["expression"]["harmonize_symbols"] = False
        self.cfg = cfg
        gate = pd.read_csv(self.root / "results" / "cohort_gate.csv")
        self.gate = gate
        self.cohorts = list(gate.loc[gate.passes_gate, "cohort"])
        self.cancer_type = gate.set_index("cohort").primary_cancer_type
        self.raw = {c: load_cohort(c, config=cfg) for c in self.cohorts}
        self.y = {c: self.raw[c].labels("primary", cfg) for c in self.cohorts}
        self.lib = build_library(self.spec)
        self.ref = self.spec["axis"]["reference_signature"]
        self.canonical = [n for n, e in self.lib.items() if e["collection"] == "canonical"]
        self._z = {}
        self._ss = {}

    # ---- helpers ---------------------------------------------------------
    def covered(self, c: str, name: str) -> list:
        idx = self.raw[c].expr.index
        return [g for g in self.lib[name]["genes"] if g in idx]

    def labeled(self, c: str, index) -> list:
        return [i for i in self.y[c].index if i in index]

    # ---- mean-z scoring ----------------------------------------------------
    def score_matrices(self) -> dict:
        """Per cohort: samples x signatures mean-z scores (direction applied)."""
        out = {}
        for c in self.cohorts:
            ex = self.raw[c].expr
            cols = {}
            for n, e in self.lib.items():
                cov = self.covered(c, n)
                if cov:
                    cols[n] = mean_z_score(ex, cov, e["direction"])
            out[c] = pd.DataFrame(cols)
        return out

    def performance(self, S: dict, labels: dict | None = None, min_n: int = 15) -> pd.DataFrame:
        """One row per signature x cohort test."""
        labels = labels or self.y
        rows = []
        for c in self.cohorts:
            y = labels[c]
            idx = [i for i in y.index if i in S[c].index]
            if len(idx) < min_n:
                continue
            yv = y.loc[idx].to_numpy()
            n_pos, n_neg = int(yv.sum()), int((yv == 0).sum())
            if not n_pos or not n_neg:
                continue
            for n in S[c].columns:
                a = auroc(S[c][n].loc[idx].to_numpy(), yv)
                se = auroc_se_hanley_mcneil(a, n_pos, n_neg)
                k, kp = len(self.covered(c, n)), len(self.lib[n]["genes"])
                rows.append(dict(
                    cohort=c, signature=n, collection=self.lib[n]["collection"],
                    direction=self.lib[n]["direction"], method="mean_z",
                    n_pos=n_pos, n_neg=n_neg, n_genes_covered=k,
                    n_genes_published=kp, coverage=k / kp, auroc=a, auroc_se=se,
                    logit_auroc=logit(a), logit_auroc_se=logit_se(a, se)))
        return pd.DataFrame(rows)

    # ---- ssGSEA as published -------------------------------------------------
    def _ssgsea_frame(self, c: str) -> tuple:
        """(values, row lookup, descending position, sample names) for one cohort.

        Row order reproduces the original's side effect: cohorts whose raw
        matrix had duplicate symbols were sorted by mean expression while the
        duplicates were collapsed; the others kept their native order. Within
        a sample, genes are ordered by ``np.argsort(x)[::-1]``, so genes tied
        at the detection floor fall in an order set by row position.
        """
        if c in self._ss:
            return self._ss[c]
        ex = self.raw[c].expr
        native = self.root / "data" / "roworder" / f"{c}.txt"
        if not native.exists():
            raise FileNotFoundError(
                f"{native} missing -- run `Rscript R/01b_export_row_order.R`.")
        sym = pd.Series(native.read_text().split("\n"))
        sym = sym[sym != ""]
        has_dup = bool(sym.duplicated().any())
        order = [g for g in sym.drop_duplicates().tolist() if g in ex.index]
        M = ex.loc[order]
        if has_dup:
            M = M.loc[M.mean(axis=1).sort_values(ascending=False, kind="stable").index]
        v = M.to_numpy(dtype=float)
        n_genes = v.shape[0]
        pos = np.empty(v.shape, dtype=np.int32)
        for j in range(v.shape[1]):
            o = np.argsort(v[:, j])[::-1]
            pos[o, j] = np.arange(n_genes)
        # A NaN anywhere in a sample poisons the running sums of the original
        # implementation, so that sample has no ssGSEA score at all.
        bad = np.isnan(v).any(axis=0)
        self._ss[c] = (v, {g: i for i, g in enumerate(M.index)}, pos, M.columns, bad)
        return self._ss[c]

    def ssgsea(self, c: str, genes, direction: int = 1) -> pd.Series | None:
        v, row, pos, cols, bad = self._ssgsea_frame(c)
        alpha = self.spec["ssgsea"]["alpha"]
        idx = [row[g] for g in dict.fromkeys(genes) if g in row]
        if not idx:
            return None
        n_genes, k = v.shape[0], len(idx)
        p = pos[idx, :].astype(float)
        w = np.abs(v[idx, :]) ** alpha
        tail = n_genes - p
        with np.errstate(invalid="ignore", divide="ignore"):
            es = ((w * tail).sum(0) / w.sum(0)
                  - (n_genes * (n_genes + 1) / 2 - tail.sum(0)) / (n_genes - k)) / n_genes
        es = es.astype(float)
        es[bad] = np.nan
        return pd.Series(direction * es, index=cols)

    def ssgsea_matrices(self) -> dict:
        out = {}
        for c in self.cohorts:
            cols = {}
            for n, e in self.lib.items():
                s = self.ssgsea(c, e["genes"], e["direction"])
                if s is not None:
                    cols[n] = s
            out[c] = pd.DataFrame(cols)
        return out

    def ssgsea_performance(self, SS: dict, min_n: int = 15) -> pd.DataFrame:
        rows = []
        for c in self.cohorts:
            y = self.y[c]
            idx = [i for i in y.index if i in SS[c].index]
            yv = y.loc[idx].to_numpy()
            for n in SS[c].columns:
                s = SS[c][n].loc[idx].to_numpy()
                ok = np.isfinite(s)
                if ok.sum() < min_n or yv[ok].sum() == 0 or (yv[ok] == 0).sum() == 0:
                    continue
                rows.append(dict(cohort=c, signature=n, method="ssgsea",
                                 auroc=auroc(s[ok], yv[ok])))
        return pd.DataFrame(rows)

    # ---- ESTIMATE ------------------------------------------------------------
    def estimate(self) -> dict:
        """Per cohort: immune, stromal, purity (cohorts with usable ssGSEA only)."""
        imm, strm = estimate_gene_sets()
        if self.spec["estimate"]["symbols"] == "original_2013":
            imm = [_ESTIMATE_2013.get(g, g) for g in imm]
            strm = [_ESTIMATE_2013.get(g, g) for g in strm]
        out = {}
        for c in self.cohorts:
            i, s = self.ssgsea(c, imm), self.ssgsea(c, strm)
            if i is None or s is None or not np.isfinite(i).any():
                continue
            out[c] = pd.DataFrame({"immune_score": i, "stromal_score": s,
                                   "estimate_score": i + s,
                                   "tumor_purity": -(i + s)})
        return out

    # ---- single axis -----------------------------------------------------------
    def pca(self, S: dict) -> tuple:
        rows, pc1 = [], {}
        for c, M in S.items():
            M = M.loc[:, M.std(ddof=1) > 0].dropna(axis=1, how="any")
            if M.shape[1] < 3 or self.ref not in M.columns or M.shape[0] < 3:
                continue
            Z = (M - M.mean()) / M.std(ddof=1)
            U, sv, _ = np.linalg.svd(Z.to_numpy(), full_matrices=False)
            var = sv ** 2 / (sv ** 2).sum()
            p = pd.Series(U[:, 0] * sv[0], index=M.index)
            r = float(np.corrcoef(p, M[self.ref])[0, 1])
            if r < 0:
                p, r = -p, -r
            pc1[c] = p
            rows.append(dict(cohort=c, n_signatures=M.shape[1], n_samples=M.shape[0],
                             pc1_var_explained=float(var[0]), pc1_corr_gep=r))
        return pd.DataFrame(rows), pc1

    def venet(self, S: dict, perf: pd.DataFrame) -> tuple:
        cohorts = [c for c in S if self.ref in S[c].columns]
        align = pd.DataFrame({c: S[c].corrwith(S[c][self.ref]) for c in cohorts}).mean(axis=1)
        mean_auc = perf[perf.cohort.isin(cohorts)].groupby("signature").auroc.mean()
        v = pd.DataFrame({"mean_corr_with_gep": align, "mean_auroc": mean_auc}).dropna()
        if not self.spec["axis"]["venet_include_reference"]:
            v = v.drop(index=self.ref, errors="ignore")
        r, p = pearsonr(v.mean_corr_with_gep, v.mean_auroc)
        return v.rename_axis("signature").reset_index(), dict(r=float(r), r2=float(r * r), p=float(p), n=len(v))

    def confound(self, S: dict, est: dict, pc1: dict) -> tuple:
        axis_rows, part_rows, est_auc = [], [], {}
        for c, E in est.items():
            if c not in pc1:
                continue
            p = pc1[c]
            ok = E.immune_score.reindex(p.index).notna()
            axis_rows.append(dict(
                cohort=c,
                pc1_corr_estimate_immune=float(np.corrcoef(p[ok], E.immune_score.reindex(p.index)[ok])[0, 1]),
                pc1_corr_tumor_purity=float(np.corrcoef(p[ok], E.tumor_purity.reindex(p.index)[ok])[0, 1])))
            idx = self.labeled(c, S[c].index)
            yv = self.y[c].loc[idx].to_numpy()
            inf = E.immune_score.reindex(idx).to_numpy()
            est_auc[c] = auroc(inf, yv)
            for n in S[c].columns:
                sv = S[c][n].loc[idx].to_numpy()
                part_rows.append(dict(cohort=c, signature=n,
                                      auroc_raw=auroc(sv, yv),
                                      auroc_partialled=auroc(_partial_out(sv, inf), yv)))
        return pd.DataFrame(axis_rows), pd.DataFrame(part_rows), pd.Series(est_auc, name="estimate_immune_auroc")

    # ---- random-signature null ---------------------------------------------------
    def _zlabeled(self, c: str) -> tuple:
        if c not in self._z:
            ex = self.raw[c].expr
            v = ex.to_numpy(dtype=float)
            with np.errstate(invalid="ignore", divide="ignore"):
                Z = (v - np.nanmean(v, 1, keepdims=True)) / np.nanstd(v, 1, ddof=1, keepdims=True)
            Z[~np.isfinite(Z)] = np.nan
            idx = self.labeled(c, ex.columns)
            loc = [ex.columns.get_loc(i) for i in idx]
            Zl = Z[:, loc]
            self._z[c] = (Zl, self.y[c].loc[idx].to_numpy(),
                          np.flatnonzero(np.isfinite(Z).all(1)))
        return self._z[c]

    def null_draws(self, c: str, k: int, n_draws: int, seed: int, batch: int = 100) -> np.ndarray:
        Zl, y, pool = self._zlabeled(c)
        rng = np.random.default_rng([seed, k, self.cohorts.index(c)])
        k = min(k, len(pool) - 1)
        out = []
        for b in range(0, n_draws, batch):
            pick = np.stack([rng.choice(pool, size=k, replace=False)
                             for _ in range(min(batch, n_draws - b))])
            out.append(_auroc_rows(np.nanmean(Zl[pick], axis=1), y))
        return np.concatenate(out)

    def null(self, perf: pd.DataFrame, seed: int | None = None, n_draws: int | None = None) -> pd.DataFrame:
        seed = self.spec["seed"] if seed is None else seed
        n_draws = n_draws or self.spec["null_model"]["n_draws"]
        flip = self.spec["null_model"]["flip_random_sets_for_negative_signatures"]
        cache, rows = {}, []
        for r in perf.itertuples():
            key = (r.cohort, r.n_genes_covered)
            if key not in cache:
                cache[key] = self.null_draws(r.cohort, r.n_genes_covered, n_draws, seed)
            nd = 1 - cache[key] if (flip and r.direction < 0) else cache[key]
            hits = int((nd >= r.auroc).sum())
            sd = float(nd.std(ddof=1))
            rows.append(dict(
                cohort=r.cohort, signature=r.signature, collection=r.collection,
                direction=r.direction, realized_size=r.n_genes_covered,
                observed_auroc=r.auroc, null_mean=float(nd.mean()), null_sd=sd,
                null_q95=float(np.quantile(nd, 0.95)),
                p_empirical=(hits + 1) / (len(nd) + 1),
                z_vs_null=(r.auroc - float(nd.mean())) / sd if sd > 0 else np.nan,
                base_seed=seed))
        N = pd.DataFrame(rows)
        N["beats_null_p05"] = N.p_empirical < 0.05
        return N

    @staticmethod
    def pool_null(N: pd.DataFrame) -> pd.DataFrame:
        from statsmodels.stats.multitest import multipletests
        rows = []
        for s, g in N.groupby("signature"):
            z = g.z_vs_null[np.isfinite(g.z_vs_null)]
            zc = float(z.sum() / np.sqrt(len(z))) if len(z) else np.nan
            rows.append(dict(signature=s, collection=g.collection.iloc[0], n_cohorts=len(g),
                             mean_observed_auroc=g.observed_auroc.mean(),
                             mean_null_auroc=g.null_mean.mean(),
                             mean_advantage=(g.observed_auroc - g.null_mean).mean(),
                             frac_cohorts_beating_null=g.beats_null_p05.mean(),
                             stouffer_z=zc, stouffer_p=float(norm.sf(zc))))
        P = pd.DataFrame(rows)
        P["fdr_q"] = multipletests(P.stouffer_p, method="fdr_bh")[1]
        P["beats_null_fdr05"] = (P.fdr_q < 0.05) & (P.mean_advantage > 0)
        return P.sort_values("mean_observed_auroc", ascending=False)

    # ---- leave-one-cohort-out ceiling ----------------------------------------------
    def panel_frame(self, S: dict, est: dict) -> pd.DataFrame:
        blocks = []
        for c in self.cohorts:
            idx = self.labeled(c, S[c].index)
            B = S[c].loc[idx].reindex(columns=list(self.lib))
            B.insert(0, "y", self.y[c].loc[idx].to_numpy())
            B.insert(0, "cohort", c)
            if c in est:
                e = est[c].immune_score.reindex(idx)
                B["ESTIMATE_immune"] = ((e - e.mean()) / e.std(ddof=1)).to_numpy()
            else:
                B["ESTIMATE_immune"] = np.nan
            blocks.append(B)
        return pd.concat(blocks)

    def loco(self, D: pd.DataFrame, feats: list) -> tuple:
        from sklearn.linear_model import LogisticRegression
        C = self.spec["ceiling"]["C"]
        preds = []
        for held in D.cohort.unique():
            tr, te = D[D.cohort != held], D[D.cohort == held]
            Xtr, Xte = tr[feats].to_numpy(float), te[feats].to_numpy(float)
            mu, sd = np.nanmean(Xtr, 0), np.nanstd(Xtr, 0)
            sd[~(sd > 0)] = 1
            Xtr, Xte = np.nan_to_num((Xtr - mu) / sd), np.nan_to_num((Xte - mu) / sd)
            m = LogisticRegression(C=C, max_iter=5000).fit(Xtr, tr.y.to_numpy())
            preds.append(pd.DataFrame({"cohort": held, "pred": m.predict_proba(Xte)[:, 1],
                                       "y": te.y.to_numpy()}))
        P = pd.concat(preds)
        return auroc(P.pred.to_numpy(), P.y.to_numpy()), P

    def cluster_bootstrap(self, P: pd.DataFrame, seed: int | None = None) -> tuple:
        rng = np.random.default_rng(self.spec["seed"] if seed is None else seed)
        cs = P.cohort.unique()
        grp = {c: P[P.cohort == c] for c in cs}
        out = []
        for _ in range(self.spec["ceiling"]["cluster_bootstrap_n"]):
            sub = pd.concat([grp[c] for c in rng.choice(cs, size=len(cs), replace=True)])
            out.append(auroc(sub.pred.to_numpy(), sub.y.to_numpy()))
        return float(np.quantile(out, 0.025)), float(np.quantile(out, 0.975))

    def random_panel(self, seed: int) -> pd.DataFrame:
        """Library-sized panel of random gene sets, drawn afresh in every cohort."""
        sizes = [len(e["genes"]) for e in self.lib.values()]
        rng = np.random.default_rng(seed)
        blocks = []
        for c in self.cohorts:
            Zl, y, pool = self._zlabeled(c)
            cols = {f"random_{j:03d}": np.nanmean(
                        Zl[rng.choice(pool, size=min(k, len(pool) - 1), replace=False)], 0)
                    for j, k in enumerate(sizes)}
            B = pd.DataFrame(cols)
            B.insert(0, "y", y)
            B.insert(0, "cohort", c)
            blocks.append(B)
        return pd.concat(blocks)

    def within_cohort_cv(self, D: pd.DataFrame, feats: list, seed: int) -> float:
        from sklearn.linear_model import LogisticRegression
        from sklearn.model_selection import StratifiedKFold
        C = self.spec["ceiling"]["C"]
        vals = []
        for c in D.cohort.unique():
            d = D[D.cohort == c]
            X = d[feats].to_numpy(float)
            X = X[:, np.isfinite(X).all(0)]
            y = d.y.to_numpy()
            k = min(5, int(y.sum()), int((y == 0).sum()))
            p = np.full(len(y), np.nan)
            for tr, te in StratifiedKFold(n_splits=k, shuffle=True, random_state=seed).split(X, y):
                mu, sd = X[tr].mean(0), X[tr].std(0)
                sd[sd == 0] = 1
                m = LogisticRegression(C=C, max_iter=5000).fit((X[tr] - mu) / sd, y[tr])
                p[te] = m.predict_proba((X[te] - mu) / sd)[:, 1]
            vals.append(auroc(p, y))
        return float(np.mean(vals))


def scoring_method_agreement(perf: pd.DataFrame, ss_perf: pd.DataFrame) -> dict:
    a = perf.groupby("signature").auroc.mean()
    b = ss_perf.groupby("signature").auroc.mean()
    v = pd.DataFrame({"mean_z": a, "ssgsea": b}).dropna()
    return dict(pearson_r=float(pearsonr(v.mean_z, v.ssgsea)[0]),
                spearman_rho=float(spearmanr(v.mean_z, v.ssgsea)[0]), n=len(v))
