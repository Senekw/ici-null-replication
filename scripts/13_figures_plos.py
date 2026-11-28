#!/usr/bin/env python3
"""Step 13 -- the manuscript figures in PLOS ONE format.

Draws Fig 1-8 of the manuscript from the committed result tables of the
corrected pipeline (``results/*.csv``) and nothing else, so a figure cannot
disagree with a table. Unlike ``09_figures.py`` this script also draws Fig 6
(the forest plots): per-cohort AUROCs and their Hanley-McNeil intervals come
from ``perf_per_sig_cohort.csv`` and the pooled REML/Hartung-Knapp estimate
from ``meta_results.csv`` (written by ``R/07_meta_analysis.R``); nothing is
re-fitted here.

PLOS ONE figure rules followed: TIFF with LZW compression, 300 dpi, width
<= 7.5 in (2250 px), height <= 8.75 in, Arial, all text >= 8 pt, no figure
number or title inside the image. A PNG copy of each figure is written next
to the TIFF for preview.

Usage:  python scripts/13_figures_plos.py [--out figures/plos]
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"

# Muted three-hue palette, boxed axes, light horizontal gridlines and framed
# legends. One colour per entity in every figure: BLUE = published signatures,
# TAN = the random-gene-set null, GREEN = the contrast series of a panel.
BLUE, TAN, GREEN = "#9cc0d4", "#d0b49c", "#98b890"
DARK, GREY, LIGHT, GRID = "#3c3c3c", "#5c5c5c", "#d0d0d0", "#e4e4e4"
EDGE = dict(edgecolor=DARK, linewidth=0.4)
FS = 8
W = 7.5  # inches; PLOS maximum width

LABELS = {
    "T_cell_inflamed_GEP_Ayers_et_al": "T-cell-inflamed GEP (Ayers)",
    "IFNG_6gene_Ayers": "IFN-gamma 6-gene (Ayers)",
    "Cytolytic_Activity_Rooney_et_al": "Cytolytic activity (Rooney)",
    "Chemokine12_Messina": "12-chemokine (Messina)",
    "TLS_12chemokine_Prabhakaran": "12-chemokine (Prabhakaran)",
    "TLS_Cabrita": "TLS 9-gene (Cabrita)",
    "Roh_immune": "Immune score (Roh)",
    "MHC_I": "MHC class I (Liu)",
    "MHC_II": "MHC class II (Liu)",
    "PDL1_CD274": "PD-L1 (CD274)",
    "PDCD1": "PD-1 (PDCD1)",
    "CTLA4": "CTLA-4 (CTLA4)",
    "CD_8_T_effector": "CD8 T effector",
}


def lab(s: str, n: int = 44) -> str:
    out = LABELS.get(s, s.replace("_et_al", "").replace("_", " "))
    return out if len(out) <= n else out[: n - 1] + "."


def style() -> None:
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": FS, "axes.titlesize": FS, "axes.labelsize": FS,
        "xtick.labelsize": FS, "ytick.labelsize": FS, "legend.fontsize": FS,
        "legend.title_fontsize": FS,
        "axes.spines.top": True, "axes.spines.right": True,
        "axes.titlelocation": "center", "axes.linewidth": 0.6,
        "axes.edgecolor": DARK, "axes.grid": True, "axes.grid.axis": "y",
        "axes.axisbelow": True, "grid.color": GRID, "grid.linewidth": 0.6,
        "legend.frameon": True, "legend.framealpha": 1.0,
        "legend.edgecolor": LIGHT, "legend.fancybox": True,
        "text.color": "black", "axes.labelcolor": "black",
        "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "figure.dpi": 100, "savefig.dpi": 300, "pdf.fonttype": 42,
        "savefig.bbox": "standard",
    })


def letter(ax, s: str, dx: float = -0.02) -> None:
    ax.text(dx, 1.04, s, transform=ax.transAxes, fontsize=10,
            fontweight="bold", va="bottom", ha="right")


def save(fig, out: Path, name: str) -> None:
    out.mkdir(parents=True, exist_ok=True)
    w, h = fig.get_size_inches()
    assert w <= 7.5 + 1e-6 and h <= 8.75 + 1e-6, (name, w, h)
    _check_layout(fig, name)
    fig.savefig(out / f"{name}.png", dpi=300)
    plt.close(fig)
    from PIL import Image
    # PLOS wants a flattened image: RGB, no alpha channel, LZW-compressed.
    Image.open(out / f"{name}.png").convert("RGB").save(
        out / f"{name}.tif", compression="tiff_lzw", dpi=(300, 300))
    print(f"  -> {out.relative_to(ROOT) if out.is_relative_to(ROOT) else out}/{name}.tif")


def _check_layout(fig, name: str) -> None:
    """Fail loudly if any text is clipped by the canvas or overlaps another."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    hidden = set()          # tick labels outside the view are never drawn
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            lo, hi = sorted(axis.get_view_interval())
            for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                if not lo - 1e-9 <= tick.get_loc() <= hi + 1e-9:
                    hidden.update((tick.label1, tick.label2))
    texts = [(t, t.get_window_extent(r)) for t in fig.findobj(mpl.text.Text)
             if t.get_text().strip() and t.get_visible() and t not in hidden]
    fb = fig.bbox
    out = [t.get_text() for t, b in texts
           if b.x0 < fb.x0 - 1 or b.x1 > fb.x1 + 1
           or b.y0 < fb.y0 - 1 or b.y1 > fb.y1 + 1]
    over = [(a.get_text(), b.get_text())
            for i, (a, ba) in enumerate(texts) for b, bb in texts[i + 1:]
            if ba.overlaps(bb)]
    small = [t.get_text() for t, _ in texts if t.get_fontsize() < 8]
    if out or over or small:
        raise SystemExit(f"{name}: clipped={out} overlapping={over} "
                         f"below 8 pt={small}")


def load() -> dict:
    d = {k: pd.read_csv(RES / f"{k}.csv") for k in (
        "cohort_gate", "perf_per_sig_cohort", "null_results", "null_pooled",
        "axis_pca_mean_z", "axis_pca_ssgsea", "venet_alignment_mean_z",
        "venet_alignment_ssgsea", "partialled_auroc_mean_z", "meta_results",
        "ceiling_loco", "optimism")}
    d["prov"] = pd.read_csv(ROOT / "signatures" / "signature_provenance.csv")
    return d


def label_points(ax, xs, ys, names, which, dx=4, dy=2):
    for x, y, n in zip(xs, ys, names):
        if n in which:
            ax.annotate(n.replace("_", " "), (x, y), fontsize=FS,
                        textcoords="offset points", xytext=which[n]
                        if isinstance(which, dict) else (dx, dy))


# --------------------------------------------------------------------------
def xgrid(ax) -> None:
    """Horizontal-bar panels read along x, so the gridlines follow x."""
    ax.grid(True, axis="x")
    ax.grid(False, axis="y")


def nogrid(ax) -> None:
    ax.grid(False)


def fig1(d, out):
    g = d["cohort_gate"]
    p = g[g.passes_gate].sort_values("n_response_labeled").reset_index(drop=True)
    y = np.arange(len(p))
    fig, axes = plt.subplots(1, 3, figsize=(W, 3.9),
                             gridspec_kw={"width_ratios": [2.0, 1.45, 1.2]})
    ax = axes[0]
    ax.barh(y, p.n_responder, color=BLUE, label="Responder (CR/PR)")
    ax.barh(y, p.n_nonresponder, left=p.n_responder, color=LIGHT,
            label="Non-responder (SD/PD)")
    for i, n in enumerate(p.n_response_labeled):
        ax.text(n + 4, i, str(int(n)), va="center", fontsize=FS, color=DARK)
    ax.set_yticks(y, [c.replace("_", " ") for c in p.cohort])
    ax.set_xlabel("Patients with response label")
    ax.set_xlim(0, p.n_response_labeled.max() * 1.14)
    ax.legend(loc="lower right", handlelength=1.2)
    ax.set_title("Response composition")
    xgrid(ax)
    letter(ax, "A", -0.22)

    types = sorted(p.primary_cancer_type.unique())
    pal = dict(zip(types, [BLUE, TAN, GREEN, "#c9a3b6", "#b3acd0", "#a9a9a9"]))
    ax = axes[1]
    for i, r in p.iterrows():
        ax.scatter(r.responder_rate, i, s=30, color=pal[r.primary_cancer_type],
                   zorder=3, **EDGE)
    pooled = p.n_responder.sum() / p.n_response_labeled.sum()
    ax.axvline(pooled, ls="--", color=DARK, lw=0.8)
    ax.text(pooled + 0.015, len(p) - 0.45, f"pooled {pooled:.2f}", fontsize=FS,
            color=DARK, va="top")
    ax.set_yticks(y, [""] * len(p))
    ax.set_xlabel("Responder rate")
    ax.set_xlim(0.15, 1.08)
    ax.set_xticks([0.2, 0.4])
    ax.legend(handles=[plt.Line2D([], [], marker="o", ls="", color=pal[t],
                                  markeredgecolor=DARK, markeredgewidth=0.4,
                                  label=t, markersize=5) for t in types],
              loc="center right", handletextpad=0.1, labelspacing=0.3)
    ax.set_title("Response rate")
    xgrid(ax)
    letter(ax, "B", -0.04)

    ax = axes[2]
    for i, r in p.iterrows():
        if r.n_with_os > 0:
            ax.scatter(r.n_with_os, i, s=30, color=BLUE, zorder=3, **EDGE)
            ax.text(r.n_with_os * 1.2, i, str(int(r.n_with_os)), fontsize=FS,
                    va="center", color=DARK)
        else:
            ax.text(0.05, i, "no OS", fontsize=FS, va="center", color=GREY,
                    style="italic", transform=ax.get_yaxis_transform())
    ax.set_xscale("log")
    ax.set_xlim(15, 900)
    ax.set_xticks([20, 50, 100, 200, 400], ["20", "50", "100", "200", "400"])
    ax.minorticks_off()
    ax.set_yticks(y, [""] * len(p))
    ax.set_xlabel("Patients with overall survival")
    ax.set_title("Survival data")
    xgrid(ax)
    letter(ax, "C", -0.04)
    for a in axes:
        a.set_ylim(-0.7, len(p) - 0.3)
    fig.tight_layout(w_pad=0.6)
    save(fig, out, "Fig1")


def fig2(d, out):
    perf = d["perf_per_sig_cohort"]
    m = perf[(perf.method == "mean_z") & perf.auroc.notna()]
    piv = m.pivot_table(index="signature", columns="cohort", values="auroc")
    order = piv.mean(axis=1).sort_values(ascending=False)
    n_show = 40
    piv = piv.loc[order.index[:n_show]]
    size = (m.groupby("cohort").n_pos.max() + m.groupby("cohort").n_neg.max())
    piv = piv[size.sort_values(ascending=False).index]

    fig, axes = plt.subplots(1, 2, figsize=(W, 7.7),
                             gridspec_kw={"width_ratios": [3.2, 1],
                                          "wspace": 0.04})
    ax = axes[0]
    # Diverging map centred on chance (0.50): blue below, tan above.
    cmap = mpl.colors.LinearSegmentedColormap.from_list(
        "blue_tan", ["#3f7fa6", BLUE, "#ffffff", TAN, "#9a6a3c"])
    cmap.set_bad("#f1f1f1")
    im = ax.imshow(np.ma.masked_invalid(piv.to_numpy()), aspect="auto",
                   cmap=cmap, vmin=0.25, vmax=0.75)
    ax.set_xticks(range(piv.shape[1]),
                  [f"{c.replace('_', ' ')} ({int(size[c])})" for c in piv.columns],
                  rotation=90)
    ax.set_yticks(range(piv.shape[0]), [lab(s) for s in piv.index])
    ax.tick_params(length=2)
    nogrid(ax)
    letter(ax, "A", -0.62)
    ax.texts[-1].set_position((-0.62, 1.03))
    cax = ax.inset_axes([0.0, 1.022, 0.45, 0.012])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal",
                      ticks=[0.25, 0.5, 0.75])
    cax.xaxis.set_ticks_position("top")
    cax.grid(False)
    cax.text(1.06, 0.5, "Response AUROC (0.50 = chance)", fontsize=FS,
             transform=cax.transAxes, va="center")
    cb.outline.set_linewidth(0.4)

    ax = axes[1]
    mm = order.loc[piv.index]
    ax.barh(range(len(mm)), mm, color=BLUE, height=0.72)
    ax.axvline(0.5, color=DARK, lw=0.8, ls="--")
    ax.set_yticks(range(len(mm)), [""] * len(mm))
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(len(mm) - 0.5, -0.5)
    ax.set_xlim(0.45, 0.67)
    ax.set_xticks([0.5, 0.55, 0.6, 0.65])
    ax.set_xlabel("Mean AUROC")
    xgrid(ax)
    letter(ax, "B", 0.0)
    fig.subplots_adjust(left=0.36, right=0.985, top=0.935, bottom=0.15)
    save(fig, out, "Fig2")


def fig3(d, out):
    null, pool = d["null_results"], d["null_pooled"]
    fig = plt.figure(figsize=(W, 6.4))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.45, 1], hspace=0.5,
                          wspace=0.34, left=0.34, right=0.985, top=0.9,
                          bottom=0.085)
    ax = fig.add_subplot(gs[:, 0])
    top = pool.sort_values("mean_observed_auroc", ascending=False).head(30)
    top = top.iloc[::-1]
    y = np.arange(len(top))
    ax.barh(y, top.mean_observed_auroc,
            color=[BLUE if b else LIGHT for b in top.beats_null_fdr05],
            height=0.7)
    ax.scatter(top.mean_null_auroc, y, s=16, color=TAN, zorder=3, **EDGE)
    ax.axvline(0.5, color=DARK, lw=0.8)
    ax.set_yticks(y, [lab(s) for s in top.signature])
    ax.set_ylim(-0.7, len(top) - 0.3)
    ax.set_xlim(0.45, 0.67)
    ax.set_xlabel("Mean AUROC across cohorts")
    handles = [mpl.patches.Patch(color=BLUE,
                                 label="published, FDR < 0.05 vs null")]
    if not top.beats_null_fdr05.all():
        handles.append(mpl.patches.Patch(color=LIGHT,
                                         label="published, not significant"))
    handles.append(plt.Line2D([], [], marker="o", ls="", color=TAN,
                              markeredgecolor=DARK, markeredgewidth=0.4,
                              markersize=4.5, label="random-set null (mean)"))
    ax.legend(handles=handles, loc="lower right", bbox_to_anchor=(1.0, 1.005),
              borderaxespad=0.0, handlelength=1.2, labelspacing=0.2)
    xgrid(ax)
    letter(ax, "A", -0.82)

    ax = fig.add_subplot(gs[0, 1])
    bins = np.linspace(0.15, 0.95, 41)
    ax.hist(null.null_mean.dropna(), bins=bins, color=TAN, alpha=0.9,
            density=True, label="random-set null (mean)")
    ax.hist(null.observed_auroc.dropna(), bins=bins, color=BLUE, alpha=0.75,
            density=True, label="published signature")
    ax.axvline(null.observed_auroc.median(), color=DARK, ls="--", lw=0.9)
    ax.axvline(null.null_q95.median(), color=DARK, ls=":", lw=1.2)
    ax.set_xlabel("AUROC (signature x cohort tests)")
    ax.set_ylabel("Density")
    ax.set_ylim(0, 10.5)
    ax.legend(loc="upper right", handlelength=1.2, labelspacing=0.2)
    ax.set_title("All tests")
    letter(ax, "B", -0.16)

    ax = fig.add_subplot(gs[1, 1])
    bc = null.groupby("cohort").agg(frac=("beats_null_p05", "mean"),
                                    npos=("n_pos", "max"), nneg=("n_neg", "max"))
    bc["n"] = bc.npos + bc.nneg
    ax.scatter(bc.n, bc.frac * 100, s=26, color=BLUE, zorder=3, **EDGE)
    off = {"Gide": (5, 0), "Nathanson": (6, -9), "Mariathasan": (-58, 5),
           "Braun": (-10, 6), "Liu": (-6, 6), "Miao1": (5, 2)}
    label_points(ax, bc.n, bc.frac * 100, bc.index, off)
    ax.axhline(5, ls="--", color=DARK, lw=0.8)
    ax.text(bc.n.max() + 12, 6.5, "nominal 5%", fontsize=FS, color=DARK,
            ha="right")
    ax.set_xlabel("Response-labeled patients in cohort")
    ax.set_ylabel("Tests beating null (%)")
    ax.set_ylim(-6, 62)
    ax.set_xlim(0, 255)
    ax.set_title("By cohort")
    letter(ax, "C", -0.16)
    save(fig, out, "Fig3")


def fig4(d, out):
    pca, ven, prov = d["axis_pca_mean_z"], d["venet_alignment_mean_z"], d["prov"]
    fig, axes = plt.subplots(1, 3, figsize=(W, 3.3))
    ax = axes[0]
    p = pca.sort_values("pc1_var_explained", ascending=False)
    ax.bar(range(len(p)), p.pc1_var_explained * 100, color=BLUE, width=0.75)
    mu = p.pc1_var_explained.mean() * 100
    ax.axhline(mu, ls="--", color=DARK, lw=0.8)
    ax.text(len(p) - 0.4, mu + 1.5, f"mean {mu:.0f}%", fontsize=FS, ha="right")
    ax.set_xticks(range(len(p)), [c.replace("_", " ") for c in p.cohort],
                  rotation=90)
    ax.set_ylabel("Variance explained by PC1 (%)")
    ax.set_ylim(0, 82)
    ax.set_title("One dominant axis")
    letter(ax, "A", -0.16)

    ax = axes[1]
    ax.scatter(pca.pc1_corr_gep, pca.pc1_corr_estimate_immune, s=26,
               color=BLUE, zorder=3, **EDGE)
    off = {"Nathanson": (-52, -3), "Miao1": (5, -3), "Braun": (5, -2),
           "Kim": (5, -2)}
    label_points(ax, pca.pc1_corr_gep, pca.pc1_corr_estimate_immune,
                 pca.cohort, off)
    ax.set_xlabel("corr(PC1, T-cell-inflamed GEP)")
    ax.set_ylabel("corr(PC1, ESTIMATE immune score)")
    ax.set_xlim(0.6, 1.0)
    ax.set_ylim(0.2, 1.05)
    ax.set_title("Axis identity")
    letter(ax, "B", -0.16)

    ax = axes[2]
    v = ven[~ven.is_reference].dropna()
    canon = set(prov.loc[prov.collection == "canonical", "signature"])
    c = v.signature.isin(canon)
    ax.scatter(v.loc[~c, "mean_corr_with_gep"], v.loc[~c, "mean_auroc"], s=14,
               color=BLUE, label="IOBR gene set", edgecolor=DARK,
               linewidth=0.25)
    ax.scatter(v.loc[c, "mean_corr_with_gep"], v.loc[c, "mean_auroc"], s=22,
               color=GREEN, zorder=3, label="canonical predictor", **EDGE)
    b = np.polyfit(v.mean_corr_with_gep, v.mean_auroc, 1)
    xs = np.linspace(v.mean_corr_with_gep.min(), v.mean_corr_with_gep.max(), 50)
    ax.plot(xs, np.polyval(b, xs), color=DARK, lw=1.0)
    r = np.corrcoef(v.mean_corr_with_gep, v.mean_auroc)[0, 1]
    ax.text(0.97, 0.05, f"$R^2$ = {r ** 2:.2f}\nn = {len(v)}",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=FS)
    ax.axhline(0.5, ls=":", color=DARK, lw=0.8)
    ax.set_xlabel("Alignment to axis (corr with GEP)")
    ax.set_ylabel("Mean response AUROC")
    ax.legend(loc="upper left", handletextpad=0.1, labelspacing=0.2)
    ax.set_ylim(0.38, 0.71)
    ax.set_title("Alignment vs performance")
    letter(ax, "C", -0.16)
    fig.tight_layout(w_pad=0.8)
    save(fig, out, "Fig4")


def fig5(d, out):
    part, pca, null = (d["partialled_auroc_mean_z"], d["axis_pca_mean_z"],
                       d["null_results"])
    pm = part.groupby("signature").agg(raw=("auroc_raw", "mean"),
                                       part=("auroc_partialled", "mean")).dropna()
    fig, axes = plt.subplots(1, 3, figsize=(W, 3.2))
    ax = axes[0]
    ax.scatter(pm.raw, pm.part, s=14, color=BLUE, edgecolor=DARK,
               linewidth=0.25)
    lim = [0.40, 0.67]
    ax.plot(lim, lim, ls="--", color=DARK, lw=0.8)
    ax.axhline(0.5, color=DARK, lw=0.6, ls=":")
    ax.axvline(0.5, color=DARK, lw=0.6, ls=":")
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_xlabel("Mean AUROC, raw score")
    ax.set_ylabel("Mean AUROC, infiltration removed")
    ax.set_title("Per signature")
    letter(ax, "A", -0.17)

    ax = axes[1]
    bars = {"best 10": pm.raw.nlargest(10).mean(), "all": pm.raw.mean(),
            "infiltration\nremoved": pm.part.mean(),
            "random-set\nnull": null.null_mean.mean()}
    ax.bar(range(4), list(bars.values()), color=[BLUE, BLUE, GREEN, TAN],
           width=0.7)
    for i, v in enumerate(bars.values()):
        ax.text(i, v + 0.004, f"{v:.3f}", ha="center", fontsize=FS)
    ax.axhline(0.5, color=DARK, lw=0.8)
    ax.set_xticks(range(4), list(bars), rotation=90)
    ax.set_ylim(0.45, 0.67)
    ax.set_ylabel("Mean AUROC over signatures")
    ax.set_title("Library mean")
    letter(ax, "B", -0.17)

    ax = axes[2]
    ax.scatter(pca.pc1_corr_estimate_immune, pca.pc1_corr_tumor_purity, s=26,
               color=BLUE, zorder=3, **EDGE)
    off = {"Nathanson": (-54, 3), "Miao1": (5, -3), "Braun": (5, 0)}
    label_points(ax, pca.pc1_corr_estimate_immune, pca.pc1_corr_tumor_purity,
                 pca.cohort, off)
    ax.set_xlabel("corr(PC1, ESTIMATE immune score)")
    ax.set_ylabel("corr(PC1, tumor purity)")
    ax.set_xlim(0.2, 1.05)
    ax.set_ylim(-1.0, -0.35)
    ax.set_title("Infiltration and purity")
    letter(ax, "C", -0.17)
    fig.tight_layout(w_pad=0.8)
    save(fig, out, "Fig5")


def fig6(d, out, sigs=("IFNG_6gene_Ayers", "T_cell_inflamed_GEP_Ayers_et_al")):
    perf, meta, gate = d["perf_per_sig_cohort"], d["meta_results"], d["cohort_gate"]
    order = list(gate[gate.passes_gate]
                 .sort_values("n_response_labeled", ascending=False).cohort)
    fig, axes = plt.subplots(1, 2, figsize=(W, 4.4), sharey=True)
    for ax, s, L in zip(axes, sigs, "AB"):
        q = perf[(perf.method == "mean_z") & (perf.signature == s)
                 & perf.auroc.notna()].set_index("cohort")
        m = meta[meta.signature == s].iloc[0]
        assert int(m.k) == len(q), (s, m.k, len(q))
        for i, c in enumerate(order):
            yy = len(order) - i
            if c not in q.index:
                ax.text(0.32, yy, "not scored", fontsize=FS, color=GREY,
                        ha="center", va="center", style="italic")
                continue
            r = q.loc[c]
            lo = 1 / (1 + np.exp(-(r.logit_auroc - 1.96 * r.logit_auroc_se)))
            hi = 1 / (1 + np.exp(-(r.logit_auroc + 1.96 * r.logit_auroc_se)))
            ax.errorbar(r.auroc, yy, xerr=[[r.auroc - lo], [hi - r.auroc]],
                        color=DARK, lw=0.9, capsize=2.5, capthick=0.9,
                        zorder=2)
            n = r.n_pos + r.n_neg
            ax.scatter(r.auroc, yy, marker="s", color=BLUE, zorder=3,
                       s=10 + 0.32 * n, **EDGE)
        ax.fill([m.ci_low, m.pooled_auroc, m.ci_high, m.pooled_auroc],
                [0, 0.3, 0, -0.3], color=GREEN, zorder=3, **EDGE)
        ax.axvline(0.5, color=DARK, lw=0.8, ls="--")
        ax.set_xlim(0.15, 1.0)
        ax.set_ylim(-0.8, len(order) + 0.7)
        ax.set_xlabel("Response AUROC (95% CI)")
        ax.set_title(f"{lab(s)}\npooled {m.pooled_auroc:.3f} "
                     f"({m.ci_low:.3f}-{m.ci_high:.3f}), "
                     f"$I^2$ = {m.I2:.0f}%, k = {int(m.k)}", fontsize=FS)
        xgrid(ax)
        letter(ax, L, -0.02 if L == "B" else -0.36)
    n_lab = gate.set_index("cohort").n_response_labeled
    axes[0].set_yticks([0] + list(range(len(order), 0, -1)),
                       ["Pooled (REML, HK)"]
                       + [f"{c.replace('_', ' ')} (n={int(n_lab[c])})"
                          for c in order])
    fig.tight_layout(w_pad=1.0)
    save(fig, out, "Fig6")


def fig7(d, out):
    ceil, opt = d["ceiling_loco"], d["optimism"]
    LABEL = {"gep_axis": "T-cell-inflamed GEP\n(single score)",
             "estimate_immune": "ESTIMATE immune\n(single score)",
             "full_panel": "Signature panel\n(trained)",
             "full_panel_plus_infiltration": "Panel + ESTIMATE\nimmune (trained)",
             "random_panel": "Random gene-set\npanel (trained)"}
    c = ceil[ceil.predictor.isin(LABEL)].sort_values("loco_auroc")
    fig, axes = plt.subplots(1, 2, figsize=(W, 3.5),
                             gridspec_kw={"width_ratios": [1.25, 1]})
    ax = axes[0]
    y = np.arange(len(c))
    ax.barh(y, c.loco_auroc, height=0.66,
            color=[TAN if p == "random_panel" else BLUE for p in c.predictor])
    for i, r in enumerate(c.itertuples()):
        if np.isfinite(r.ci_low):
            ax.errorbar(r.loco_auroc, i,
                        xerr=[[r.loco_auroc - r.ci_low],
                              [r.ci_high - r.loco_auroc]],
                        color=DARK, lw=0.9, capsize=3, capthick=0.9)
        ax.text(0.725, i, f"{r.loco_auroc:.3f}", fontsize=FS, va="center",
                ha="right")
    ax.axvline(0.5, color=DARK, lw=0.8)
    ax.set_yticks(y, [LABEL[p] for p in c.predictor])
    ax.set_xlim(0.45, 0.73)
    ax.set_xlabel("Held-out AUROC, leave-one-cohort-out")
    ax.set_title("Transferable performance")
    xgrid(ax)
    letter(ax, "A", -0.5)

    ax = axes[1]
    LAB2 = {"best_signature_selected_in_cohort": "best\nsignature\nin cohort",
            "within_cohort_cv_panel": "trained\npanel\nin-cohort CV",
            "transferable_ceiling_gep_axis": "single\naxis\nheld out",
            "transferable_full_panel": "trained\npanel\nheld out"}
    o = opt[opt.quantity.isin(LAB2)]
    ax.bar(range(len(o)), o.auroc, width=0.7,
           color=[GREEN if ("in_cohort" in q or "within_cohort" in q) else BLUE
                  for q in o.quantity])
    for i, v in enumerate(o.auroc):
        ax.text(i, v + 0.006, f"{v:.3f}", ha="center", fontsize=FS)
    ax.axhline(0.5, color=DARK, lw=0.8)
    ax.set_xticks(range(len(o)), [LAB2[q] for q in o.quantity])
    ax.set_ylim(0.45, 0.84)
    ax.set_ylabel("AUROC")
    ax.legend(handles=[mpl.patches.Patch(color=GREEN, label="within cohort"),
                       mpl.patches.Patch(color=BLUE, label="cohort held out")],
              loc="upper right", handlelength=1.2)
    ax.set_title("In-cohort optimism")
    letter(ax, "B", -0.16)
    fig.tight_layout(w_pad=1.0)
    save(fig, out, "Fig7")


def fig8(d, out):
    perf, null, gate = d["perf_per_sig_cohort"], d["null_results"], d["cohort_gate"]
    fig, axes = plt.subplots(1, 3, figsize=(W, 3.2))
    ax = axes[0]
    mz = perf[(perf.method == "mean_z") & perf.auroc.notna()]
    ss = perf[(perf.method == "ssgsea") & perf.auroc.notna()]
    j = (mz.groupby("signature").auroc.mean().to_frame("mean_z")
         .join(ss.groupby("signature").auroc.mean().rename("ssgsea")).dropna())
    ax.scatter(j.mean_z, j.ssgsea, s=14, color=BLUE, edgecolor=DARK,
               linewidth=0.25)
    lim = [0.38, 0.68]
    ax.plot(lim, lim, ls="--", color=DARK, lw=0.8)
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.text(0.05, 0.95, f"r = {j.mean_z.corr(j.ssgsea):.2f}\n"
            f"rho = {j.mean_z.corr(j.ssgsea, method='spearman'):.2f}",
            transform=ax.transAxes, va="top", fontsize=FS)
    ax.set_xlabel("Mean AUROC, mean-z scoring")
    ax.set_ylabel("Mean AUROC, ssGSEA scoring")
    ax.set_title("Scoring method")
    letter(ax, "A", -0.17)

    ax = axes[1]
    ct = gate.set_index("cohort").primary_cancer_type
    n = null.assign(ct=null.cohort.map(ct))
    by = n.groupby("ct").agg(frac=("beats_null_p05", "mean"),
                             k=("cohort", "nunique")).sort_values("frac")
    ax.barh(range(len(by)), by.frac * 100, color=BLUE, height=0.68)
    ax.axvline(5, ls="--", color=DARK, lw=0.8)
    ax.set_yticks(range(len(by)),
                  [f"{t} ({int(k)})" for t, k in zip(by.index, by.k)])
    ax.set_xlabel("Tests beating null (%)")
    ax.set_xlim(0, 50)
    ax.set_title("Cancer type")
    xgrid(ax)
    letter(ax, "B", -0.4)

    ax = axes[2]
    vals = []
    for m in ("mean_z", "ssgsea"):
        v = d[f"venet_alignment_{m}"]
        v = v[~v.is_reference].dropna()
        r2 = np.corrcoef(v.mean_corr_with_gep, v.mean_auroc)[0, 1] ** 2
        vals.append((d[f"axis_pca_{m}"].pc1_var_explained.mean(), r2))
    x = np.arange(2)
    w = 0.36
    for i, (name, (pc1, r2)) in enumerate(zip(("mean-z", "ssGSEA"), vals)):
        ax.bar(x + (i - 0.5) * w, [pc1, r2], width=w, color=[BLUE, GREEN][i],
               label=name)
        for xi, v in zip(x + (i - 0.5) * w, [pc1, r2]):
            ax.text(xi, v + 0.015, f"{v:.2f}", ha="center", fontsize=FS)
    ax.set_xticks(x, ["PC1 variance\nexplained", "alignment $R^2$"])
    ax.set_ylim(0, 1.12)
    ax.set_ylabel("Proportion")
    ax.legend(loc="upper left", handlelength=1.2)
    ax.set_title("Single-axis collapse")
    letter(ax, "C", -0.17)
    fig.tight_layout(w_pad=0.8)
    save(fig, out, "Fig8")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(ROOT / "figures" / "plos"))
    args, _ = ap.parse_known_args()
    out = Path(args.out)
    style()
    d = load()
    for f in (fig1, fig2, fig3, fig4, fig5, fig6, fig7, fig8):
        f(d, out)


if __name__ == "__main__":
    main()
