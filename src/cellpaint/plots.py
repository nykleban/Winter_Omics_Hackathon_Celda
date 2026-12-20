"""Figures: static PNG (matplotlib, for slides) and interactive HTML (plotly, hover shows the feature)."""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from scipy.cluster.hierarchy import leaves_list, linkage
from sklearn.decomposition import PCA

from .analysis import Main
from .data import COMPOUNDS, CONTROL
from .pipeline import Warmup

COL = {"Piperine": "#0072B2", "Cmpd 1": "#E69F00", "Cmpd 2": "#009E73", "Cmpd 3": "#CC79A7", "DMSO": "#7f7f7f"}
MARK = {"EC20": "o", "EC50": "s", "EC90": "^", "control": "D"}
DOSES = ["EC20", "EC50", "EC90"]
plt.rcParams.update({"figure.dpi": 110, "savefig.dpi": 170, "font.size": 9, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.grid": True, "grid.alpha": 0.25})


def _save(fig, out: Path, name: str) -> None:
    fig.savefig(out / f"{name}.png", bbox_inches="tight")
    plt.close(fig)


def _cond_color(c: str) -> str:
    return COL[c.rsplit(" EC", 1)[0] if " EC" in c else c]


# ---------------------------------------------------------------------------------------------
def cell_counts(w: Warmup, out: Path) -> None:
    order = [CONTROL] + [f"{c} {d}" for c in COMPOUNDS for d in ("EC20", "EC50", "EC90")]
    t, X, meta = w.counts, w.plate.X, w.plate.meta
    fig, ax = plt.subplots(figsize=(9, 3.6))
    for i, c in enumerate(order):
        v = X.loc[meta["condition"] == c, "Nuclei Nuclei Count wv1"].to_numpy()
        ax.bar(i, v.mean(), color=_cond_color(c), alpha=0.75, width=0.7)
        ax.scatter(np.full(4, i) + np.linspace(-0.2, 0.2, 4), v, color="k", s=9, zorder=3)
        ax.text(i, v.max() + 80, f"{t.loc[c, 'pct_dmso']:.0f}%", ha="center", fontsize=8)
    ax.axhline(t.loc[CONTROL, "mean_cells"] * 0.5, ls="--", c="grey", lw=0.8)
    ax.text(len(order) - 0.5, t.loc[CONTROL, "mean_cells"] * 0.5 + 60, "50 % of DMSO", ha="right", fontsize=8, color="grey")
    ax.set_xticks(range(len(order)), [c.replace(" EC", "\nEC") for c in order], fontsize=8)
    ax.set_ylabel("nuclei per well")
    ax.set_title("Cell number per well (dots = 4 replicate wells, labels = % of DMSO mean)")
    _save(fig, out, "fig1_cell_counts")


def dose_response(m: Main, out: Path) -> None:
    panels = [("pct_dmso", "cells, % of DMSO", False), ("effect_strength", "effect strength (RMS z)", True),
              ("maha", "Mahalanobis distance to DMSO", False)]
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.4))
    for ax, (col, lab, log) in zip(axes, panels):
        for comp in COMPOUNDS:
            y = [m.cond.loc[f"{comp} {d}", col] for d in DOSES]
            mono = (np.all(np.diff(y) < 0) or np.all(np.diff(y) > 0))
            ax.plot(range(3), y, color=COL[comp], lw=1.6, ls="-" if mono else "--",
                    label=comp + ("" if mono else " (non-monotonic)"))
            for k, d in enumerate(DOSES):
                ax.scatter(k, y[k], color=COL[comp], marker=MARK[d], s=34, zorder=3)
        if col == "pct_dmso":
            ax.axhline(100, c="grey", lw=0.8)
        if log:
            ax.set_yscale("log")
        ax.set_xticks(range(3), DOSES)
        ax.set_ylabel(lab)
    axes[0].legend(fontsize=7, frameon=False)
    fig.suptitle("Dose-dependence (dashed = not monotonic)", y=1.02)
    _save(fig, out, "fig2_dose_response")


def _feature_order(m: Main) -> list[str]:
    a = m.ann.copy()
    a["o"] = a["object"].map({"Nuclei": 0, "Cells": 1, "Organelles": 2})
    a["s"] = a["structure"].map({"DNA": 0, "ER": 1, "RNA": 2, "AGP": 3, "Mito": 4})
    return list(a.sort_values(["o", "s", "class"]).index)


def heatmap(m: Main, out: Path) -> None:
    feats = _feature_order(m)
    conds = [c for c in m.profiles.index if c != CONTROL]
    M = np.arcsinh(m.profiles.loc[conds, feats].to_numpy())
    fig, ax = plt.subplots(figsize=(13, 4.6))
    im = ax.imshow(M, aspect="auto", cmap="RdBu_r", vmin=-4, vmax=4, interpolation="nearest")
    ax.set_yticks(range(len(conds)), conds, fontsize=8)
    blocks = m.ann.loc[feats, "block"].to_numpy()
    edges = [0] + [i for i in range(1, len(blocks)) if blocks[i] != blocks[i - 1]] + [len(blocks)]
    ax.set_xticks([(a + b - 1) / 2 for a, b in zip(edges[:-1], edges[1:])], [blocks[a] for a in edges[:-1]],
                  rotation=40, ha="right", fontsize=8)
    for e in edges[1:-1]:
        ax.axvline(e - 0.5, c="k", lw=0.6)
    ax.grid(False)
    cb = fig.colorbar(im, ax=ax, pad=0.01, fraction=0.025)
    cb.set_label("asinh(median z)")
    ax.set_title("Condition profiles: 106 features grouped by object x channel (red = up, blue = down vs DMSO)")
    _save(fig, out, "fig3_profile_heatmap")

    hov = np.array([[f"{c}<br>{f}<br>median z = {m.profiles.loc[c, f]:.2f}" for f in feats] for c in conds])
    fig2 = go.Figure(go.Heatmap(z=M, x=list(range(len(feats))), y=conds, text=hov, hoverinfo="text",
                                colorscale="RdBu_r", zmin=-4, zmax=4, colorbar=dict(title="asinh(z)")))
    fig2.update_xaxes(tickmode="array", tickvals=[(a + b - 1) / 2 for a, b in zip(edges[:-1], edges[1:])],
                      ticktext=[blocks[a] for a in edges[:-1]], tickangle=-40)
    fig2.update_layout(title="Condition profiles (hover for feature and median z)", height=520,
                       yaxis=dict(autorange="reversed"), margin=dict(l=110, b=130))
    fig2.write_html(out / "fig3_profile_heatmap.html", include_plotlyjs="cdn")


def pca(w: Warmup, m: Main, out: Path) -> pd.DataFrame:
    A = np.arcsinh(w.Z.to_numpy())
    p = PCA(n_components=5, random_state=0).fit(A)
    S = p.transform(A)
    ev = p.explained_variance_ratio_
    meta = w.plate.meta
    scores = pd.DataFrame(S[:, :5], index=w.Z.index, columns=[f"PC{i+1}" for i in range(5)])
    fig, ax = plt.subplots(figsize=(6.4, 5))
    for i, (wid, r) in enumerate(meta.iterrows()):
        ax.scatter(S[i, 0], S[i, 1], color=COL[r["compound"]], marker=MARK[r["dose"]], s=26, alpha=0.8,
                   edgecolor="k", linewidth=0.3)
    for comp in COMPOUNDS:
        cs = [S[(meta["condition"] == f"{comp} {d}").to_numpy(), :2].mean(axis=0) for d in DOSES]
        ax.plot([c[0] for c in cs], [c[1] for c in cs], "-", color=COL[comp], lw=1.2, alpha=0.9)
        ax.annotate("", xy=cs[2], xytext=cs[1], arrowprops=dict(arrowstyle="->", color=COL[comp]))
    ax.set_xlabel(f"PC1 ({ev[0]*100:.0f} %)")
    ax.set_ylabel(f"PC2 ({ev[1]*100:.0f} %)")
    handles = [plt.Line2D([], [], marker="o", ls="", color=COL[c], label=c) for c in COMPOUNDS + [CONTROL]]
    handles += [plt.Line2D([], [], marker=MARK[d], ls="", color="grey", label=d) for d in DOSES]
    ax.legend(handles=handles, fontsize=7, frameon=False, ncol=2)
    ax.set_title("PCA of 52 wells, asinh(z), 106 features (line = EC20 -> EC50 -> EC90)")
    _save(fig, out, "fig4_pca_wells")

    fig2 = go.Figure()
    for cond, g in meta.groupby("condition", sort=False):
        idx = [list(meta.index).index(i) for i in g.index]
        comp, dose = g["compound"].iloc[0], g["dose"].iloc[0]
        fig2.add_trace(go.Scatter(
            x=S[idx, 0], y=S[idx, 1], mode="markers", name=cond,
            marker=dict(color=COL[comp], size=10, symbol={"EC20": "circle", "EC50": "square", "EC90": "triangle-up", "control": "diamond"}[dose],
                        line=dict(width=0.5, color="black")),
            text=[f"{i}<br>{cond}<br>cells = {w.plate.X.loc[i, 'Nuclei Nuclei Count wv1']:.0f}" for i in g.index], hoverinfo="text"))
    fig2.update_layout(title="PCA of wells (hover: well, condition, cells)", xaxis_title=f"PC1 ({ev[0]*100:.0f} %)",
                       yaxis_title=f"PC2 ({ev[1]*100:.0f} %)", height=560)
    fig2.write_html(out / "fig4_pca_wells.html", include_plotlyjs="cdn")
    scores["explained_variance_ratio"] = np.nan
    scores.loc[scores.index[:5], "explained_variance_ratio"] = ev
    return scores


def similarity(m: Main, out: Path) -> None:
    S = m.sim_pearson_asinh
    order = leaves_list(linkage(1 - S.to_numpy()[np.triu_indices(len(S), 1)], "average"))
    So = S.iloc[order, order]
    fig, ax = plt.subplots(figsize=(7.4, 6.2))
    im = ax.imshow(So.to_numpy(), cmap="RdBu_r", vmin=-1, vmax=1)
    ax.set_xticks(range(len(So)), So.columns, rotation=60, ha="right", fontsize=7)
    ax.set_yticks(range(len(So)), So.index, fontsize=7)
    for i in range(len(So)):
        for j in range(len(So)):
            ax.text(j, i, f"{So.iloc[i, j]:.2f}", ha="center", va="center", fontsize=6)
    ax.grid(False)
    fig.colorbar(im, ax=ax, fraction=0.04).set_label("Pearson r of asinh(median z) profiles")
    ax.set_title("Similarity between condition profiles (average-linkage order)")
    _save(fig, out, "fig5_profile_similarity")
    fig2 = go.Figure(go.Heatmap(z=So.to_numpy(), x=list(So.columns), y=list(So.index), zmin=-1, zmax=1,
                                colorscale="RdBu_r", text=np.round(So.to_numpy(), 2), texttemplate="%{text}"))
    fig2.update_layout(title="Similarity between condition profiles", height=620, yaxis=dict(autorange="reversed"))
    fig2.write_html(out / "fig5_profile_similarity.html", include_plotlyjs="cdn")


def blocks(m: Main, out: Path) -> None:
    B = m.blocks["block"]
    fig, ax = plt.subplots(figsize=(9, 3.8))
    im = ax.imshow(np.log10(B.to_numpy().T), aspect="auto", cmap="viridis")
    ax.set_xticks(range(len(B.index)), B.index, rotation=45, ha="right", fontsize=8)
    ax.set_yticks(range(len(B.columns)), B.columns, fontsize=8)
    for i in range(B.shape[1]):
        for j in range(B.shape[0]):
            ax.text(j, i, f"{B.iloc[j, i]:.1f}", ha="center", va="center", fontsize=6.5, color="w")
    ax.grid(False)
    fig.colorbar(im, ax=ax, fraction=0.03).set_label("log10 mean |z|")
    ax.set_title("Which structures move: mean |median z| per object x channel block")
    _save(fig, out, "fig6_blocks")


def effect_vs_cells(m: Main, out: Path) -> None:
    wt = m.wells[m.wells["compound"] != CONTROL]
    fig, ax = plt.subplots(figsize=(6, 4.4))
    for comp in COMPOUNDS:
        for d in DOSES:
            g = wt[(wt["compound"] == comp) & (wt["dose"] == d)]
            ax.scatter(-g["log2_cells_vs_dmso"], g["median_abs_z"], color=COL[comp], marker=MARK[d], s=30,
                       edgecolor="k", linewidth=0.3)
    ax.set_yscale("log")
    ax.set_xlabel("cell loss, -log2(cells / DMSO mean)")
    ax.set_ylabel("median |z| of the well")
    r = m.notes["spearman_well_effect_vs_cell_loss_all_treated"]
    ax.set_title(f"Per-well effect vs cell loss (Spearman {r:.2f}, 48 treated wells)")
    handles = [plt.Line2D([], [], marker="o", ls="", color=COL[c], label=c) for c in COMPOUNDS]
    handles += [plt.Line2D([], [], marker=MARK[d], ls="", color="grey", label=d) for d in DOSES]
    ax.legend(handles=handles, fontsize=7, frameon=False, ncol=2)
    _save(fig, out, "fig7_effect_vs_cell_loss")


def confusion(m: Main, out: Path) -> None:
    items = [("LORO condition", "Leave-one-replicate-out\n(which of 12 conditions)"),
             ("LODO compound", "Leave-one-dose-out\n(which compound)"),
             ("LOCO dose", "Leave-one-compound-out\n(which dose level)")]
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.4), gridspec_kw={"width_ratios": [1.9, 1, 1]})
    for ax, (k, title) in zip(axes, items):
        C = m.confusion[k]
        ax.imshow(C.to_numpy(), cmap="Blues", vmin=0, vmax=4 if k != "LOCO dose" else 16 if False else C.to_numpy().max())
        ax.set_xticks(range(C.shape[1]), C.columns, rotation=55, ha="right", fontsize=7)
        ax.set_yticks(range(C.shape[0]), C.index, fontsize=7)
        for i in range(C.shape[0]):
            for j in range(C.shape[1]):
                ax.text(j, i, int(C.iloc[i, j]), ha="center", va="center", fontsize=7,
                        color="w" if C.iloc[i, j] > C.to_numpy().max() * 0.55 else "k")
        ax.set_xlabel("predicted")
        ax.set_ylabel("true")
        ax.set_title(title, fontsize=9)
        ax.grid(False)
    fig.suptitle("What the profiles can and cannot tell apart (nearest centroid, Pearson r, asinh z)", y=1.03)
    _save(fig, out, "fig8_discrimination")


def make_all(w: Warmup, m: Main, out: Path) -> pd.DataFrame:
    out.mkdir(parents=True, exist_ok=True)
    cell_counts(w, out)
    dose_response(m, out)
    heatmap(m, out)
    scores = pca(w, m, out)
    similarity(m, out)
    blocks(m, out)
    effect_vs_cells(m, out)
    confusion(m, out)
    return scores
