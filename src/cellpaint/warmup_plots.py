"""Slide-ready figures for the warm-up (static PNG + interactive plotly HTML)."""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import plotly.graph_objects as go

from .plots import COL, MARK, _cond_color
from .pipeline import Warmup, REPRO_THRESHOLD


def _save(fig, out: Path, name: str):
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / f"{name}.png", bbox_inches="tight")


def label(c: str, letter: dict[str, str]) -> str:
    return f"{letter[c]} {c}"


def funnel(w: Warmup, out: Path):
    rep = w.selection.report
    n = len(rep); names = {"a_zero_variance": "а) нульова дисперсія", "b_dmso_cv_below_threshold": "б) CV у DMSO < 0.1 %",
                           "c_correlated": "в) |r| > 0.95 (дублікати)"}
    stages = [("початково", n)]
    for k, lab in names.items():
        removed = int((rep["reason"] == k).sum()); n -= removed
        stages.append((f"{lab}: -{removed}", n))
    fig, ax = plt.subplots(figsize=(7, 3))
    ax.barh([s for s, _ in stages][::-1], [v for _, v in stages][::-1], color="#0072B2")
    for i, (_, v) in enumerate(stages[::-1]):
        ax.text(v + 2, i, str(v), va="center")
    ax.set_xlabel("кількість ознак"); ax.set_xlim(0, 270); ax.set_title("Відбір ознак: 238 → %d" % w.selection.n_kept)
    _save(fig, out, "w1_feature_funnel")
    return stages


def counts_plot(w: Warmup, out: Path):
    t, X, meta, letter = w.counts, w.plate.X, w.plate.meta, dict(zip(w.table.index, w.table["letter"]))
    from .data import COUNT_COL
    cnt = w.plate.X[COUNT_COL]
    fig, ax = plt.subplots(figsize=(9, 3.8))
    for i, c in enumerate(t.index):
        ax.bar(i, t.loc[c, "mean_cells"], color=_cond_color(c), alpha=.75)
        v = cnt[meta["condition"] == c]
        ax.scatter(np.full(len(v), i), v, color="k", s=10, zorder=3)
        ax.text(i, max(v.max(), t.loc[c, "mean_cells"]) + 70, f"{t.loc[c,'pct_dmso']:.0f}%", ha="center", fontsize=8)
    ax.axhline(t.loc["DMSO", "mean_cells"], ls="--", c="gray", lw=1)
    ax.set_xticks(range(len(t))); ax.set_xticklabels([label(c, letter) for c in t.index], rotation=45, ha="right")
    ax.set_ylabel("клітин на лунку"); ax.set_title("Крок 1: кількість клітин (% від DMSO над стовпчиками)")
    _save(fig, out, "w2_cell_counts")


def dmso_check(w: Warmup, out: Path):
    m = w.plate.meta["condition"] == "DMSO"
    z = w.Z[m.values]
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.3))
    ax[0].hist(z.values.ravel(), bins=40, color="#7f7f7f"); ax[0].set_title("z у лунках DMSO (n=4×%d)" % z.shape[1])
    ax[0].set_xlabel("z")
    ax[1].hist(z.mean().values, bins=20, color="#7f7f7f"); ax[1].set_title("середнє z по ознаках (має бути 0)")
    _save(fig, out, "w3_dmso_check")


def effect_repro(w: Warmup, out: Path):
    t = w.table.drop(index="DMSO")
    letter = dict(zip(t.index, t["letter"]))
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
    ax[0].bar(range(len(t)), t["effect_strength"], color=[_cond_color(c) for c in t.index])
    ax[0].set_xticks(range(len(t))); ax[0].set_xticklabels([label(c, letter) for c in t.index], rotation=45, ha="right")
    ax[0].set_ylabel("effect_strength = √(середнє z²)"); ax[0].set_title("Сила ефекту")
    for c in t.index:
        ax[1].scatter(t.loc[c, "effect_strength"], t.loc[c, "reproducibility"], s=70,
                      color=_cond_color(c), marker=MARK[t.loc[c, "dose"]])
        ax[1].annotate(letter[c], (t.loc[c, "effect_strength"], t.loc[c, "reproducibility"]), xytext=(4, 4),
                       textcoords="offset points", fontsize=8)
    ax[1].axhline(REPRO_THRESHOLD, ls="--", c="r"); ax[1].set_xlabel("effect_strength"); ax[1].set_ylabel("відтворюваність (r)")
    ax[1].set_title("Відтворюваність ≥ 0.8 = надійний сигнал")
    _save(fig, out, "w4_effect_reproducibility")


def feature_heatmap(med: pd.DataFrame, letters: dict[str, str], out: Path, cap: float = 10):
    """features x letters, median z (step 4). Interactive: hover shows the feature name."""
    cols = [letters[c] for c in med.columns]
    order = med.abs().max(axis=1).sort_values(ascending=False).index
    d = med.loc[order]
    fig = go.Figure(go.Heatmap(z=d.values, x=cols, y=list(d.index), zmin=-cap, zmax=cap, colorscale="RdBu_r",
                               colorbar=dict(title="медіана z")))
    fig.update_layout(title="Профіль z по ознаках і групах-літерах (відсортовано за max|z|)", height=900,
                      yaxis=dict(autorange="reversed", showticklabels=False), xaxis_title="літера (рядок плашки)")
    fig.write_html(out / "w5_feature_by_letter.html", include_plotlyjs="cdn")
    fig2, ax = plt.subplots(figsize=(6, 7))
    im = ax.imshow(np.clip(d.values, -cap, cap), aspect="auto", cmap="RdBu_r", vmin=-cap, vmax=cap)
    ax.set_xticks(range(len(cols))); ax.set_xticklabels(cols); ax.set_yticks([]); ax.set_ylabel("106 ознак")
    plt.colorbar(im, label="медіана z (обрізано ±%d)" % cap); ax.set_title("Ознаки × літери")
    ax.grid(False)
    _save(fig2, out, "w5_feature_by_letter")


def top_contrib(eff_abs: pd.DataFrame, letters: dict[str, str], out: Path, k: int = 5):
    """Share of the sum of z^2 carried by top-k features per group."""
    sq = eff_abs ** 2
    share = (sq.apply(lambda s: s.nlargest(k).sum() / s.sum()))
    fig, ax = plt.subplots(figsize=(8, 3))
    ax.bar([letters[c] for c in share.index], share.values * 100, color="#555")
    ax.set_ylabel(f"частка Σz² від топ-{k} ознак, %"); ax.set_title("Скільки ефекту несуть кілька ознак")
    _save(fig, out, "w6_top_feature_share")
    return share


def channel_heatmaps(tabs: dict[str, pd.DataFrame], out: Path):
    """Three small heatmaps channel x letter: RMS z, mean |z|, mean signed z."""
    spec = [("rms_z", "RMS z (сила ефекту каналу)", "viridis", None), ("mean_abs_z", "середнє |z|", "viridis", None),
            ("mean_signed_z", "середнє z зі знаком (↑ червоне, ↓ синє)", "RdBu_r", "sym")]
    fig, axs = plt.subplots(1, 3, figsize=(16, 3.4))
    for ax, (k, title, cmap, mode) in zip(axs, spec):
        d = tabs[k]
        vmax = np.abs(d.values).max()
        im = ax.imshow(d.values, aspect="auto", cmap=cmap, vmin=-vmax if mode else 0, vmax=vmax)
        ax.set_xticks(range(d.shape[1])); ax.set_xticklabels(d.columns); ax.set_yticks(range(d.shape[0]))
        ax.set_yticklabels(d.index if ax is axs[0] else [""] * d.shape[0]); ax.set_title(title); ax.grid(False)
        for i in range(d.shape[0]):
            for j in range(d.shape[1]):
                v = d.values[i, j]; ax.text(j, i, f"{v:.1f}", ha="center", va="center", fontsize=7,
                                            color="w" if (abs(v) / vmax > .6 and not mode) or (mode and abs(v) / vmax > .6) else "k")
        plt.colorbar(im, ax=ax, fraction=.046)
    _save(fig, out, "w7_channel_by_letter")


def reliability_figs(d: pd.DataFrame, out: Path, top: int = 4):
    letters = list(dict.fromkeys(d["letter"]))
    # (1) how many features can be trusted, per group
    s = d.groupby("letter", sort=False).agg(strong=("abs_median_z", lambda x: (x >= 3).sum()), reliable=("reliable", "sum"),
                                              same=("n_same_sign", lambda x: (x == 4).sum())).loc[letters]
    fig, ax = plt.subplots(figsize=(9, 3.4)); x = np.arange(len(letters)); bw = .27
    ax.bar(x - bw, s["same"], bw, color="#bbb", label="усі 4 лунки одного знака (з 106)")
    ax.bar(x, s["strong"], bw, color="#E69F00", label="сильні: |медіана z| ≥ 3")
    ax.bar(x + bw, s["reliable"], bw, color="#009E73", label="надійні: сильні + 4/4 + SNR ≥ 2 + mean≈median")
    ax.set_xticks(x); ax.set_xticklabels(letters); ax.set_xlabel("група (літера)"); ax.set_ylabel("кількість ознак")
    ax.set_title("Скільки ознак можна вважати надійними"); ax.legend(fontsize=7, loc="upper left", bbox_to_anchor=(1, 1))
    _save(fig, out, "w8_reliable_feature_counts")
    # (2) most relevant features: union of top-N reliable per group, median z, hatch = not reliable
    sel = []
    for l in letters:
        g = d[(d["letter"] == l) & d["reliable"]].nlargest(top, "abs_median_z")["feature"].tolist(); sel += [f for f in g if f not in sel]
    P = d.pivot(index="feature", columns="letter", values="median_z").loc[sel, letters]
    R = d.pivot(index="feature", columns="letter", values="reliable").loc[sel, letters]
    fig, ax = plt.subplots(figsize=(7.5, 0.28 * len(sel) + 1.8)); cap = 15
    im = ax.imshow(np.clip(P.values, -cap, cap), cmap="RdBu_r", vmin=-cap, vmax=cap, aspect="auto")
    for i in range(P.shape[0]):
        for j in range(P.shape[1]):
            v = P.values[i, j]; ok = bool(R.values[i, j])
            ax.text(j, i, f"{v:.0f}" if abs(v) >= 10 else f"{v:.1f}", ha="center", va="center", fontsize=6.5,
                    fontweight="bold" if ok else "normal",
                    color=("w" if ok else "#ddd") if abs(v) > 0.6 * cap else ("k" if ok else "#777"))
    ax.set_xticks(range(len(letters))); ax.set_xticklabels(letters); ax.set_yticks(range(len(sel))); ax.set_yticklabels(sel, fontsize=7)
    ax.grid(False); plt.colorbar(im, label=f"медіана z (обрізано ±{cap})")
    ax.set_title("Найрелевантніші ознаки: жирне = надійне, сіре = ненадійне", fontsize=9)
    _save(fig, out, "w9_relevant_features")
    # (3) mean vs median
    fig, ax = plt.subplots(figsize=(5.2, 5)); lim = 30
    rel = d["reliable"].values
    ax.scatter(d["median_z"][~rel], d["mean_z"][~rel], s=5, c="#bbb", label="інші")
    ax.scatter(d["median_z"][rel], d["mean_z"][rel], s=7, c="#009E73", label="надійні")
    ax.plot([-lim, lim], [-lim, lim], "k--", lw=.7); ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
    ax.set_xlabel("медіана z по 4 лунках"); ax.set_ylabel("середнє z по 4 лунках")
    ax.set_title("Середнє проти медіани (по діагоналі = збігаються)"); ax.legend(fontsize=7)
    _save(fig, out, "w10_mean_vs_median")
    return sel
