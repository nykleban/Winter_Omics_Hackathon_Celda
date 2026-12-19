"""Figures for the bonus block (PNG for slides, one interactive plotly HTML)."""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import plotly.graph_objects as go

from .bonus import COUNT, DOSES

plt.rcParams.update({"figure.dpi": 110, "savefig.dpi": 170, "font.size": 9, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.grid": True, "grid.alpha": .25})
CX = {"DMSO": "#7f7f7f", "EC20": "#9ecae1", "EC50": "#4292c6", "EC80": "#08306b"}
SHORT = {"Nuclei Nuclei Count wv1": "Nuclei count", "Cells Cell Count wv5": "Cell count (wv5)"}


def _save(fig, out, name):
    out.mkdir(parents=True, exist_ok=True); fig.savefig(out / f"{name}.png", bbox_inches="tight"); plt.close(fig)


def layout(d: pd.DataFrame, out: Path):
    rows, cols = list("HIJKL"), [14, 15, 16, 17]
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.2))
    code = {"DMSO": 0, "EC20": 1, "EC50": 2, "EC80": 3}
    M = np.array([[code[d.loc[f"{r}{c}", "condition"]] for c in cols] for r in rows])
    C = np.array([[d.loc[f"{r}{c}", COUNT] for c in cols] for r in rows])
    from matplotlib.colors import ListedColormap
    ax[0].imshow(M, cmap=ListedColormap([CX[k] for k in CX]), vmin=0, vmax=3)
    for i, r in enumerate(rows):
        for j, c in enumerate(cols):
            ax[0].text(j, i, f"{r}{c}\n{d.loc[f'{r}{c}', 'condition']}", ha="center", va="center", fontsize=7,
                       color="w" if M[i, j] in (2, 3) else "k")
    im = ax[1].imshow(C, cmap="viridis")
    for i in range(5):
        for j in range(4):
            ax[1].text(j, i, f"{C[i, j]:.0f}", ha="center", va="center", fontsize=8, color="w")
    for a, t in zip(ax, ["Розкладка (H14-L17)", "Кількість клітин у лунці"]):
        a.set_xticks(range(4)); a.set_xticklabels(cols); a.set_yticks(range(5)); a.set_yticklabels(rows); a.grid(False); a.set_title(t)
    _save(fig, out, "b1_layout_counts")


def profile_heatmap(p: pd.DataFrame, out: Path, cap: float = 8):
    z = p.pivot(index="feature", columns="dose", values="z_vs_dmso")[DOSES]
    q = p.pivot(index="feature", columns="dose", values="q_bh")[DOSES]
    order = z["EC80"].abs().sort_values(ascending=False).index
    z, q = z.loc[order], q.loc[order]
    fig, ax = plt.subplots(figsize=(6.2, 6.2))
    im = ax.imshow(np.clip(z.values, -cap, cap), cmap="RdBu_r", vmin=-cap, vmax=cap, aspect="auto")
    for i in range(z.shape[0]):
        for j in range(3):
            star = "**" if q.values[i, j] < .05 else ("*" if q.values[i, j] < .10 else "")
            ax.text(j, i, f"{z.values[i, j]:.1f}{star}", ha="center", va="center", fontsize=7,
                    color="w" if abs(z.values[i, j]) > .6 * cap else "k")
    ax.set_xticks(range(3)); ax.set_xticklabels(DOSES); ax.set_yticks(range(len(z))); ax.set_yticklabels(z.index, fontsize=7); ax.grid(False)
    plt.colorbar(im, label=f"z відносно DMSO (обрізано ±{cap})")
    ax.set_title("Профіль сполуки X: ** q<0.05, * q<0.10 (BH)", fontsize=9)
    _save(fig, out, "b2_profile_heatmap")
    h = go.Figure(go.Heatmap(z=z.values, x=DOSES, y=list(z.index), zmin=-cap, zmax=cap, colorscale="RdBu_r",
                             customdata=q.values, hovertemplate="%{y}<br>%{x}: z=%{z:.2f}, q=%{customdata:.3f}<extra></extra>"))
    h.update_layout(height=620, yaxis=dict(autorange="reversed"), title="Профіль сполуки X (z відносно DMSO)", margin=dict(l=260))
    h.write_html(out / "b2_profile_heatmap.html", include_plotlyjs="cdn")


def dose_panels(d: pd.DataFrame, feats: list[str], out: Path, name="b3_dose_response", ncol=4):
    n = len(feats); nrow = int(np.ceil(n / ncol))
    fig, axs = plt.subplots(nrow, ncol, figsize=(3.1 * ncol, 2.6 * nrow)); axs = np.atleast_1d(axs).ravel()
    ctrl = d[d["condition"] == "DMSO"]
    for ax, f in zip(axs, feats):
        m, s = ctrl[f].mean(), ctrl[f].std(ddof=1)
        ax.axhspan(100 * (m - 2 * s) / m, 100 * (m + 2 * s) / m, color="#ddd", alpha=.8, lw=0)
        ax.axhline(100, color="#777", lw=.8)
        for k, c in enumerate(["DMSO"] + DOSES):
            v = 100 * d[d["condition"] == c][f] / m
            ax.scatter(np.full(len(v), k) + np.linspace(-.12, .12, len(v)), v, color=CX[c], s=16, edgecolor="k", lw=.3, zorder=3)
            ax.plot([k - .2, k + .2], [v.mean()] * 2, color="k", lw=1.2, zorder=4)
        ax.set_xticks(range(4)); ax.set_xticklabels(["DMSO", "EC20", "EC50", "EC80"], fontsize=7)
        ax.set_title(SHORT.get(f, f), fontsize=7.5)
    for ax in axs[n:]:
        ax.axis("off")
    fig.supylabel("% від середнього DMSO", fontsize=8); fig.tight_layout(); _save(fig, out, name)


def density_plot(d: pd.DataFrame, feats: list[str], out: Path):
    ctrl = d[d["condition"] == "DMSO"]
    fig, axs = plt.subplots(1, len(feats), figsize=(3.4 * len(feats), 3))
    for ax, f in zip(np.atleast_1d(axs), feats):
        b, a = np.polyfit(ctrl[COUNT], ctrl[f], 1); xs = np.linspace(d[COUNT].min(), d[COUNT].max(), 20)
        ax.plot(xs, a + b * xs, "--", color="#777", lw=1, label="тренд у DMSO")
        for c in ["DMSO"] + DOSES:
            t = d[d["condition"] == c]; ax.scatter(t[COUNT], t[f], color=CX[c], s=26, edgecolor="k", lw=.3, label=c, zorder=3)
        ax.set_xlabel("кількість клітин у лунці"); ax.set_title(f, fontsize=8)
    np.atleast_1d(axs)[0].legend(fontsize=7)
    fig.tight_layout(); _save(fig, out, "b4_density_control")


def volcano(p: pd.DataFrame, out: Path):
    fig, axs = plt.subplots(1, 3, figsize=(11, 3.4), sharey=True)
    for ax, dose in zip(axs, DOSES):
        t = p[p["dose"] == dose]
        ax.scatter(t["z_vs_dmso"], -np.log10(t["q_bh"]), c=np.where(t["q_bh"] < .05, "#D55E00", "#999"), s=28)
        ax.axhline(-np.log10(.05), color="r", ls="--", lw=.8); ax.axvline(0, color="#777", lw=.6)
        for _, r in t[t["q_bh"] < .05].iterrows():
            ax.annotate(r["feature"].replace(" wv", " "), (r["z_vs_dmso"], -np.log10(r["q_bh"])), fontsize=5.5, xytext=(2, 2), textcoords="offset points")
        ax.set_title(dose); ax.set_xlabel("z відносно DMSO")
    axs[0].set_ylabel("-log10 q (BH)"); fig.tight_layout(); _save(fig, out, "b5_volcano")
