"""Piperine: our 4T1 data versus the Enamine poster (Dmytrovska et al.), Figure 3 (PCA) and Table 1 (IC50).

The poster publishes no numbers except IC50, so the comparison is qualitative/semi-quantitative:
poster PC2 values of piperine points were read off the 3D plot by eye (uncertainty about +-3 units), ours are computed.
Numbers are compared as a fraction of the EC90 displacement from DMSO, because PCA axes differ between the two analyses.
"""
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / "src"))
import numpy as np
import pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.image import imread
from sklearn.decomposition import PCA
from cellpaint.data import load_main
from cellpaint.pipeline import run_warmup

POSTER_PNG = ROOT / "results" / "figures" / "poster_fig3_crop.png"
R = ROOT / "data" / "raw" / "main-task"
w = run_warmup(load_main(R / "CP_4T1summary_by_well_raw_data_main_task.csv", R / "CP_4T1_main_task_plate_map.xlsx"))
Z = w.Z; cond = w.plate.meta["condition"]
sel = cond.isin(["DMSO"] + [f"Piperine {d}" for d in ("EC20", "EC50", "EC90")])
X = Z[sel.values]; c = cond[sel].values
pca = PCA(n_components=3).fit(X); S = pca.transform(X)
if S[c == "Piperine EC90", 0].mean() < S[c == "DMSO", 0].mean():
    S[:, 0] *= -1
dm = S[c == "DMSO", 0].mean()
ours = {k: S[c == k, 0].mean() - dm for k in ["Piperine EC20", "Piperine EC50", "Piperine EC90"]}
ours_frac = {k: v / ours["Piperine EC90"] for k, v in ours.items()}
# poster, PC2, read off Figure 3 (red points): DMSO ~0-1, EC20 ~0-2, EC50 ~4-9, EC90 ~20-26
poster = {"Piperine EC20": (0, 2), "Piperine EC50": (4, 9), "Piperine EC90": (20, 26)}
pm = {k: np.mean(v) for k, v in poster.items()}; pfrac = {k: pm[k] / pm["Piperine EC90"] for k in pm}
pfrac_lo = {k: poster[k][0] / poster["Piperine EC90"][1] for k in pm}; pfrac_hi = {k: poster[k][1] / poster["Piperine EC90"][0] for k in pm}
tab = pd.DataFrame({"ours_PC1_displacement": ours, "ours_fraction_of_EC90": ours_frac, "poster_PC2_mid_fraction_of_EC90": pfrac,
                    "poster_fraction_low": pfrac_lo, "poster_fraction_high": pfrac_hi})
tab["ours_pct_cells_of_DMSO"] = [float(w.table[(w.table.compound == "Piperine") & (w.table.dose == k.split()[1])]["pct_dmso"].iloc[0]) for k in tab.index]
tab.round(3).to_csv(ROOT / "results" / "piperine_vs_poster.csv")
print(tab.round(2)); print("var explained", pca.explained_variance_ratio_.round(2))

fig = plt.figure(figsize=(15, 5.6))
ax0 = fig.add_subplot(1, 3, 1); ax0.imshow(imread(POSTER_PNG)); ax0.axis("off"); ax0.set_title("Постер Enamine, Fig. 3 (4T1, PCA)\nчервоні = піперин, чорні = DMSO", fontsize=10)
ax1 = fig.add_subplot(1, 3, 2)
col = {"DMSO": "#777777", "Piperine EC20": "#f4a6b0", "Piperine EC50": "#e8505f", "Piperine EC90": "#b00020"}
for k in col:
    m = c == k; ax1.scatter(S[m, 0], S[m, 1], s=70, color=col[k], edgecolor="k", lw=.4, label=k)
ax1.set_xlabel(f"PC1 ({pca.explained_variance_ratio_[0]*100:.0f} %)"); ax1.set_ylabel(f"PC2 ({pca.explained_variance_ratio_[1]*100:.0f} %)")
ax1.set_title("Наші дані: PCA лише DMSO + піперин (4T1)", fontsize=10); ax1.legend(fontsize=8); ax1.grid(alpha=.25)
ax2 = fig.add_subplot(1, 3, 3); x = np.arange(3); lab = ["EC20", "EC50", "EC90"]; ks = list(col)[1:]
ax2.bar(x - .2, [ours_frac[k] for k in ks], .38, color="#2C5F9E", label="наші (PC1, частка від EC90)")
ax2.bar(x + .2, [pfrac[k] for k in ks], .38, color="#e8505f", label="постер (PC2, зчитано з графіка)",
        yerr=[[pfrac[k] - pfrac_lo[k] for k in ks], [pfrac_hi[k] - pfrac[k] for k in ks]], capsize=4)
ax2.set_xticks(x); ax2.set_xticklabels(lab); ax2.set_ylabel("зсув від DMSO, частка від EC90"); ax2.set_ylim(0, 1.25)
ax2.set_title("Порівняння зсуву піперину від DMSO", fontsize=10); ax2.legend(fontsize=8, loc="upper left"); ax2.grid(alpha=.25, axis="y")
fig.tight_layout(); fig.savefig(ROOT / "results" / "figures" / "piperine_vs_poster.png", dpi=150, bbox_inches="tight")
