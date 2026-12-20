"""Sensitivity check, not a decision tool: a small classifier of mechanism class trained on LINCS (A549) using only the 4
features that exist in both data sets, then applied to compound X. Compound-level leave-one-out CV shows how much the 4 features can
separate classes at all. Scale of z differs between data sets, so asinh(z) is used and X is also scored under a x0.5 / x2 scale shift."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import LeaveOneGroupOut, cross_val_predict
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]; EXT = ROOT / "data" / "external" / "lincs"
FEAT = ["Nuclei_AreaShape_Area", "Cells_AreaShape_Area", "Nuclei_Intensity_MeanIntensity_DNA", "Nuclei_Intensity_IntegratedIntensity_DNA"]
CLS = {"B_HDAC": "HDAC inhibitor", "A_tubulin": "tubulin polymerization inhibitor|microtubule", "C_topo": "topoisomerase inhibitor",
       "D_Aurora": "Aurora kinase inhibitor", "E_mTOR": "mTOR inhibitor"}
c = pd.read_csv(EXT / "consensus_median_dmso.csv.gz", usecols=lambda x: x.startswith("Metadata") or x in FEAT)
m = pd.read_csv(EXT / "moa_map.tsv", sep="\t")
c["broad_id"] = c["Metadata_broad_sample"].str[:13]
c = c.merge(m[["broad_id", "pert_iname", "moa"]].drop_duplicates("broad_id"), on="broad_id", how="left")
c = c[c["Metadata_dose_recode"] >= 5]
c["cls"] = None
for k, pat in CLS.items():
    c.loc[c["moa"].fillna("").str.contains(pat, case=False) & c["cls"].isna(), "cls"] = k
d = c.dropna(subset=["cls"]).copy()
X = np.arcsinh(d[FEAT].values); y = d["cls"].values; g = d["pert_iname"].values
pipe = make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=2000, class_weight="balanced"))
pred = cross_val_predict(pipe, X, y, groups=g, cv=LeaveOneGroupOut())
cm = pd.crosstab(pd.Series(y, name="true"), pd.Series(pred, name="pred"))
acc = (pred == y).mean(); chance = max((y == k).mean() for k in CLS)
# permutation null for the leave-compound-out accuracy
rng = np.random.default_rng(0); null = []
for _ in range(100):
    yp = pd.Series(y).groupby(g).transform(lambda s: s.iloc[0])   # keep compound-level labels
    perm = dict(zip(*np.unique(g, return_index=True)))
    labs = pd.Series(y, index=g).groupby(level=0).first(); sh = dict(zip(labs.index, rng.permutation(labs.values)))
    yy = np.array([sh[i] for i in g]); null.append((cross_val_predict(pipe, X, yy, groups=g, cv=LeaveOneGroupOut()) == yy).mean())
p = (np.sum(np.array(null) >= acc) + 1) / (len(null) + 1)
# compound X (EC80 z vs DMSO from the bonus profile)
bx = pd.read_csv(ROOT / "results" / "bonus_profile_per_feature.csv"); bd = pd.read_csv(ROOT / "results" / "bonus_profile_derived.csv")
get = lambda f, df: float(df[(df.feature == f) & (df.dose == "EC80")]["z_vs_dmso"].iloc[0])
dna_int = get("Nuclei Intensity wv1", bx); dna_tot = get("DNA total, area x mean intensity (if 'Intensity' is a mean)", bd)
x0 = np.array([get("Nuclei Area wv1", bx), get("Cells Area wv5", bx), dna_int, dna_tot])
pipe.fit(X, y); out = {}
for s in (0.5, 1.0, 2.0):
    out[f"scale_{s}"] = dict(zip(pipe.classes_, pipe.predict_proba(np.arcsinh([x0 * s]))[0].round(3)))
res = {"n_profiles": int(len(d)), "n_compounds": int(d["pert_iname"].nunique()), "loco_accuracy": round(float(acc), 3), "majority_baseline": round(float(chance), 3),
       "perm_p": round(float(p), 3), "X_features_z": dict(zip(["nuc_area", "cell_area", "nuc_mean_dna", "dna_total"], x0.round(2).tolist())), "X_class_probability": out}
print(cm); print(json.dumps(res, indent=1, ensure_ascii=False))
cm.to_csv(ROOT / "results" / "bonus_lincs_classifier_confusion.csv"); json.dump(res, open(ROOT / "results" / "bonus_lincs_classifier.json", "w"), indent=1, ensure_ascii=False)
