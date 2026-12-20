"""Reference check for the bonus: direction of change of a few features for known mechanism classes in LINCS (A549, cpg0004).

Uses ONE file: the DMSO-normalised consensus profiles (compound x dose) of batch 2016_04_01_a549_48hr_batch1 (58 MB, Git LFS)
plus the MoA map from the same repository. Both are downloaded on first run to data/external/lincs/.
Only signs and rough magnitudes of single features are compared (task rule); A549 vs MDA-MB-231 and different feature sets
mean that profile shape is NOT compared.
"""
import sys, urllib.request
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]; EXT = ROOT / "data" / "external" / "lincs"; EXT.mkdir(parents=True, exist_ok=True)
REV = "da8ae6a"
URLS = {
    "consensus_median_dmso.csv.gz": f"https://media.githubusercontent.com/media/broadinstitute/lincs-cell-painting/{REV}/consensus/2016_04_01_a549_48hr_batch1/2016_04_01_a549_48hr_batch1_consensus_median_dmso.csv.gz",
    "moa_map.tsv": f"https://raw.githubusercontent.com/broadinstitute/lincs-cell-painting/{REV}/metadata/moa/repurposing_info_external_moa_map_resolved.tsv",
}
for name, url in URLS.items():
    if not (EXT / name).exists() or (EXT / name).stat().st_size < 1000:
        print("downloading", name); urllib.request.urlretrieve(url, EXT / name)

c = pd.read_csv(EXT / "consensus_median_dmso.csv.gz"); m = pd.read_csv(EXT / "moa_map.tsv", sep="\t")
c["broad_id"] = c["Metadata_broad_sample"].str[:13]
c = c.merge(m[["broad_id", "pert_iname", "moa"]].drop_duplicates("broad_id"), on="broad_id", how="left")
FEAT = {"Nuclei area": "Nuclei_AreaShape_Area", "Cell area": "Cells_AreaShape_Area",
        "Nuclei mean DNA intensity": "Nuclei_Intensity_MeanIntensity_DNA", "Nuclei integrated DNA": "Nuclei_Intensity_IntegratedIntensity_DNA"}
CLS = {"B  HDAC inhibitors": "HDAC inhibitor", "A  tubulin / microtubule": "tubulin polymerization inhibitor|microtubule",
       "C  topoisomerase inhibitors": "topoisomerase inhibitor", "D  Aurora kinase inhibitors": "Aurora kinase inhibitor",
       "E  mTOR inhibitors": "mTOR inhibitor"}
hi = c[c["Metadata_dose_recode"] >= 5]                     # the two highest of 6-7 doses
rows = []
for k, pat in CLS.items():
    s = hi[hi["moa"].fillna("").str.contains(pat, case=False)]
    for n, f in FEAT.items():
        rows.append({"class": k, "feature": n, "n_profiles": len(s), "n_compounds": s["pert_iname"].nunique(),
                     "median_z_vs_dmso": s[f].median(), "frac_profiles_positive": (s[f] > 0).mean()})
r = pd.DataFrame(rows); r.round(3).to_csv(ROOT / "results" / "bonus_lincs_class_reference.csv", index=False)
print(r.pivot(index="class", columns="feature", values="median_z_vs_dmso").round(2))
