"""Bonus block: profile of compound X per concentration, per-feature tests, density control, derived ratios."""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / "src"))
import pandas as pd  # noqa: E402
from cellpaint import bonus as B, bonus_plots as BP  # noqa: E402

RAW = ROOT / "data" / "raw" / "bonus-task"; OUT = ROOT / "results"; FIG = OUT / "figures" / "bonus"


def main():
    d, feats = B.load_bonus(RAW / "CP_MDA_MB_231_summary_by_well_bonus_task.csv", RAW / "CP-MDA-MB_231_plate_map.xlsx")
    dv = B.derived(d); dd = pd.concat([d, dv], axis=1)
    p = B.profile(dd, feats); pd_ = B.profile(dd, list(dv.columns))          # two separate multiple-testing families
    tr = B.trend_test(dd, feats + list(dv.columns))
    den = B.density_adjusted(dd, feats + list(dv.columns))
    p.round(5).to_csv(OUT / "bonus_profile_per_feature.csv", index=False)
    pd_.round(5).to_csv(OUT / "bonus_profile_derived.csv", index=False)
    tr.round(5).to_csv(OUT / "bonus_dose_trend.csv", index=False)
    den.round(4).to_csv(OUT / "bonus_density_control.csv", index=False)
    wide = p.pivot(index="feature", columns="dose", values="z_vs_dmso")[B.DOSES].add_prefix("z_").join(
        p.pivot(index="feature", columns="dose", values="pct_of_dmso")[B.DOSES].add_prefix("pct_")).join(
        p.pivot(index="feature", columns="dose", values="q_bh")[B.DOSES].add_prefix("q_"))
    wide.round(3).to_csv(OUT / "bonus_profile_X.csv", index_label="feature")
    dd[["condition", "dose_rank"] + feats + list(dv.columns)].round(4).to_csv(OUT / "bonus_wells.csv", index_label="well")
    BP.layout(dd, FIG); BP.profile_heatmap(p, FIG)
    key = ["Cells Area wv5", "Nuclei Area wv1", "Nuclei Intensity wv1", "Nuclei Nuclei Count wv1", "Organelles Org per Cell wv4",
           "Organelles 1 Org per Cell wv3", "Organelles 1 Intensity wv3", "Organelles 2 Average Fiber Length wv3"]
    BP.dose_panels(dd, key, FIG)
    BP.dose_panels(dd, list(dv.columns[[0, 1, 2, 3, 4, 6]]), FIG, name="b3b_derived_dose_response", ncol=3)
    BP.density_plot(dd, ["Cells Area wv5", "Nuclei Area wv1", "Organelles 1 Org per Cell wv3"], FIG); BP.volcano(p, FIG)
    notes = {"n_dmso": 11, "n_per_dose": 3, "n_features": len(feats),
             "count_like_duplicates": ["Nuclei Nuclei Count wv1", "Cells Cell Count wv5", "Organelles 2 Cells with Org wv3"],
             "min_possible_exact_perm_p": 2 / 364}
    json.dump(notes, open(OUT / "bonus_notes.json", "w"), indent=1)
    pd.set_option("display.width", 250); print(wide.round(2).to_string()); print(tr.round(3).to_string())


if __name__ == "__main__":
    main()
