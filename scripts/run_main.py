"""Main problem. Runs the warm-up, then every analysis of the main task; writes results/ and results/figures/."""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import json  # noqa: E402

import pandas as pd  # noqa: E402

from cellpaint import plots  # noqa: E402
from cellpaint.analysis import N_PERM, run_main  # noqa: E402
from cellpaint.data import CONDITION_ORDER_BY_DOSE, load_main  # noqa: E402
from cellpaint.pipeline import run_warmup  # noqa: E402

RAW = ROOT / "data" / "raw" / "main-task"
OUT = ROOT / "results"


def main() -> None:
    OUT.mkdir(exist_ok=True)
    plate = load_main(RAW / "CP_4T1summary_by_well_raw_data_main_task.csv",
                      RAW / "CP_4T1_main_task_plate_map.xlsx")
    w = run_warmup(plate)
    m = run_main(w, n_perm=N_PERM)

    # ---- the file that is handed in: one row per condition, metrics first, then the z-profile ----
    c = m.cond
    cols = {
        "compound": "compound", "dose": "dose", "n_wells": "n_wells", "mean_cells": "mean_cells",
        "cv_cells_pct": "cv_cells_pct", "pct_dmso": "pct_dmso",
        "effect_strength": "effect_strength_rms_z", "median_abs_z": "median_abs_z", "maha": "mahalanobis",
        "p_rms": "perm_p_rms", "q_rms": "perm_q_rms", "p_maha": "perm_p_mahalanobis", "q_maha": "perm_q_mahalanobis",
        "rms_morph": "rms_z_morphology_only", "maha_morph": "mahalanobis_morphology_only",
        "reproducibility": "reproducibility", "repro_min": "repro_min", "signal": "signal", "flag": "flag",
    }
    head = c[list(cols)].rename(columns=cols).loc[CONDITION_ORDER_BY_DOSE]
    profiles_main = head.join(m.profiles.loc[CONDITION_ORDER_BY_DOSE].add_prefix("z|"))
    profiles_main.round(5).to_csv(OUT / "profiles_main.csv", index_label="condition")

    m.cond.round(5).to_csv(OUT / "main_condition_metrics.csv", index_label="condition")
    m.dose.round(4).to_csv(OUT / "main_dose_response.csv", index=False)
    m.dose_similarity.round(4).to_csv(OUT / "main_dose_profile_similarity.csv", index=False)
    m.top.round(3).to_csv(OUT / "main_top_features.csv", index=False)
    for k, v in m.blocks.items():
        v.round(3).to_csv(OUT / f"main_blocks_abs_z_by_{k}.csv", index_label="condition")
    for k, v in m.blocks_signed.items():
        v.round(3).to_csv(OUT / f"main_blocks_signed_z_by_{k}.csv", index_label="condition")
    m.sim_pearson_asinh.round(4).to_csv(OUT / "main_profile_similarity_pearson_asinh.csv", index_label="condition")
    m.sim_pearson.round(4).to_csv(OUT / "main_profile_similarity_pearson_z.csv", index_label="condition")
    m.overlap.round(3).to_csv(OUT / "main_top15_feature_overlap.csv", index_label="condition")
    m.discrimination.round(4).to_csv(OUT / "main_discrimination.csv", index=False)
    m.sensitivity.round(4).to_csv(OUT / "main_sensitivity_normalisation.csv", index=False)
    m.sensitivity_dose.round(4).to_csv(OUT / "main_sensitivity_dose_monotonicity.csv", index=False)
    m.density.round(4).to_csv(OUT / "main_feature_vs_cell_count.csv", index_label="feature")
    m.wells.round(4).to_csv(OUT / "main_wells.csv", index_label="well")
    scores = plots.make_all(w, m, OUT / "figures")
    scores.round(4).to_csv(OUT / "main_pca_scores_wells.csv", index_label="well")
    (OUT / "main_notes.json").write_text(json.dumps(m.notes, indent=2, default=float), encoding="utf-8")

    pd.set_option("display.width", 220, "display.max_columns", 40)
    print("\n".join(w.checks))
    print(f"\nfeatures kept: {w.selection.n_kept}; morphology-only subset: {m.notes['n_morph_only_features']}")
    print(profiles_main.iloc[:, :14].round(3).to_string())
    print(m.discrimination.round(3).to_string())
    print(json.dumps(m.notes, indent=1, default=float))


if __name__ == "__main__":
    main()
