"""Warm-up: steps 1-6 of the task. Writes results/warmup_*.csv and prints the sanity checks."""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import pandas as pd  # noqa: E402

from cellpaint.data import load_main  # noqa: E402
from cellpaint.features import annotate_features  # noqa: E402
from cellpaint.pipeline import run_warmup  # noqa: E402

RAW = ROOT / "data" / "raw" / "main-task"
OUT = ROOT / "results"


def main() -> None:
    OUT.mkdir(exist_ok=True)
    plate = load_main(RAW / "CP_4T1summary_by_well_raw_data_main_task.csv",
                      RAW / "CP_4T1_main_task_plate_map.xlsx")
    w = run_warmup(plate)

    w.counts.round(3).to_csv(OUT / "warmup_step1_cell_counts.csv", index_label="condition")
    ann = annotate_features(list(plate.X.columns))
    rep = w.selection.report.join(ann)
    rep.to_csv(OUT / "warmup_feature_selection.csv", index_label="feature")
    w.Z.round(5).to_csv(OUT / "z_wells.csv", index_label="well")
    w.profiles.round(5).to_csv(OUT / "z_profiles.csv", index_label="condition")
    w.table.round(4).to_csv(OUT / "warmup_conditions.csv", index_label="condition")

    print("\n".join(w.checks))
    pd.set_option("display.width", 200, "display.max_columns", 30)
    print(f"\nfeatures kept: {w.selection.n_kept} of {len(rep)}")
    print(w.table.round(2).to_string())


if __name__ == "__main__":
    main()
