"""Per-feature effect by group letter (warm-up steps 4-5). Writes results/warmup_effect_per_feature*.csv."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np
import pandas as pd  # noqa: E402
from cellpaint.data import load_main, CONDITION_ORDER, LETTER_OF  # noqa: E402
from cellpaint.pipeline import run_warmup  # noqa: E402
from cellpaint.profiles import feature_effect_by_group, channel_by_group
from cellpaint.features import annotate_features  # noqa: E402

RAW = ROOT / "data" / "raw" / "main-task"
OUT = ROOT / "results"


def build(w):
    order = [c for c in CONDITION_ORDER if c != "DMSO"]
    r = feature_effect_by_group(w.Z, w.plate.meta, order)
    L = {c: LETTER_OF[c] for c in order}
    med, mean, ab = (r[k].rename(columns=L) for k in ("median_z", "mean_z", "effect_abs_median_z"))
    summ = pd.DataFrame({
        "condition": [c for c in order],
        "effect_strength_median": np.sqrt((med ** 2).mean()).values,   # task step 5 (median profile)
        "effect_strength_mean": np.sqrt((mean ** 2).mean()).values,    # same, replicates averaged
        "mean_abs_median_z": ab.mean().values,
        "max_abs_median_z": ab.max().values,
        "top_feature": [ab[l].idxmax() for l in med.columns],
    }, index=med.columns)
    summ.index.name = "letter"
    return med, mean, ab, summ


def main():
    plate = load_main(RAW / "CP_4T1summary_by_well_raw_data_main_task.csv", RAW / "CP_4T1_main_task_plate_map.xlsx")
    w = run_warmup(plate)
    med, mean, ab, summ = build(w)
    med.round(5).to_csv(OUT / "warmup_effect_per_feature_median_z.csv", index_label="feature")
    mean.round(5).to_csv(OUT / "warmup_effect_per_feature_mean_z.csv", index_label="feature")
    ab.round(5).to_csv(OUT / "warmup_effect_per_feature_abs.csv", index_label="feature")
    summ.round(4).to_csv(OUT / "warmup_effect_by_letter.csv")
    chan = channel_by_group(med, annotate_features(list(med.index))["channel"])
    for k, d in chan.items():
        d.round(4).to_csv(OUT / f"warmup_channel_by_letter_{k}.csv", index_label="channel")
    print(chan["rms_z"].round(2).to_string())
    print(summ.round(3).to_string())
    chk = (w.table.set_index("letter")["effect_strength"].drop("B") - summ["effect_strength_median"]).abs().max()
    print("max |diff| vs pipeline effect_strength:", chk)


if __name__ == "__main__":
    main()
