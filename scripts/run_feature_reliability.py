"""Per-feature reliability and comparison of the mean / median / |median| tables."""
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / "src"))
import pandas as pd  # noqa: E402
from cellpaint.data import load_main, CONDITION_ORDER, LETTER_OF, COMPOUNDS  # noqa: E402
from cellpaint.pipeline import run_warmup  # noqa: E402
from cellpaint.reliability import feature_reliability, variant_comparison, dose_dependent_features  # noqa: E402

RAW = ROOT / "data" / "raw" / "main-task"; OUT = ROOT / "results"
plate = load_main(RAW / "CP_4T1summary_by_well_raw_data_main_task.csv", RAW / "CP_4T1_main_task_plate_map.xlsx")
w = run_warmup(plate)
order = [c for c in CONDITION_ORDER if c != "DMSO"]
d = feature_reliability(w.Z, plate.meta, order, LETTER_OF)
d.round(4).to_csv(OUT / "warmup_feature_reliability.csv", index=False)
v = variant_comparison(d); v.round(3).to_csv(OUT / "warmup_variant_comparison.csv")
dd = dose_dependent_features(d, [c for c in COMPOUNDS if c != "DMSO"]); dd.round(3).to_csv(OUT / "warmup_dose_dependent_features.csv", index=False)
pd.set_option("display.width", 250, "display.max_columns", 30)
print(v.round(2).to_string()); print(dd.groupby("compound").size())
