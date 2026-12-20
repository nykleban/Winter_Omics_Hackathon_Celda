"""One command to reproduce everything: python scripts/run_all.py

Runs every analysis step in the right order (each writes into results/) and, at the end, the tests.
Needs the input files in data/raw/ (see README). Takes a few minutes, most of it permutation tests.

Options:
  --skip-tests       do not run pytest at the end
  --with-reference   also run the optional LINCS check of the bonus (needs internet, ~58 MB)
"""
from __future__ import annotations

import argparse
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW_FILES = [
    "data/raw/main-task/CP_4T1summary_by_well_raw_data_main_task.csv",
    "data/raw/main-task/CP_4T1_main_task_plate_map.xlsx",
    "data/raw/bonus-task/CP_MDA_MB_231_summary_by_well_bonus_task.csv",
    "data/raw/bonus-task/CP-MDA-MB_231_plate_map.xlsx",
]
STEPS = [
    ("warm-up (steps 1-6)", "scripts/run_warmup.py"),
    ("effect per feature and channel", "scripts/run_warmup_effect.py"),
    ("feature reliability", "scripts/run_feature_reliability.py"),
    ("main problem", "scripts/run_main.py"),
    ("bonus block", "scripts/run_bonus.py"),
]
OPTIONAL_STEPS = [
    ("download LINCS reference", "scripts/run_bonus_reference.py"),
    ("small classifier on LINCS", "scripts/run_bonus_classifier.py"),
    ("piperine vs the Enamine poster", "scripts/run_piperine_vs_poster.py"),
]


def run(title: str, cmd: list[str]) -> None:
    print(f"\n=== {title}: {' '.join(cmd)}", flush=True)
    t0 = time.time()
    if subprocess.run(cmd, cwd=ROOT).returncode != 0:
        sys.exit(f"FAILED: {title}")
    print(f"--- done in {time.time() - t0:.0f} s", flush=True)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--skip-tests", action="store_true")
    ap.add_argument("--with-reference", action="store_true")
    args = ap.parse_args()

    missing = [f for f in RAW_FILES if not (ROOT / f).exists()]
    if missing:
        sys.exit("Input data are missing. Put these files into data/raw/ first (see README):\n  " + "\n  ".join(missing))

    steps = STEPS + (OPTIONAL_STEPS if args.with_reference else [])
    for title, script in steps:
        run(title, [sys.executable, script])
    if not args.skip_tests:
        run("tests", [sys.executable, "-m", "pytest", "-q"])
    print("\nAll done. Tables are in results/, figures in results/figures/.")


if __name__ == "__main__":
    main()
