"""Minimal regression tests. Run:  pytest -q"""
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from cellpaint import features as F  # noqa: E402
from cellpaint import inference as INF  # noqa: E402
from cellpaint.data import load_main  # noqa: E402
from cellpaint.pipeline import run_warmup  # noqa: E402

RAW = ROOT / "data" / "raw" / "main-task"


@pytest.fixture(scope="module")
def warmup():
    return run_warmup(load_main(RAW / "CP_4T1summary_by_well_raw_data_main_task.csv",
                                RAW / "CP_4T1_main_task_plate_map.xlsx"))


def test_shapes(warmup):
    assert warmup.plate.X.shape == (52, 238)
    assert warmup.profiles.shape == (13, warmup.selection.n_kept)
    assert 100 <= warmup.selection.n_kept <= 120


def test_dmso_is_100_percent(warmup):
    assert warmup.counts.loc["DMSO", "pct_dmso"] == pytest.approx(100.0)


def test_no_correlated_pair_left(warmup):
    C = np.abs(np.corrcoef(warmup.plate.X[warmup.selection.kept].to_numpy(), rowvar=False))
    np.fill_diagonal(C, 0)
    assert C.max() <= 0.95


def test_zscore_of_controls(warmup):
    zc = warmup.Z[warmup.plate.control_mask]
    assert np.allclose(zc.mean(), 0) and np.allclose(zc.std(ddof=1), 1)


def test_bh_fdr_monotone():
    q = INF.bh_fdr(np.array([0.01, 0.04, 0.03, 0.5]))
    assert q.tolist() == pytest.approx([0.04, 0.0533333, 0.0533333, 0.5], rel=1e-4)


def test_zero_variance_filter_works():
    import pandas as pd
    X = pd.DataFrame({"a": [1.0, 1, 1, 1, 1, 1, 1, 1], "b": [1.0, 2, 3, 4, 5, 6, 7, 8.5],
                      "c": [2.0, 4, 6, 8, 10, 12, 14, 17]})
    ctrl = np.array([True] * 4 + [False] * 4)
    sel = F.select_features(X, ctrl)
    assert sel.report.loc["a", "reason"] == "a_zero_variance"
    assert sel.report.loc["c", "reason"] == "c_correlated" or sel.report.loc["b", "reason"] == "c_correlated"
