"""Bonus block: compound X on MDA-MB-231 (19 features, 3 concentrations x 3 wells, 11 DMSO wells).

The warm-up reproducibility criterion (steps 5-6) is NOT applied here, as the task says: with 19 features and the
effect concentrated in a few of them, profile correlation is meaningless. Everything is done per feature.
"""
from __future__ import annotations

from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

DOSES = ["EC20", "EC50", "EC80"]                 # EC80 is the highest concentration in this set
DOSE_RANK = {"DMSO": 0, "EC20": 1, "EC50": 2, "EC80": 3}
WELLS = {"EC80": ["I15", "J15", "K15"], "EC50": ["I16", "J16", "K16"], "EC20": ["I17", "J17", "K17"]}
DMSO_WELLS = ["H14", "H15", "H16", "H17", "I14", "J14", "K14", "L14", "L15", "L16", "L17"]
COUNT = "Nuclei Nuclei Count wv1"
META = ["Row", "Column", "WELL LABEL", "Z", "T", "Plate ID", "well"]
DNA_CH, CELL_CH = "wv1", "wv5"


def read_layout(plate_map: Path) -> dict[str, str]:
    """Decode the plate map colours (theme colour + tint) into {well: label}; the legend gives the key."""
    import openpyxl
    ws = openpyxl.load_workbook(plate_map).active

    def key(c):
        f = c.fill
        if not f or not f.fill_type:
            return None
        col = f.fgColor
        return (col.theme if col.type == "theme" else col.rgb, round(col.tint, 2))

    legend = {}
    for row in ws.iter_rows():
        for c in row:
            if isinstance(c.value, str) and c.column > 4:
                left = ws.cell(row=c.row, column=c.column - 1)
                if c.value.startswith("Compound X"):
                    legend[key(left)] = c.value.replace("Compound X ", "")
                elif c.value.startswith("DMSO"):
                    legend[key(left)] = "DMSO"
                elif c.value.startswith("ignore"):
                    legend[key(left)] = "ignore"
    hdr = next(r for r in range(1, 8) if ws.cell(row=r, column=3).value == 1)       # row with column numbers 1, 2, ...
    first_row = next(r for r in range(hdr + 1, hdr + 4) if ws.cell(row=r, column=2).value == "A")
    out = {}
    for i, L in enumerate("ABCDEFGHIJKLMNO"):
        for n in range(1, 21):
            c = ws.cell(row=first_row + i, column=n + 2)
            out[f"{L}{n}"] = legend.get(key(c), "?")
    return out


def load_bonus(csv: Path, plate_map: Path) -> tuple[pd.DataFrame, list[str]]:
    d = pd.read_csv(csv)
    d["well"] = d["Row"] + d["Column"].astype(str)
    layout = read_layout(plate_map)
    feats = [c for c in d.columns if c not in META]
    cond = {w: "DMSO" for w in DMSO_WELLS}
    for dose, ws_ in WELLS.items():
        cond.update({w: dose for w in ws_})
    # cross-check the task text against the plate-map colours (DMSO wells and the 3 x 3 block)
    for w, c in cond.items():
        assert layout[w] == c, f"plate map disagrees with the task text at {w}: {layout[w]} vs {c}"
    d = d[d["well"].isin(cond)].copy()
    d["condition"] = d["well"].map(cond)
    d["dose_rank"] = d["condition"].map(DOSE_RANK)
    return d.set_index("well"), feats


def derived(d: pd.DataFrame) -> pd.DataFrame:
    """Ratios built from the 19 features (not extra measurements). Used for interpretation, not for the main test."""
    x = pd.DataFrame(index=d.index)
    x["DNA total, area x mean intensity (if 'Intensity' is a mean)"] = d["Nuclei Area wv1"] * d["Nuclei Intensity wv1"]
    x["Nuclear fraction of cell area"] = d["Nuclei Area wv1"] / d["Cells Area wv5"]
    x["Cytoplasm area (cell - nucleus)"] = d["Cells Area wv5"] - d["Nuclei Area wv1"]
    x["Fraction of cells with wv4 organelles"] = d["Organelles Cells with Org wv4"] / d[COUNT]
    x["Fraction of cells with wv3 organelles (1)"] = d["Organelles 1 Cells with Org wv3"] / d[COUNT]
    x["Total wv4 organelle area per cell"] = d["Organelles Org per Cell wv4"] * d["Organelles Area wv4"]
    x["Total wv3 organelle (1) area per cell"] = d["Organelles 1 Org per Cell wv3"] * d["Organelles 1 Area wv3"]
    return x


def bh(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, float); n = len(p); o = np.argsort(p)
    q = p[o] * n / (np.arange(n) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n); out[o] = np.clip(q, 0, 1)
    return out


def exact_perm_p(treated: np.ndarray, control: np.ndarray) -> float:
    """Exact two-sided permutation test on the difference of means: all C(n_t + n_c, n_t) relabellings.

    p = min(1, 2 * min(P[stat >= obs], P[stat <= obs])). With 3 vs 11 wells the smallest possible p is 2/364 = 0.0055.
    """
    x = np.r_[treated, control]; n = len(x); k = len(treated); tot = x.sum()
    obs = treated.mean() - control.mean()
    hi = lo = cnt = 0
    for idx in combinations(range(n), k):
        s = x[list(idx)].sum(); st = s / k - (tot - s) / (n - k)
        hi += st >= obs - 1e-9 * abs(obs) - 1e-12; lo += st <= obs + 1e-9 * abs(obs) + 1e-12; cnt += 1
    return min(1.0, 2 * min(hi, lo) / cnt)


def profile(d: pd.DataFrame, cols: list[str]) -> pd.DataFrame:
    """Long table: per feature and concentration, mean, % of DMSO, z vs DMSO (sd of 11 wells), Hedges g, exact permutation p."""
    ctrl = d[d["condition"] == "DMSO"][cols]
    rows = []
    for dose in DOSES:
        t = d[d["condition"] == dose][cols]
        for f in cols:
            sd = ctrl[f].std(ddof=1)
            sp = np.sqrt(((len(t) - 1) * t[f].var(ddof=1) + (len(ctrl) - 1) * sd ** 2) / (len(t) + len(ctrl) - 2))
            g = (t[f].mean() - ctrl[f].mean()) / sp * (1 - 3 / (4 * (len(t) + len(ctrl)) - 9)) if sp > 0 else 0.0
            rows.append({"feature": f, "dose": dose, "dmso_mean": ctrl[f].mean(), "dmso_cv_pct": 100 * sd / ctrl[f].mean(),
                         "mean": t[f].mean(), "pct_of_dmso": 100 * t[f].mean() / ctrl[f].mean(),
                         "z_vs_dmso": (t[f].mean() - ctrl[f].mean()) / sd, "hedges_g": g,
                         "p_perm": exact_perm_p(t[f].values, ctrl[f].values)})
    r = pd.DataFrame(rows)
    r["q_bh"] = r.groupby("dose")["p_perm"].transform(lambda x: pd.Series(bh(x.values), index=x.index))   # BH within each concentration
    return r


def trend_test(d: pd.DataFrame, cols: list[str], n_perm: int = 20000, seed: int = 1) -> pd.DataFrame:
    """Dose trend over all 20 wells (DMSO = 0, EC20 = 1, EC50 = 2, EC80 = 3): Spearman rho, permutation p."""
    from scipy.stats import rankdata
    rng = np.random.default_rng(seed)
    dose = d["dose_rank"].values.astype(float); rd = rankdata(dose)
    out = []
    for f in cols:
        rx = rankdata(d[f].values)
        obs = np.corrcoef(rx, rd)[0, 1]
        null = np.array([np.corrcoef(rx, rng.permutation(rd))[0, 1] for _ in range(n_perm)])
        out.append({"feature": f, "spearman_vs_dose": obs, "p_trend": (np.abs(null) >= abs(obs) - 1e-12).mean()})
    r = pd.DataFrame(out); r["q_trend"] = bh(r["p_trend"].values)
    return r


def density_adjusted(d: pd.DataFrame, cols: list[str]) -> pd.DataFrame:
    """Does the shift survive when the (lower) cell density of treated wells is taken into account?

    Slope of each feature versus cell count is estimated in the DMSO wells only; treated wells are then moved to the
    mean DMSO density. Treated counts (about 1900-2650) lie inside or just under the DMSO range (2160-2751).
    """
    ctrl = d[d["condition"] == "DMSO"]; c0 = ctrl[COUNT].mean(); rows = []
    for f in cols:
        if f == COUNT:
            continue
        b, a = np.polyfit(ctrl[COUNT], ctrl[f], 1)
        res_sd = np.std(ctrl[f] - (a + b * ctrl[COUNT]), ddof=2)
        r_in_dmso = np.corrcoef(ctrl[COUNT], ctrl[f])[0, 1]
        for dose in DOSES:
            t = d[d["condition"] == dose]
            adj = t[f] - b * (t[COUNT] - c0)
            rows.append({"feature": f, "dose": dose, "r_with_count_in_DMSO": r_in_dmso, "slope_per_100_cells": 100 * b,
                         "raw_z": (t[f].mean() - ctrl[f].mean()) / ctrl[f].std(ddof=1),
                         "density_adjusted_z": (adj.mean() - ctrl[f].mean()) / res_sd if res_sd > 0 else np.nan,
                         "pct_of_shift_explained_by_density": 100 * (b * (t[COUNT].mean() - c0)) / (t[f].mean() - ctrl[f].mean())
                         if t[f].mean() != ctrl[f].mean() else np.nan})
    return pd.DataFrame(rows)
