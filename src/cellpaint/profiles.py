"""Warm-up steps 1, 4, 5, 6: cell counts, condition profiles, effect strength, reproducibility."""
from __future__ import annotations

from itertools import combinations

import numpy as np
import pandas as pd

from .data import CONTROL


def cell_count_table(meta: pd.DataFrame, X: pd.DataFrame, count_col: str, order: list[str]) -> pd.DataFrame:
    """Step 1. mean, CV (sd with ddof=1 over the 4 wells) and % of the DMSO mean, per condition."""
    n = X[count_col]
    g = n.groupby(meta["condition"])
    out = pd.DataFrame({
        "n_wells": g.size(),
        "mean_cells": g.mean(),
        "sd_cells": g.std(ddof=1),
    })
    out["cv_cells_pct"] = out["sd_cells"] / out["mean_cells"] * 100.0
    out["pct_dmso"] = out["mean_cells"] / out.loc[CONTROL, "mean_cells"] * 100.0
    return out.loc[order]


def condition_profiles(Z: pd.DataFrame, meta: pd.DataFrame, order: list[str]) -> pd.DataFrame:
    """Step 4. Median z over the replicate wells, per feature."""
    return Z.groupby(meta["condition"]).median().loc[order]


def effect_strength(profiles: pd.DataFrame) -> pd.Series:
    """Step 5. sqrt(mean(z^2)) of the condition profile over all selected features."""
    return np.sqrt((profiles ** 2).mean(axis=1))


def replicate_reproducibility(Z: pd.DataFrame, meta: pd.DataFrame, order: list[str]) -> pd.DataFrame:
    """Step 6. Pairwise Pearson r between the z-profiles of the replicate wells; median of the 6 pairs."""
    rows = {}
    for cond in order:
        wells = Z.index[meta["condition"] == cond]
        r = [np.corrcoef(Z.loc[a], Z.loc[b])[0, 1] for a, b in combinations(wells, 2)]
        rows[cond] = {"reproducibility": float(np.median(r)), "repro_min": float(np.min(r)),
                      "repro_max": float(np.max(r)), "n_pairs": len(r)}
    return pd.DataFrame(rows).T


def rank_spearman(a: pd.Series, b: pd.Series) -> float:
    return float(a.rank().corr(b.rank()))


def feature_effect_by_group(Z: pd.DataFrame, meta: pd.DataFrame, order: list[str]) -> dict[str, pd.DataFrame]:
    """Per-feature view of warm-up steps 4-5, one column per group (plate row letter).

    From the task text:
      step 3  z_{w,i}   = (x_{w,i} - mean_DMSO,i) / sd_DMSO,i                      (per feature i, per well w)
      step 4  p_{g,i}   = median over the 4 replicate wells of group g of z_{w,i}   ("Медіана z-score по чотирьох реплікатах")
      step 5  effect_g  = sqrt( (1/N) * sum_i p_{g,i}^2 )                          ("Корінь із середнього квадрата z-score профілю по всіх ознаках")
    A single feature's contribution is e_{g,i} = sqrt(p_{g,i}^2) = |p_{g,i}|, so effect_g is the RMS of e_{g,.}.

    Section 02 of the task also calls the profile 'усереднений по реплікатах' (averaged), while step 4 says median.
    Both are returned; 'median' is the primary (step 4 is the explicit instruction).
    """
    g = Z.groupby(meta["condition"])
    med = g.median().loc[order]
    mean = g.mean().loc[order]
    out = {
        "median_z": med.T,                      # features x groups
        "mean_z": mean.T,
        "effect_abs_median_z": med.abs().T,     # e_{g,i} = |p_{g,i}|
    }
    return out


CHANNEL_NAME = {"wv1": "DNA", "wv2": "ER", "wv3": "RNA", "wv4": "AGP", "wv5": "Mito"}


def channel_by_group(med: pd.DataFrame, channel_of: pd.Series) -> dict[str, pd.DataFrame]:
    """Aggregate the per-feature median-z table (features x letters) over the features of each channel.

    rms      = sqrt(mean p^2)   : same formula as effect_strength, restricted to the features of one channel
    mean_abs = mean |p|         : average size of the shift
    mean_z   = mean p           : average signed shift (up/down), cancels when features move in both directions
    """
    ch = channel_of.reindex(med.index)
    rms = (med ** 2).groupby(ch).mean() ** 0.5
    mabs = med.abs().groupby(ch).mean()
    msig = med.groupby(ch).mean()
    n = ch.value_counts().sort_index()
    out = {"rms_z": rms, "mean_abs_z": mabs, "mean_signed_z": msig}
    for k, d in out.items():
        d.index = [f"{c} ({CHANNEL_NAME[c]}, n={n[c]})" for c in d.index]
    return out
