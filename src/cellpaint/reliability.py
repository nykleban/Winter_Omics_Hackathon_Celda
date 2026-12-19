"""Feature-level reliability: which per-feature effects can be trusted, and which of mean / median / |median| to use."""
from __future__ import annotations

import numpy as np
import pandas as pd

MIN_Z = 3.0          # a feature counts as a strong effect if |median z| >= 3
MIN_SNR = 2.0        # |median z| / sd between the 4 replicate wells
MAX_GAP = 0.5        # |mean - median| / |median|: mean and median must agree within 50 %


def feature_reliability(Z: pd.DataFrame, meta: pd.DataFrame, order: list[str], letter_of: dict[str, str]) -> pd.DataFrame:
    """Long table (group x feature) with median, mean, |median|, replicate sd and consistency checks.

    n_same_sign : how many of the 4 wells have the same sign as the median (4 = all replicates agree on direction)
    snr         : |median z| / replicate sd
    gap_rel     : |mean - median| / |median|, large when one well drags the mean (outlier well)
    reliable    : strong (|median| >= MIN_Z) AND 4/4 same sign AND snr >= MIN_SNR AND gap_rel <= MAX_GAP
    """
    out = []
    for c in order:
        z = Z[(meta["condition"] == c).values]
        med, mean, sd = z.median(), z.mean(), z.std(ddof=1)
        out.append(pd.DataFrame({
            "letter": letter_of[c], "condition": c, "feature": z.columns,
            "median_z": med.values, "mean_z": mean.values, "abs_median_z": med.abs().values,
            "sd_rep": sd.values, "n_same_sign": (np.sign(z) == np.sign(med)).sum().values,
            "max_abs_well": z.abs().max().values}))
    d = pd.concat(out, ignore_index=True)
    d["snr"] = d["abs_median_z"] / d["sd_rep"].clip(lower=1e-9)
    d["gap_rel"] = (d["mean_z"] - d["median_z"]).abs() / d["abs_median_z"].clip(lower=1e-9)
    d["sign_flip_mean_vs_median"] = np.sign(d["mean_z"]) != np.sign(d["median_z"])
    d["reliable"] = (d["abs_median_z"] >= MIN_Z) & (d["n_same_sign"] == 4) & (d["snr"] >= MIN_SNR) & (d["gap_rel"] <= MAX_GAP)
    return d


def variant_comparison(d: pd.DataFrame, k: int = 10) -> pd.DataFrame:
    """Per group: how much do the three versions of the table (mean, median, |median|) agree on which features matter."""
    rows = []
    for l, g in d.groupby("letter", sort=False):
        top_med = set(g.nlargest(k, "abs_median_z")["feature"])
        top_mean = set(g.assign(a=g["mean_z"].abs()).nlargest(k, "a")["feature"])
        rows.append({"letter": l, "condition": g["condition"].iloc[0],
                     "spearman_|mean|_vs_|median|": g["mean_z"].abs().corr(g["abs_median_z"], method="spearman"),
                     f"top{k}_overlap_mean_vs_median": len(top_med & top_mean) / k,
                     "sign_flips_mean_vs_median": int(g["sign_flip_mean_vs_median"].sum()),
                     "outlier_driven_mean (gap>50 %, |med|>=3)": int(((g["gap_rel"] > MAX_GAP) & (g["abs_median_z"] >= MIN_Z)).sum()),
                     "strong_features (|med|>=3)": int((g["abs_median_z"] >= MIN_Z).sum()),
                     "reliable_features": int(g["reliable"].sum()),
                     "4_of_4_same_sign (all 106)": int((g["n_same_sign"] == 4).sum())})
    return pd.DataFrame(rows).set_index("letter")


def dose_dependent_features(d: pd.DataFrame, compounds: list[str]) -> pd.DataFrame:
    """Features whose median z keeps its sign and grows in |z| from EC20 to EC50 to EC90 for a compound."""
    rows = []
    for comp in compounds:
        g = {dose: d[d["condition"] == f"{comp} {dose}"].set_index("feature") for dose in ("EC20", "EC50", "EC90")}
        a20, a50, a90 = (g[x]["median_z"] for x in ("EC20", "EC50", "EC90"))
        ok = (np.sign(a20) == np.sign(a50)) & (np.sign(a50) == np.sign(a90)) & (a20.abs() < a50.abs()) & (a50.abs() < a90.abs())
        t = pd.DataFrame({"compound": comp, "z_EC20": a20, "z_EC50": a50, "z_EC90": a90,
                          "reliable_EC90": g["EC90"]["reliable"], "reliable_EC50": g["EC50"]["reliable"]})[ok]
        rows.append(t.reset_index().rename(columns={"index": "feature"}))
    return pd.concat(rows, ignore_index=True)
