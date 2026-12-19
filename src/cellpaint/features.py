"""Feature selection (warm-up step 2), normalisation (step 3) and feature annotation."""
from __future__ import annotations

import re
from dataclasses import dataclass

import numpy as np
import pandas as pd

# ----------------------------------------------------------------------------- annotation
CHANNELS = {
    "wv1": "DNA", "wv2": "ER", "wv3": "RNA", "wv4": "AGP", "wv5": "Mito",
}
_NAME_RE = re.compile(r"^(Nuclei|Cells|Organelles)\s+(.*?)\s+(wv\d)$")

_TEXTURE = {"Energy", "Entropy", "Grey Level Non uniformity", "High Grey Level Run Emphasis",
            "Low Grey Level Run Emphasis", "Run Length Non uniformity"}
_MORPH = {"Area", "Total Area", "Form Factor", "Elongation", "Compactness", "Chord Ratio",
          "Gyration Radius", "Displacement", "Diameter", "Perimeter", "Major Axis", "Minor Axis",
          "Nuc/Cell Area"}
_COUNT = {"Nuclei Count", "Cell Count", "Cells with Org", "Org per Cell", "Neighbor Count", "Spacing"}
_POSITION = {"cg X", "cg Y", "Major Axis Angle"}
_DISTRIBUTION = {"Skewness", "Kurtosis", "Intensity Spreading"}
_BACKGROUND = {"Global Bckg Intensity", "Bckg Intensity", "Intensity/Global Bckg",
               "Cyto Intensity/Global Bckg"}


def feature_class(measure: str) -> str:
    """texture | morphology | count_density | position | background | intensity_distribution | intensity"""
    if measure in _TEXTURE:
        return "texture"
    if measure in _MORPH:
        return "morphology"
    if measure in _COUNT:
        return "count_density"
    if measure in _POSITION:
        return "position"
    if measure in _BACKGROUND:
        return "background"
    if measure in _DISTRIBUTION or measure.startswith("Intensity CV") or measure.startswith("Intensity SD"):
        return "intensity_distribution"
    return "intensity"


def annotate_features(names: list[str]) -> pd.DataFrame:
    rows = []
    for n in names:
        m = _NAME_RE.match(n)
        if not m:
            raise ValueError(f"cannot parse feature name: {n!r}")
        obj, measure, wv = m.groups()
        rows.append({"feature": n, "object": obj, "measure": measure, "channel": wv,
                     "structure": CHANNELS[wv], "class": feature_class(measure),
                     "block": f"{obj} {CHANNELS[wv]}"})
    return pd.DataFrame(rows).set_index("feature")


# ----------------------------------------------------------------------------- selection
@dataclass
class Selection:
    kept: list[str]
    report: pd.DataFrame      # one row per input feature: status, reason, partner, |r|

    @property
    def n_kept(self) -> int:
        return len(self.kept)


def _cv_pct(x: np.ndarray) -> np.ndarray:
    mean = np.abs(x.mean(axis=0))
    sd = x.std(axis=0, ddof=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        cv = np.where(mean > 0, sd / mean * 100.0, np.where(sd > 0, np.inf, 0.0))
    return cv


def prune_correlated(X: pd.DataFrame, threshold: float = 0.95) -> tuple[list[str], dict[str, tuple[str, float]]]:
    """Drop features until no pair has |r| > threshold.

    Rule (as in pycytominer / Arevalo et al. 2024): take the most correlated remaining pair and
    drop the member with the larger mean |r| to all other remaining features. This does not depend
    on column order, and it removes the more redundant member of a pair. Ties go to the column
    that comes later in the file. Returns kept names and {dropped: (partner, |r|)}.
    """
    names = list(X.columns)
    C = np.abs(np.corrcoef(X.to_numpy(), rowvar=False))
    np.fill_diagonal(C, 0.0)
    alive = np.ones(len(names), bool)
    dropped: dict[str, tuple[str, float]] = {}
    while True:
        sub = np.where(alive[:, None] & alive[None, :], C, 0.0)
        i, j = np.unravel_index(np.argmax(sub), sub.shape)
        if sub[i, j] <= threshold:
            break
        mean_i = sub[i][alive].sum() / (alive.sum() - 1)
        mean_j = sub[j][alive].sum() / (alive.sum() - 1)
        drop, keep = (i, j) if (mean_i > mean_j or (mean_i == mean_j and i > j)) else (j, i)
        alive[drop] = False
        dropped[names[drop]] = (names[keep], float(sub[i, j]))
    return [n for n, a in zip(names, alive) if a], dropped


def prune_correlated_by_order(X: pd.DataFrame, threshold: float = 0.95) -> list[str]:
    """Simpler alternative used only as a sensitivity check: first-come-first-kept in column order."""
    C = np.abs(np.corrcoef(X.to_numpy(), rowvar=False))
    kept: list[int] = []
    for i in range(C.shape[0]):
        if all(C[i, j] <= threshold for j in kept):
            kept.append(i)
    return [X.columns[i] for i in kept]


def select_features(X: pd.DataFrame, control_mask: np.ndarray, min_cv_pct: float = 0.1,
                    corr_threshold: float = 0.95) -> Selection:
    """The three sequential column filters of warm-up step 2. One list for all wells."""
    rep = pd.DataFrame(index=X.columns)
    rep["status"] = "kept"
    rep["reason"] = ""
    rep["partner"] = ""
    rep["abs_r"] = np.nan

    var = X.var(axis=0, ddof=1).to_numpy()
    rep["variance_all"] = var
    rep["cv_dmso_pct"] = _cv_pct(X.to_numpy()[control_mask])
    # a) zero variance over all wells
    zero = var == 0
    rep.loc[zero, ["status", "reason"]] = ["dropped", "a_zero_variance"]
    # b) CV over the DMSO wells: 0 or < min_cv_pct
    low = (~zero) & (rep["cv_dmso_pct"].to_numpy() < min_cv_pct)
    rep.loc[low, ["status", "reason"]] = ["dropped", "b_dmso_cv_below_threshold"]
    # c) redundancy
    alive = rep.index[rep["status"] == "kept"]
    kept, dropped = prune_correlated(X[alive], corr_threshold)
    for f, (partner, r) in dropped.items():
        rep.loc[f, ["status", "reason", "partner", "abs_r"]] = ["dropped", "c_correlated", partner, r]
    return Selection(kept=kept, report=rep)


# ----------------------------------------------------------------------------- normalisation
def zscore(X: pd.DataFrame, control_mask: np.ndarray, method: str = "mean_sd",
           cv_floor_pct: float = 0.0) -> pd.DataFrame:
    """z-score of every well relative to the control wells, per feature.

    mean_sd    (x - mean_DMSO) / sd_DMSO, sd with ddof=1.  The task's definition; used in warm-up.
    median_mad (x - median_DMSO) / (1.4826 * MAD_DMSO).     Robust variant, sensitivity analysis.
    plate      (x - mean_DMSO) / sd_all over all 52 wells.  Centred on the control, scaled by the
                                                            plate-wide spread, so it does not rely on the
                                                            very noisy 4-well control sd.

    cv_floor_pct (mean_sd only): sd is raised to at least cv_floor_pct % of |mean_DMSO|. With four
    control wells in one row, a feature can have a DMSO CV of 0.1-2 % by chance (or because
    row-to-row technical variation is simply not sampled), and any small shift then becomes z = 30-80.
    The floor is a sensitivity analysis, not part of the warm-up definition.
    """
    A = X.to_numpy()
    if method == "mean_sd":
        c = A[control_mask]
        centre, scale = c.mean(axis=0), c.std(axis=0, ddof=1)
        if cv_floor_pct > 0:
            scale = np.maximum(scale, cv_floor_pct / 100.0 * np.abs(centre))
    elif method == "median_mad":
        c = A[control_mask]
        centre = np.median(c, axis=0)
        scale = 1.4826 * np.median(np.abs(c - centre), axis=0)
    elif method == "plate":
        centre, scale = A[control_mask].mean(axis=0), A.std(axis=0, ddof=1)
    else:
        raise ValueError(method)
    if not (scale > 0).all():
        bad = list(X.columns[~(scale > 0)])
        raise ValueError(f"zero spread under '{method}' for: {bad[:5]}")
    return pd.DataFrame((A - centre) / scale, index=X.index, columns=X.columns)
