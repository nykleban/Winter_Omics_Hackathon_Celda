"""Main problem: distances to control, exact permutation tests, dose-response, driver features,
and structure-aware discrimination of compounds (leave-one-replicate-out, leave-one-dose-out)."""
from __future__ import annotations

from itertools import combinations

import numpy as np
import pandas as pd
from sklearn.covariance import LedoitWolf

from .data import CONTROL


# ----------------------------------------------------------------------------- utilities
def bh_fdr(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values."""
    p = np.asarray(p, float)
    order = np.argsort(p)
    ranked = p[order] * len(p) / (np.arange(len(p)) + 1)
    adj = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty_like(adj)
    out[order] = np.minimum(adj, 1.0)
    return out


def pearson_rows(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """Pearson r between every row of A and every row of B."""
    A = A - A.mean(axis=1, keepdims=True)
    B = B - B.mean(axis=1, keepdims=True)
    A /= np.linalg.norm(A, axis=1, keepdims=True)
    B /= np.linalg.norm(B, axis=1, keepdims=True)
    return A @ B.T


def cosine_rows(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    A = A / np.linalg.norm(A, axis=1, keepdims=True)
    B = B / np.linalg.norm(B, axis=1, keepdims=True)
    return A @ B.T


# ----------------------------------------------------------------------------- distance to control
def pooled_precision(Xs: np.ndarray, groups: np.ndarray) -> tuple[np.ndarray, float]:
    """Precision matrix of the replicate (technical) noise.

    Covariance of the residuals after subtracting each condition's mean (13 conditions x 4 wells
    -> 39 degrees of freedom for ~100 features, so the raw estimate is singular) with a
    Ledoit-Wolf shrinkage towards a scaled identity. Rescaled from /n to /(n - g).
    """
    resid = Xs.copy()
    for g in np.unique(groups):
        m = groups == g
        resid[m] -= resid[m].mean(axis=0)
    lw = LedoitWolf(assume_centered=True).fit(resid)
    n, g = Xs.shape[0], len(np.unique(groups))
    cov = lw.covariance_ * n / (n - g)
    return np.linalg.pinv(cov), float(lw.shrinkage_)


def mahalanobis(m1: np.ndarray, m0: np.ndarray, P: np.ndarray) -> float:
    d = m1 - m0
    return float(np.sqrt(max(d @ P @ d, 0.0)))


def _rms_of_median_z(treated: np.ndarray, ctrl: np.ndarray) -> float:
    mu, sd = ctrl.mean(axis=0), ctrl.std(axis=0, ddof=1)
    if (sd == 0).any():
        # 'Max Intensity' features are strongly discretised, so four wells can tie exactly in some
        # permutation splits. Fall back to the spread of all eight wells for that feature/split.
        both = np.vstack([treated, ctrl]).std(axis=0, ddof=1)
        sd = np.where(sd == 0, both, sd)
    z = (treated - mu) / sd
    return float(np.sqrt(np.mean(np.median(z, axis=0) ** 2)))


def permutation_tests(X: pd.DataFrame, meta: pd.DataFrame, conditions: list[str],
                      P: np.ndarray, Xs: np.ndarray) -> pd.DataFrame:
    """Exact label-permutation test of every treated condition against DMSO (4 vs 4 wells).

    All C(8,4) = 70 ways to call four of the eight wells 'treated' are enumerated. For each split
    the full statistic is recomputed, including the z-scoring against the four wells called
    'control' in that split. Two statistics:
      rms    sqrt(mean(median-z^2)), the warm-up effect strength, on the raw selected features
      maha   Mahalanobis distance between the two group means under the replicate-noise
             covariance, on plate-standardised features (fixed precision matrix P)
    p = share of the 70 splits with a statistic >= the observed one (observed split included),
    so the smallest attainable p is 1/70.
    """
    A = X.to_numpy()
    ctrl_idx = np.flatnonzero((meta["condition"] == CONTROL).to_numpy())
    rows = []
    for cond in conditions:
        t_idx = np.flatnonzero((meta["condition"] == cond).to_numpy())
        pool = np.concatenate([t_idx, ctrl_idx])
        rms, maha = [], []
        for comb in combinations(range(8), 4):
            tr = pool[list(comb)]
            ct = pool[[i for i in range(8) if i not in comb]]
            rms.append(_rms_of_median_z(A[tr], A[ct]))
            maha.append(mahalanobis(Xs[tr].mean(axis=0), Xs[ct].mean(axis=0), P))
        rms, maha = np.array(rms), np.array(maha)
        obs_rms = _rms_of_median_z(A[t_idx], A[ctrl_idx])
        obs_maha = mahalanobis(Xs[t_idx].mean(axis=0), Xs[ctrl_idx].mean(axis=0), P)
        rows.append({
            "condition": cond,
            "rms": obs_rms, "rms_null_median": float(np.median(rms)),
            "rms_null_p95": float(np.quantile(rms, 0.95)),
            "p_rms": float(np.mean(rms >= obs_rms - 1e-12)),
            "maha": obs_maha, "maha_null_median": float(np.median(maha)),
            "maha_null_p95": float(np.quantile(maha, 0.95)),
            "p_maha": float(np.mean(maha >= obs_maha - 1e-12)),
        })
    out = pd.DataFrame(rows).set_index("condition")
    out["q_rms"] = bh_fdr(out["p_rms"].to_numpy())
    out["q_maha"] = bh_fdr(out["p_maha"].to_numpy())
    return out


# ----------------------------------------------------------------------------- dose-response
def dose_response_table(cond_table: pd.DataFrame, metrics: list[str]) -> pd.DataFrame:
    """One row per compound x metric: value at EC20/EC50/EC90, monotonicity, Spearman vs dose."""
    rows = []
    for comp, g in cond_table[cond_table["compound"] != CONTROL].groupby("compound", sort=False):
        g = g.sort_values("dose_rank")
        for m in metrics:
            v = g[m].to_numpy()
            inc, dec = bool(np.all(np.diff(v) > 0)), bool(np.all(np.diff(v) < 0))
            rows.append({
                "compound": comp, "metric": m,
                "EC20": v[0], "EC50": v[1], "EC90": v[2],
                "monotonic": "increasing" if inc else "decreasing" if dec else "NOT monotonic",
                "spearman_vs_dose": float(pd.Series(v).rank().corr(pd.Series([1, 2, 3.0]))),
            })
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------- drivers
def top_features(profiles: pd.DataFrame, ann: pd.DataFrame, n: int = 10) -> pd.DataFrame:
    rows = []
    for cond, v in profiles.iterrows():
        for rank, f in enumerate(v.abs().sort_values(ascending=False).index[:n], 1):
            rows.append({"condition": cond, "rank": rank, "feature": f, "z": v[f],
                         "direction": "up" if v[f] > 0 else "down",
                         "block": ann.loc[f, "block"], "class": ann.loc[f, "class"]})
    return pd.DataFrame(rows)


def block_summary(profiles: pd.DataFrame, ann: pd.DataFrame, by: str) -> pd.DataFrame:
    """Mean |z| of the features that fall in each block (rows: conditions, columns: blocks)."""
    groups = ann.loc[profiles.columns, by]
    return profiles.abs().T.groupby(groups).mean().T


def signed_block_summary(profiles: pd.DataFrame, ann: pd.DataFrame, by: str) -> pd.DataFrame:
    groups = ann.loc[profiles.columns, by]
    return profiles.T.groupby(groups).mean().T


def topn_overlap(profiles: pd.DataFrame, n: int = 15) -> pd.DataFrame:
    tops = {c: set(profiles.loc[c].abs().nlargest(n).index) for c in profiles.index}
    idx = list(profiles.index)
    return pd.DataFrame([[len(tops[a] & tops[b]) / n for b in idx] for a in idx], index=idx, columns=idx)


# ----------------------------------------------------------------------------- discrimination
def _centroids(V: np.ndarray, labels: np.ndarray, classes: list[str]) -> tuple[np.ndarray, np.ndarray]:
    sums = np.stack([V[labels == c].sum(axis=0) for c in classes])
    n = np.array([(labels == c).sum() for c in classes], float)
    return sums, n


def loro_predict(V: np.ndarray, labels: np.ndarray, classes: list[str]) -> np.ndarray:
    """Leave-one-replicate-out nearest centroid (max Pearson r). Each well is classified against
    centroids built without it."""
    sums, n = _centroids(V, labels, classes)
    pred = np.empty(len(V), dtype=object)
    for i in range(len(V)):
        k = classes.index(labels[i])
        s, m = sums.copy(), n.copy()
        s[k] -= V[i]
        m[k] -= 1
        r = pearson_rows(V[i:i + 1], s / m[:, None])[0]
        pred[i] = classes[int(np.argmax(r))]
    return pred


def loro_accuracy_null(V: np.ndarray, labels: np.ndarray, classes: list[str], map_to: dict | None,
                       n_perm: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    out = np.empty(n_perm)
    for b in range(n_perm):
        lab = rng.permutation(labels)
        pred = loro_predict(V, lab, classes)
        if map_to:
            out[b] = np.mean([map_to[p] == map_to[t] for p, t in zip(pred, lab)])
        else:
            out[b] = np.mean(pred == lab)
    return out


def lodo_predict(V: np.ndarray, cond_labels: np.ndarray, cond_to_compound: dict[str, str],
                 compounds: list[str]) -> pd.DataFrame:
    """Leave-one-dose-out. Hold out one whole condition (one plate row); build a centroid per
    compound from the remaining conditions only; assign each held-out well to the compound whose
    centroid it correlates with best. A row-specific plate artefact cannot help here because the
    held-out row never enters the training centroids."""
    comp_of_well = np.array([cond_to_compound[c] for c in cond_labels])
    rows = []
    for held in np.unique(cond_labels):
        train = cond_labels != held
        C = np.stack([V[train & (comp_of_well == c)].mean(axis=0) for c in compounds])
        for i in np.flatnonzero(~train):
            r = pearson_rows(V[i:i + 1], C)[0]
            rows.append({"well_idx": i, "condition": held, "true": cond_to_compound[held],
                         "pred": compounds[int(np.argmax(r))], "r_best": float(r.max())})
    return pd.DataFrame(rows)


def lodo_accuracy_null(V: np.ndarray, cond_labels: np.ndarray, cond_to_compound: dict[str, str],
                       compounds: list[str], n_perm: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    conds = list(cond_to_compound)
    labels = np.array([cond_to_compound[c] for c in conds])
    out = np.empty(n_perm)
    for b in range(n_perm):
        perm = dict(zip(conds, rng.permutation(labels)))
        res = lodo_predict(V, cond_labels, perm, compounds)
        out[b] = np.mean(res["pred"] == res["true"])
    return out


def loco_dose_predict(V: np.ndarray, cond_labels: np.ndarray, cond_to_compound: dict[str, str],
                      cond_to_dose: dict[str, str], compounds: list[str]) -> pd.DataFrame:
    """Leave-one-compound-out dose-level classification: hold out all wells of one compound, build a
    centroid per dose level (EC20/EC50/EC90) from the other three compounds, and assign each held-out
    well to the dose level it correlates with best. High accuracy means the profiles are organised by
    a response shared between compounds (dose / toxicity level), not by compound identity."""
    comp = np.array([cond_to_compound[c] for c in cond_labels])
    dose = np.array([cond_to_dose[c] for c in cond_labels])
    levels = ["EC20", "EC50", "EC90"]
    rows = []
    for held in compounds:
        train = comp != held
        C = np.stack([V[train & (dose == d)].mean(axis=0) for d in levels])
        for i in np.flatnonzero(~train):
            r = pearson_rows(V[i:i + 1], C)[0]
            rows.append({"compound": held, "true": dose[i], "pred": levels[int(np.argmax(r))]})
    return pd.DataFrame(rows)
