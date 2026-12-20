"""Main problem, assembled: every table the report and the figures are built from."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from . import features as F
from . import inference as INF
from . import profiles as PR
from .data import COMPOUNDS, CONDITION_ORDER, CONTROL, COUNT_COL, DOSE_RANK
from .pipeline import Warmup

N_PERM = 1000
SEED = 20261219


@dataclass
class Main:
    cond: pd.DataFrame              # one row per condition: counts, effect measures, tests, reproducibility
    profiles: pd.DataFrame          # conditions x features (median z)
    ann: pd.DataFrame               # feature annotation for the selected features
    dose: pd.DataFrame
    dose_similarity: pd.DataFrame
    top: pd.DataFrame
    blocks: dict[str, pd.DataFrame]
    blocks_signed: dict[str, pd.DataFrame]
    sim_pearson: pd.DataFrame
    sim_pearson_asinh: pd.DataFrame
    overlap: pd.DataFrame
    discrimination: pd.DataFrame
    confusion: dict[str, pd.DataFrame]
    sensitivity: pd.DataFrame
    sensitivity_dose: pd.DataFrame
    density: pd.DataFrame
    wells: pd.DataFrame
    notes: dict[str, float | str]


def _asinh(z: pd.DataFrame | np.ndarray):
    return np.arcsinh(z)


def run_main(w: Warmup, n_perm: int = N_PERM, seed: int = SEED) -> Main:
    plate, Z, X = w.plate, w.Z, w.plate.X[w.selection.kept]
    meta, ctrl = plate.meta, plate.control_mask
    treated = [c for c in CONDITION_ORDER if c != CONTROL]
    ann = F.annotate_features(list(Z.columns))
    notes: dict[str, float | str] = {}

    # ---------------- per-condition table -----------------------------------------------------
    cond = w.table.copy()
    cond["dose_rank"] = cond["dose"].map(DOSE_RANK).fillna(0).astype(int)
    cond["median_abs_z"] = w.profiles.abs().median(axis=1)
    groups = meta["condition"].to_numpy()

    Xs = ((X - X.mean()) / X.std(ddof=1)).to_numpy()                       # plate-standardised
    P, shrink = INF.pooled_precision(Xs, groups)
    notes["ledoit_wolf_shrinkage_all"] = shrink
    perm = INF.permutation_tests(X, meta, treated, P, Xs)
    cond = cond.join(perm[["maha", "p_rms", "q_rms", "p_maha", "q_maha",
                           "rms_null_median", "rms_null_p95", "maha_null_median", "maha_null_p95"]])

    # morphology-only profile: drop cell-number/density and image-position features
    morph_cols = list(ann.index[~ann["class"].isin(["count_density", "position"])])
    notes["n_morph_only_features"] = len(morph_cols)
    Xm, Zm = X[morph_cols], Z[morph_cols]
    cond["rms_morph"] = PR.effect_strength(PR.condition_profiles(Zm, meta, CONDITION_ORDER))
    Xms = ((Xm - Xm.mean()) / Xm.std(ddof=1)).to_numpy()
    Pm, shrink_m = INF.pooled_precision(Xms, groups)
    notes["ledoit_wolf_shrinkage_morph"] = shrink_m
    permm = INF.permutation_tests(Xm, meta, treated, Pm, Xms)
    cond["maha_morph"] = permm["maha"]
    cond["p_maha_morph"] = permm["p_maha"]
    cond["q_maha_morph"] = permm["q_maha"]
    cond["log2_cells_vs_dmso"] = np.log2(cond["pct_dmso"] / 100.0)

    # how much of the 'effect' simply tracks the number of cells?
    tr = cond.loc[treated]
    for m in ["effect_strength", "median_abs_z", "maha", "rms_morph", "maha_morph"]:
        notes[f"spearman_{m}_vs_cell_loss"] = PR.rank_spearman(tr[m], -tr["log2_cells_vs_dmso"])

    # ---------------- dose-response -----------------------------------------------------------
    dose = INF.dose_response_table(
        cond.reset_index(),
        ["pct_dmso", "effect_strength", "median_abs_z", "maha", "rms_morph", "maha_morph"])
    Zp = w.profiles
    rows = []
    for comp in COMPOUNDS:
        e = {d: f"{comp} {d}" for d in ("EC20", "EC50", "EC90")}
        for a, b in [("EC20", "EC50"), ("EC50", "EC90"), ("EC20", "EC90")]:
            rows.append({"compound": comp, "pair": f"{a} vs {b}",
                         "pearson_z": float(np.corrcoef(Zp.loc[e[a]], Zp.loc[e[b]])[0, 1]),
                         "pearson_asinh_z": float(np.corrcoef(_asinh(Zp.loc[e[a]]), _asinh(Zp.loc[e[b]]))[0, 1]),
                         "cells_a_pct": cond.loc[e[a], "pct_dmso"], "cells_b_pct": cond.loc[e[b], "pct_dmso"]})
    dose_sim = pd.DataFrame(rows)

    # ---------------- drivers -----------------------------------------------------------------
    prof = w.profiles.loc[treated]
    top = INF.top_features(prof, ann, n=10)
    blocks = {k: INF.block_summary(prof, ann, k) for k in ["block", "class", "structure", "object"]}
    blocks_signed = {k: INF.signed_block_summary(prof, ann, k) for k in ["block", "class", "structure"]}
    sim = pd.DataFrame(np.corrcoef(prof.to_numpy()), index=prof.index, columns=prof.index)
    sim_a = pd.DataFrame(np.corrcoef(_asinh(prof).to_numpy()), index=prof.index, columns=prof.index)
    overlap = INF.topn_overlap(prof, 15)

    # does profile similarity between two conditions just follow how many cells they lost?
    iu = np.triu_indices(len(treated), 1)
    l2 = cond.loc[treated, "log2_cells_vs_dmso"].to_numpy()
    cell_dist = np.abs(l2[:, None] - l2[None, :])[iu]
    notes["spearman_pair_similarity_vs_cell_ratio_distance"] = float(
        pd.Series(sim_a.to_numpy()[iu]).corr(pd.Series(cell_dist), method="spearman"))
    notes["spearman_pair_similarity_vs_cell_ratio_distance_p"] = float(__import__("scipy.stats", fromlist=["x"]).spearmanr(sim_a.to_numpy()[iu], cell_dist).pvalue)

    # ---------------- discrimination ----------------------------------------------------------
    Zt = Z[~ctrl]
    lab = meta.loc[Zt.index, "condition"].to_numpy()
    comp_of = {c: meta.loc[meta["condition"] == c, "compound"].iloc[0] for c in treated}
    dose_of = {c: meta.loc[meta["condition"] == c, "dose"].iloc[0] for c in treated}
    res_rows, conf = [], {}
    # exploratory: remove the linear component explained by log10 cell count (fit on all 52 wells).
    # Cell number is itself an outcome of treatment, so this can also remove real effects.
    logn_all = np.log10(plate.X[COUNT_COL].to_numpy())
    D = np.column_stack([np.ones(len(logn_all)), logn_all])
    A_all = _asinh(Z).to_numpy()
    resid = A_all - D @ np.linalg.lstsq(D, A_all, rcond=None)[0]
    V_adj = resid[~ctrl]
    variants = {"asinh(z), all features": _asinh(Zt).to_numpy(),
                "z, all features": Zt.to_numpy(),
                "asinh(z), morphology only": _asinh(Zt[morph_cols]).to_numpy(),
                "asinh(z), cell-count adjusted (exploratory)": V_adj}
    for vname, V in variants.items():
        pred = INF.loro_predict(V, lab, treated)
        acc_c = float(np.mean(pred == lab))
        acc_k = float(np.mean([comp_of[p] == comp_of[t] for p, t in zip(pred, lab)]))
        null_c = INF.loro_accuracy_null(V, lab, treated, None, n_perm, seed)
        null_k = INF.loro_accuracy_null(V, lab, treated, comp_of, n_perm, seed + 1)
        res_rows.append({"scheme": "LORO", "variant": vname, "target": "condition (12 classes)",
                         "accuracy": acc_c, "chance_perm_mean": float(null_c.mean()),
                         "perm_p": float((np.sum(null_c >= acc_c) + 1) / (n_perm + 1)), "n": len(lab)})
        res_rows.append({"scheme": "LORO", "variant": vname, "target": "compound (4 classes)",
                         "accuracy": acc_k, "chance_perm_mean": float(null_k.mean()),
                         "perm_p": float((np.sum(null_k >= acc_k) + 1) / (n_perm + 1)), "n": len(lab)})
        ld = INF.lodo_predict(V, lab, comp_of, COMPOUNDS)
        acc_l = float(np.mean(ld["pred"] == ld["true"]))
        null_l = INF.lodo_accuracy_null(V, lab, comp_of, COMPOUNDS, n_perm, seed + 2)
        res_rows.append({"scheme": "LODO", "variant": vname, "target": "compound (4 classes)",
                         "accuracy": acc_l, "chance_perm_mean": float(null_l.mean()),
                         "perm_p": float((np.sum(null_l >= acc_l) + 1) / (n_perm + 1)), "n": len(ld)})
        if vname == "asinh(z), all features":
            lc = INF.loco_dose_predict(V, lab, comp_of, dose_of, COMPOUNDS)
            acc_d = float(np.mean(lc["pred"] == lc["true"]))
            rng = np.random.default_rng(seed + 3)
            null_d = np.empty(n_perm)
            for b in range(n_perm):
                lc_b = lc.copy()
                lc_b["true"] = rng.permutation(lc_b["true"].to_numpy())
                null_d[b] = np.mean(lc_b["pred"] == lc_b["true"])
            res_rows.append({"scheme": "LOCO", "variant": vname, "target": "dose level (3 classes)",
                             "accuracy": acc_d, "chance_perm_mean": float(null_d.mean()),
                             "perm_p": float((np.sum(null_d >= acc_d) + 1) / (n_perm + 1)), "n": len(lc)})
            conf["LOCO dose"] = pd.crosstab(lc["true"], lc["pred"]).reindex(
                index=["EC20", "EC50", "EC90"], columns=["EC20", "EC50", "EC90"], fill_value=0)
            ld["dose"] = ld["condition"].map(dose_of)
            for d, g in ld.groupby("dose"):
                res_rows.append({"scheme": "LODO", "variant": vname, "target": f"compound, {d} only",
                                 "accuracy": float(np.mean(g["pred"] == g["true"])), "chance_perm_mean": 0.25,
                                 "perm_p": np.nan, "n": len(g)})
            conf["LODO compound"] = pd.crosstab(ld["true"], ld["pred"]).reindex(
                index=COMPOUNDS, columns=COMPOUNDS, fill_value=0)
            conf["LORO condition"] = pd.crosstab(pd.Series(lab, name="true"), pd.Series(pred, name="pred")).reindex(
                index=treated, columns=treated, fill_value=0)
            per_cond = pd.DataFrame({"true": lab, "pred": pred}).assign(ok=lambda d: d.true == d.pred)
            conf["_loro_per_condition"] = per_cond.groupby("true")["ok"].mean().reindex(treated).to_frame("accuracy")
    # LODO restricted to the two doses that carry a signal (EC50 <-> EC90): the weak EC20 profiles are
    # mostly noise and dilute every compound centroid in the full version.
    V0 = _asinh(Zt).to_numpy()
    hi = np.array([dose_of[c] in ("EC50", "EC90") for c in lab])
    comp_hi = {c: comp_of[c] for c in treated if dose_of[c] in ("EC50", "EC90")}
    ld_hi = INF.lodo_predict(V0[hi], lab[hi], comp_hi, COMPOUNDS)
    acc_hi = float(np.mean(ld_hi["pred"] == ld_hi["true"]))
    null_hi = INF.lodo_accuracy_null(V0[hi], lab[hi], comp_hi, COMPOUNDS, n_perm, seed + 4)
    res_rows.append({"scheme": "LODO", "variant": "asinh(z), all features", "target": "compound, EC50<->EC90 only",
                     "accuracy": acc_hi, "chance_perm_mean": float(null_hi.mean()),
                     "perm_p": float((np.sum(null_hi >= acc_hi) + 1) / (n_perm + 1)), "n": len(ld_hi)})
    discrimination = pd.DataFrame(res_rows)

    # ---------------- well level: is the effect a function of the cells that are left? --------
    wells = pd.DataFrame({
        "condition": meta["condition"], "compound": meta["compound"], "dose": meta["dose"],
        "cells": plate.X[COUNT_COL],
        "log2_cells_vs_dmso": np.log2(plate.X[COUNT_COL] / plate.X.loc[ctrl, COUNT_COL].mean()),
        "rms_z": np.sqrt((Z ** 2).mean(axis=1)),
        "median_abs_z": Z.abs().median(axis=1),
    })
    wt = wells[~ctrl]
    notes["spearman_well_effect_vs_cell_loss_all_treated"] = float(
        wt["median_abs_z"].corr(-wt["log2_cells_vs_dmso"], method="spearman"))
    for comp in COMPOUNDS:
        g = wt[wt["compound"] == comp]
        notes[f"spearman_well_effect_vs_cell_loss_{comp}"] = float(
            g["median_abs_z"].corr(-g["log2_cells_vs_dmso"], method="spearman"))

    # ---------------- sensitivity to the normalisation ----------------------------------------
    variants_z = {
        "mean/sd vs DMSO (task definition)": F.zscore(X, ctrl, "mean_sd"),
        "mean/sd vs DMSO, sd floor 2 % of mean": F.zscore(X, ctrl, "mean_sd", cv_floor_pct=2.0),
        "median/MAD vs DMSO": F.zscore(X, ctrl, "median_mad"),
        "plate z (all 52 wells)": F.zscore(X, ctrl, "plate"),
    }
    base_top = set(w.profiles.abs().mean().nlargest(15).index)
    s_rows, sd_rows, base_eff = [], [], None
    for name, Zv in variants_z.items():
        pv = PR.condition_profiles(Zv, meta, CONDITION_ORDER)
        eff = PR.effect_strength(pv).loc[treated]
        base_eff = eff if base_eff is None else base_eff
        rep = PR.replicate_reproducibility(Zv, meta, CONDITION_ORDER)["reproducibility"].loc[treated]
        top15 = set(pv.loc[treated].abs().mean().nlargest(15).index)
        s_rows.append({"variant": name, "spearman_effect_vs_baseline": PR.rank_spearman(eff, base_eff),
                       "top15_features_overlap_baseline": len(top15 & base_top) / 15,
                       "n_reproducible_conditions": int((rep >= 0.8).sum()),
                       "median_repro": float(rep.median()),
                       "max_abs_z": float(np.abs(Zv.to_numpy()).max()),
                       **{f"effect[{c}]": float(eff[c]) for c in treated}})
        for comp in COMPOUNDS:
            v = [eff[f"{comp} {d}"] for d in ("EC20", "EC50", "EC90")]
            sd_rows.append({"variant": name, "compound": comp, "EC20": v[0], "EC50": v[1], "EC90": v[2],
                            "monotonic": bool(v[0] < v[1] < v[2])})
    sensitivity, sens_dose = pd.DataFrame(s_rows), pd.DataFrame(sd_rows)

    # ---------------- density confound at feature level ---------------------------------------
    logn = np.log10(plate.X[COUNT_COL].to_numpy())
    dens = pd.Series({f: np.corrcoef(Z[f].to_numpy(), logn)[0, 1] for f in Z.columns}, name="r_with_log_cell_count")
    density = pd.DataFrame({"r_with_log_cell_count": dens}).join(ann)
    density["abs_r"] = density["r_with_log_cell_count"].abs()
    notes["n_features_abs_r_gt_0.8_with_cell_count"] = int((density["abs_r"] > 0.8).sum())
    notes["n_features"] = len(Z.columns)

    return Main(cond=cond, profiles=w.profiles, ann=ann, dose=dose, dose_similarity=dose_sim, top=top,
                blocks=blocks, blocks_signed=blocks_signed, sim_pearson=sim, sim_pearson_asinh=sim_a,
                overlap=overlap, discrimination=discrimination, confusion=conf, sensitivity=sensitivity,
                sensitivity_dose=sens_dose, density=density.sort_values("abs_r", ascending=False),
                wells=wells, notes=notes)
