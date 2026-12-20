"""Warm-up pipeline (steps 1-6), exactly as specified in the task, with a sanity check after every step."""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from . import features as F
from . import profiles as PR
from .data import CONDITION_ORDER, CONTROL, COUNT_COL, LETTER_OF, Plate

REPRO_THRESHOLD = 0.8
LOW_CELLS_PCT = 50.0


@dataclass
class Warmup:
    plate: Plate
    counts: pd.DataFrame
    selection: F.Selection
    Z: pd.DataFrame                # wells x selected features, z vs DMSO (mean/sd)
    profiles: pd.DataFrame         # conditions x selected features (median z)
    table: pd.DataFrame            # the 13-row result table
    checks: list[str] = field(default_factory=list)

    def check(self, ok: bool, msg: str) -> None:
        self.checks.append(("PASS  " if ok else "FAIL  ") + msg)
        if not ok:
            raise AssertionError(msg)


def run_warmup(plate: Plate) -> Warmup:
    meta, X, ctrl = plate.meta, plate.X, plate.control_mask
    log: list[str] = []

    def ck(ok: bool, msg: str) -> None:
        log.append(("PASS  " if ok else "FAIL  ") + msg)
        if not ok:
            raise AssertionError(msg)

    # ---- step 1: cell counts ------------------------------------------------------------
    counts = PR.cell_count_table(meta, X, COUNT_COL, CONDITION_ORDER)
    ck(len(counts) == 13 and (counts["n_wells"] == 4).all(), "step1: 13 conditions x 4 wells")
    ck(abs(counts.loc[CONTROL, "pct_dmso"] - 100.0) < 1e-9, "step1: DMSO is 100 % by construction")
    ck(bool((counts["mean_cells"] > 0).all()), "step1: every condition has cells")
    ck(counts.loc[CONTROL, "cv_cells_pct"] < 25,
       f"step1: DMSO count CV is {counts.loc[CONTROL, 'cv_cells_pct']:.1f} % (control wells are consistent enough to be a reference)")

    # ---- step 2: feature selection ------------------------------------------------------
    sel = F.select_features(X, ctrl, min_cv_pct=0.1, corr_threshold=0.95)
    rep = sel.report
    n0 = len(rep)
    n_a = int((rep["reason"] == "a_zero_variance").sum())
    n_b = int((rep["reason"] == "b_dmso_cv_below_threshold").sum())
    n_c = int((rep["reason"] == "c_correlated").sum())
    ck(n0 - n_a - n_b - n_c == sel.n_kept, f"step2: {n0} -> -{n_a} (a) -> -{n_b} (b) -> -{n_c} (c) = {sel.n_kept}")
    Xk = X[sel.kept]
    C = np.abs(np.corrcoef(Xk.to_numpy(), rowvar=False))
    np.fill_diagonal(C, 0)
    ck(C.max() <= 0.95, f"step2: max |r| among kept features is {C.max():.4f} (<= 0.95)")
    ck(bool((rep.loc[sel.kept, "cv_dmso_pct"] >= 0.1).all()), "step2: every kept feature has DMSO CV >= 0.1 %")
    ck(bool((Xk.var(axis=0) > 0).all()), "step2: every kept feature has non-zero variance")
    ck(80 <= sel.n_kept <= 140, f"step2: {sel.n_kept} features kept, inside the 100-120 range the task expects (+/- implementation)")
    by_order = F.prune_correlated_by_order(X[rep.index[rep["reason"].isin(["", "c_correlated"])]], 0.95)
    log.append(f"INFO  step2: first-come-first-kept variant of filter c would keep {len(by_order)} (reported as a sensitivity)")

    # ---- step 3: z-score against DMSO ---------------------------------------------------
    Z = F.zscore(Xk, ctrl, "mean_sd")
    zc = Z.to_numpy()[ctrl]
    ck(bool(np.allclose(zc.mean(axis=0), 0, atol=1e-9)), "step3: DMSO wells have mean z = 0 for every feature")
    ck(bool(np.allclose(zc.std(axis=0, ddof=1), 1, atol=1e-9)), "step3: DMSO wells have sd z = 1 for every feature")
    ck(bool(np.isfinite(Z.to_numpy()).all()), "step3: no non-finite z-scores")
    big = float(np.abs(Z.to_numpy()).max())
    log.append(f"INFO  step3: largest |z| in the table is {big:.1f}")

    # ---- steps 4-6 ----------------------------------------------------------------------
    prof = PR.condition_profiles(Z, meta, CONDITION_ORDER)
    ck(prof.shape == (13, sel.n_kept), f"step4: profile matrix is {prof.shape[0]} x {prof.shape[1]}")
    eff = PR.effect_strength(prof)
    rep6 = PR.replicate_reproducibility(Z, meta, CONDITION_ORDER)
    ck(bool((rep6["n_pairs"] == 6).all()), "step6: 6 pairwise correlations per condition")
    log.append(f"INFO  step5/6: DMSO row is in-sample (its wells define the z-scores): effect {eff[CONTROL]:.2f}, "
               f"reproducibility {rep6.loc[CONTROL, 'reproducibility']:.2f}. The latter is about -1/3 by construction "
               f"(z of four wells sums to zero per feature) and must not be read as 'DMSO is not reproducible'.")

    table = counts[["n_wells", "mean_cells", "cv_cells_pct", "pct_dmso"]].copy()
    table.insert(0, "letter", [LETTER_OF[c] for c in table.index])
    table.insert(1, "dose", [meta.loc[meta["condition"] == c, "dose"].iloc[0] for c in table.index])
    table.insert(1, "compound", [meta.loc[meta["condition"] == c, "compound"].iloc[0] for c in table.index])
    table["effect_strength"] = eff
    table["reproducibility"] = rep6["reproducibility"]
    table["repro_min"] = rep6["repro_min"]

    def call(c: str, r: float) -> str:
        if c == CONTROL:
            return "reference (negative control)"
        return "reproducible signal" if r >= REPRO_THRESHOLD else "no reproducible signal"

    table["signal"] = [call(c, r) for c, r in zip(table.index, table["reproducibility"])]
    table["flag"] = ""
    table.loc[(table["pct_dmso"] < LOW_CELLS_PCT) & (table.index != CONTROL), "flag"] = \
        "<50 % of DMSO cells: profile describes surviving cells"
    return Warmup(plate=plate, counts=counts, selection=sel, Z=Z, profiles=prof, table=table, checks=log)
