"""Loading the 4T1 main-task plate and checking it against the plate map.

The row -> condition table below is copied from the task description (PDF, section 02).
The plate map (.xlsx, coloured cells + legend) is parsed independently and the two are
asserted to agree, so a typo in either source is caught before any numbers are computed.
"""
from __future__ import annotations

import warnings
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

META_COLS = ["Row", "Column", "WELL LABEL", "Z", "T", "Plate ID"]
COUNT_COL = "Nuclei Nuclei Count wv1"
CONTROL = "DMSO"

# row letter -> (compound, dose). Insertion order = order of the table in the PDF.
# NB: the file has no row K and labels Cmpd 2 EC20 as row O. Per the lab, the group written as "O" is
# physically row K (confirmed by the team, cannot be seen in the files). Letters below follow the files so that
# every table matches the CSV; PHYSICAL_ROW records the correction.
ROW_MAP: dict[str, tuple[str, str | None]] = {
    "B": ("DMSO", None),
    "C": ("Piperine", "EC90"), "D": ("Piperine", "EC50"), "E": ("Piperine", "EC20"),
    "F": ("Cmpd 1", "EC90"), "G": ("Cmpd 1", "EC50"), "H": ("Cmpd 1", "EC20"),
    "I": ("Cmpd 2", "EC90"), "J": ("Cmpd 2", "EC50"), "O": ("Cmpd 2", "EC20"),
    "L": ("Cmpd 3", "EC90"), "M": ("Cmpd 3", "EC50"), "N": ("Cmpd 3", "EC20"),
}
PHYSICAL_ROW = {"O": "K"}
DOSE_RANK = {"EC20": 1, "EC50": 2, "EC90": 3}
COMPOUNDS = ["Piperine", "Cmpd 1", "Cmpd 2", "Cmpd 3"]


def condition_name(compound: str, dose: str | None) -> str:
    return CONTROL if dose is None else f"{compound} {dose}"


CONDITION_ORDER = [condition_name(*v) for v in ROW_MAP.values()]
LETTER_OF = {condition_name(*v): k for k, v in ROW_MAP.items()}   # condition -> letter used in the CSV
# dose-ascending order inside each compound, handy for dose-response plots
CONDITION_ORDER_BY_DOSE = [CONTROL] + [
    f"{c} {d}" for c in COMPOUNDS for d in ("EC20", "EC50", "EC90")
]


@dataclass
class Plate:
    meta: pd.DataFrame   # index = well id ("B2"), columns: row, column, condition, compound, dose, dose_rank
    X: pd.DataFrame      # raw features, same index
    source: str = ""

    @property
    def control_mask(self) -> np.ndarray:
        return (self.meta["condition"] == CONTROL).to_numpy()


def _annotate(df: pd.DataFrame) -> pd.DataFrame:
    meta = pd.DataFrame(index=df["Row"].astype(str) + df["Column"].astype(int).astype(str))
    meta["row"] = df["Row"].astype(str).to_numpy()
    meta["column"] = df["Column"].astype(int).to_numpy()
    unknown = sorted(set(meta["row"]) - set(ROW_MAP))
    if unknown:
        raise ValueError(f"rows not described in the task table: {unknown}")
    meta["row_physical"] = meta["row"].map(lambda r: PHYSICAL_ROW.get(r, r))
    meta["compound"] = meta["row"].map(lambda r: ROW_MAP[r][0])
    meta["dose"] = meta["row"].map(lambda r: ROW_MAP[r][1] or "control")
    meta["condition"] = [condition_name(*ROW_MAP[r]) for r in meta["row"]]
    meta["dose_rank"] = meta["dose"].map(DOSE_RANK).fillna(0).astype(int)
    return meta


# ----------------------------------------------------------------------------- plate map
def _fill_sig(cell) -> tuple | None:
    f = cell.fill
    if f is None or f.fill_type is None:
        return None
    c = f.fgColor
    if c.type == "rgb":
        return ("rgb", c.rgb)
    if c.type == "theme":
        return ("theme", c.theme, round(float(c.tint or 0), 2))
    return ("idx", c.indexed)


def _norm_label(text: str) -> str:
    t = " ".join(str(text).split())
    if "DMSO" in t.upper() or "vehicle" in t.lower():
        return CONTROL
    return t


def read_plate_map(xlsx: str | Path) -> dict[str, str]:
    """well id -> condition label, read from the cell colours + legend of the plate map."""
    import openpyxl

    ws = openpyxl.load_workbook(xlsx).active
    legend_row = next(
        r for r in range(1, ws.max_row + 1) if str(ws.cell(r, 3).value).strip() == "Legend:"
    )
    sig2label: dict[tuple, str] = {}
    for r in range(legend_row + 1, ws.max_row + 1):
        sig, text = _fill_sig(ws.cell(r, 3)), ws.cell(r, 4).value
        if sig is not None and text:
            sig2label[sig] = _norm_label(text)
    wells: dict[str, str] = {}
    for r in range(3, legend_row):
        letter = ws.cell(r, 1).value
        if not (isinstance(letter, str) and len(letter.strip()) == 1):
            continue
        for plate_col in range(1, 25):
            sig = _fill_sig(ws.cell(r, plate_col + 1))   # sheet column = plate column + 1
            label = sig2label.get(sig)
            if label and not label.lower().startswith("ignore"):
                wells[f"{letter.strip()}{plate_col}"] = label
    return wells


def verify_against_plate_map(meta: pd.DataFrame, xlsx: str | Path) -> None:
    pm = read_plate_map(xlsx)
    from_table = meta["condition"].to_dict()
    missing = set(from_table) ^ set(pm)
    if missing:
        raise AssertionError(f"wells present in only one of CSV / plate map: {sorted(missing)}")
    bad = {w: (from_table[w], pm[w]) for w in from_table if from_table[w] != pm[w]}
    if bad:
        raise AssertionError(f"row table and plate map disagree: {bad}")


# ----------------------------------------------------------------------------- loading
def load_main(csv: str | Path, plate_map: str | Path | None = None) -> Plate:
    df = pd.read_csv(csv)
    meta = _annotate(df)
    feat_cols = [c for c in df.columns if c not in META_COLS]
    X = df[feat_cols].apply(pd.to_numeric, errors="raise").astype(float)
    X.index = meta.index
    if X.isna().any().any() or not np.isfinite(X.to_numpy()).all():
        raise ValueError("non-finite values in the feature matrix")
    if meta.index.duplicated().any():
        raise ValueError("duplicated wells")
    counts = meta.groupby("condition").size()
    if not (counts == 4).all() or len(counts) != 13:
        raise ValueError(f"expected 13 conditions x 4 wells, got {counts.to_dict()}")
    if plate_map is not None:
        verify_against_plate_map(meta, plate_map)
    else:
        warnings.warn("plate map not supplied: row table was not cross-checked")
    return Plate(meta=meta, X=X, source=str(csv))
