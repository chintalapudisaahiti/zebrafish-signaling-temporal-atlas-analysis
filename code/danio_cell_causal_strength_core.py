"""
Shared DanioCell RTK→NRTK causal-strength utilities (ΔP, Fisher/TwoPropZ, I/O).

Used by:
  - RTK_NRTK_KEGG_Pathway_Flow_Pairs_Causal_Strength_Analysis.py  (KEGG flow pairs)
  - rtk_nrtk_full_list_causal_strength_analysis.py                (full mapping list)
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.sparse import load_npz, spmatrix
from scipy.stats import fisher_exact, norm

ALPHA = 0.05
MIN_ARM_FOR_Z_TEST = 5
COCHRAN_N_TOTAL_MIN = 20
EXPECTED_CELL_MIN = 5.0

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent

BASE_DATA_PATH = REPO_ROOT / "data" / "daniocell"
METADATA_PATH = BASE_DATA_PATH / "GSE223922_Sur2023_metadata.tsv"
COUNTS_MTX_PATH = BASE_DATA_PATH / "Sur2023_counts.mtx"
COUNTS_NPZ_PATH = BASE_DATA_PATH / "Sur2023_counts.npz"
CELL_NAMES_PATH = BASE_DATA_PATH / "GSE223922_Sur2023_counts_cols_cells.txt"
GENE_NAMES_PATH = BASE_DATA_PATH / "GSE223922_Sur2023_counts_rows_genes.txt"

GROUP_COL = "tissue.name"
CANDIDATE_STAGE_COLS = [
    "stage", "development.stage", "stage_name", "dev_stage", "timepoint",
    "age.hpf", "age_dpf", "stage_label", "stage.integer",
]

SUMMARY_COLUMNS = ["NRTK", "RTK", "Tissue", "stages"]


def contingency_counts(n_tgt_rec, n_tgt_not, n_rec_pos, n_rec_neg):
    a = n_tgt_rec
    c = n_tgt_not
    b = n_rec_pos - a
    d = n_rec_neg - c
    return a, b, c, d


def expected_cells(a, b, c, d):
    n = a + b + c + d
    r1, r2 = a + b, c + d
    col1, col2 = a + c, b + d
    return [r1 * col1 / n, r1 * col2 / n, r2 * col1 / n, r2 * col2 / n]


def pearson_phi(a, b, c, d):
    den = (a + b) * (c + d) * (a + c) * (b + d)
    if den <= 0:
        return np.nan
    return (a * d - b * c) / np.sqrt(den)


def two_prop_z_pooled(a, b, c, d):
    n1, n2 = a + b, c + d
    if n1 <= 0 or n2 <= 0:
        return np.nan, np.nan, np.nan
    p1, p2 = a / n1, c / n2
    n = n1 + n2
    p_pooled = (a + c) / n
    if p_pooled <= 0 or p_pooled >= 1:
        return (0.0, 1.0, np.nan) if p1 == p2 else (np.nan, np.nan, np.nan)
    se = np.sqrt(p_pooled * (1.0 - p_pooled) * (1.0 / n1 + 1.0 / n2))
    if not np.isfinite(se) or se == 0:
        return np.nan, np.nan, np.nan
    z = (p1 - p2) / se
    return z, 2.0 * norm.sf(abs(z)), se


def use_fisher_exact(n_cells, n_rec_pos, n_rec_neg, a, b, c, d) -> bool:
    if min(n_rec_pos, n_rec_neg) < MIN_ARM_FOR_Z_TEST:
        return True
    if n_cells < COCHRAN_N_TOTAL_MIN:
        return True
    if any(e < EXPECTED_CELL_MIN for e in expected_cells(a, b, c, d)):
        return True
    return False


def relation_from_dp_and_p(dp, p_val) -> str:
    if not np.isfinite(p_val) or not np.isfinite(dp):
        return "O"
    if p_val >= ALPHA:
        return "O"
    return "P" if dp > 0 else ("N" if dp < 0 else "O")


def compute_stratum_stats(
    n: int,
    n_rec_pos: int,
    n_tgt_and_rec: int,
    n_tgt_and_not: int,
) -> dict:
    n_rec_neg = n - n_rec_pos
    min_group_size = min(n_rec_pos, n_rec_neg)

    p1 = (n_tgt_and_rec / n_rec_pos) if n_rec_pos > 0 else np.nan
    p0 = (n_tgt_and_not / n_rec_neg) if n_rec_neg > 0 else np.nan
    dP = (p1 - p0) if (np.isfinite(p1) and np.isfinite(p0)) else np.nan

    relative_delta_p = relative_gain = relative_suppression = np.nan
    if np.isfinite(dP):
        if dP > 0 and p1 > 0:
            relative_delta_p = dP / p1
            relative_gain = relative_delta_p
        elif dP < 0 and p0 > 0:
            relative_delta_p = dP / p0
            relative_suppression = relative_delta_p

    a, b, c, d = contingency_counts(n_tgt_and_rec, n_tgt_and_not, n_rec_pos, n_rec_neg)
    fisher_or = fisher_p = np.nan
    z_scr = z_p = z_se = np.nan
    phi_coef = pearson_phi(a, b, c, d)

    invalid_margin = (n_rec_pos <= 0) or (n_rec_neg <= 0)
    decision_name = ""
    decision_stat = np.nan
    decision_p = np.nan

    if invalid_margin:
        decision_name = "InvalidMargin(no_2x2)"
    else:
        z_scr, z_p, z_se = two_prop_z_pooled(a, b, c, d)
        try:
            fisher_or, fisher_p = fisher_exact([[a, b], [c, d]], alternative="two-sided")
        except ValueError:
            fisher_or, fisher_p = np.nan, np.nan

        if use_fisher_exact(n, n_rec_pos, n_rec_neg, a, b, c, d):
            decision_name = "FisherExact(two-sided)"
            decision_stat = fisher_or
            decision_p = fisher_p
        else:
            decision_name = "TwoPropZ"
            decision_stat = z_scr
            decision_p = z_p

    return {
        "N_cells": n,
        "N_receptor>0": n_rec_pos,
        "N_receptor=0": n_rec_neg,
        "N_target∧receptor": n_tgt_and_rec,
        "N_target∧¬receptor": n_tgt_and_not,
        "P(target|receptor>0)": p1,
        "P(target|receptor=0)": p0,
        "P(target|receptor>0) - P(target|receptor=0)": dP,
        "p1=P(target|receptor>0)_recalc": p1,
        "p0=P(target|receptor=0)_recalc": p0,
        "ΔP": dP,
        "relativeDeltaP": relative_delta_p,
        "relative_gain": relative_gain,
        "relative_suppression": relative_suppression,
        "ΔP_recalc": dP,
        "fisher_odds_ratio": fisher_or,
        "fisher_p_value": fisher_p,
        "phi": phi_coef,
        "z": z_scr,
        "z_p_value": z_p,
        "z_se_pooled": z_se,
        "min_group_size": min_group_size,
        "decision_test_name": decision_name,
        "decision_stat": decision_stat,
        "decision_p_value": decision_p,
        "relation": relation_from_dp_and_p(dP, decision_p),
    }


def build_gene_index(gene_names: list[str]) -> tuple[dict, dict]:
    gene_to_idx = {g: i for i, g in enumerate(gene_names)}
    gene_to_idx_lower = {g.lower(): i for i, g in enumerate(gene_names)}
    return gene_to_idx, gene_to_idx_lower


def resolve_gene_idx(
    name: str,
    gene_names: list[str],
    gene_to_idx: dict,
    gene_to_idx_lower: dict,
) -> tuple[int, str]:
    if name in gene_to_idx:
        return gene_to_idx[name], name
    lname = name.lower()
    if lname in gene_to_idx_lower:
        idx = gene_to_idx_lower[lname]
        return idx, gene_names[idx]
    if "(" in name and ")" in name:
        base = name.split("(")[0].strip()
        if base in gene_to_idx:
            return gene_to_idx[base], base
        if base.lower() in gene_to_idx_lower:
            idx = gene_to_idx_lower[base.lower()]
            return idx, gene_names[idx]
    raise KeyError(f"Gene '{name}' not found in DanioCell gene list.")


def resolve_additional_rows(names: list[str], gene_to_idx: dict) -> list[int]:
    """
    Matrix rows that hold the same gene as its main row.

    Exact names only: resolve_gene_idx would strip "(1 of many)" and quietly return
    the main row again.
    """
    missing = [n for n in names if n not in gene_to_idx]
    if missing:
        raise ValueError(f"Additional matrix rows not in the DanioCell gene list: {missing}")
    return [gene_to_idx[n] for n in names]


def detected_in_any_row(M: spmatrix, row_idx: list[int]) -> np.ndarray:
    """True for each cell with a count above 0 in at least one of the rows."""
    detected = np.zeros(M.shape[1], dtype=bool)
    for idx in row_idx:
        detected |= np.asarray(M[idx, :].todense()).ravel() > 0
    return detected


def detect_stage_col(metadata: pd.DataFrame) -> str | None:
    for cand in CANDIDATE_STAGE_COLS:
        if cand in metadata.columns:
            return cand
    return None


def load_expression_matrix() -> spmatrix:
    print("Loading counts matrix...")
    if COUNTS_NPZ_PATH.exists():
        M = load_npz(str(COUNTS_NPZ_PATH)).tocsc()
    elif COUNTS_MTX_PATH.exists():
        M = mmread(str(COUNTS_MTX_PATH)).tocsc()
    else:
        raise FileNotFoundError(
            f"No counts matrix found at {COUNTS_NPZ_PATH} or {COUNTS_MTX_PATH}"
        )
    return M


def filter_significant_rows(df: pd.DataFrame) -> pd.DataFrame:
    p_vals = pd.to_numeric(df["decision_p_value"], errors="coerce")
    mask = (p_vals < ALPHA) & df["relation"].isin(["P", "N"])
    return df.loc[mask].copy()


def stage_sort_key(stage) -> tuple[int, float | str]:
    if pd.isna(stage) or str(stage).strip() == "":
        return (1, "")
    try:
        return (0, float(stage))
    except (TypeError, ValueError):
        return (0, str(stage).strip())


def format_stage(stage) -> str:
    if isinstance(stage, (int, np.integer)):
        return str(int(stage))
    if isinstance(stage, float) and np.isfinite(stage) and stage == int(stage):
        return str(int(stage))
    return str(stage).strip()


def write_significant_csv(full_csv: Path, sig_csv: Path) -> tuple[int, int]:
    df = pd.read_csv(full_csv)
    sig = filter_significant_rows(df)
    sig.to_csv(sig_csv, index=False, encoding="utf-8")
    return len(sig), len(df)


def write_summary_csv(sig_csv: Path, summary_csv: Path) -> int:
    sig = pd.read_csv(sig_csv)
    summary_rows: list[dict[str, str]] = []

    for (nrtk, rtk, tissue), sub in sig.groupby(["target", "receptor", "tissue"], sort=False):
        stages = sorted(sub["stage"].dropna().unique(), key=stage_sort_key)
        summary_rows.append({
            "NRTK": nrtk,
            "RTK": rtk,
            "Tissue": tissue,
            "stages": ", ".join(format_stage(s) for s in stages),
        })

    summary_rows.sort(
        key=lambda row: (
            str(row["NRTK"]).lower(),
            str(row["RTK"]).lower(),
            str(row["Tissue"]).lower(),
        )
    )
    pd.DataFrame(summary_rows, columns=SUMMARY_COLUMNS).to_csv(
        summary_csv, index=False, encoding="utf-8"
    )
    return len(summary_rows)


def write_derived_outputs(
    full_csv: Path, sig_csv: Path, summary_csv: Path
) -> tuple[int, int, int]:
    n_sig, n_all = write_significant_csv(full_csv, sig_csv)
    n_summary = write_summary_csv(sig_csv, summary_csv)
    return n_sig, n_all, n_summary
