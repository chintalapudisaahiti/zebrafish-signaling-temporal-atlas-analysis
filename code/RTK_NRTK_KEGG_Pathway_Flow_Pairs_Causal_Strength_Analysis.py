"""
KEGG × DanioCell RTK→NRTK flow-pair causal-strength analysis.

Compares KEGG-pathway-validated RTK→NRTK flow pairs against Sur2023 (DanioCell)
single-cell expression. For each compiled flow pair, computes ΔP and significance
stratified by tissue and developmental stage.

Outputs (under data/rtk_nrtk_kegg_flow_pairs_causal_strength/)
---------------------------------------------------------
1. kegg_flow_pairs_causal_strength.csv
       All rows for all flow pairs (tissue × stage).

2. kegg_flow_pairs_causal_strength_significant.csv
       Rows that pass the routed significance test at α=0.05 (relation P or N).

3. kegg_flow_pairs_causal_strength_significant_summary.csv
       One row per NRTK / RTK / tissue with comma-separated significant stages.

Default: if file (1) already exists, skip matrix loading and regenerate (2) and (3)
from it. Use --overwrite to recompute all three from expression data.

Statistical routing (same as legacy ΔP pipeline)
------------------------------------------------
- Fisher exact (two-sided) when sample size is small or expected counts < 5.
- Otherwise pooled two-proportion z-test (large-sample alternative to χ²).
- decision_p_value records the p-value from the test that was actually chosen.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from danio_cell_causal_strength_core import (
    ALPHA,
    CELL_NAMES_PATH,
    COCHRAN_N_TOTAL_MIN,
    EXPECTED_CELL_MIN,
    GENE_NAMES_PATH,
    GROUP_COL,
    METADATA_PATH,
    MIN_ARM_FOR_Z_TEST,
    build_gene_index,
    compute_stratum_stats,
    detect_stage_col,
    load_expression_matrix,
    resolve_gene_idx,
    write_derived_outputs,
)

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent
DATA_DIR = REPO_ROOT / "data"

COMPILED_FLOW_PAIRS_JSON = (
    DATA_DIR
    / "KEGG_pathways_filtered_RTK_NRTK"
    / "RTK_NRTK_KEGG_Flow_Pairs_Compiled.json"
)

OUT_ROOT = DATA_DIR / "rtk_nrtk_kegg_flow_pairs_causal_strength"
OUT_ALL = OUT_ROOT / "kegg_flow_pairs_causal_strength.csv"
OUT_SIGNIFICANT = OUT_ROOT / "kegg_flow_pairs_causal_strength_significant.csv"
OUT_SUMMARY = OUT_ROOT / "kegg_flow_pairs_causal_strength_significant_summary.csv"

FIELDNAMES = [
    "pathway_id", "pathway_title", "path_length",
    "rtk_family", "nrtk_family",
    "receptor", "target", "rtk_kegg_gene_id", "nrtk_kegg_gene_id",
    "tissue", "stage",
    "N_cells", "N_receptor>0", "N_receptor=0",
    "N_target∧receptor", "N_target∧¬receptor",
    "P(target|receptor>0)", "P(target|receptor=0)",
    "P(target|receptor>0) - P(target|receptor=0)",
    "p1=P(target|receptor>0)_recalc", "p0=P(target|receptor=0)_recalc",
    "ΔP", "relativeDeltaP", "relative_gain", "relative_suppression", "ΔP_recalc",
    "fisher_odds_ratio", "fisher_p_value",
    "phi",
    "z", "z_p_value", "z_se_pooled",
    "min_group_size",
    "decision_test_name", "decision_stat", "decision_p_value",
    "relation",
]


def danio_cell_symbol(gene_entry: dict) -> str:
    sym = str(gene_entry.get("gene_symbol", "")).strip()
    if not sym:
        raise ValueError(f"Missing gene_symbol: {gene_entry!r}")
    if sym.lower().startswith("dre:"):
        raise ValueError(f"Expected DanioCell symbol, got KEGG id: {sym!r}")
    return sym


def pair_sort_key(pair: dict) -> tuple:
    pathway_id = (pair.get("pathway") or {}).get("pathway_id", "")
    return (
        danio_cell_symbol(pair["nrtk"]).lower(),
        danio_cell_symbol(pair["rtk"]).lower(),
        pathway_id,
    )


def load_flow_pairs() -> list[dict]:
    with open(COMPILED_FLOW_PAIRS_JSON, encoding="utf-8") as fh:
        return json.load(fh)


def run_full_analysis(out_csv: Path = OUT_ALL) -> None:
    """Compute all tissue/stage rows for every KEGG flow pair; write file 1."""
    print("Loading compiled KEGG flow pairs...")
    flow_pairs = load_flow_pairs()
    print(f"  {len(flow_pairs)} RTK->NRTK pairs from {COMPILED_FLOW_PAIRS_JSON.name}")

    print("Loading metadata...")
    metadata = pd.read_csv(METADATA_PATH, sep="\t", low_memory=False)

    print("Loading gene and cell names...")
    gene_names = pd.read_csv(GENE_NAMES_PATH, header=None)[0].astype(str).tolist()
    cell_names = pd.read_csv(CELL_NAMES_PATH, header=None)[0].astype(str).tolist()

    M = load_expression_matrix()
    if M.shape[0] != len(gene_names):
        raise ValueError("Row count != #genes")
    if M.shape[1] != len(cell_names):
        raise ValueError("Column count != #cells")

    gene_to_idx, gene_to_idx_lower = build_gene_index(gene_names)
    metadata = metadata.set_index("cell")
    valid_cells = [c for c in cell_names if c in metadata.index]
    valid_idx = np.array([cell_names.index(c) for c in valid_cells], dtype=int)
    stage_col = detect_stage_col(metadata)

    sorted_pairs = sorted(flow_pairs, key=pair_sort_key)
    unique_nrtks = sorted({danio_cell_symbol(p["nrtk"]) for p in flow_pairs})

    print(
        f"\nThresholds: ALPHA={ALPHA}; Fisher if min_arm<{MIN_ARM_FOR_Z_TEST} OR "
        f"N_cells<{COCHRAN_N_TOTAL_MIN} OR any expected<{EXPECTED_CELL_MIN}; "
        f"else TwoPropZ (large-sample).\n"
    )
    print(f"Flow pairs: {len(sorted_pairs)}  |  Unique NRTKs: {unique_nrtks}\n")
    print(f"Writing all results to:\n  {out_csv}\n")

    def analyze_pair(
        receptor_gene: str,
        target_gene: str,
        pathway_meta: dict,
        rtk_family: str,
        nrtk_family: str,
        path_length: int,
        rtk_kegg_gene_id: str,
        nrtk_kegg_gene_id: str,
        writer: csv.DictWriter,
    ) -> None:
        try:
            idx_rec, actual_rec = resolve_gene_idx(
                receptor_gene, gene_names, gene_to_idx, gene_to_idx_lower
            )
            idx_tgt, actual_tgt = resolve_gene_idx(
                target_gene, gene_names, gene_to_idx, gene_to_idx_lower
            )
        except KeyError as exc:
            print(f"  [SKIP] {receptor_gene} -> {target_gene}: {exc}")
            return

        rec_vec = np.asarray(M[idx_rec, :].todense()).ravel()[valid_idx]
        tgt_vec = np.asarray(M[idx_tgt, :].todense()).ravel()[valid_idx]
        rec_pos = rec_vec > 0
        tgt_pos = tgt_vec > 0

        df = pd.DataFrame({
            "cell": np.array(valid_cells),
            GROUP_COL: metadata.loc[valid_cells, GROUP_COL].values,
            "rec_pos": rec_pos,
            "tgt_pos": tgt_pos,
        })
        if stage_col is not None:
            df[stage_col] = metadata.loc[valid_cells, stage_col].values

        groupby_cols = [GROUP_COL] + ([stage_col] if stage_col is not None else [])

        for keys, sub in df.groupby(groupby_cols):
            if isinstance(keys, tuple):
                tissue = keys[0]
                stage_val = keys[1] if len(keys) > 1 else ""
            else:
                tissue = keys
                stage_val = ""

            n = len(sub)
            if n == 0:
                continue

            stats = compute_stratum_stats(
                n,
                int(sub["rec_pos"].sum()),
                int((sub["tgt_pos"] & sub["rec_pos"]).sum()),
                int((sub["tgt_pos"] & ~sub["rec_pos"]).sum()),
            )

            writer.writerow({
                "pathway_id": pathway_meta.get("pathway_id", ""),
                "pathway_title": pathway_meta.get("pathway_title", ""),
                "path_length": path_length,
                "rtk_family": rtk_family,
                "nrtk_family": nrtk_family,
                "receptor": actual_rec,
                "target": actual_tgt,
                "rtk_kegg_gene_id": rtk_kegg_gene_id,
                "nrtk_kegg_gene_id": nrtk_kegg_gene_id,
                "tissue": tissue,
                "stage": stage_val,
                **stats,
            })

    with open(out_csv, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=FIELDNAMES)
        writer.writeheader()
        for pair in sorted_pairs:
            rtk_entry = pair["rtk"]
            nrtk_entry = pair["nrtk"]
            rtk_sym = danio_cell_symbol(rtk_entry)
            nrtk_sym = danio_cell_symbol(nrtk_entry)
            pathway_meta = pair.get("pathway", {})
            print(
                f"  Analyzing: {rtk_sym} -> {nrtk_sym}  "
                f"[{pathway_meta.get('pathway_id', '')}]"
            )
            analyze_pair(
                rtk_sym,
                nrtk_sym,
                pathway_meta,
                rtk_entry.get("family", ""),
                nrtk_entry.get("family", ""),
                pair.get("path_length", ""),
                rtk_entry.get("kegg_gene_id", ""),
                nrtk_entry.get("kegg_gene_id", ""),
                writer,
            )

    if stage_col:
        print(f"Grouped by: '{GROUP_COL}' and stage '{stage_col}'")
    else:
        print(f"Grouped by: '{GROUP_COL}' (no stage column detected)")


def generate_all_outputs(*, overwrite: bool = False) -> dict[str, int | Path | bool]:
    """Produce all three CSV files."""
    OUT_ROOT.mkdir(parents=True, exist_ok=True)

    if OUT_ALL.exists() and not overwrite:
        print(f"Found existing full results:\n  {OUT_ALL.resolve()}")
        print("Skipping expression-matrix analysis (use --overwrite to regenerate).\n")
        n_sig, n_all, n_summary = write_derived_outputs(OUT_ALL, OUT_SIGNIFICANT, OUT_SUMMARY)
        return {
            "all_csv": OUT_ALL,
            "significant_csv": OUT_SIGNIFICANT,
            "summary_csv": OUT_SUMMARY,
            "n_all": n_all,
            "n_significant": n_sig,
            "n_summary": n_summary,
            "regenerated_full": False,
        }

    if overwrite and OUT_ALL.exists():
        print(f"--overwrite: replacing existing {OUT_ALL.name}\n")
        OUT_ALL.unlink()

    run_full_analysis(OUT_ALL)
    n_sig, n_all, n_summary = write_derived_outputs(OUT_ALL, OUT_SIGNIFICANT, OUT_SUMMARY)
    return {
        "all_csv": OUT_ALL,
        "significant_csv": OUT_SIGNIFICANT,
        "summary_csv": OUT_SUMMARY,
        "n_all": n_all,
        "n_significant": n_sig,
        "n_summary": n_summary,
        "regenerated_full": True,
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "KEGG × DanioCell RTK→NRTK flow-pair ΔP analysis. "
            "Writes all-rows, significant-only, and tissue/stage summary CSVs."
        )
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Recompute the full CSV from Sur2023 expression data, then rewrite derived files.",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    result = generate_all_outputs(overwrite=args.overwrite)

    print("\n=== DONE ===")
    if result["regenerated_full"]:
        print(f"Full CSV written to:\n  {result['all_csv'].resolve()}")
    else:
        print(f"Full CSV reused:\n  {result['all_csv'].resolve()}")
    print(f"All rows: {result['n_all']}")
    print(f"Significant rows: {result['n_significant']}")
    print(f"Significant CSV:\n  {result['significant_csv'].resolve()}")
    print(f"Summary rows: {result['n_summary']}")
    print(f"Summary CSV:\n  {result['summary_csv'].resolve()}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
