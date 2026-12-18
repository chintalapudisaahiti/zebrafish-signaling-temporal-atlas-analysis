"""
Full RTK × NRTK causal-strength analysis from rtk_nrtk_gene_mapping.json.

Same ΔP / significance workflow as RTK_NRTK_KEGG_Pathway_Flow_Pairs_Causal_Strength_Analysis.py,
but pairs every RTK gene record against every NRTK gene record in the mapping JSON
(instead of KEGG-pathway flow pairs only).

Gene lookup uses Sur2023 row names from the mapping when available
(`identifiers.sur2023_row_name`), otherwise `canonical_symbol`.

Outputs (under data/rtk_nrtk_full_list_causal_strength/)
----------------------------------------------------
1. full_list_causal_strength.csv          — all RTK×NRTK rows (tissue × stage)
2. full_list_causal_strength_significant.csv
3. full_list_causal_strength_significant_summary.csv

Default: if (1) exists, skip matrix load and regenerate (2)+(3). Use --overwrite
to recompute from expression data.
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
    GENE_NAMES_PATH,
    GROUP_COL,
    METADATA_PATH,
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

GENE_MAPPING_JSON = DATA_DIR / "RTK_NRTK_Gene_Mapping" / "rtk_nrtk_gene_mapping.json"

OUT_ROOT = DATA_DIR / "rtk_nrtk_full_list_causal_strength"
OUT_ALL = OUT_ROOT / "full_list_causal_strength.csv"
OUT_SIGNIFICANT = OUT_ROOT / "full_list_causal_strength_significant.csv"
OUT_SUMMARY = OUT_ROOT / "full_list_causal_strength_significant_summary.csv"

FIELDNAMES = [
    "rtk_family", "nrtk_family",
    "rtk_mapping_status", "nrtk_mapping_status",
    "receptor", "target",
    "rtk_kegg_gene_id", "nrtk_kegg_gene_id",
    "rtk_sur2023_row", "nrtk_sur2023_row",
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

def sur2023_lookup_symbol(gene: dict) -> str:
    """Prefer mapped Sur2023 matrix row name for expression lookup."""
    row = (gene.get("identifiers") or {}).get("sur2023_row_name")
    if row:
        return str(row).strip()
    sur = gene.get("sur2023") or {}
    if sur.get("resolved_row_name"):
        return str(sur["resolved_row_name"]).strip()
    return str(gene.get("canonical_symbol", "")).strip()


def first_kegg_id(gene: dict) -> str:
    ids = (gene.get("identifiers") or {}).get("kegg_gene_id") or []
    return str(ids[0]) if ids else ""


def kegg_family_label(gene: dict) -> str:
    fams = (gene.get("kegg") or {}).get("families") or []
    return "; ".join(fams)


def load_mapping_genes() -> tuple[list[dict], list[dict]]:
    with open(GENE_MAPPING_JSON, encoding="utf-8") as fh:
        payload = json.load(fh)
    genes = payload.get("genes") or []
    rtks = [g for g in genes if g.get("gene_class") == "RTK"]
    nrtks = [g for g in genes if g.get("gene_class") == "NRTK"]
    return rtks, nrtks


def unique_genes(
    genes: list[dict], gene_names: list[str], gene_to_idx: dict, gene_to_idx_lower: dict
) -> list[dict]:
    """
    Keep one record per expression-matrix row, so no pair is computed twice.

    Records that resolve to the same row (aliases, repeated mapping entries) are
    collapsed; the record carrying the most KEGG annotation is kept. Records with
    no matrix row are passed through so they are still reported as skipped.
    """
    kept: dict = {}
    for i, gene in enumerate(genes):
        symbol = sur2023_lookup_symbol(gene)
        try:
            key, _ = resolve_gene_idx(symbol, gene_names, gene_to_idx, gene_to_idx_lower)
        except KeyError:
            kept[("unresolved", i)] = gene
            continue
        if key not in kept:
            kept[key] = gene
            continue
        score = lambda g: bool(first_kegg_id(g)) + bool(kegg_family_label(g))
        winner, loser = (
            (gene, kept[key]) if score(gene) > score(kept[key]) else (kept[key], gene)
        )
        kept[key] = winner
        print(
            f"  [DUPLICATE] {loser.get('canonical_symbol')} and "
            f"{winner.get('canonical_symbol')} share matrix row '{gene_names[key]}'; "
            f"keeping {winner.get('canonical_symbol')}"
        )
    return list(kept.values())


def assert_no_duplicate_contexts(full_csv: Path) -> None:
    """Stop if a receptor/target/tissue/stage key appears more than once."""
    keys = ["receptor", "target", "tissue", "stage"]
    n_dup = int(pd.read_csv(full_csv, usecols=keys, dtype=str).duplicated().sum())
    if n_dup:
        raise ValueError(
            f"{full_csv.name} has {n_dup:,} repeated receptor/target/tissue/stage rows. "
            "Rerun with --overwrite to recompute it."
        )


def pair_sort_key(pair: tuple[dict, dict]) -> tuple[str, str]:
    rtk, nrtk = pair
    return (
        sur2023_lookup_symbol(nrtk).lower(),
        sur2023_lookup_symbol(rtk).lower(),
    )


def run_full_analysis(out_csv: Path = OUT_ALL) -> None:
    print(f"Loading gene mapping: {GENE_MAPPING_JSON.name}")
    rtks, nrtks = load_mapping_genes()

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
    rtks = unique_genes(rtks, gene_names, gene_to_idx, gene_to_idx_lower)
    nrtks = unique_genes(nrtks, gene_names, gene_to_idx, gene_to_idx_lower)
    pairs = sorted(((r, n) for r in rtks for n in nrtks), key=pair_sort_key)
    print(f"  RTKs: {len(rtks)}  |  NRTKs: {len(nrtks)}  |  pairs: {len(pairs)}")
    metadata = metadata.set_index("cell")
    valid_cells = [c for c in cell_names if c in metadata.index]
    valid_idx = np.array([cell_names.index(c) for c in valid_cells], dtype=int)
    stage_col = detect_stage_col(metadata)

    print(
        f"\nThresholds: ALPHA={ALPHA}; same Fisher / TwoPropZ routing as KEGG flow-pair script.\n"
    )
    print(f"Writing all results to:\n  {out_csv}\n")

    skipped = 0
    analyzed = 0

    def analyze_pair(rtk_gene: dict, nrtk_gene: dict, writer: csv.DictWriter) -> None:
        nonlocal skipped, analyzed
        receptor_gene = sur2023_lookup_symbol(rtk_gene)
        target_gene = sur2023_lookup_symbol(nrtk_gene)
        try:
            idx_rec, actual_rec = resolve_gene_idx(
                receptor_gene, gene_names, gene_to_idx, gene_to_idx_lower
            )
            idx_tgt, actual_tgt = resolve_gene_idx(
                target_gene, gene_names, gene_to_idx, gene_to_idx_lower
            )
        except KeyError as exc:
            skipped += 1
            print(f"  [SKIP] {receptor_gene} -> {target_gene}: {exc}")
            return

        analyzed += 1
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
                "rtk_family": kegg_family_label(rtk_gene),
                "nrtk_family": kegg_family_label(nrtk_gene),
                "rtk_mapping_status": rtk_gene.get("mapping_status", ""),
                "nrtk_mapping_status": nrtk_gene.get("mapping_status", ""),
                "receptor": actual_rec,
                "target": actual_tgt,
                "rtk_kegg_gene_id": first_kegg_id(rtk_gene),
                "nrtk_kegg_gene_id": first_kegg_id(nrtk_gene),
                "rtk_sur2023_row": sur2023_lookup_symbol(rtk_gene),
                "nrtk_sur2023_row": sur2023_lookup_symbol(nrtk_gene),
                "tissue": tissue,
                "stage": stage_val,
                **stats,
            })

    with open(out_csv, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=FIELDNAMES)
        writer.writeheader()
        for i, (rtk_gene, nrtk_gene) in enumerate(pairs, 1):
            rtk_sym = sur2023_lookup_symbol(rtk_gene)
            nrtk_sym = sur2023_lookup_symbol(nrtk_gene)
            if i == 1 or i % 50 == 0 or i == len(pairs):
                print(f"  [{i}/{len(pairs)}] {rtk_sym} -> {nrtk_sym}")
            analyze_pair(rtk_gene, nrtk_gene, writer)

    print(f"\nPairs analyzed: {analyzed}  |  skipped (missing Sur row): {skipped}")
    if stage_col:
        print(f"Grouped by: '{GROUP_COL}' and stage '{stage_col}'")
    else:
        print(f"Grouped by: '{GROUP_COL}' (no stage column detected)")


def generate_all_outputs(*, overwrite: bool = False) -> dict:
    OUT_ROOT.mkdir(parents=True, exist_ok=True)

    if OUT_ALL.exists() and not overwrite:
        print(f"Found existing full results:\n  {OUT_ALL.resolve()}")
        print("Skipping expression-matrix analysis (use --overwrite to regenerate).\n")
        assert_no_duplicate_contexts(OUT_ALL)
        n_sig, n_all, n_summary = write_derived_outputs(
            OUT_ALL, OUT_SIGNIFICANT, OUT_SUMMARY
        )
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
    n_sig, n_all, n_summary = write_derived_outputs(
        OUT_ALL, OUT_SIGNIFICANT, OUT_SUMMARY
    )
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
            "Full RTK×NRTK ΔP analysis from rtk_nrtk_gene_mapping.json. "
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
    if not GENE_MAPPING_JSON.is_file():
        print(f"Missing gene mapping: {GENE_MAPPING_JSON}", file=sys.stderr)
        return 1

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
