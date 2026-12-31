"""
Build Supplementary Tables S1 and S2.

S1 - Table_S1_kinase_inventory.csv
    One row per kinase in the gene mapping, with its identifiers, whether it was
    screened, and how many records of the curated source lists it accounts for.
S2 - Table_S2_screen_positive_contexts.csv
    Every screen-positive RTK-NRTK tissue x stage context, with readable column
    names. Values are copied unchanged from the significant table.

Uses the Python standard library only.

Input
    data/RTK_NRTK_Gene_Mapping/rtk_nrtk_gene_mapping.json
    data/rtk_list.csv, data/nrtk_list.csv
    data/rtk_nrtk_full_list_causal_strength/full_list_causal_strength_significant.csv
Output
    data/supplementary/

Usage
    python code/Build_Supplementary_Tables.py [repo_root]
"""

import csv
import json
import sys
from pathlib import Path

S1_COLUMNS = [
    "canonical_symbol",
    "gene_class",
    "family",
    "kegg_gene_id",
    "sur2023_row_name",
    "ensembl_gene_id",
    "zfin_id",
    "mapping_status",
    "screened",
    "exclusion_reason",
    "n_source_records",
    "source_row_names",
]

# Source column -> output column, in output order.
S2_COLUMNS = {
    "receptor": "rtk",
    "target": "nrtk",
    "rtk_family": "rtk_family",
    "nrtk_family": "nrtk_family",
    "tissue": "tissue",
    "stage": "stage",
    "N_cells": "n_cells",
    "N_receptor>0": "n_rtk_positive",
    "N_receptor=0": "n_rtk_negative",
    "N_target∧receptor": "n_nrtk_positive_in_rtk_positive",
    "N_target∧¬receptor": "n_nrtk_positive_in_rtk_negative",
    "P(target|receptor>0)": "p_nrtk_given_rtk_positive",
    "P(target|receptor=0)": "p_nrtk_given_rtk_negative",
    "ΔP": "delta_p",
    "decision_test_name": "test",
    "decision_stat": "test_statistic",
    "decision_p_value": "p_value",
    "relation": "relation",
}

NOT_IN_MATRIX = "no Daniocell matrix row"
NOT_IN_SOURCE_LISTS = (
    "separate Daniocell matrix row; no record of its own in the curated source lists"
)


def entry_symbols(entry: dict) -> set:
    names = entry["nomenclature"]
    symbols = [
        entry["canonical_symbol"],
        *names["pipeline_strings"],
        *names["query_symbols"],
    ]
    return {s.lower() for s in symbols}


def attribute_source_rows(genes: list, data_dir: Path) -> list:
    """Return, for each mapping entry, the matrix row names of its source records."""
    symbols = [entry_symbols(e) for e in genes]
    attributed = [[] for _ in genes]
    for name in ("rtk_list.csv", "nrtk_list.csv"):
        with open(data_dir / name, encoding="utf-8-sig", newline="") as fh:
            for row in csv.DictReader(fh):
                symbol = row["canonical_symbol"].lower()
                hits = [i for i, s in enumerate(symbols) if symbol in s]
                if len(hits) != 1:
                    raise ValueError(
                        f"{name}: {symbol} matches {len(hits)} mapping entries, expected 1"
                    )
                attributed[hits[0]].append(row["sur2023_row_name"])
    return attributed


def build_s1(data_dir: Path, out_path: Path) -> int:
    mapping = data_dir / "RTK_NRTK_Gene_Mapping" / "rtk_nrtk_gene_mapping.json"
    with open(mapping, encoding="utf-8") as fh:
        genes = json.load(fh)["genes"]

    rows = []
    for entry, source_rows in zip(genes, attribute_source_rows(genes, data_dir)):
        ids = entry["identifiers"]
        matrix_row = ids["sur2023_row_name"] or ""
        if not matrix_row:
            reason = NOT_IN_MATRIX
        elif not source_rows:
            reason = NOT_IN_SOURCE_LISTS
        else:
            reason = ""
        rows.append(
            {
                "canonical_symbol": entry["canonical_symbol"],
                "gene_class": entry["gene_class"],
                "family": "; ".join(entry["kegg"]["families"]),
                "kegg_gene_id": "; ".join(ids["kegg_gene_id"]),
                "sur2023_row_name": matrix_row,
                "ensembl_gene_id": ids["ensembl_gene_id"] or "",
                "zfin_id": "; ".join(ids["zfin_id"]),
                "mapping_status": entry["mapping_status"],
                "screened": "yes" if matrix_row else "no",
                "exclusion_reason": reason,
                "n_source_records": len(source_rows),
                "source_row_names": "; ".join(sorted(set(source_rows))),
            }
        )
    rows.sort(key=lambda r: (r["gene_class"], r["canonical_symbol"].lower()))

    with open(out_path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=S1_COLUMNS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return len(rows)


def build_s2(data_dir: Path, out_path: Path) -> int:
    source = (
        data_dir
        / "rtk_nrtk_full_list_causal_strength"
        / "full_list_causal_strength_significant.csv"
    )
    n = 0
    with open(source, encoding="utf-8-sig", newline="") as src, open(
        out_path, "w", encoding="utf-8", newline=""
    ) as dst:
        writer = csv.writer(dst, lineterminator="\n")
        writer.writerow(S2_COLUMNS.values())
        for row in csv.DictReader(src):
            writer.writerow([row[c] for c in S2_COLUMNS])
            n += 1
    return n


def main() -> None:
    root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent.parent
    data_dir = root / "data"
    out_dir = data_dir / "supplementary"
    out_dir.mkdir(parents=True, exist_ok=True)

    s1 = out_dir / "Table_S1_kinase_inventory.csv"
    s2 = out_dir / "Table_S2_screen_positive_contexts.csv"
    print(f"{s1.name}: {build_s1(data_dir, s1):,} rows")
    print(f"{s2.name}: {build_s2(data_dir, s2):,} rows")


if __name__ == "__main__":
    main()
