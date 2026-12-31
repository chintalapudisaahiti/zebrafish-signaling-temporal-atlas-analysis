"""
KEGG positive-control comparisons for the full RTK x NRTK causal-strength screen.

For every pair, count the tissue x stage contexts where the pair is significant
(relation P or N, unadjusted p < 0.05). Then compare the KEGG flow pairs with:

1. All other pairs (KEGG enrichment).
   Are KEGG pairs significant in more contexts than the rest of the screen?
2. The other pairings of the same kinases (same-kinase comparison).
   Is that explained by which kinases are in the KEGG set, whatever their partner?

Each comparison reports context rates, the fold difference, medians, and a
one-sided Mann-Whitney U test (KEGG pairs greater). A KEGG pair that is on more
than one pathway map is counted once.

Every input is in the repository. The count matrix and the full (all-tests)
table are not needed.

Outputs (under data/rtk_nrtk_kegg_flow_pairs_causal_strength/)
----------------------------------------------------
1. kegg_comparison_pair_counts.csv  - one row per RTK x NRTK pair
2. kegg_comparison_summary.csv      - one row per comparison
"""

from __future__ import annotations

import json
import sys

import pandas as pd
from scipy.stats import mannwhitneyu

from danio_cell_causal_strength_core import (
    GROUP_COL,
    METADATA_PATH,
    REPO_ROOT,
    detect_stage_col,
    filter_significant_rows,
)

DATA_DIR = REPO_ROOT / "data"
GENE_MAPPING_JSON = DATA_DIR / "RTK_NRTK_Gene_Mapping" / "rtk_nrtk_gene_mapping.json"
SIGNIFICANT_CSV = (
    DATA_DIR
    / "rtk_nrtk_full_list_causal_strength"
    / "full_list_causal_strength_significant.csv"
)
KEGG_FLOW_PAIRS_JSON = (
    DATA_DIR
    / "KEGG_pathways_filtered_RTK_NRTK"
    / "RTK_NRTK_KEGG_Flow_Pairs_Compiled.json"
)

OUT_ROOT = DATA_DIR / "rtk_nrtk_kegg_flow_pairs_causal_strength"
OUT_PAIR_COUNTS = OUT_ROOT / "kegg_comparison_pair_counts.csv"
OUT_SUMMARY = OUT_ROOT / "kegg_comparison_summary.csv"

CONTEXT_KEYS = ["receptor", "target", "tissue", "stage"]


def load_screened_genes() -> tuple[list[str], list[str]]:
    """RTK and NRTK expression-matrix row names used in the full screen."""
    with open(GENE_MAPPING_JSON, encoding="utf-8") as fh:
        genes = json.load(fh)["genes"]

    def rows(gene_class: str) -> list[str]:
        return sorted({
            g["identifiers"]["sur2023_row_name"]
            for g in genes
            if g["gene_class"] == gene_class and g["identifiers"].get("sur2023_row_name")
        })

    return rows("RTK"), rows("NRTK")


def load_kegg_pairs() -> set[tuple[str, str]]:
    """Unique (RTK, NRTK) pairs; the JSON has one entry per pathway map."""
    with open(KEGG_FLOW_PAIRS_JSON, encoding="utf-8") as fh:
        flow_pairs = json.load(fh)
    return {(p["rtk"]["gene_symbol"], p["nrtk"]["gene_symbol"]) for p in flow_pairs}


def count_contexts() -> int:
    """Number of tissue x stage combinations that contain at least one cell."""
    stage_col = detect_stage_col(pd.read_csv(METADATA_PATH, sep="\t", nrows=0))
    if stage_col is None:
        raise ValueError(f"No stage column found in {METADATA_PATH.name}")
    metadata = pd.read_csv(METADATA_PATH, sep="\t", usecols=[GROUP_COL, stage_col])
    return len(metadata.dropna().drop_duplicates())


def build_pair_counts(n_contexts: int) -> pd.DataFrame:
    """One row per screened pair, including pairs with no significant context."""
    rtks, nrtks = load_screened_genes()
    kegg_pairs = load_kegg_pairs()
    all_pairs = pd.MultiIndex.from_product([rtks, nrtks], names=["RTK", "NRTK"])

    missing = kegg_pairs - set(all_pairs)
    if missing:
        raise ValueError(f"KEGG pairs absent from the full screen: {sorted(missing)}")

    sig = filter_significant_rows(
        pd.read_csv(SIGNIFICANT_CSV, usecols=CONTEXT_KEYS + ["decision_p_value", "relation"])
    )
    n_dup = int(sig.duplicated(CONTEXT_KEYS).sum())
    if n_dup:
        raise ValueError(
            f"{SIGNIFICANT_CSV.name} has {n_dup:,} repeated pair/tissue/stage rows."
        )
    counts = sig.groupby(["receptor", "target"]).size()
    unknown = set(counts.index) - set(all_pairs)
    if unknown:
        raise ValueError(f"Significant pairs absent from the gene mapping: {sorted(unknown)}")

    df = counts.reindex(all_pairs, fill_value=0).rename("n_significant_contexts").reset_index()
    df["n_contexts"] = n_contexts

    kegg_rtks = {rtk for rtk, _ in kegg_pairs}
    kegg_nrtks = {nrtk for _, nrtk in kegg_pairs}

    def group(rtk: str, nrtk: str) -> str:
        if (rtk, nrtk) in kegg_pairs:
            return "kegg"
        if rtk in kegg_rtks and nrtk in kegg_nrtks:
            return "same_kinases_not_kegg"
        return "other"

    df["group"] = [group(r, n) for r, n in zip(df["RTK"], df["NRTK"])]
    return df


def compare(name: str, kegg: pd.DataFrame, other: pd.DataFrame) -> dict:
    k, o = kegg["n_significant_contexts"], other["n_significant_contexts"]
    kegg_total, other_total = int(kegg["n_contexts"].sum()), int(other["n_contexts"].sum())
    kegg_rate, other_rate = k.sum() / kegg_total, o.sum() / other_total
    test = mannwhitneyu(k, o, alternative="greater")
    return {
        "comparison": name,
        "kegg_pairs": len(k),
        "kegg_pairs_with_significant_context": int((k > 0).sum()),
        "comparison_pairs": len(o),
        "comparison_pairs_with_significant_context": int((o > 0).sum()),
        "kegg_significant_contexts": int(k.sum()),
        "kegg_total_contexts": kegg_total,
        "comparison_significant_contexts": int(o.sum()),
        "comparison_total_contexts": other_total,
        "kegg_rate": kegg_rate,
        "comparison_rate": other_rate,
        "fold_difference": kegg_rate / other_rate,
        "kegg_median_contexts": k.median(),
        "comparison_median_contexts": o.median(),
        "mann_whitney_u": test.statistic,
        "p_value_one_sided": test.pvalue,
    }


def main() -> int:
    for path in (GENE_MAPPING_JSON, SIGNIFICANT_CSV, KEGG_FLOW_PAIRS_JSON, METADATA_PATH):
        if not path.is_file():
            print(f"Missing input: {path}", file=sys.stderr)
            return 1

    pairs = build_pair_counts(count_contexts())
    kegg = pairs[pairs["group"] == "kegg"]
    summary = pd.DataFrame([
        compare("kegg_vs_all_other_pairs", kegg, pairs[pairs["group"] != "kegg"]),
        compare(
            "kegg_vs_same_kinases_not_kegg",
            kegg,
            pairs[pairs["group"] == "same_kinases_not_kegg"],
        ),
    ])

    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    pairs.to_csv(OUT_PAIR_COUNTS, index=False, encoding="utf-8")
    summary.to_csv(OUT_SUMMARY, index=False, encoding="utf-8")

    for row in summary.to_dict("records"):
        print(f"\n{row['comparison']}")
        print(
            f"  KEGG:       {row['kegg_pairs']} pairs, "
            f"{row['kegg_significant_contexts']:,}/{row['kegg_total_contexts']:,} contexts "
            f"({row['kegg_rate']:.1%}), median {row['kegg_median_contexts']:g}"
        )
        print(
            f"  Comparison: {row['comparison_pairs']:,} pairs, "
            f"{row['comparison_significant_contexts']:,}/{row['comparison_total_contexts']:,} "
            f"contexts ({row['comparison_rate']:.1%}), "
            f"median {row['comparison_median_contexts']:g}"
        )
        print(
            f"  Fold difference {row['fold_difference']:.2f}; "
            f"one-sided Mann-Whitney P = {row['p_value_one_sided']:.2g}"
        )
    print(f"\nWrote:\n  {OUT_PAIR_COUNTS}\n  {OUT_SUMMARY}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
