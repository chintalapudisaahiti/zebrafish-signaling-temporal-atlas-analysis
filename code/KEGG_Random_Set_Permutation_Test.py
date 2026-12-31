"""
Random-set permutation test for the KEGG positive-control pairs.

Asks whether 32 pairs drawn at random from the screen would be screen-positive
as often as the 32 KEGG RTK->NRTK pairs. Each draw takes 32 pairs without
replacement from all 3,268 screened pairs and pools their tissue x stage
contexts into one screen-positive rate.

P = (1 + random sets with a rate at or above the KEGG rate) / (1 + draws)

The seed (20261208) and the 10,000 draws are the ones given in the paper.
Uses the Python standard library only.

Input  (data/rtk_nrtk_kegg_flow_pairs_causal_strength/)
    kegg_comparison_pair_counts.csv, from KEGG_Enrichment_and_Same_Kinase_Comparison.py
Output (same folder)
    kegg_random_set_permutation.csv - one row per random set
"""

import csv
import random
from pathlib import Path

DATA_DIR = (
    Path(__file__).resolve().parent.parent
    / "data"
    / "rtk_nrtk_kegg_flow_pairs_causal_strength"
)
PAIR_COUNTS = DATA_DIR / "kegg_comparison_pair_counts.csv"
OUT_CSV = DATA_DIR / "kegg_random_set_permutation.csv"

SEED = 20261208
N_DRAWS = 10_000


def main() -> None:
    with open(PAIR_COUNTS, encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    pairs = [(int(r["n_significant_contexts"]), int(r["n_contexts"])) for r in rows]
    kegg = [p for p, r in zip(pairs, rows) if r["group"] == "kegg"]

    def pooled(sample: list[tuple[int, int]]) -> tuple[int, int, float]:
        positive = sum(p[0] for p in sample)
        total = sum(p[1] for p in sample)
        return positive, total, positive / total

    kegg_rate = pooled(kegg)[2]
    rng = random.Random(SEED)
    draws = [pooled(rng.sample(pairs, len(kegg))) for _ in range(N_DRAWS)]
    rates = [d[2] for d in draws]
    n_extreme = sum(rate >= kegg_rate for rate in rates)
    p_value = (1 + n_extreme) / (1 + N_DRAWS)

    with open(OUT_CSV, "w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["draw", "n_significant_contexts", "n_contexts", "rate"])
        for i, (positive, total, rate) in enumerate(draws, start=1):
            writer.writerow([i, positive, total, f"{rate:.8f}"])

    print(f"Pairs screened: {len(pairs):,}; KEGG pairs: {len(kegg)}")
    print(f"KEGG rate: {kegg_rate:.5%}")
    print(f"Random sets: {N_DRAWS:,} of {len(kegg)} pairs (seed {SEED})")
    print(f"Random-set mean: {sum(rates) / N_DRAWS:.3%}; max: {max(rates):.3%}")
    print(f"Random sets at or above the KEGG rate: {n_extreme}")
    print(f"Permutation P = {p_value:.5f}")
    print(f"Wrote {OUT_CSV}")


if __name__ == "__main__":
    main()
