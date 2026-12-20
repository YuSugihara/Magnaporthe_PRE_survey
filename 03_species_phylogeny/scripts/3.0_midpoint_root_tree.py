#!/usr/bin/env python3
"""Step 3.0: Midpoint-root the 106-genome BUSCO supermatrix tree with Biopython and
apply topology-preserving internal-node rotation to group host-lineage clades contiguously."""

from __future__ import annotations

import argparse
import csv
import itertools
from pathlib import Path

from Bio import Phylo

TARGET_ORDER_NEWICK = [
    "Oryza",
    "Setaria",
    "Brachiaria 2",
    "Triticum",
    "Lolium",
    "Eleusine",
    "Eragrostis",
    "Stenotaphrum",
    "Brachiaria 1",
    "M. grisea",
    "M. pennisetigena",
]


def load_tip_to_clade(metadata_path: Path) -> dict[str, str]:
    tip_to_clade: dict[str, str] = {}
    with metadata_path.open("r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            tip_id = f"{row['NCBI_Assembly_Accession']}_sordariomycetes_odb12"
            tip_to_clade[tip_id] = row["Clade_Label"]
    return tip_to_clade


def optimize_clade_order(clade, tip_to_clade: dict[str, str], rank: dict[str, int]):
    """Exact bottom-up DP computing minimal-transition leaf orders per (first, last) clade."""
    if clade.is_terminal():
        c = tip_to_clade[clade.name]
        return {(c, c): ((0, 0, 0), (), ())}

    k = len(clade.clades)
    child_dps = [optimize_clade_order(ch, tip_to_clade, rank) for ch in clade.clades]
    if k > 5:
        raise ValueError(f"Unexpected multifurcation of degree {k}; expected <= 5")

    states = {}
    for perm in itertools.permutations(range(k)):
        flip_pen = 0 if perm == tuple(range(k)) else 1
        ordered_dps = [child_dps[i] for i in perm]
        # Enumerate valid state combinations across ordered children
        for combo in itertools.product(*(list(dp.items()) for dp in ordered_dps)):
            first_c = combo[0][0][0]
            last_c = combo[-1][0][1]
            transitions = sum(st[1][0][0] for st in combo)
            inversions = sum(st[1][0][1] for st in combo)
            flips = sum(st[1][0][2] for st in combo) + flip_pen
            for idx in range(k - 1):
                prev_last = combo[idx][0][1]
                next_first = combo[idx + 1][0][0]
                if prev_last != next_first:
                    transitions += 1
                    if rank[prev_last] > rank[next_first]:
                        inversions += 1
            cost = (transitions, inversions, flips)
            key = (first_c, last_c)
            if key not in states or cost < states[key][0]:
                child_keys = tuple(st[0] for st in combo)
                states[key] = (cost, perm, child_keys)
    return states


def apply_optimal_order(clade, dp_map: dict, target_key: tuple[str, str], child_dps_cache: dict) -> None:
    if clade.is_terminal():
        return
    _, perm, child_keys = dp_map[target_key]
    original_children = list(clade.clades)
    reordered_children = [original_children[i] for i in perm]
    clade.clades = reordered_children
    for ch, ch_key in zip(reordered_children, child_keys):
        apply_optimal_order(ch, child_dps_cache[id(ch)], ch_key, child_dps_cache)


def build_cache_and_dp(clade, tip_to_clade: dict[str, str], rank: dict[str, int], cache: dict):
    if clade.is_terminal():
        c = tip_to_clade[clade.name]
        dp = {(c, c): ((0, 0, 0), (), ())}
        cache[id(clade)] = dp
        return dp
    for ch in clade.clades:
        build_cache_and_dp(ch, tip_to_clade, rank, cache)
    dp = optimize_clade_order(clade, tip_to_clade, rank)
    cache[id(clade)] = dp
    return dp


def contiguous_runs(labels: list[str]) -> list[tuple[str, int]]:
    runs: list[tuple[str, int]] = []
    for lbl in labels:
        if not runs or runs[-1][0] != lbl:
            runs.append((lbl, 1))
        else:
            runs[-1] = (lbl, runs[-1][1] + 1)
    return runs


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input-tree",
        default="03_species_phylogeny/data/inputs/3.0_busco_supermatrix.tree",
        help="Input unrooted Newick species tree",
    )
    parser.add_argument(
        "--metadata",
        default="01_genome_annotation/data/inputs/1.0_genome_metadata.tsv",
        help="Genome metadata TSV mapping accession to Clade_Label",
    )
    parser.add_argument(
        "--output-tree",
        default="03_species_phylogeny/data/results/3.0_busco_supermatrix_midpoint.tree",
        help="Output midpoint-rooted and node-rotated Newick tree",
    )
    args = parser.parse_args()

    out_path = Path(args.output_tree)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    tip_to_clade = load_tip_to_clade(Path(args.metadata))
    rank = {c: i for i, c in enumerate(TARGET_ORDER_NEWICK)}

    tree = Phylo.read(args.input_tree, "newick")
    tree.root_at_midpoint()
    tree.ladderize(reverse=False)

    cache: dict = {}
    root_dp = build_cache_and_dp(tree.root, tip_to_clade, rank, cache)
    best_root_key = min(
        root_dp.keys(),
        key=lambda k: (
            root_dp[k][0][0],
            root_dp[k][0][1],
            0 if k[0] == "Oryza" else 1,
            0 if k[1] == "M. pennisetigena" else 1,
            root_dp[k][0][2],
        ),
    )
    apply_optimal_order(tree.root, root_dp, best_root_key, cache)

    Phylo.write(tree, str(out_path), "newick")

    ordered_clades = [tip_to_clade[t.name] for t in tree.get_terminals()]
    runs = contiguous_runs(ordered_clades)
    print(f"Midpoint-rooted & node-rotated tree written to {out_path} ({tree.count_terminals()} tips)")
    print(f"Contiguous clade blocks ({len(runs)}):")
    for idx, (clade_name, count) in enumerate(runs, 1):
        print(f"  {idx:2d}. {clade_name} (n={count})")

    assert len(runs) == 11, f"Expected 11 contiguous clade blocks, got {len(runs)}"
    assert [c for c, _ in runs] == TARGET_ORDER_NEWICK, (
        f"Clade order mismatch: {[c for c, _ in runs]} != {TARGET_ORDER_NEWICK}"
    )


if __name__ == "__main__":
    main()
