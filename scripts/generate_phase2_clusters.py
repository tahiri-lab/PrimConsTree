#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Generate Phase 2 clustered tree datasets from multiple base trees.

Idea
----
Instead of generating all noisy trees from a single base tree, this script:
1. takes several base trees,
2. generates several perturbed copies from each base tree,
3. assigns each family of perturbed copies to one cluster.

This is more suitable for within-cluster vs between-cluster evaluation.

Example
-------
python scripts/generate_phase2_clusters.py \
    --base-dir datasets/kmedoids \
    --base-files cluster1.txt cluster2.txt cluster3.txt cluster4.txt \
    --trees-per-base 5 \
    --out-dir outputs/phase2_clusters \
    --seed 7

Outputs
-------
outputs/phase2_clusters/
├── trees/
│   ├── g1_001.nwk
│   ├── g1_002.nwk
│   ├── ...
├── metadata/
│   ├── tree_groups.csv
│   ├── generation_summary.csv
│   └── config.json
└── all_trees.txt
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import random
from pathlib import Path
from typing import List, Optional, Set

import ete3


# -----------------------------
# Basic helpers
# -----------------------------

def ensure_dir(path: Path) -> None:
    path.mkdir(parents=True, exist_ok=True)


def positive(x: Optional[float], eps: float = 1e-8) -> float:
    if x is None or x <= 0:
        return eps
    return x


def load_tree_with_positive_lengths(path: Path, eps: float = 1e-8) -> ete3.Tree:
    t = ete3.Tree(str(path), format=1)
    for n in t.traverse():
        n.dist = positive(getattr(n, "dist", None), eps)
    return t


def get_leaf_names(t: ete3.Tree) -> List[str]:
    return [lf.name for lf in t.iter_leaves()]


def root_height(t: ete3.Tree) -> float:
    return max(t.get_distance(leaf) for leaf in t.iter_leaves())


def scale_all_edges(
    t: ete3.Tree, factor: float, protected: Optional[Set[ete3.Tree]] = None
) -> None:
    protected = protected or set()
    for n in t.traverse():
        if n in protected:
            continue
        n.dist = positive(n.dist * factor)


def contract_unary_nodes(t: ete3.Tree) -> ete3.Tree:
    changed = True
    while changed:
        changed = False
        for n in list(t.traverse("postorder")):
            if n.is_root():
                continue
            if (not n.is_leaf()) and len(n.children) == 1:
                child = n.children[0]
                child.dist = positive(child.dist + n.dist)
                parent = n.up
                child.detach()
                parent.add_child(child)
                n.detach()
                changed = True
    return t


# -----------------------------
# Topology noise
# -----------------------------

def swap_leaf_labels_with_lengths(
    t: ete3.Tree,
    frac: float,
    anchors: Set[str],
    protect_anchors: bool = True,
) -> None:
    if frac <= 0.0:
        return

    leaves = list(t.iter_leaves())
    if protect_anchors and anchors:
        leaves = [lf for lf in leaves if lf.name not in anchors]

    n = len(leaves)
    if n < 2:
        return

    k = int(round(frac * n))
    k = max(2, min(k, n))
    if k % 2 == 1:
        k -= 1
    if k < 2:
        return

    chosen = random.sample(leaves, k)
    random.shuffle(chosen)

    for i in range(0, k, 2):
        a = chosen[i]
        b = chosen[i + 1]
        a.name, b.name = b.name, a.name
        a.dist, b.dist = b.dist, a.dist


def parse_nni_moves(value: float, n_leaves: int) -> int:
    if value <= 0:
        return 0
    if value < 1.0:
        return max(1, int(round(value * n_leaves)))
    return int(round(value))


def nni_perturb(
    t: ete3.Tree,
    moves: int,
    anchors: Set[str],
    protect_anchors: bool = True,
) -> None:
    if moves <= 0:
        return

    def contains_anchor(node: ete3.Tree) -> bool:
        return any((lf.name in anchors) for lf in node.iter_leaves())

    for _ in range(moves):
        candidates = []
        for v in t.traverse("preorder"):
            u = v.up
            if u is None:
                continue
            if len(u.children) != 2 or len(v.children) != 2:
                continue

            a = u.children[0] if u.children[1] is v else u.children[1]
            b, c = v.children[0], v.children[1]

            if protect_anchors and anchors:
                if contains_anchor(a) or contains_anchor(b) or contains_anchor(c):
                    continue

            candidates.append((u, v, a, b, c))

        if not candidates:
            return

        u, v, a, b, c = random.choice(candidates)
        swap_with = b if random.random() < 0.5 else c

        a_dist = float(getattr(a, "dist", 0.0) or 0.0)
        sw_dist = float(getattr(swap_with, "dist", 0.0) or 0.0)

        a.detach()
        swap_with.detach()
        u.add_child(swap_with)
        v.add_child(a)

        swap_with.dist = positive(a_dist)
        a.dist = positive(sw_dist)


def apply_topology_noise(
    t: ete3.Tree,
    topology_noise: str,
    swap_fraction: float,
    nni_moves: float,
    anchors: Set[str],
    protect_anchors_in_noise: bool = True,
) -> None:
    mode = (topology_noise or "none").lower()

    if mode == "none":
        return

    if mode == "swap_labels":
        swap_leaf_labels_with_lengths(
            t,
            frac=swap_fraction,
            anchors=anchors,
            protect_anchors=protect_anchors_in_noise,
        )
        return

    if mode == "nni":
        moves = parse_nni_moves(nni_moves, len(list(t.iter_leaves())))
        nni_perturb(
            t,
            moves=moves,
            anchors=anchors,
            protect_anchors=protect_anchors_in_noise,
        )
        return

    raise ValueError(f"Unknown topology_noise mode: {mode}")


# -----------------------------
# Branch length noise
# -----------------------------

def apply_length_scaling(
    t: ete3.Tree,
    length_scaling: str,
    mu: float,
    sigma: float,
    renormalize_root_height: str,
    base_height: float,
) -> None:
    mode = (length_scaling or "none").lower()

    if mode == "none":
        return

    def lognormal_scale() -> float:
        return math.exp(random.gauss(mu, sigma))

    if mode == "global":
        scale_all_edges(t, lognormal_scale())

    elif mode == "edgewise_lognormal":
        for n in t.traverse():
            n.dist = positive(n.dist * lognormal_scale())

    elif mode == "pendant_only_jitter":
        for n in t.iter_leaves():
            n.dist = positive(n.dist * lognormal_scale())

    elif mode == "internal_only_jitter":
        for n in t.traverse():
            if not n.is_leaf() and not n.is_root():
                n.dist = positive(n.dist * lognormal_scale())
    else:
        raise ValueError(f"Unknown length_scaling mode: {mode}")

    if (renormalize_root_height or "none").lower() == "to_base":
        h = root_height(t)
        if h > 0:
            scale_all_edges(t, base_height / h)


# -----------------------------
# Input parsing
# -----------------------------

def read_newick_lines(path: Path) -> List[str]:
    if not path.exists():
        raise FileNotFoundError(f"Missing file: {path}")
    text = path.read_text(encoding="utf-8").strip()
    if not text:
        return []
    lines = [x.strip() for x in text.splitlines() if x.strip()]
    cleaned = []
    for s in lines:
        if not s.endswith(";"):
            s += ";"
        cleaned.append(s)
    return cleaned


def choose_base_tree_from_file(path: Path, index: Optional[int] = None) -> ete3.Tree:
    trees = read_newick_lines(path)
    if not trees:
        raise ValueError(f"No trees found in {path}")

    if index is None:
        chosen = trees[0]
    else:
        if index < 0 or index >= len(trees):
            raise IndexError(f"Index {index} out of range for {path} with {len(trees)} trees")
        chosen = trees[index]

    return ete3.Tree(chosen, format=1)


# -----------------------------
# Main generation
# -----------------------------

def main() -> None:
    parser = argparse.ArgumentParser(description="Generate Phase 2 clustered noisy trees")
    parser.add_argument(
        "--base-dir",
        type=Path,
        default=Path("datasets/kmedoids"),
        help="Directory containing base tree files",
    )
    parser.add_argument(
        "--base-files",
        nargs="+",
        required=True,
        help="Base tree files, e.g. cluster1.txt cluster2.txt cluster3.txt cluster4.txt",
    )
    parser.add_argument(
        "--base-indexes",
        nargs="*",
        type=int,
        default=None,
        help="Optional index per base file (0-based). If omitted, first tree in each file is used.",
    )
    parser.add_argument(
        "--trees-per-base",
        type=int,
        default=5,
        help="How many noisy copies to generate per base tree",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        required=True,
        help="Output directory",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=7,
        help="Random seed",
    )

    # noise parameters
    parser.add_argument(
        "--topology-noise",
        choices=["none", "swap_labels", "nni"],
        default="nni",
    )
    parser.add_argument(
        "--swap-fraction",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--nni-moves",
        type=float,
        default=2.0,
        help="If <1, interpreted as fraction of leaves; else absolute number of NNI moves",
    )
    parser.add_argument(
        "--length-scaling",
        choices=["none", "global", "edgewise_lognormal", "pendant_only_jitter", "internal_only_jitter"],
        default="edgewise_lognormal",
    )
    parser.add_argument(
        "--mu",
        type=float,
        default=0.0,
        help="Lognormal mu for branch length perturbation",
    )
    parser.add_argument(
        "--sigma",
        type=float,
        default=0.15,
        help="Lognormal sigma for branch length perturbation",
    )
    parser.add_argument(
        "--renormalize-root-height",
        choices=["none", "to_base"],
        default="to_base",
    )

    args = parser.parse_args()
    random.seed(args.seed)

    if args.base_indexes is not None and len(args.base_indexes) not in (0, len(args.base_files)):
        raise ValueError("--base-indexes must have the same length as --base-files, or be omitted")

    out_dir = args.out_dir
    trees_dir = out_dir / "trees"
    meta_dir = out_dir / "metadata"
    ensure_dir(out_dir)
    ensure_dir(trees_dir)
    ensure_dir(meta_dir)

    all_newicks: List[str] = []
    tree_groups_rows = []
    generation_rows = []

    global_tree_id = 1

    for group_id, base_file in enumerate(args.base_files, start=1):
        base_path = args.base_dir / base_file
        base_index = None
        if args.base_indexes and len(args.base_indexes) > 0:
            base_index = args.base_indexes[group_id - 1]

        base_tree = choose_base_tree_from_file(base_path, base_index)
        for n in base_tree.traverse():
            n.dist = positive(getattr(n, "dist", None), 1e-8)

        base_height = root_height(base_tree)
        anchors: Set[str] = set()

        for copy_idx in range(1, args.trees_per_base + 1):
            t = base_tree.copy(method="deepcopy")
            contract_unary_nodes(t)

            apply_topology_noise(
                t=t,
                topology_noise=args.topology_noise,
                swap_fraction=args.swap_fraction,
                nni_moves=args.nni_moves,
                anchors=anchors,
                protect_anchors_in_noise=True,
            )

            apply_length_scaling(
                t=t,
                length_scaling=args.length_scaling,
                mu=args.mu,
                sigma=args.sigma,
                renormalize_root_height=args.renormalize_root_height,
                base_height=base_height,
            )

            out_name = f"g{group_id}_{copy_idx:03d}.nwk"
            out_path = trees_dir / out_name
            t.write(format=1, outfile=str(out_path))
            nwk = t.write(format=1).strip()
            all_newicks.append(nwk)

            tree_groups_rows.append({
                "tree_id": global_tree_id,
                "filename": out_name,
                "group": group_id,
                "source_file": base_file,
                "source_index": 0 if base_index is None else base_index,
            })

            generation_rows.append({
                "tree_id": global_tree_id,
                "filename": out_name,
                "group": group_id,
                "n_leaves": len(get_leaf_names(t)),
                "topology_noise": args.topology_noise,
                "swap_fraction": args.swap_fraction,
                "nni_moves": args.nni_moves,
                "length_scaling": args.length_scaling,
                "mu": args.mu,
                "sigma": args.sigma,
                "root_height": root_height(t),
                "source_file": base_file,
                "source_index": 0 if base_index is None else base_index,
            })

            global_tree_id += 1

    # all_trees.txt
    with (out_dir / "all_trees.txt").open("w", encoding="utf-8") as f:
        for nwk in all_newicks:
            f.write(nwk + "\n")

    # tree_groups.csv
    with (meta_dir / "tree_groups.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=["tree_id", "filename", "group", "source_file", "source_index"],
        )
        writer.writeheader()
        writer.writerows(tree_groups_rows)

    # generation_summary.csv
    with (meta_dir / "generation_summary.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=[
                "tree_id",
                "filename",
                "group",
                "n_leaves",
                "topology_noise",
                "swap_fraction",
                "nni_moves",
                "length_scaling",
                "mu",
                "sigma",
                "root_height",
                "source_file",
                "source_index",
            ],
        )
        writer.writeheader()
        writer.writerows(generation_rows)

    # config.json
    config = {
        "base_dir": str(args.base_dir),
        "base_files": args.base_files,
        "base_indexes": args.base_indexes,
        "trees_per_base": args.trees_per_base,
        "seed": args.seed,
        "topology_noise": args.topology_noise,
        "swap_fraction": args.swap_fraction,
        "nni_moves": args.nni_moves,
        "length_scaling": args.length_scaling,
        "mu": args.mu,
        "sigma": args.sigma,
        "renormalize_root_height": args.renormalize_root_height,
    }
    (meta_dir / "config.json").write_text(json.dumps(config, indent=2), encoding="utf-8")

    print(f"Done. Generated {len(all_newicks)} trees.")
    print(f"Trees dir: {trees_dir}")
    print(f"Groups CSV: {meta_dir / 'tree_groups.csv'}")
    print(f"Summary CSV: {meta_dir / 'generation_summary.csv'}")
    print(f"Combined file: {out_dir / 'all_trees.txt'}")


if __name__ == "__main__":
    main()