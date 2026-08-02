#!/usr/bin/env python3
"""
compare_toy_consensus.py

Minimal sanity-check script: feed it exactly two conflicting trees
(tree1.nwk vs tree2.nwk) and watch how PrimConsTree v2 ("pct_v1" in your
METHODS dict — no old_prim kwarg) and FDCT actually resolve a genuine
50/50 topological tie, with wildly asymmetric branch lengths (100 vs 1)
layered on top.

This is NOT the Phase 3 pipeline. No clusters, no within/between,
no ground truth loop. Just: two trees in, two consensus trees out,
side by side, so you can eyeball exactly what each method did to the
conflict and to the branch lengths.

Usage:
    python compare_toy_consensus.py --tree1 tree1.nwk --tree2 tree2.nwk

If your repo layout differs from the Phase 3 script's assumptions,
fix REPO / the sys.path inserts below — same pattern as your original.
"""
from __future__ import annotations

import sys
import argparse
import tempfile
import os
from pathlib import Path
from typing import Dict, List

import numpy as np
import ete3

# ─── repo path wiring (same pattern as your phase3 script) ──────────────────
REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))
if str(REPO / "src") not in sys.path:
    sys.path.insert(0, str(REPO / "src"))

from scripts.utils.consensus import consensus
from scripts.utils.distances import bsd

# Only the two methods this toy example is actually about.
# NOTE on naming, since it trips people up every time:
#   alg="pct", no kwargs        -> PrimConsTree v2 (the paper's new version)
#   alg="pct", old_prim=True    -> PrimConsTree v1 (Sifat & Tahiri original)
# Your own METHODS dict calls these "pct_v1" and "pct_v0" respectively,
# which is a confusing offset from the paper's v1/v2 labels. Not my circus,
# not my monkeys — just don't mix up "pct_v1" (your code) with "PrimConsTree
# v1" (the paper). They are NOT the same thing.
METHODS = {
    "pct_v2 (PrimConsTree v2)": {"alg": "pct", "kwargs": {}},
    "fdct":                     {"alg": "fdct", "kwargs": {}},
}

# Where each method's consensus tree gets saved on disk.
OUTPUT_FILENAMES = {
    "pct_v2 (PrimConsTree v2)": "consensus_pct_v2.nwk",
    "fdct":                     "consensus_fdct.nwk",
}


def load_tree(path: Path) -> ete3.Tree:
    return ete3.Tree(str(path), format=1)


def write_two_tree_file(t1: ete3.Tree, t2: ete3.Tree) -> str:
    """consensus() wants a file with one newick per line. We only have two."""
    with tempfile.NamedTemporaryFile(mode="w", suffix=".txt", delete=False) as f:
        f.write(t1.write(format=1) + "\n")
        f.write(t2.write(format=1) + "\n")
        return f.name


def compute_consensus_tree(method_name: str, temp_file: str) -> ete3.Tree:
    spec = METHODS[method_name]
    cons, _ = consensus(filename=temp_file, alg=spec["alg"], coal=1.0, **spec["kwargs"])
    return cons


def get_split_bl_map(tree: ete3.Tree) -> Dict[frozenset, float]:
    """Map each bipartition (frozenset of leaves on each side) -> branch length."""
    leaves = set(tree.get_leaf_names())
    out = {}
    for node in tree.traverse():
        if node.is_root():
            continue
        child_leaves = frozenset(node.get_leaf_names())
        other_leaves = frozenset(leaves - child_leaves)
        split = frozenset([child_leaves, other_leaves])
        out[split] = node.dist
    return out


def rf_distance(t1: ete3.Tree, t2: ete3.Tree) -> float:
    rf, max_rf = t1.robinson_foulds(t2, unrooted_trees=True)[:2]
    return rf / max_rf if max_rf else 0.0


def describe_tree(label: str, t: ete3.Tree):
    print(f"\n--- {label} ---")
    print(t.write(format=1))
    print(t.get_ascii(show_internal=False, attributes=["name", "dist"]))
    bls = [n.dist for n in t.traverse() if not n.is_root()]
    print(f"  branch lengths: {sorted(round(b, 4) for b in bls)}")
    print(f"  std(branch lengths) = {np.std(bls):.6f}  "
          f"(near 0.0 with >1 distinct value is FDCT's forced-BL=1 fingerprint)")


def main():
    ap = argparse.ArgumentParser(description="Compare pct_v2 vs fdct on two toy trees.")
    ap.add_argument("--tree1", default="tree1.nwk", help="Path to first tree")
    ap.add_argument("--tree2", default="tree2.nwk", help="Path to second tree")
    ap.add_argument("--outdir", default=".", help="Where to write consensus_*.nwk files")
    args = ap.parse_args()

    t1_path, t2_path = Path(args.tree1), Path(args.tree2)
    if not t1_path.exists() or not t2_path.exists():
        print(f"❌ Missing input: {t1_path} exists={t1_path.exists()}, "
              f"{t2_path} exists={t2_path.exists()}")
        sys.exit(1)

    t1 = load_tree(t1_path)
    t2 = load_tree(t2_path)

    print("=" * 80)
    print("INPUT TREES")
    print("=" * 80)
    describe_tree("Tree 1 (input)", t1)
    describe_tree("Tree 2 (input)", t2)

    print(f"\nRF(tree1, tree2) = {rf_distance(t1, t2):.4f}  "
          f"(nonzero confirms these two actually conflict, not just decoration)")

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    temp_file = write_two_tree_file(t1, t2)
    results = {}
    try:
        for method_name in METHODS:
            print("\n" + "=" * 80)
            print(f"RUNNING: {method_name}")
            print("=" * 80)
            try:
                cons = compute_consensus_tree(method_name, temp_file)
            except Exception as e:
                print(f"  ⚠️  Consensus failed for {method_name}: {e}")
                continue
            results[method_name] = cons
            describe_tree(f"{method_name} consensus (output)", cons)

            out_path = outdir / OUTPUT_FILENAMES[method_name]
            cons.write(outfile=str(out_path), format=1)
            print(f"  💾 saved to: {out_path.resolve()}")

            print(f"  RF(consensus, tree1) = {rf_distance(cons, t1):.4f}")
            print(f"  RF(consensus, tree2) = {rf_distance(cons, t2):.4f}")
            try:
                print(f"  BSD(consensus, tree1) = {bsd(cons, t1, normalize=True):.4f}")
                print(f"  BSD(consensus, tree2) = {bsd(cons, t2, normalize=True):.4f}")
            except Exception as e:
                print(f"  ⚠️  BSD failed: {e}")
    finally:
        os.unlink(temp_file)

    # ─── Side-by-side branch length fingerprint ─────────────────────────────
    print("\n" + "=" * 80)
    print("BRANCH-LENGTH FIDELITY CHECK (per matched split)")
    print("=" * 80)
    print("If a method preserves real branch lengths, matched splits should show")
    print("the true asymmetric values (100, 99, 1, 1...). If a method flattens")
    print("everything to a constant, that's the fingerprint of a topology-only")
    print("method masquerading as branch-length-aware.\n")

    for method_name, cons in results.items():
        try:
            cons_map = get_split_bl_map(cons)
        except Exception as e:
            print(f"{method_name}: ⚠️  could not build split map ({e})\n")
            continue
        print(f"{method_name}:")
        for split, bl in sorted(cons_map.items(), key=lambda kv: -kv[1]):
            leafset = sorted(min(split, key=len))
            print(f"    split~{leafset}: BL={bl:.4f}")
        print()

    print("=" * 80)
    print("VERDICT HINTS")
    print("=" * 80)
    print("- If pct_v2's output has RF=0 against exactly one of tree1/tree2 and")
    print("  RF>0 against the other: it broke the 50/50 tie by picking ONE input")
    print("  tree's topology outright. WHICH one it picked is implementation")
    print("  tie-break order, not biology — rerun with tree1/tree2 swapped in the")
    print("  file to see if the 'winner' flips (it should, if it's just insertion")
    print("  order breaking the tie).")
    print("- If fdct's output is a star polytomy with every branch length == 1.0,")
    print("  that's expected: FDCT requires strict majority to resolve a clade,")
    print("  and this toy example is built so nothing clears that bar. It is")
    print("  being honest about the ambiguity, at the cost of discarding the")
    print("  100-vs-1 branch length signal entirely.")


if __name__ == "__main__":
    main()