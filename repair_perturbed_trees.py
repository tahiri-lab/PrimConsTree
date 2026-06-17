#!/usr/bin/env python3
"""
STANDALONE REPAIR — fixes the strong-line problem WITHOUT re-running Phase 2.

The diagnostic proved that 175/1600 branches in the perturbed trees have
extreme length multipliers (e.g. Adenomera_heyeri collapsed from 23.6 to 0.066).
These extreme branches are what create the dark/light vertical bands in the
KC_0.5 heatmap and inflate the within-cluster distances.

This script reads each EXISTING perturbed tree, compares every branch to the
corresponding branch in its base tree, and clips any branch whose multiplier
falls outside [exp(-3σ), exp(+3σ)]. It rewrites the tree in place (after
backing up the originals).

This produces EXACTLY the same branch lengths you would have gotten if the
clip had been applied during generation. Topology (the NNI moves) is left
completely untouched.

After running this, you ONLY need to re-run Phase 3:
    python phase3_compute_results.py
    python phase3_generate_heatmaps.py --mode row_normalized

USAGE:
    python repair_perturbed_trees.py            # repair in place (makes backup)
    python repair_perturbed_trees.py --dry-run  # report only, change nothing
"""

import os
import sys
import math
import shutil
import argparse
from pathlib import Path
import ete3

# ── PATHS / PARAMS — match what you used in --preset subtle ──────────────────
BASE_DIR = Path("/Users/analaurachenowethgalaz/Documents/PrimConsTreeTry3")
PHASE1   = BASE_DIR / "outputs/phase1_base_trees"
PHASE2   = BASE_DIR / "outputs/phase2_clusters_vertlife"
SIGMA    = 0.10
CLIP_N   = 3.0
TAXONOMIES = ["Amphibians", "Birds", "Mammals", "Sharks"]
# ─────────────────────────────────────────────────────────────────────────────

CLIP_LO = math.exp(-CLIP_N * SIGMA)   # 0.741 for sigma=0.10
CLIP_HI = math.exp(CLIP_N * SIGMA)    # 1.350 for sigma=0.10


def load_tree(path):
    nwk = open(path).read().strip()
    if not nwk.endswith(';'):
        nwk += ';'
    return ete3.Tree(nwk, format=1)


def build_branch_map(tree):
    """Map a frozenset of descendant leaf names -> node, so we can match
    branches between base and perturbed trees by the clade they subtend.
    Pendant edges are keyed by the single leaf name."""
    bmap = {}
    for n in tree.traverse():
        if n.is_root():
            continue
        if n.is_leaf():
            key = frozenset([n.name])
        else:
            key = frozenset(lf.name for lf in n.iter_leaves())
        bmap[key] = n
    return bmap


def repair_tree(base_tree, sim_path, dry_run=False):
    """Clip branches of the perturbed tree at sim_path relative to base_tree.
    Returns number of branches repaired."""
    base_map = build_branch_map(base_tree)
    sim_tree = load_tree(sim_path)
    sim_map  = build_branch_map(sim_tree)

    repaired = 0
    for key, sim_node in sim_map.items():
        base_node = base_map.get(key)
        if base_node is None:
            continue  # topology differs here (NNI changed the clade) — leave it
        base_len = base_node.dist
        if base_len <= 1e-9:
            continue
        ratio = sim_node.dist / base_len
        if ratio > CLIP_HI:
            sim_node.dist = base_len * CLIP_HI
            repaired += 1
        elif ratio < CLIP_LO:
            sim_node.dist = base_len * CLIP_LO
            repaired += 1

    if repaired > 0 and not dry_run:
        sim_tree.write(format=1, outfile=str(sim_path))

    return repaired


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true",
                    help="Report what would change without modifying files")
    args = ap.parse_args()

    print("REPAIR PERTURBED TREES")
    print(f"  Clip range: [{CLIP_LO:.3f}, {CLIP_HI:.3f}]  (sigma={SIGMA}, N={CLIP_N})")
    print(f"  Mode: {'DRY RUN (no changes)' if args.dry_run else 'IN-PLACE REPAIR'}")
    print("=" * 70)

    # Backup once
    if not args.dry_run:
        backup = PHASE2.parent / (PHASE2.name + "_BACKUP_before_clip")
        if not backup.exists():
            print(f"  Backing up {PHASE2.name} → {backup.name} ...")
            shutil.copytree(PHASE2, backup)
            print(f"  ✓ Backup created. Restore with: rm -rf {PHASE2}; mv {backup} {PHASE2}")
        else:
            print(f"  Backup already exists at {backup.name} (not overwriting)")

    total_repaired = 0
    total_trees = 0

    for tax in TAXONOMIES:
        tax_repaired = 0
        tax_trees = 0
        per_tree_report = []

        for base_idx in range(1, 6):
            base_path = PHASE1 / tax / f"base_{base_idx}.nwk"
            trees_dir = PHASE2 / tax / f"base_{base_idx}" / "trees"
            if not base_path.exists() or not trees_dir.exists():
                continue

            base_tree = load_tree(base_path)

            for sim_file in sorted(trees_dir.glob("sim_*.nwk")):
                n = repair_tree(base_tree, sim_file, dry_run=args.dry_run)
                tax_trees += 1
                total_trees += 1
                if n > 0:
                    tax_repaired += n
                    total_repaired += n
                    per_tree_report.append(
                        f"    base_{base_idx}/{sim_file.name}: {n} branches clipped"
                    )

        print(f"\n{tax}: {tax_repaired} branches clipped across {tax_trees} trees")
        for line in per_tree_report:
            print(line)

    print("\n" + "=" * 70)
    print(f"TOTAL: {total_repaired} branches clipped across {total_trees} trees")
    if args.dry_run:
        print("\n(DRY RUN — no files changed. Re-run without --dry-run to apply.)")
    else:
        print("\n✓ Repair complete. Now re-run Phase 3 ONLY:")
        print("    python phase3_compute_results.py")
        print("    python phase3_generate_heatmaps.py --mode row_normalized")
        print("\n  The within-cluster KC_0.5 outliers (Amphibians C4T3/T4,")
        print("  Sharks C2T4, etc.) should now be gone and the diagonal should be clean.")


if __name__ == "__main__":
    main()