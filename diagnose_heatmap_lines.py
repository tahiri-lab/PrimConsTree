#!/usr/bin/env python3
"""
DIAGNOSTIC SCRIPT — Root cause analysis of strong vertical bands in KC_0.5 heatmap.

Run this from your PrimConsTreeTry3 directory:
    python diagnose_heatmap_lines.py

It checks THREE possible causes:
  1. gen_noisy_trees.py clip NOT applied  → multipliers outside [0.74, 1.35]
  2. Base tree branch length SCALE differences → some base trees 5–10× longer
  3. Selection of base trees → which specific tree is the outlier cluster
"""

import os
import math
from pathlib import Path
import numpy as np
import ete3

# ── PATHS — adjust if needed ──────────────────────────────────────────────────
BASE_DIR  = Path("/Users/analaurachenowethgalaz/Documents/PrimConsTreeTry3")
PHASE1    = BASE_DIR / "outputs/phase1_base_trees"
PHASE2    = BASE_DIR / "outputs/phase2_clusters_vertlife"
SIGMA     = 0.10   # the sigma you used in --preset subtle
CLIP_N    = 3.0    # the clip_sigma_n you set (3.0 * sigma = 0.30)
# ─────────────────────────────────────────────────────────────────────────────


def tree_stats(t: ete3.Tree):
    """Return (total_length, max_branch, mean_branch, n_branches)."""
    lengths = [n.dist for n in t.traverse() if not n.is_root()]
    if not lengths:
        return 0.0, 0.0, 0.0, 0
    return sum(lengths), max(lengths), sum(lengths)/len(lengths), len(lengths)


def load_tree(path):
    nwk = open(path).read().strip()
    if not nwk.endswith(';'):
        nwk += ';'
    return ete3.Tree(nwk, format=1)


# ─────────────────────────────────────────────────────────────────────────────
# CHECK 1: Is the lognormal clip actually being applied?
# We compare branch lengths in base trees vs perturbed trees.
# If clip is working: max(perturbed/base) ≤ exp(3σ), min ≥ exp(-3σ)
# ─────────────────────────────────────────────────────────────────────────────

def check_clip_applied():
    print("\n" + "="*70)
    print("CHECK 1: Is the lognormal clip actually being applied?")
    print(f"  Expected multiplier range: [{math.exp(-CLIP_N*SIGMA):.3f}, {math.exp(CLIP_N*SIGMA):.3f}]")
    print("="*70)

    clip_lo = math.exp(-CLIP_N * SIGMA)
    clip_hi = math.exp(CLIP_N * SIGMA)
    violations = 0
    total_edges = 0

    for tax in ["Amphibians", "Birds", "Mammals", "Sharks"]:
        for base_idx in range(1, 6):
            base_path = PHASE1 / tax / f"base_{base_idx}.nwk"
            trees_dir = PHASE2 / tax / f"base_{base_idx}" / "trees"

            if not base_path.exists() or not trees_dir.exists():
                continue

            base_tree = load_tree(base_path)
            base_lengths = {n.name: n.dist for n in base_tree.traverse() if not n.is_root()}

            for sim_file in sorted(trees_dir.glob("sim_*.nwk")):
                sim_tree = load_tree(sim_file)
                sim_lengths = {n.name: n.dist for n in sim_tree.traverse() if not n.is_root()}

                for node_name, base_len in base_lengths.items():
                    if base_len <= 1e-9:
                        continue
                    sim_len = sim_lengths.get(node_name, None)
                    if sim_len is None:
                        continue
                    ratio = sim_len / base_len
                    total_edges += 1
                    if ratio > clip_hi * 1.01 or ratio < clip_lo * 0.99:
                        violations += 1
                        if violations <= 5:
                            print(f"  VIOLATION: {tax}/base_{base_idx}/{sim_file.name} "
                                  f"node={node_name} ratio={ratio:.4f} "
                                  f"(base={base_len:.4f} sim={sim_len:.4f})")

    if violations == 0:
        print(f"  ✓ CLIP IS WORKING — checked {total_edges} edges, 0 violations")
    else:
        print(f"\n  ✗ CLIP IS NOT WORKING — {violations}/{total_edges} edges outside [{clip_lo:.3f}, {clip_hi:.3f}]")
        print(f"    → gen_noisy_trees.py patch was NOT applied. Apply it and re-run Phase 2.")


# ─────────────────────────────────────────────────────────────────────────────
# CHECK 2: Branch length SCALE of each base tree
# If base trees have very different total lengths, their perturbed offspring
# will have very different absolute KC_0.5 distances to all consensus trees.
# This creates dark/light vertical bands REGARDLESS of the clip.
# ─────────────────────────────────────────────────────────────────────────────

def check_base_tree_scales():
    print("\n" + "="*70)
    print("CHECK 2: Branch length scale differences across base trees")
    print("  Dark column = that cluster's base tree has LONGER branches than others")
    print("  Light column = that cluster's base tree has SHORTER branches than others")
    print("="*70)

    for tax in ["Amphibians", "Birds", "Mammals", "Sharks"]:
        print(f"\n{tax}:")
        print(f"  {'Cluster':>8}  {'TotalLen':>10}  {'MaxBranch':>10}  {'MeanBranch':>11}  {'Ratio_to_mean':>14}")

        total_lengths = []
        stats_list = []
        for base_idx in range(1, 6):
            base_path = PHASE1 / tax / f"base_{base_idx}.nwk"
            if not base_path.exists():
                stats_list.append(None)
                continue
            t = load_tree(base_path)
            tot, mx, mn, nb = tree_stats(t)
            total_lengths.append(tot)
            stats_list.append((tot, mx, mn, nb))

        if not total_lengths:
            print("  (no base trees found)")
            continue

        mean_total = np.mean(total_lengths)
        for i, s in enumerate(stats_list):
            if s is None:
                continue
            tot, mx, mn, nb = s
            ratio = tot / mean_total
            flag = ""
            if ratio > 1.5:
                flag = "  ← LONG BRANCHES  → dark column expected"
            elif ratio < 0.5:
                flag = "  ← SHORT BRANCHES → light column expected"
            print(f"  {'C'+str(i+1):>8}  {tot:>10.3f}  {mx:>10.4f}  {mn:>11.4f}  {ratio:>14.2f}×{flag}")

        print(f"  {'mean':>8}  {mean_total:>10.3f}")
        print(f"  max/min ratio: {max(total_lengths)/min(total_lengths):.2f}× "
              f"({'PROBLEMATIC' if max(total_lengths)/min(total_lengths) > 3 else 'ok'})")


# ─────────────────────────────────────────────────────────────────────────────
# CHECK 3: Actual perturbed tree stats — confirm which cluster causes problems
# ─────────────────────────────────────────────────────────────────────────────

def check_perturbed_tree_scales():
    print("\n" + "="*70)
    print("CHECK 3: Perturbed tree total lengths per cluster")
    print("  Shows mean ± std of total branch length across 5 perturbed trees")
    print("="*70)

    for tax in ["Amphibians", "Birds", "Mammals", "Sharks"]:
        print(f"\n{tax}:")
        print(f"  {'Cluster':>8}  {'Mean_TotalLen':>14}  {'Std_TotalLen':>13}  {'Min':>8}  {'Max':>8}")

        cluster_means = []
        for base_idx in range(1, 6):
            trees_dir = PHASE2 / tax / f"base_{base_idx}" / "trees"
            if not trees_dir.exists():
                cluster_means.append(None)
                continue

            sim_files = sorted(trees_dir.glob("sim_*.nwk"))
            lengths = []
            for sf in sim_files:
                try:
                    t = load_tree(sf)
                    tot, _, _, _ = tree_stats(t)
                    lengths.append(tot)
                except Exception:
                    pass

            if not lengths:
                cluster_means.append(None)
                continue

            m, s = np.mean(lengths), np.std(lengths)
            cluster_means.append(m)
            print(f"  {'C'+str(base_idx):>8}  {m:>14.3f}  {s:>13.3f}  {min(lengths):>8.3f}  {max(lengths):>8.3f}")

        valid = [x for x in cluster_means if x is not None]
        if len(valid) > 1:
            ratio = max(valid) / min(valid)
            print(f"  max/min cluster mean ratio: {ratio:.2f}× "
                  f"({'PROBLEMATIC — explains strong bands' if ratio > 2 else 'ok'})")


# ─────────────────────────────────────────────────────────────────────────────
# CHECK 4: Quick recommendation
# ─────────────────────────────────────────────────────────────────────────────

def print_recommendations():
    print("\n" + "="*70)
    print("RECOMMENDATIONS based on findings")
    print("="*70)
    print("""
If CHECK 1 shows VIOLATIONS:
  → The gen_noisy_trees.py patch was not applied.
  → Apply the two-change patch (lognormal_scale function + resolve_defaults).
  → Re-run Phase 2 and Phase 3.

If CHECK 2/3 show large max/min ratios (> 2–3×):
  → The base trees themselves have very different branch length scales.
  → The lognormal clip helps with extreme multipliers but cannot fix
    the fact that a base tree with total length 10 will produce perturbed
    trees that are absolutely farther in KC_0.5 from everything.
  → TWO FIX OPTIONS:

  Option A — Normalize branch lengths in gen_noisy_trees.py BEFORE perturbation:
    In create_config_yaml(), set:
        "renormalize_root_height": "to_base"  ← was "none"
    This rescales each perturbed tree so its root height matches the base tree's.
    Different clusters will then be on the same absolute scale.

  Option B — Use KC_0 (λ=0) for the heatmap instead of KC_0.5:
    KC_0 is purely topological and completely immune to branch length scale.
    In phase3_generate_heatmaps.py, change:
        METRIC = "KC_0"   ← was "KC_0.5"
    The heatmap will show clean diagonal without the dark/light bands.
    This is the FASTEST fix and the most defensible for the paper.

  Option C — Select base trees that have similar branch length scales:
    Add a branch-length-scale filter in step1_4_divergent.py:
    After greedy max-min selection, check if any selected tree's total
    length is > 2× the mean of selected trees; if so, replace it with
    the next-best RF-divergent tree that falls within the scale range.
""")


# ─────────────────────────────────────────────────────────────────────────────

if __name__ == "__main__":
    print("HEATMAP STRONG-LINE DIAGNOSTIC")
    print("Running three checks to find the root cause...")

    check_clip_applied()
    check_base_tree_scales()
    check_perturbed_tree_scales()
    print_recommendations()