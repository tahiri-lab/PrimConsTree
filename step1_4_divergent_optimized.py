#!/usr/bin/env python3
import os
import re
import sys
import json
import shutil
import argparse
from pathlib import Path
import numpy as np
import ete3
from scripts.utils.distances import bsd
from scripts.utils.kcdist import KC_dist
# ─────────────────────────────────────────────────────────────────────────────
# NEXUS parsing
# ─────────────────────────────────────────────────────────────────────────────
def parse_nexus_file(filepath):
    trees = {}
    with open(filepath, 'r') as f:
        content = f.read()
    trees_block_match = re.search(
        r'BEGIN TREES;(.*?)END;', content, re.DOTALL | re.IGNORECASE
    )
    if not trees_block_match:
        print(f"  ✗ No TREES block found in {filepath}")
        return trees
    trees_block = trees_block_match.group(1)
    tree_pattern = r'TREE\s+(\w+)\s*=\s*([^;]+);'
    for match in re.finditer(tree_pattern, trees_block, re.IGNORECASE):
        tree_name = match.group(1)
        newick = match.group(2).strip()
        if newick.startswith('['):
            end = newick.find(']')
            if end != -1:
                newick = newick[end + 1:].strip()
        trees[tree_name] = newick
    return trees

def extract_trees_to_files(taxonomy_name, nexus_file, output_dir):
    print(f"\n  📂 Parsing {nexus_file.name}...")
    os.makedirs(output_dir, exist_ok=True)
    trees = parse_nexus_file(str(nexus_file))
    print(f"     ✓ Extracted {len(trees)} trees")
    tree_files = []
    def _sort_key(name):
        m = re.search(r'\d+', name)
        return int(m.group()) if m else 0
    for tree_name in sorted(trees.keys(), key=_sort_key):
        newick = trees[tree_name]
        output_file = os.path.join(output_dir, f"{tree_name}.nwk")
        with open(output_file, 'w') as f:
            if not newick.endswith(';'):
                newick += ';'
            f.write(newick + '\n')
        tree_files.append(output_file)
    return tree_files

def load_ete3_trees(tree_files):
    ete_trees = []
    for tf in tree_files:
        with open(tf) as f:
            nwk = f.read().strip()
        if not nwk.endswith(';'):
            nwk = nwk + ';'
        ete_trees.append(ete3.Tree(nwk, format=1))
    return ete_trees

def compute_pairwise_distance_matrix(trees_list, metric='rf'):
    n = len(trees_list)
    D = np.zeros((n, n))
    print(f"     Computing {n}×{n} pairwise {metric} distance matrix...", end=" ")
    for i in range(n):
        for j in range(i + 1, n):
            try:
                if metric == "rf":
                    cmp = trees_list[i].compare(trees_list[j], unrooted=True)
                    d = cmp["rf"]
                elif metric == "norm_rf":
                    cmp = trees_list[i].compare(trees_list[j], unrooted=True)
                    d = cmp["norm_rf"]
                elif metric == "bsd":
                    d = bsd(trees_list[i], trees_list[j], normalize=True)
                elif metric == "kc05":
                    s1 = trees_list[i].write(format=1)
                    s2 = trees_list[j].write(format=1)
                    d = KC_dist(s1, s2, lam=0.5)
                else:
                    raise ValueError(f"Unknown metric: {metric}")
                D[i, j] = d
                D[j, i] = d
            except Exception as e:
                print(f"\nERROR ({i},{j}): {e}")
                D[i, j] = np.nan
                D[j, i] = np.nan
    print("✓")
    return D

# ─────────────────────────────────────────────────────────────────────────────
# Greedy farthest-point sampling
# ─────────────────────────────────────────────────────────────────────────────
def greedy_max_min_select(D, n_select=5, start_idx=None):
    """
    Greedy farthest-point sampling from a fixed starting tree.
    Returns the selected indices.
    """
    n = D.shape[0]
    if start_idx is None:
        mean_d = np.nanmean(D, axis=1)
        start_idx = int(np.nanargmax(mean_d))
    selected = [start_idx]
    while len(selected) < n_select:
        best_idx = -1
        best_score = -np.inf
        for i in range(n):
            if i in selected:
                continue
            min_d_to_selected = min(D[i, s] for s in selected)
            if min_d_to_selected > best_score:
                best_score = min_d_to_selected
                best_idx = i
        if best_idx == -1:
            break
        selected.append(best_idx)
    return selected

def _selection_min_pairwise(D, selected):
    """Minimum pairwise distance among a set of selected indices."""
    pairs = [D[selected[i], selected[j]]
             for i in range(len(selected))
             for j in range(i + 1, len(selected))]
    valid = [p for p in pairs if not np.isnan(p)]
    return min(valid) if valid else -np.inf

def greedy_max_min_select_optimized(D, n_select=5):
    """
    ── CHANGE 1 (new) ──────────────────────────────────────────────────────
    Try EVERY possible starting tree (all n of them) and return the selection
    whose minimum pairwise distance is largest.

    The standard greedy max-min is already near-optimal, but the very first
    seed matters: a bad seed can leave one cluster "near" another.  Running
    all starts (100 trees × O(n·k) greedy) takes ~seconds and guarantees
    the globally best greedy solution for a given metric.
    ────────────────────────────────────────────────────────────────────────
    """
    n = D.shape[0]
    best_selected = None
    best_min_d = -np.inf
    for start in range(n):
        sel = greedy_max_min_select(D, n_select, start_idx=start)
        min_d = _selection_min_pairwise(D, sel)
        if min_d > best_min_d:
            best_min_d = min_d
            best_selected = sel
    return best_selected, best_min_d

# ─────────────────────────────────────────────────────────────────────────────
# Save selected trees
# ─────────────────────────────────────────────────────────────────────────────
def save_base_trees(taxonomy_name, tree_files, selected_indices, output_base_dir):
    output_dir = os.path.join(output_base_dir, taxonomy_name)
    os.makedirs(output_dir, exist_ok=True)
    file_mapping = {}
    for i, idx in enumerate(selected_indices, 1):
        src_file = tree_files[idx]
        with open(src_file, 'r') as f:
            newick = f.read()
        dst_file = os.path.join(output_dir, f"base_{i}.nwk")
        with open(dst_file, 'w') as f:
            f.write(newick)
        file_mapping[f"base_{i}"] = os.path.basename(src_file)
    return output_dir, file_mapping

# ─────────────────────────────────────────────────────────────────────────────
# Main
# ─────────────────────────────────────────────────────────────────────────────
def main():
    parser = argparse.ArgumentParser(
        description="Step 1.4: Pick 5 maximally-divergent base trees per taxonomy"
    )
    parser.add_argument(
        "vertlife_dir",
        nargs='?',
        default='/Users/analaurachenowethgalaz/Documents/PrimConsTreeTry3/datasets/biological/vertlife',
    )
    parser.add_argument(
        "output_base_dir",
        nargs='?',
        default='/Users/analaurachenowethgalaz/Documents/PrimConsTreeTry3/outputs/phase1_base_trees',
    )
    parser.add_argument(
        "--metric",
        default="bsd",
        choices=["rf", "norm_rf", "bsd", "kc05"],
        help="Distance metric for pairwise comparison (default: bsd)"
    )
    # ── CHANGE 2 (new) ──────────────────────────────────────────────────────
    parser.add_argument(
        "--start-idx",
        type=int,
        default=None,
        help=(
            "Fix the greedy-selection seed to this tree index (0-based). "
            "Default (None) = pick the tree with max mean distance. "
            "Ignored when --optimize is set."
        ),
    )
    parser.add_argument(
        "--optimize",
        action="store_true",
        help=(
            "Try ALL possible starting trees and keep the selection that "
            "maximises the minimum pairwise distance.  Guarantees the best "
            "greedy solution for the chosen metric.  Adds a few seconds per "
            "taxonomy on a 100-tree posterior."
        ),
    )
    # ────────────────────────────────────────────────────────────────────────
    args = parser.parse_args()

    vertlife_dir   = Path(args.vertlife_dir)
    output_base_dir = Path(args.output_base_dir)

    if not vertlife_dir.exists():
        print(f"\n❌ VertLife directory not found: {vertlife_dir}")
        sys.exit(1)

    print(f"\n{'='*80}")
    print(f"STEP 1.4 (DIVERGENT): Pick 5 Maximally-Divergent Base Trees")
    print(f"{'='*80}")
    print(f"\nInput:    {vertlife_dir}")
    print(f"Output:   {output_base_dir}")
    print(f"Metric:   {args.metric}")
    # ── CHANGE 3 (new) ──────────────────────────────────────────────────────
    if args.optimize:
        print(f"Mode:     OPTIMIZED (all starting trees tried)")
    elif args.start_idx is not None:
        print(f"Mode:     fixed start-idx={args.start_idx}")
    else:
        print(f"Mode:     auto start (max mean distance)")
    # ────────────────────────────────────────────────────────────────────────
    print()
    os.makedirs(output_base_dir, exist_ok=True)

    taxonomies = {
        'Amphibians': 'AMPHIBIANS/output.nex',
        'Birds':      'BIRDS/output.nex',
        'Mammals':    'MAMMALS/output.nex',
        'Sharks':     'SHARKS/output.nex',
    }
    summary = {}

    for tax_name, rel_path in taxonomies.items():
        print(f"{'─'*80}")
        print(f"Processing: {tax_name}")
        print(f"{'─'*80}")

        nexus_file = vertlife_dir / rel_path
        if not nexus_file.exists():
            print(f"  ✗ File not found: {nexus_file}")
            continue

        temp_extract_dir = os.path.join(output_base_dir, f"_temp_{tax_name}")
        tree_files = extract_trees_to_files(tax_name, nexus_file, temp_extract_dir)
        if len(tree_files) < 5:
            print(f"  ✗ Only {len(tree_files)} trees, need at least 5")
            shutil.rmtree(temp_extract_dir, ignore_errors=True)
            continue

        ete_trees = load_ete3_trees(tree_files)
        D = compute_pairwise_distance_matrix(ete_trees, metric=args.metric)

        # ── CHANGE 4 (new): selection strategy ──────────────────────────────
        if args.optimize:
            print(f"     Trying all {len(tree_files)} starting trees (optimizing min pairwise)...")
            selected_idx, best_min_d = greedy_max_min_select_optimized(D, n_select=5)
            print(f"     ✓ Best selection: {selected_idx}  (min pairwise = {best_min_d:.4f})")
        else:
            selected_idx = greedy_max_min_select(D, n_select=5, start_idx=args.start_idx)
        # ────────────────────────────────────────────────────────────────────

        print(f"     Selected indices (max-min): {selected_idx}")

        upper_tri = D[np.triu_indices_from(D, k=1)]
        all_pairs_mean = float(np.nanmean(upper_tri))
        all_pairs_max  = float(np.nanmax(upper_tri))
        sel_pairs = [D[selected_idx[i], selected_idx[j]]
                     for i in range(len(selected_idx))
                     for j in range(i + 1, len(selected_idx))]
        sel_mean = float(np.mean(sel_pairs))
        sel_min  = float(np.min(sel_pairs))
        ratio    = (sel_mean / all_pairs_mean) if all_pairs_mean > 0 else float('nan')

        print(f"\n     📊 Divergence diagnostics ({args.metric}):")
        print(f"        All {len(tree_files)} trees, mean pairwise:  {all_pairs_mean:.4f}")
        print(f"        All {len(tree_files)} trees, max pairwise:   {all_pairs_max:.4f}")
        print(f"        Selected 5,   mean pairwise:    {sel_mean:.4f}  ({ratio:.2f}× all)")
        print(f"        Selected 5,   min pairwise:     {sel_min:.4f}")

        # ── CHANGE 5 (new): show full 5×5 pairwise matrix of selected ───────
        print(f"\n     Pairwise {args.metric} matrix of the 5 selected trees:")
        header = "         " + "".join(f"  B{i+1:1d}   " for i in range(len(selected_idx)))
        print(header)
        for ri, ii in enumerate(selected_idx):
            row = f"     B{ri+1:1d}   "
            for ci, jj in enumerate(selected_idx):
                row += f"{D[ii,jj]:6.3f} "
            print(row)
        # ────────────────────────────────────────────────────────────────────

        if ratio < 1.1:
            print(f"\n        ⚠️  Selected trees barely more divergent than random.")
        else:
            print(f"\n        ✓  Selected 5 are {(ratio-1)*100:.0f}% more spread than average.")

        base_tree_dir, file_mapping = save_base_trees(
            tax_name, tree_files, selected_idx, str(output_base_dir)
        )
        print(f"\n     ✓ Saved 5 base trees to: {os.path.basename(base_tree_dir)}/")
        for clean_name, orig_name in file_mapping.items():
            print(f"       - {clean_name}.nwk (from {orig_name})")

        shutil.rmtree(temp_extract_dir, ignore_errors=True)
        summary[tax_name] = {
            'total_trees_in_posterior': len(tree_files),
            'selected_indices': selected_idx,
            'selected_trees': list(file_mapping.values()),
            'mean_pairwise_dist_all': all_pairs_mean,
            'mean_pairwise_dist_selected': sel_mean,
            'min_pairwise_dist_selected': sel_min,
            'spread_ratio': ratio,
            'metric': args.metric,
            'optimized': args.optimize,
            'start_idx_used': selected_idx[0],
            'base_tree_directory': tax_name,
        }
        print()

    print(f"{'='*80}")
    print(f"STEP 1.4 COMPLETE")
    print(f"{'='*80}\n")
    summary_file = os.path.join(output_base_dir, 'STEP_1_4_SUMMARY.json')
    with open(summary_file, 'w') as f:
        json.dump(summary, f, indent=2)
    for tax_name, info in summary.items():
        print(f"  {tax_name}:")
        print(f"    Mean pairwise (selected):  {info['mean_pairwise_dist_selected']:.4f}")
        print(f"    Min  pairwise (selected):  {info['min_pairwise_dist_selected']:.4f}")
        print(f"    Spread ratio:              {info['spread_ratio']:.2f}×")
        print()
    print(f"✅ Summary saved to: {summary_file}")

if __name__ == '__main__':
    main()