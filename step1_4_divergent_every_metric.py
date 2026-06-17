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
    """Parse NEXUS file and return {tree_name: newick_string}."""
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
        # Strip any leading [&R] / [&U] rooting annotation
        if newick.startswith('['):
            end = newick.find(']')
            if end != -1:
                newick = newick[end + 1:].strip()
        trees[tree_name] = newick

    return trees


def extract_trees_to_files(taxonomy_name, nexus_file, output_dir):
    """Extract all trees from NEXUS and save as individual .nwk files."""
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


# ─────────────────────────────────────────────────────────────────────────────
# Pairwise distances
# ─────────────────────────────────────────────────────────────────────────────

def load_ete3_trees(tree_files):
    """Load tree files as ete3 Tree objects."""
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
                    cmp = trees_list[i].compare(
                        trees_list[j],
                        unrooted=True
                    )
                    d = cmp["rf"]

                elif metric == "norm_rf":
                    cmp = trees_list[i].compare(
                        trees_list[j],
                        unrooted=True
                    )
                    d = cmp["norm_rf"]

                elif metric == "bsd":
                    d = bsd(
                        trees_list[i],
                        trees_list[j],
                        normalize=True
                    )
                elif metric == "kc05":

                    s1 = trees_list[i].write(format=1)
                    s2 = trees_list[j].write(format=1)

                    d = KC_dist(
                        s1,
                        s2,
                        lam=0.5
                    )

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
    Greedy farthest-point sampling.

    Step 1: pick the tree with the largest mean distance to all others as seed.
    Step 2: at each step, pick the unselected tree whose MINIMUM distance to
            the already-selected set is largest. (max-min objective)

    This gives you n_select trees spread out across tree space — far better
    than evenly-spaced indices when samples are exchangeable.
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


# ─────────────────────────────────────────────────────────────────────────────
# Save selected trees
# ─────────────────────────────────────────────────────────────────────────────

def save_base_trees(taxonomy_name, tree_files, selected_indices, output_base_dir):
    """Copy selected trees to base_trees directory with clean naming."""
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
        help="VertLife datasets directory"
    )
    parser.add_argument(
        "output_base_dir",
        nargs='?',
        default='/Users/analaurachenowethgalaz/Documents/PrimConsTreeTry3/outputs/phase1_base_trees',
        help="Output base trees directory"
    )
    parser.add_argument(
        "--metric",
        default="kc05",
        choices=["rf", "norm_rf", "bsd", "kc05"],
        help=(
            "Distance metric for pairwise comparison. "
            "Use the SAME metric you evaluate with so clusters are well-separated "
            "in that space. kc05 (default) = KC lambda=0.5, matches phase3 heatmap. "
            "rf/norm_rf = topology only. bsd = branch lengths only."
        )
    )

    args = parser.parse_args()

    vertlife_dir = Path(args.vertlife_dir)
    output_base_dir = Path(args.output_base_dir)

    if not vertlife_dir.exists():
        print(f"\n❌ VertLife directory not found: {vertlife_dir}")
        sys.exit(1)

    print(f"\n{'='*80}")
    print(f"STEP 1.4 (DIVERGENT): Pick 5 Maximally-Divergent Base Trees")
    print(f"{'='*80}")
    print(f"\nInput:  {vertlife_dir}")
    print(f"Output: {output_base_dir}")
    print(f"Metric: {args.metric}\n")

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

        # 1. Extract all trees
        temp_extract_dir = os.path.join(output_base_dir, f"_temp_{tax_name}")
        tree_files = extract_trees_to_files(tax_name, nexus_file, temp_extract_dir)

        if len(tree_files) < 5:
            print(f"  ✗ Only {len(tree_files)} trees, need at least 5")
            shutil.rmtree(temp_extract_dir, ignore_errors=True)
            continue

        # 2. Load as ete3 trees and compute pairwise RF
        ete_trees = load_ete3_trees(tree_files)
        D = compute_pairwise_distance_matrix(
            ete_trees,
            metric=args.metric
        )

        # 3. Greedy max-min selection
        selected_idx = greedy_max_min_select(D, n_select=5)
        print(f"     Selected indices (max-min): {selected_idx}")

        # 4. Diagnostics: how much more divergent are the selected 5
        #    compared to a random sample of 5?
        upper_tri = D[np.triu_indices_from(D, k=1)]
        all_pairs_mean = float(np.nanmean(upper_tri))
        all_pairs_max = float(np.nanmax(upper_tri))

        sel_pairs = []
        for i in range(len(selected_idx)):
            for j in range(i + 1, len(selected_idx)):
                sel_pairs.append(D[selected_idx[i], selected_idx[j]])
        sel_mean = float(np.mean(sel_pairs))
        sel_min = float(np.min(sel_pairs))

        ratio = (sel_mean / all_pairs_mean) if all_pairs_mean > 0 else float('nan')

        print(f"\n     📊 Divergence diagnostics ({args.metric}):")
        print(f"        All {len(tree_files)} trees, mean pairwise:  {all_pairs_mean:.2f}")
        print(f"        All {len(tree_files)} trees, max pairwise:   {all_pairs_max:.2f}")
        print(f"        Selected 5,   mean pairwise:    {sel_mean:.2f}  ({ratio:.2f}× all)")
        print(f"        Selected 5,   min pairwise:     {sel_min:.2f}")
        if ratio < 1.1:
            print(f"        ⚠️  Selected trees are barely more divergent than random.")
            print(f"           Posterior may be very tight; consider downloading more trees.")
        else:
            print(f"        ✓  Selected 5 are {(ratio-1)*100:.0f}% more spread than average.")

        # 5. Save base trees
        base_tree_dir, file_mapping = save_base_trees(
            tax_name, tree_files, selected_idx, str(output_base_dir)
        )
        print(f"\n     ✓ Saved 5 base trees to: {os.path.basename(base_tree_dir)}/")
        for clean_name, orig_name in file_mapping.items():
            print(f"       - {clean_name}.nwk (from {orig_name})")

        # Clean up
        shutil.rmtree(temp_extract_dir, ignore_errors=True)

        summary[tax_name] = {
            'total_trees_in_posterior': len(tree_files),
            'selected_indices': selected_idx,
            'selected_trees': list(file_mapping.values()),
            'mean_pairwise_rf_all': all_pairs_mean,
            'mean_pairwise_rf_selected': sel_mean,
            'min_pairwise_rf_selected': sel_min,
            'spread_ratio': ratio,
            'metric': args.metric,
            'base_tree_directory': tax_name,
        }

        print()

    # Save summary
    print(f"{'='*80}")
    print(f"STEP 1.4 COMPLETE")
    print(f"{'='*80}\n")

    summary_file = os.path.join(output_base_dir, 'STEP_1_4_SUMMARY.json')
    with open(summary_file, 'w') as f:
        json.dump(summary, f, indent=2)

    print(f"📊 Summary:\n")
    for tax_name, info in summary.items():
        print(f"  {tax_name}:")
        print(f"    Posterior size:                {info['total_trees_in_posterior']}")
        print(f"    Selected indices:              {info['selected_indices']}")
        print(f"    Mean pairwise RF (all):        {info['mean_pairwise_rf_all']:.2f}")
        print(f"    Mean pairwise RF (selected):   {info['mean_pairwise_rf_selected']:.2f}")
        print(f"    Spread ratio:                  {info['spread_ratio']:.2f}×")
        print()

    print(f"✅ All base trees saved to: {output_base_dir}")
    print(f"✅ Summary saved to: {summary_file}")
    print(f"\n📋 Next step:")
    print(f"   1. Re-run Phase 2 perturbation (your phase2_simple_clusters.py)")
    print(f"      → Try --preset subtle or --preset light first; with more divergent")
    print(f"        base trees you want SMALLER perturbations, not bigger ones.")
    print(f"   2. Re-generate consensus trees")
    print(f"   3. Re-run phase3_generate_heatmaps.py and check diag-pref%\n")


if __name__ == '__main__':
    main()