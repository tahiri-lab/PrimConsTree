#!/usr/bin/env python3
"""
PHASE 3 (Part 3): Compute TWO types of distances:

1. CONSENSUS-TO-TREE DISTANCES (existing analysis)
   - Distance from each consensus tree to perturbed trees
   - Shows how well each method recovers the tree group

2. PAIRWISE CONSENSUS DISTANCES (new analysis)
   - Distance BETWEEN consensus trees of different methods
   - Shows how much methods agree/disagree
   - Useful for heatmaps comparing methods

Output:
- consensus_to_tree_distances.json (existing data reorganized)
- pairwise_consensus_distances.json (NEW - distances between consensuses)
- comparison_summary.csv (summary statistics)

Usage:
    python phase3_distance_analysis.py \
        --consensus-dir outputs/phase3_consensus_trees \
        --phase2-dir outputs/phase2_clusters_vertlife \
        --output-dir outputs/phase3_consensus_eval
"""
import json
import csv
import argparse
import numpy as np
import ete3
from pathlib import Path
from typing import Dict, List
import sys

# Distance computation functions
def normalized_rf(t1: ete3.Tree, t2: ete3.Tree) -> float:
    """Robinson-Foulds distance (normalized)."""
    try:
        rf, max_rf = t1.robinson_foulds(t2, unrooted_trees=True)[:2]
        return rf / max_rf if max_rf else np.nan
    except:
        return np.nan

def kc_distance(t1: ete3.Tree, t2: ete3.Tree, lam: float) -> float:
    """Kendall-Colijn distance."""
    try:
        # Try importing from your repo
        from scripts.utils.kcdist import KC_dist
        s1 = t1.write(format=1)
        s2 = t2.write(format=1)
        return KC_dist(s1, s2, lam=lam)
    except:
        return np.nan

def bsd_distance(t1: ete3.Tree, t2: ete3.Tree) -> float:
    """Branch Score Distance (normalized)."""
    try:
        from scripts.utils.distances import bsd
        return bsd(t1, t2, normalize=True)
    except:
        return np.nan

def compute_distance(metric: str, t1: ete3.Tree, t2: ete3.Tree) -> float:
    """Compute distance based on metric type."""
    if metric == "RF":
        return normalized_rf(t1, t2)
    elif metric == "KC_0":
        return kc_distance(t1, t2, lam=0.0)
    elif metric == "KC_0.5":
        return kc_distance(t1, t2, lam=0.5)
    elif metric == "BSD":
        return bsd_distance(t1, t2)
    else:
        return np.nan

METHODS = ["pct_v1", "pct_v0", "maj", "fdct"]
TAXONOMIES = ["Amphibians", "Birds", "Mammals", "Sharks"]
METRICS = ["RF", "KC_0", "KC_0.5", "BSD"]

def load_consensus_trees(consensus_dir: Path) -> Dict:
    """
    Load all consensus trees.
    
    Returns: {
        'method': {
            'taxonomy': {
                base_idx: tree
            }
        }
    }
    """
    data = {}
    
    for method in METHODS:
        method_dir = consensus_dir / method
        if not method_dir.exists():
            print(f"Warning: {method} directory not found")
            continue
        
        data[method] = {}
        
        for taxonomy in TAXONOMIES:
            tax_dir = method_dir / taxonomy
            if not tax_dir.exists():
                continue
            
            data[method][taxonomy] = {}
            
            for tree_file in sorted(tax_dir.glob("base_*_consensus.nwk")):
                try:
                    base_idx = int(tree_file.name.split("_")[1])
                    tree = ete3.Tree(str(tree_file), format=1)
                    data[method][taxonomy][base_idx] = tree
                except Exception as e:
                    print(f"Warning: Could not load {tree_file}: {e}")
    
    return data

def load_phase2_data(phase2_dir: Path) -> Dict:
    """
    Load Phase 2 perturbed trees for consensus-to-tree distances.
    
    Returns: {
        'taxonomy': {
            base_idx: [tree1, tree2, ...]
        }
    }
    """
    data = {}
    
    for taxonomy in TAXONOMIES:
        tax_dir = phase2_dir / taxonomy
        if not tax_dir.exists():
            continue
        
        data[taxonomy] = {}
        
        for base_dir in sorted(tax_dir.iterdir()):
            if not base_dir.is_dir() or not base_dir.name.startswith("base_"):
                continue
            
            try:
                base_idx = int(base_dir.name.split("_")[1])
            except (IndexError, ValueError):
                continue
            
            trees_dir = base_dir / "trees"
            tree_files = sorted(trees_dir.glob("sim_*.nwk"))
            
            perturbed_trees = []
            for tree_file in tree_files:
                try:
                    t = ete3.Tree(str(tree_file), format=1)
                    perturbed_trees.append(t)
                except Exception as e:
                    print(f"Warning: Could not load {tree_file}: {e}")
            
            if perturbed_trees:
                data[taxonomy][base_idx] = perturbed_trees
    
    return data

def compute_consensus_to_tree_distances(
    consensus_trees: Dict,
    phase2_data: Dict,
) -> Dict:
    """
    Compute distances from consensus trees to perturbed trees.

    Returns:
    {
        'metric': {
            'taxonomy': {
                'method': {
                    base_idx: {
                        'within': [...],
                        'between': [...],
                        'gap': [...]
                    }
                }
            }
        }
    }
    """

    results = {}

    for metric in METRICS:
        results[metric] = {}

        for taxonomy in TAXONOMIES:
            results[metric][taxonomy] = {}

            for method in METHODS:
                results[metric][taxonomy][method] = {}

                if (
                    method not in consensus_trees
                    or taxonomy not in consensus_trees[method]
                ):
                    continue

                # Iterate over each consensus tree
                for base_idx, consensus in consensus_trees[method][taxonomy].items():

                    if base_idx not in phase2_data[taxonomy]:
                        continue

                    # -----------------------------
                    # WITHIN distances
                    # -----------------------------
                    within_distances = []

                    perturbed_same_cluster = phase2_data[taxonomy][base_idx]

                    for tree in perturbed_same_cluster:
                        d = compute_distance(metric, consensus, tree)

                        if not np.isnan(d):
                            within_distances.append(d)

                    # -----------------------------
                    # BETWEEN distances
                    # -----------------------------
                    between_distances = []

                    for other_idx, other_trees in phase2_data[taxonomy].items():

                        # Skip same cluster
                        if other_idx == base_idx:
                            continue

                        for other_tree in other_trees:

                            d = compute_distance(
                                metric,
                                consensus,
                                other_tree
                            )

                            if not np.isnan(d):
                                between_distances.append(d)

                    # -----------------------------
                    # GAP
                    # -----------------------------
                    gap_distances = []

                    if between_distances:

                        mean_between = np.mean(between_distances)

                        for d in within_distances:
                            gap_distances.append(mean_between - d)

                    results[metric][taxonomy][method][base_idx] = {
                        'within': within_distances,
                        'between': between_distances,
                        'gap': gap_distances,
                    }

    return results

def compute_pairwise_consensus_distances(consensus_trees: Dict) -> Dict:
    """
    Compute distances BETWEEN consensus trees of different methods.
    
    Returns: {
        'metric': {
            'taxonomy': {
                base_idx: {
                    'pairwise_distances': {
                        'pct_v1_vs_pct_v0': distance,
                        'pct_v1_vs_maj': distance,
                        ...
                    },
                    'matrix': [[method1 vs method1, method1 vs method2, ...],
                               [method2 vs method1, method2 vs method2, ...],
                               ...]
                }
            }
        }
    }
    """
    results = {}
    
    for metric in METRICS:
        results[metric] = {}
        
        for taxonomy in TAXONOMIES:
            results[metric][taxonomy] = {}
            
            if taxonomy not in consensus_trees.get(METHODS[0], {}):
                continue
            
            for base_idx in consensus_trees[METHODS[0]][taxonomy]:
                # Check if all methods have this base_idx
                if not all(
                    method in consensus_trees 
                    and taxonomy in consensus_trees[method]
                    and base_idx in consensus_trees[method][taxonomy]
                    for method in METHODS
                ):
                    continue
                
                pairwise_dists = {}
                matrix = []
                
                for i, method1 in enumerate(METHODS):
                    matrix_row = []
                    for j, method2 in enumerate(METHODS):
                        if i == j:
                            d = 0.0
                        else:
                            tree1 = consensus_trees[method1][taxonomy][base_idx]
                            tree2 = consensus_trees[method2][taxonomy][base_idx]
                            d = compute_distance(metric, tree1, tree2)
                        
                        matrix_row.append(float(d) if not np.isnan(d) else None)
                        
                        if i < j:  # Only store upper triangle
                            key = f"{method1}_vs_{method2}"
                            pairwise_dists[key] = float(d) if not np.isnan(d) else None
                    
                    matrix.append(matrix_row)
                
                results[metric][taxonomy][base_idx] = {
                    'pairwise_distances': pairwise_dists,
                    'matrix': matrix,
                }
    
    return results

def main():
    parser = argparse.ArgumentParser(
        description="Compute Consensus-to-Tree and Pairwise Consensus distances"
    )
    parser.add_argument(
        "--consensus-dir",
        default="outputs/phase3_consensus_trees",
        help="Directory with consensus trees"
    )
    parser.add_argument(
        "--phase2-dir",
        default="outputs/phase2_clusters_vertlife",
        help="Phase 2 output directory"
    )
    parser.add_argument(
        "--output-dir",
        default="outputs/phase3_consensus_eval",
        help="Output directory"
    )
    
    args = parser.parse_args()
    
    consensus_dir = Path(args.consensus_dir)
    phase2_dir = Path(args.phase2_dir)
    output_dir = Path(args.output_dir)
    
    if not consensus_dir.exists():
        print(f"❌ Consensus directory not found: {consensus_dir}")
        sys.exit(1)
    
    if not phase2_dir.exists():
        print(f"❌ Phase 2 directory not found: {phase2_dir}")
        sys.exit(1)
    
    output_dir.mkdir(parents=True, exist_ok=True)
    
    print(f"\n{'='*80}")
    print(f"📊 Computing Consensus-to-Tree and Pairwise Distances")
    print(f"{'='*80}\n")
    
    # Load data
    print(f"Loading consensus trees from: {consensus_dir}")
    consensus_trees = load_consensus_trees(consensus_dir)
    print(f"✓ Loaded consensus trees\n")
    
    print(f"Loading Phase 2 perturbed trees from: {phase2_dir}")
    phase2_data = load_phase2_data(phase2_dir)
    print(f"✓ Loaded Phase 2 data\n")
    
    # Compute distances
    print(f"Computing consensus-to-tree distances...")
    c2t_distances = compute_consensus_to_tree_distances(consensus_trees, phase2_data)
    print(f"✓ Done\n")
    
    print(f"Computing pairwise consensus distances...")
    pairwise_distances = compute_pairwise_consensus_distances(consensus_trees)
    print(f"✓ Done\n")
    
    # Save results
    c2t_file = output_dir / "consensus_to_tree_distances.json"
    with open(c2t_file, 'w') as f:
        json.dump(c2t_distances, f, indent=2)
    print(f"✅ Saved consensus-to-tree distances: {c2t_file}")
    
    pairwise_file = output_dir / "pairwise_consensus_distances.json"
    with open(pairwise_file, 'w') as f:
        json.dump(pairwise_distances, f, indent=2)
    print(f"✅ Saved pairwise consensus distances: {pairwise_file}")
    
    # Generate comparison summary
    print(f"\n{'='*80}")
    print(f"PAIRWISE CONSENSUS DISTANCE SUMMARY")
    print(f"{'='*80}\n")
    
    summary_rows = []
    
    for metric in METRICS:
        for taxonomy in TAXONOMIES:
            if taxonomy not in pairwise_distances[metric]:
                continue
            
            print(f"\n{metric} - {taxonomy}:")
            print(f"{'Base':<6} {'pct_v1 vs pct_v0':<18} {'pct_v1 vs maj':<18} {'pct_v1 vs fdct':<18} {'pct_v0 vs maj':<18} {'pct_v0 vs fdct':<18} {'maj vs fdct':<18}")
            print(f"{'-'*130}")
            
            for base_idx in sorted(pairwise_distances[metric][taxonomy].keys()):
                pairwise = pairwise_distances[metric][taxonomy][base_idx]['pairwise_distances']
                
                row_data = {
                    'metric': metric,
                    'taxonomy': taxonomy,
                    'base_idx': base_idx,
                }
                
                comparisons = [
                    'pct_v1_vs_pct_v0',
                    'pct_v1_vs_maj',
                    'pct_v1_vs_fdct',
                    'pct_v0_vs_maj',
                    'pct_v0_vs_fdct',
                    'maj_vs_fdct',
                ]
                
                values = []
                for comp in comparisons:
                    d = pairwise.get(comp, np.nan)
                    values.append(f"{d:.4f}" if d is not None else "N/A")
                    row_data[comp] = d
                
                print(f"{base_idx:<6} {values[0]:<18} {values[1]:<18} {values[2]:<18} {values[3]:<18} {values[4]:<18} {values[5]:<18}")
                summary_rows.append(row_data)
    
    # Save summary CSV
    summary_file = output_dir / "pairwise_consensus_summary.csv"
    if summary_rows:
        with open(summary_file, 'w', newline='') as f:
            fieldnames = ['metric', 'taxonomy', 'base_idx', 'pct_v1_vs_pct_v0', 'pct_v1_vs_maj', 'pct_v1_vs_fdct', 'pct_v0_vs_maj', 'pct_v0_vs_fdct', 'maj_vs_fdct']
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(summary_rows)
        print(f"\n✅ Saved summary: {summary_file}")
    
    print(f"\n{'='*80}\n")
    print(f"📁 Output files:")
    print(f"  - {c2t_file}")
    print(f"  - {pairwise_file}")
    if summary_rows:
        print(f"  - {summary_file}")
    print()

if __name__ == "__main__":
    main()