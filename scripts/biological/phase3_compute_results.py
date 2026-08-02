#!/usr/bin/env python3
"""
Phase 3: Consensus Evaluation

This script evaluates consensus tree methods on the perturbed datasets
generated in Phase 2.

For each cluster (base tree + 5 perturbed replicates):
- Computes consensus trees using 4 methods (PCT V2, PCT V1, Majority Rule, FDCT)
- Measures distance from consensus to ground truth (base tree)
- Computes within-cluster and between-cluster distances

Metrics:
- Robinson-Foulds (RF)
- Kendall-Colijn with lambda values: 0.0, 0.1, 0.25, 0.5, 0.75, 1.0
- Branch Score Distance (BSD)

Usage:
    python scripts/biological/phase3_compute_results.py
"""

import os
import sys
import csv
import json
import argparse
import tempfile
from pathlib import Path
from typing import Dict, List, Optional, Any

import numpy as np
import ete3

# Add project root to path for imports
sys.path.insert(0, str(Path(__file__).parent.parent.parent))

from scripts.utils.consensus import consensus
from scripts.utils.distances import bsd
from scripts.utils.kcdist import KC_dist


# ============================================================================
# Configuration
# ============================================================================

TAXONOMIES = ["Amphibians", "Birds", "Mammals", "Sharks"]

# Consensus methods
METHODS = {
    "pct_v2": {"alg": "pct", "kwargs": {}},
    "pct_v1": {"alg": "pct", "kwargs": {"old_prim": True}},
    "maj":    {"alg": "maj", "kwargs": {}},
    "fdct":   {"alg": "fdct", "kwargs": {}},
}

# Distance metrics to evaluate
METRICS = [
    "RF",
    "KC_0.0",
    "KC_0.1",
    "KC_0.25",
    "KC_0.5",
    "KC_0.75",
    "KC_1.0",
    "BSD"
]


# ============================================================================
# Distance computation utilities
# ============================================================================

def normalized_rf(t1: ete3.Tree, t2: ete3.Tree) -> float:
    """
    Compute normalized Robinson-Foulds distance.
    
    Args:
        t1: First tree
        t2: Second tree
    
    Returns:
        Normalized RF distance (0-1)
    """
    rf, max_rf = t1.robinson_foulds(t2, unrooted_trees=True)[:2]
    return rf / max_rf if max_rf > 0 else 0.0


def bsd_distance(t1: ete3.Tree, t2: ete3.Tree) -> float:
    """
    Compute normalized Branch Score Distance.
    
    Args:
        t1: First tree
        t2: Second tree
    
    Returns:
        Normalized BSD
    """
    return bsd(t1, t2, normalize=True)


def kc_distance(t1: ete3.Tree, t2: ete3.Tree, lam: float) -> float:
    """
    Compute Kendall-Colijn distance with specified lambda.
    
    Args:
        t1: First tree
        t2: Second tree
        lam: Lambda parameter (0 = topology only, 1 = branch lengths only)
    
    Returns:
        Kendall-Colijn distance
    """
    s1 = t1.write(format=1)
    s2 = t2.write(format=1)
    return KC_dist(s1, s2, lam=lam)


def compute_distance(metric: str, t1: ete3.Tree, t2: ete3.Tree) -> float:
    """
    Compute distance based on metric type.
    
    Args:
        metric: Metric name
        t1: First tree
        t2: Second tree
    
    Returns:
        Distance value
    """
    try:
        if metric == "RF":
            return normalized_rf(t1, t2)
        elif metric == "KC_0.0":
            return kc_distance(t1, t2, lam=0.0)
        elif metric == "KC_0.1":
            return kc_distance(t1, t2, lam=0.1)
        elif metric == "KC_0.25":
            return kc_distance(t1, t2, lam=0.25)
        elif metric == "KC_0.5":
            return kc_distance(t1, t2, lam=0.5)
        elif metric == "KC_0.75":
            return kc_distance(t1, t2, lam=0.75)
        elif metric == "KC_1.0":
            return kc_distance(t1, t2, lam=1.0)
        elif metric == "BSD":
            return bsd_distance(t1, t2)
        else:
            raise ValueError(f"Unknown metric: {metric}")
    except Exception as e:
        return float('nan')


# ============================================================================
# Data loading
# ============================================================================

def load_phase2_data(phase2_dir: Path) -> Dict:
    """
    Load all Phase 2 data (base trees and perturbed trees).
    
    Args:
        phase2_dir: Directory containing Phase 2 output
    
    Returns:
        Dictionary: {taxonomy: {base_idx: {'base_tree': ete3.Tree, 'perturbed_trees': [...]}}}
    """
    data = {}
    
    for taxonomy in TAXONOMIES:
        tax_dir = phase2_dir / taxonomy
        if not tax_dir.exists():
            print(f"Warning: {taxonomy} directory not found")
            continue
        
        data[taxonomy] = {}
        
        # Find base tree directories
        base_dirs = sorted([d for d in tax_dir.iterdir() 
                           if d.is_dir() and d.name.startswith("base_")])
        
        for base_dir in base_dirs:
            try:
                base_idx = int(base_dir.name.split("_")[1])
            except (IndexError, ValueError):
                continue
            
            # Find base tree file
            base_tree_path = None
            possible_paths = [
                Path("outputs/eval_bio/base_trees") / taxonomy / f"base_{base_idx}.nwk",
                Path.cwd() / "outputs/eval_bio/base_trees" / taxonomy / f"base_{base_idx}.nwk",
            ]
            
            for path in possible_paths:
                if path.exists():
                    base_tree_path = path
                    break
            
            base_tree = None
            if base_tree_path and base_tree_path.exists():
                try:
                    base_tree = ete3.Tree(str(base_tree_path), format=1)
                except Exception as e:
                    print(f"Warning: Could not load base tree {base_tree_path}: {e}")
            
            # Load perturbed trees
            trees_dir = base_dir / "trees"
            if not trees_dir.exists():
                continue
                
            tree_files = sorted(trees_dir.glob("sim_*.nwk"))
            
            perturbed_trees = []
            for tree_file in tree_files:
                try:
                    t = ete3.Tree(str(tree_file), format=1)
                    perturbed_trees.append(t)
                except Exception as e:
                    print(f"Warning: Could not load {tree_file}: {e}")
            
            if perturbed_trees:
                data[taxonomy][base_idx] = {
                    'base_tree': base_tree,
                    'perturbed_trees': perturbed_trees,
                }
        
        print(f"Loaded {len(data[taxonomy])} clusters for {taxonomy}")
    
    return data


# ============================================================================
# Consensus computation
# ============================================================================

def compute_consensus(method_name: str, trees: List[ete3.Tree]) -> ete3.Tree:
    """
    Compute consensus tree using specified method.
    
    Args:
        method_name: Name of consensus method
        trees: List of input trees
    
    Returns:
        Consensus tree
    """
    with tempfile.NamedTemporaryFile(mode='w', suffix='.txt', delete=False) as f:
        for tree in trees:
            f.write(tree.write(format=1) + "\n")
        temp_file = f.name
    
    try:
        spec = METHODS[method_name]
        cons, _ = consensus(
            filename=temp_file,
            alg=spec["alg"],
            coal=1.0,
            **spec["kwargs"],
        )
        return cons
    finally:
        os.unlink(temp_file)


# ============================================================================
# Cluster evaluation
# ============================================================================

def evaluate_cluster(
    taxonomy: str,
    base_idx: int,
    base_tree: ete3.Tree,
    perturbed_trees: List[ete3.Tree],
    all_data: Dict,
    consensus_dir: Path
) -> Dict:
    """
    Evaluate all methods on one cluster.
    
    Args:
        taxonomy: Taxonomic group name
        base_idx: Base tree index
        base_tree: Ground truth tree
        perturbed_trees: List of perturbed trees
        all_data: All loaded data for between-cluster distances
        consensus_dir: Directory to save consensus trees
    
    Returns:
        Dictionary of results by method and metric
    """
    results = {}
    
    for method_name in METHODS:
        results[method_name] = {}
        
        # Compute consensus
        try:
            consensus_tree = compute_consensus(method_name, perturbed_trees)
            
            # Save consensus tree
            method_dir = consensus_dir / method_name / taxonomy
            method_dir.mkdir(parents=True, exist_ok=True)
            
            output_file = method_dir / f"base_{base_idx}_consensus.nwk"
            consensus_tree.write(outfile=str(output_file), format=1)
            
        except Exception as e:
            print(f"    Warning: Consensus failed for {method_name}: {e}")
            continue
        
        # Evaluate each metric
        for metric in METRICS:
            # Within-cluster distances (consensus vs each perturbed tree)
            within_distances = []
            for tree in perturbed_trees:
                d = compute_distance(metric, consensus_tree, tree)
                if not np.isnan(d):
                    within_distances.append(d)
            
            # Between-cluster distances (consensus vs trees from other clusters)
            between_distances = []
            for other_tax in TAXONOMIES:
                if other_tax != taxonomy:
                    continue
                for other_idx, other_data in all_data[other_tax].items():
                    if other_idx == base_idx:
                        continue
                    for other_tree in other_data['perturbed_trees']:
                        d = compute_distance(metric, consensus_tree, other_tree)
                        if not np.isnan(d):
                            between_distances.append(d)
            
            # Distance to ground truth
            to_gt = float('nan')
            if base_tree is not None:
                to_gt = compute_distance(metric, consensus_tree, base_tree)
            
            # Store results
            results[method_name][metric] = {
                'within': within_distances,
                'between': between_distances,
                'to_gt': to_gt,
                'mean_within': float(np.mean(within_distances)) if within_distances else float('nan'),
                'mean_between': float(np.mean(between_distances)) if between_distances else float('nan'),
                'gap': (float(np.mean(between_distances) - np.mean(within_distances))
                       if within_distances and between_distances else float('nan')),
            }
    
    return results


# ============================================================================
# Main entry point
# ============================================================================

def main():
    """Main entry point."""
    parser = argparse.ArgumentParser(
        description="Phase 3: Compute consensus evaluation results"
    )
    parser.add_argument(
        "--phase2-dir",
        type=Path,
        default=Path("outputs/eval_bio/perturbed_trees"),
        help="Phase 2 output directory (default: outputs/eval_bio/perturbed_trees)"
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("outputs/eval_bio/consensus_eval"),
        help="Output directory for results (default: outputs/eval_bio/consensus_eval)"
    )
    parser.add_argument(
        "--consensus-dir",
        type=Path,
        default=Path("outputs/eval_bio/consensus_trees"),
        help="Directory to save consensus trees (default: outputs/eval_bio/consensus_trees)"
    )
    parser.add_argument(
        "--quiet",
        action="store_true",
        help="Suppress verbose output"
    )
    
    args = parser.parse_args()
    
    phase2_dir = args.phase2_dir
    output_dir = args.output_dir
    consensus_dir = args.consensus_dir
    
    # Validate inputs
    if not phase2_dir.exists():
        print(f"Error: Phase 2 directory not found: {phase2_dir}")
        sys.exit(1)
    
    # Create output directories
    output_dir.mkdir(parents=True, exist_ok=True)
    consensus_dir.mkdir(parents=True, exist_ok=True)
    
    if not args.quiet:
        print(f"\n{'='*80}")
        print(f"Phase 3: Consensus Evaluation")
        print(f"{'='*80}")
        print(f"\nPhase 2 data: {phase2_dir}")
        print(f"Output:       {output_dir}")
        print(f"Consensus trees: {consensus_dir}")
    
    # Load data
    if not args.quiet:
        print("\nLoading Phase 2 data...")
    
    all_data = load_phase2_data(phase2_dir)
    
    if not all_data:
        print("Error: No data loaded")
        sys.exit(1)
    
    # Evaluate all clusters
    if not args.quiet:
        print("\nEvaluating clusters...\n")
    
    # Initialize results structures
    csv_rows = []
    
    # Boxplot data: {method: {metric: {taxonomy: {'within': [], 'between': [], 'to_gt': [], 'gap': []}}}}
    boxplot_data = {}
    for method in METHODS:
        boxplot_data[method] = {}
        for metric in METRICS:
            boxplot_data[method][metric] = {
                tax: {'within': [], 'between': [], 'to_gt': [], 'gap': []}
                for tax in TAXONOMIES
            }
    
    # Process each taxonomy and cluster
    for taxonomy in TAXONOMIES:
        if taxonomy not in all_data:
            continue
        
        if not args.quiet:
            print(f"{'─'*80}")
            print(f"Taxonomy: {taxonomy}")
            print(f"{'─'*80}")
        
        for base_idx, cluster_data in sorted(all_data[taxonomy].items()):
            if not args.quiet:
                print(f"\nBase {base_idx}:")
            
            base_tree = cluster_data['base_tree']
            perturbed_trees = cluster_data['perturbed_trees']
            
            cluster_results = evaluate_cluster(
                taxonomy=taxonomy,
                base_idx=base_idx,
                base_tree=base_tree,
                perturbed_trees=perturbed_trees,
                all_data=all_data,
                consensus_dir=consensus_dir
            )
            
            # Add to CSV rows and boxplot data
            for method_name in METHODS:
                for metric in METRICS:
                    if (method_name not in cluster_results or 
                        metric not in cluster_results[method_name]):
                        continue
                    
                    metric_results = cluster_results[method_name][metric]
                    
                    # Add to CSV
                    csv_rows.append({
                        'taxonomy': taxonomy,
                        'base_idx': base_idx,
                        'method': method_name,
                        'metric': metric,
                        'mean_within': metric_results['mean_within'],
                        'mean_between': metric_results['mean_between'],
                        'gap': metric_results['gap'],
                        'to_ground_truth': metric_results['to_gt'],
                    })
                    
                    # Add to boxplot data
                    boxplot_data[method_name][metric][taxonomy]['within'].extend(
                        metric_results['within']
                    )
                    boxplot_data[method_name][metric][taxonomy]['between'].extend(
                        metric_results['between']
                    )
                    boxplot_data[method_name][metric][taxonomy]['to_gt'].append(
                        metric_results['to_gt']
                    )
                    if not np.isnan(metric_results['gap']):
                        boxplot_data[method_name][metric][taxonomy]['gap'].append(
                            metric_results['gap']
                        )
                    
                    # Print summary for this cluster
                    if not args.quiet:
                        mean_w = metric_results['mean_within']
                        mean_b = metric_results['mean_between']
                        gap = metric_results['gap']
                        to_gt = metric_results['to_gt']
                        print(f"  {method_name:8s} {metric:8s}: within={mean_w:.4f}, between={mean_b:.4f}, gap={gap:.4f}, to_gt={to_gt:.4f}")
    
    # Save CSV results
    csv_file = output_dir / "phase3_results.csv"
    with open(csv_file, 'w', newline='') as f:
        fieldnames = ['taxonomy', 'base_idx', 'method', 'metric', 
                     'mean_within', 'mean_between', 'gap', 'to_ground_truth']
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(csv_rows)
    
    if not args.quiet:
        print(f"\nCSV results saved to: {csv_file}")
    
    # Save boxplot data
    json_file = output_dir / "phase3_boxplot_data.json"
    with open(json_file, 'w') as f:
        json.dump(boxplot_data, f, indent=2)
    
    if not args.quiet:
        print(f"Boxplot data saved to: {json_file}")
    
    # Print overall summary
    if not args.quiet:
        print(f"\n{'='*80}")
        print("Overall Summary by Method")
        print(f"{'='*80}\n")
        
        for method_name in METHODS:
            print(f"\n{method_name.upper()}:")
            for metric in METRICS:
                sub_rows = [r for r in csv_rows 
                           if r['method'] == method_name and r['metric'] == metric]
                
                if sub_rows:
                    mean_within = np.nanmean([r['mean_within'] for r in sub_rows])
                    mean_between = np.nanmean([r['mean_between'] for r in sub_rows])
                    mean_gap = np.nanmean([r['gap'] for r in sub_rows])
                    mean_to_gt = np.nanmean([r['to_ground_truth'] for r in sub_rows])
                    
                    print(f"  {metric:8s}: within={mean_within:.4f}, between={mean_between:.4f}, gap={mean_gap:.4f}, to_gt={mean_to_gt:.4f}")
        
        print(f"\n{'='*80}\n")
        print("Phase 3 Complete")


if __name__ == "__main__":
    main()