#!/usr/bin/env python3
"""
PHASE 3 (CORRECTED): Consensus Evaluation with Ground Truth

Takes your Phase 2 output (20 clusters × 5 perturbed trees each)
and evaluates all 4 consensus methods with 4 distance metrics.

For each cluster:
- Uses the base tree as GROUND TRUTH
- Computes consensus from the 5 perturbed trees
- Measures distance from consensus to ground truth
- Computes within-cluster (consensus vs perturbed) and between-cluster distances

Output:
- CSV with mean within/between values per cluster/method/metric
- 4 boxplot figures (one per consensus method)
  Each boxplot shows: 4 metrics × 4 taxonomies

Usage:
    python phase3_consensus_eval.py \
        --phase2-dir outputs/phase2_clusters_vertlife \
        --output-dir outputs/phase3_consensus_eval
"""

import os
import sys
import csv
import math
import argparse
import subprocess
from pathlib import Path
from typing import Dict, List, Tuple
import json

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import ete3

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))
if str(REPO / "src") not in sys.path:
    sys.path.insert(0, str(REPO / "src"))

from scripts.utils.consensus import consensus
from scripts.utils.distances import bsd
from scripts.utils.kcdist import KC_dist

# Consensus methods
METHODS = {
    "pct_v1": {"alg": "pct", "kwargs": {}},
    "pct_v0": {"alg": "pct", "kwargs": {"old_prim": True}},
    "maj":    {"alg": "maj", "kwargs": {}},
    "fdct":   {"alg": "fdct", "kwargs": {}},
}

TAXONOMIES = ["Amphibians", "Birds", "Mammals", "Sharks"]

METRICS = ["RF", "KC_0", "KC_0.5", "BSD"]

# Color scheme for each metric (inspired by your plot_phase2_consensus_results3.py)
METRIC_COLORS = {
    "RF": {
        "within": "#9ecae1",   # Light blue
        "between": "#3182bd",  # Dark blue
        "to_gt": "#6baed6",    # Medium blue
    },
    "KC_0": {
        "within": "#a1d99b",   # Light green
        "between": "#31a354",  # Dark green
        "to_gt": "#74c476",    # Medium green
    },
    "KC_0.5": {
        "within": "#fdd0a2",   # Light orange
        "between": "#e6550d",  # Dark orange
        "to_gt": "#fd8d3c",    # Medium orange
    },
    "BSD": {
        "within": "#fcbba1",   # Light red
        "between": "#cb181d",  # Dark red
        "to_gt": "#fb6a4a",    # Medium red
    },
}

# ─── Distance helpers ────────────────────────────────────────────────────────

def normalized_rf(t1: ete3.Tree, t2: ete3.Tree) -> float:
    """Robinson-Foulds distance (normalized)."""
    rf, max_rf = t1.robinson_foulds(t2, unrooted_trees=True)[:2]
    return rf / max_rf if max_rf else 0.0


def bsd_distance(t1: ete3.Tree, t2: ete3.Tree) -> float:
    """Branch Score Distance (normalized)."""
    return bsd(t1, t2, normalize=True)


def kc_distance(t1: ete3.Tree, t2: ete3.Tree, lam: float) -> float:
    """Kendall-Colijn distance."""
    s1 = t1.write(format=1)
    s2 = t2.write(format=1)
    return KC_dist(s1, s2, lam=lam)


def compute_distance(metric: str, t1: ete3.Tree, t2: ete3.Tree) -> float:
    """Compute distance based on metric type."""
    try:
        if metric == "RF":
            return normalized_rf(t1, t2)
        elif metric == "KC_0":
            return kc_distance(t1, t2, lam=0.0)
        elif metric == "KC_0.5":
            return kc_distance(t1, t2, lam=0.5)
        elif metric == "BSD":
            return bsd_distance(t1, t2)
        else:
            raise ValueError(f"Unknown metric: {metric}")
    except Exception as e:
        print(f"    Warning: Distance computation failed: {e}")
        return np.nan


# ─── I/O helpers ────────────────────────────────────────────────────────────

def load_phase2_data(phase2_dir: Path) -> Dict:
    """
    Load all Phase 2 data (base trees and perturbed trees).
    
    Returns: {taxonomy: {base_idx: {
        'base_tree': ete3.Tree,
        'perturbed_trees': [tree1, tree2, ...]
    }}}
    """
    data = {}
    
    for taxonomy in TAXONOMIES:
        tax_dir = phase2_dir / taxonomy
        if not tax_dir.exists():
            print(f"Warning: {taxonomy} directory not found")
            continue
        
        data[taxonomy] = {}
        
        for base_dir in sorted(tax_dir.iterdir()):
            if not base_dir.is_dir() or not base_dir.name.startswith("base_"):
                continue
            
            try:
                base_idx = int(base_dir.name.split("_")[1])
            except (IndexError, ValueError):
                continue
            
            # Load base tree (ground truth)
            # For now, we'll use the consensus of all perturbed trees as reference
            # OR we can load from a separate ground truth file if it exists
            base_tree_path = Path(__file__).parent / "outputs" / "phase1_base_trees" / taxonomy / f"base_{base_idx}.nwk"
            
            if not base_tree_path.exists():
                # Try alternate path
                base_tree_path = Path.cwd() / "outputs" / "phase1_base_trees" / taxonomy / f"base_{base_idx}.nwk"
            
            base_tree = None
            if base_tree_path.exists():
                try:
                    base_tree = ete3.Tree(str(base_tree_path), format=1)
                except Exception as e:
                    print(f"Warning: Could not load base tree {base_tree_path}: {e}")
            
            # Load perturbed trees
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
                data[taxonomy][base_idx] = {
                    'base_tree': base_tree,
                    'perturbed_trees': perturbed_trees,
                }
        
        print(f"✓ Loaded {len(data[taxonomy])} clusters for {taxonomy}")
    
    return data


def compute_consensus(method_name: str, trees: List[ete3.Tree]) -> ete3.Tree:
    """Compute consensus tree using specified method."""
    import tempfile
    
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


# ─── Evaluation ──────────────────────────────────────────────────────────────

def evaluate_cluster_all_methods(
    taxonomy: str,
    base_idx: int,
    base_tree: ete3.Tree,
    perturbed_trees: List[ete3.Tree],
    all_data: Dict,
) -> Dict:
    """
    Evaluate all methods on one cluster with all metrics.
    
    Returns: {method: {metric: {
        'within': [distances],
        'between': [distances],
        'to_gt': distance_to_ground_truth,
        'mean_within': float,
        'mean_between': float,
    }}}
    """
    results = {}
    
    for method in METHODS:
        results[method] = {}
        
        # Compute consensus
        try:
            consensus_tree = compute_consensus(method, perturbed_trees)
        except Exception as e:
            print(f"    Warning: Consensus failed for {method}: {e}")
            continue
        
        for metric in METRICS:
            # Within-cluster distances
            within_distances = []
            for tree in perturbed_trees:
                d = compute_distance(metric, consensus_tree, tree)
                if not np.isnan(d):
                    within_distances.append(d)
            
            # Between-cluster distances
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
            to_gt = np.nan
            if base_tree is not None:
                to_gt = compute_distance(metric, consensus_tree, base_tree)
            
            results[method][metric] = {
                'within': within_distances,
                'between': between_distances,
                'to_gt': to_gt,
                'mean_within': float(np.mean(within_distances)) if within_distances else np.nan,
                'mean_between': float(np.mean(between_distances)) if between_distances else np.nan,
            }
    
    return results


def main():
    parser = argparse.ArgumentParser(
        description="Phase 3: Evaluate consensus methods on Phase 2 clusters"
    )
    parser.add_argument(
        "--phase2-dir",
        default="outputs/phase2_clusters_vertlife",
        help="Phase 2 output directory"
    )
    parser.add_argument(
        "--output-dir",
        default="outputs/phase3_consensus_eval",
        help="Output directory for results"
    )
    
    args = parser.parse_args()
    
    phase2_dir = Path(args.phase2_dir)
    output_dir = Path(args.output_dir)
    
    if not phase2_dir.exists():
        print(f"❌ Phase 2 directory not found: {phase2_dir}")
        sys.exit(1)
    
    output_dir.mkdir(parents=True, exist_ok=True)
    
    print(f"\nLoading Phase 2 data from: {phase2_dir}\n")
    all_data = load_phase2_data(phase2_dir)
    
    # ─── Evaluate all clusters ───────────────────────────────────────────────
    
    print(f"\nEvaluating clusters...\n")
    
    # Structure: {taxonomy: {method: {metric: {'within': [...], 'between': [...]}}}}
    all_results = {}
    
    # Also collect data for boxplots: {method: {metric: {taxonomy: {'within': [...], 'between': [...]}}}}
    boxplot_data = {}
    boxplot_gt_data = {}  # Ground truth distances
    for method in METHODS:
        boxplot_data[method] = {}
        boxplot_gt_data[method] = {}
        for metric in METRICS:
            boxplot_data[method][metric] = {tax: {'within': [], 'between': []} for tax in TAXONOMIES}
            boxplot_gt_data[method][metric] = {tax: [] for tax in TAXONOMIES}
    
    # CSV output rows
    csv_rows = []
    
    for taxonomy in TAXONOMIES:
        if taxonomy not in all_data:
            continue
        
        print(f"{'='*80}")
        print(f"Taxonomy: {taxonomy}")
        print(f"{'='*80}")
        
        all_results[taxonomy] = {}
        
        for base_idx, cluster_data in sorted(all_data[taxonomy].items()):
            print(f"\nBase {base_idx}:")
            
            base_tree = cluster_data['base_tree']
            perturbed_trees = cluster_data['perturbed_trees']
            
            cluster_results = evaluate_cluster_all_methods(
                taxonomy, base_idx, base_tree, perturbed_trees, all_data
            )
            
            all_results[taxonomy][base_idx] = cluster_results
            
            # Add to CSV rows
            for method in METHODS:
                for metric in METRICS:
                    if method not in cluster_results or metric not in cluster_results[method]:
                        continue
                    
                    metric_results = cluster_results[method][metric]
                    
                    csv_rows.append({
                        'taxonomy': taxonomy,
                        'base_idx': base_idx,
                        'method': method,
                        'metric': metric,
                        'mean_within': metric_results['mean_within'],
                        'mean_between': metric_results['mean_between'],
                        'to_ground_truth': metric_results['to_gt'],
                    })
                    
                    # Add to boxplot data
                    boxplot_data[method][metric][taxonomy]['within'].extend(
                        metric_results['within']
                    )
                    boxplot_data[method][metric][taxonomy]['between'].extend(
                        metric_results['between']
                    )
                    
                    # Add ground truth distance
                    if not np.isnan(metric_results['to_gt']):
                        boxplot_gt_data[method][metric][taxonomy].append(
                            metric_results['to_gt']
                        )
                    
                    print(f"  {method:8s} {metric:8s}: within={metric_results['mean_within']:.4f}, between={metric_results['mean_between']:.4f}, to_gt={metric_results['to_gt']:.4f}")
    
    # ─── Save CSV ────────────────────────────────────────────────────────────
    
    csv_file = output_dir / "phase3_results.csv"
    with open(csv_file, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=[
            'taxonomy', 'base_idx', 'method', 'metric',
            'mean_within', 'mean_between', 'to_ground_truth'
        ])
        writer.writeheader()
        writer.writerows(csv_rows)
    
    print(f"\n✅ CSV saved to: {csv_file}\n")
    
    # ─── Create boxplots (one per method) ────────────────────────────────────
    
    print(f"Creating boxplots...\n")
    
    for method in METHODS:
        print(f"  Creating within/between boxplot for {method}...")
        
        # FIXED: 4 rows (metrics) × 4 columns (taxonomies)
        fig, axes = plt.subplots(4, 4, figsize=(16, 12))
        #fig.suptitle(f"{method.upper()}: Within vs Between Cluster Distances", 
                     #fontsize=16, fontweight='bold')
        
        for metric_idx, metric in enumerate(METRICS):
            for tax_idx, taxonomy in enumerate(TAXONOMIES):
                ax = axes[metric_idx, tax_idx]
                
                within = boxplot_data[method][metric][taxonomy]['within']
                between = boxplot_data[method][metric][taxonomy]['between']
                
                # Get metric-specific colors
                colors = METRIC_COLORS[metric]
                
                # Create boxplot
                data_to_plot = []
                positions = []
                box_colors = []
                labels = []
                
                if within:
                    data_to_plot.append(within)
                    positions.append(1)
                    box_colors.append(colors['within'])
                    labels.append('within')
                
                if between:
                    data_to_plot.append(between)
                    positions.append(2)
                    box_colors.append(colors['between'])
                    labels.append('between')
                
                if data_to_plot:
                    bp = ax.boxplot(data_to_plot, positions=positions, patch_artist=True,
                                    widths=0.6)
                    
                    # Apply metric-specific colors
                    for patch, color in zip(bp['boxes'], box_colors):
                        patch.set_facecolor(color)
                        patch.set_edgecolor('black')
                        patch.set_linewidth(1.2)
                    
                    # Style whiskers, caps, medians
                    for element in ['whiskers', 'caps', 'medians']:
                        for item in bp[element]:
                            item.set_color('black')
                            item.set_linewidth(1.2)
                    
                    ax.set_xticks(positions)
                    ax.set_xticklabels(labels, fontsize=8)
                    
                    # Set ylabel only for leftmost column
                    if tax_idx == 0:
                        ax.set_ylabel(metric, fontsize=10, fontweight='bold')
                    
                    # Set title only for top row
                    if metric_idx == 0:
                        ax.set_title(taxonomy, fontsize=10, fontweight='bold')
                    
                    ax.grid(True, alpha=0.25, axis='y')
                else:
                    ax.text(0.5, 0.5, 'No data', ha='center', va='center',
                           transform=ax.transAxes)
        
        plt.tight_layout()
        output_file = output_dir / f"boxplot_{method}.png"
        plt.savefig(output_file, dpi=150, bbox_inches='tight')
        print(f"    ✓ Saved to {output_file}")
        plt.close()
        
        # ─── Create ground truth boxplot ─────────────────────────────────────
        
        print(f"  Creating ground truth boxplot for {method}...")
        
        fig, axes = plt.subplots(4, 4, figsize=(16, 12))
        #fig.suptitle(f"{method.upper()}: Distance to Ground Truth", 
                     #fontsize=16, fontweight='bold')
        
        for metric_idx, metric in enumerate(METRICS):
            for tax_idx, taxonomy in enumerate(TAXONOMIES):
                ax = axes[metric_idx, tax_idx]
                
                gt_distances = boxplot_gt_data[method][metric][taxonomy]
                
                # Get metric-specific color
                gt_color = METRIC_COLORS[metric]['to_gt']
                
                if gt_distances:
                    bp = ax.boxplot([gt_distances], positions=[1], patch_artist=True,
                                    widths=0.6)
                    
                    # Apply metric-specific color
                    bp['boxes'][0].set_facecolor(gt_color)
                    bp['boxes'][0].set_edgecolor('black')
                    bp['boxes'][0].set_linewidth(1.2)
                    
                    # Style whiskers, caps, medians
                    for element in ['whiskers', 'caps', 'medians']:
                        for item in bp[element]:
                            item.set_color('black')
                            item.set_linewidth(1.2)
                    
                    ax.set_xticks([1])
                    ax.set_xticklabels(['to GT'], fontsize=8)
                    
                    # Set ylabel only for leftmost column
                    if tax_idx == 0:
                        ax.set_ylabel(metric, fontsize=10, fontweight='bold')
                    
                    # Set title only for top row
                    if metric_idx == 0:
                        ax.set_title(taxonomy, fontsize=10, fontweight='bold')
                    
                    ax.grid(True, alpha=0.25, axis='y')
                    
                    # Add mean value annotation
                    mean_val = np.mean(gt_distances)
                    ax.text(1, mean_val, f'{mean_val:.3f}', 
                           ha='left', va='center', fontsize=7,
                           bbox=dict(boxstyle='round,pad=0.3', facecolor='yellow', alpha=0.3))
                else:
                    ax.text(0.5, 0.5, 'No data', ha='center', va='center',
                           transform=ax.transAxes)
        
        plt.tight_layout()
        output_file_gt = output_dir / f"boxplot_{method}_gt.png"
        plt.savefig(output_file_gt, dpi=150, bbox_inches='tight')
        print(f"    ✓ Saved to {output_file_gt}")
        plt.close()
    
    print(f"\n✅ All results saved to: {output_dir}\n")
    print(f"Files generated:")
    print(f"  - phase3_results.csv (summary statistics)")
    print(f"\nWithin/Between boxplots:")
    print(f"  - boxplot_pct_v1.png")
    print(f"  - boxplot_pct_v0.png")
    print(f"  - boxplot_maj.png")
    print(f"  - boxplot_fdct.png")
    print(f"\nGround Truth boxplots:")
    print(f"  - boxplot_pct_v1_gt.png")
    print(f"  - boxplot_pct_v0_gt.png")
    print(f"  - boxplot_maj_gt.png")
    print(f"  - boxplot_fdct_gt.png")


if __name__ == "__main__":
    main()