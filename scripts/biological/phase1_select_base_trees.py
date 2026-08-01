#!/usr/bin/env python3
"""
Phase 1: Base Tree Selection

This script implements the base tree selection procedure described in:
" A Graph-Based Approach for Constructing Phylogenetic Consensus Trees 
Using Maximum Spanning Trees" (Chenoweth Galaz et al., 2026)

Given a set of posterior trees from VertLife, this script selects 5 maximally
divergent trees using greedy farthest-point sampling (max-min criterion).

Input: VertLife NEXUS files containing posterior tree samples
Output: 5 base trees per taxonomic group and a JSON summary

Usage:
    python scripts/phase1_select_base_trees.py [--metric bsd] [--output-dir OUTPUT_DIR]
"""

import os
import re
import sys
import json
import shutil
import argparse
from pathlib import Path
from typing import Dict, List, Tuple, Optional, Any

import numpy as np
import ete3

from ..utils.distances import bsd


# ─────────────────────────────────────────────────────────────────────────────
# NEXUS parsing utilities
# ─────────────────────────────────────────────────────────────────────────────

def parse_nexus_file(filepath: Path) -> Dict[str, str]:
    """
    Extract tree definitions from a NEXUS file.
    
    Args:
        filepath: Path to NEXUS file
    
    Returns:
        Dictionary mapping tree names to Newick strings
    """
    with open(filepath, 'r') as f:
        content = f.read()
    
    trees = {}
    trees_block_match = re.search(
        r'BEGIN TREES;(.*?)END;', 
        content, 
        re.DOTALL | re.IGNORECASE
    )
    
    if not trees_block_match:
        return trees
    
    trees_block = trees_block_match.group(1)
    tree_pattern = r'TREE\s+(\w+)\s*=\s*([^;]+);'
    
    for match in re.finditer(tree_pattern, trees_block, re.IGNORECASE):
        tree_name = match.group(1)
        newick = match.group(2).strip()
        
        # Remove any [&R] / [&U] rooting annotation
        if newick.startswith('['):
            end = newick.find(']')
            if end != -1:
                newick = newick[end + 1:].strip()
        
        trees[tree_name] = newick
    
    return trees


def extract_trees_to_files(taxonomy_name: str, nexus_file: Path, output_dir: Path) -> List[Path]:
    """
    Extract all trees from a NEXUS file and save as individual Newick files.
    
    Args:
        taxonomy_name: Name of taxonomic group
        nexus_file: Path to NEXUS file
        output_dir: Directory to save extracted trees
    
    Returns:
        List of paths to saved tree files
    """
    trees = parse_nexus_file(nexus_file)
    output_dir.mkdir(parents=True, exist_ok=True)
    
    tree_files = []
    
    def sort_key(name: str) -> int:
        """Extract numeric suffix for sorting tree names."""
        match = re.search(r'\d+', name)
        return int(match.group()) if match else 0
    
    for tree_name in sorted(trees.keys(), key=sort_key):
        newick = trees[tree_name].strip()
        if not newick.endswith(';'):
            newick += ';'
        
        output_file = output_dir / f"{tree_name}.nwk"
        output_file.write_text(newick + '\n')
        tree_files.append(output_file)
    
    return tree_files


# ─────────────────────────────────────────────────────────────────────────────
# Tree loading and distance computation
# ─────────────────────────────────────────────────────────────────────────────

def load_ete3_trees(tree_files: List[Path]) -> List[ete3.Tree]:
    """
    Load Newick files as ete3 Tree objects.
    
    Args:
        tree_files: List of paths to Newick files
    
    Returns:
        List of ete3 Tree objects
    """
    trees = []
    for tf in tree_files:
        newick = tf.read_text().strip()
        if not newick.endswith(';'):
            newick += ';'
        trees.append(ete3.Tree(newick, format=1))
    return trees


def compute_pairwise_distance_matrix(
    trees: List[ete3.Tree], 
    metric: str = 'bsd'
) -> np.ndarray:
    """
    Compute pairwise distance matrix between trees.
    
    Args:
        trees: List of ete3 Tree objects
        metric: Distance metric ('rf', 'norm_rf', or 'bsd')
    
    Returns:
        n×n distance matrix
    """
    n = len(trees)
    D = np.zeros((n, n))
    
    for i in range(n):
        for j in range(i + 1, n):
            if metric == "rf":
                cmp = trees[i].compare(trees[j], unrooted=True)
                d = cmp["rf"]
            elif metric == "norm_rf":
                cmp = trees[i].compare(trees[j], unrooted=True)
                d = cmp["norm_rf"]
            elif metric == "bsd":
                d = bsd(trees[i], trees[j], normalize=True)
            else:
                raise ValueError(f"Unknown metric: {metric}")
            
            D[i, j] = d
            D[j, i] = d
    
    return D


# ─────────────────────────────────────────────────────────────────────────────
# Greedy farthest-point sampling
# ─────────────────────────────────────────────────────────────────────────────

def greedy_farthest_point_selection(
    distance_matrix: np.ndarray, 
    n_select: int = 5,
    start_idx: Optional[int] = None
) -> List[int]:
    """
    Select n_select points using greedy farthest-point sampling (max-min).
    
    This implements the max-min criterion:
    1. First point: tree with largest mean distance to all others
    2. Subsequent points: tree with maximum minimum distance to selected set
    
    Args:
        distance_matrix: n×n pairwise distance matrix
        n_select: Number of points to select
        start_idx: Optional starting index (if None, use max mean distance)
    
    Returns:
        List of selected indices
    """
    n = distance_matrix.shape[0]
    
    # Step 1: Pick the most centrally isolated point
    if start_idx is None:
        mean_distances = np.nanmean(distance_matrix, axis=1)
        start_idx = int(np.nanargmax(mean_distances))
    
    selected = [start_idx]
    
    # Step 2: Greedy max-min selection
    while len(selected) < n_select:
        best_idx = -1
        best_score = -np.inf
        
        for i in range(n):
            if i in selected:
                continue
            
            min_distance_to_selected = min(distance_matrix[i, s] for s in selected)
            
            if min_distance_to_selected > best_score:
                best_score = min_distance_to_selected
                best_idx = i
        
        if best_idx == -1:  # No valid candidate found
            break
        
        selected.append(best_idx)
    
    return selected


# ─────────────────────────────────────────────────────────────────────────────
# File I/O utilities
# ─────────────────────────────────────────────────────────────────────────────

def save_base_trees(
    taxonomy_name: str,
    tree_files: List[Path],
    selected_indices: List[int],
    output_base_dir: Path
) -> Tuple[Path, Dict[str, str]]:
    """
    Copy selected trees to the base_trees directory with clean naming.
    
    Args:
        taxonomy_name: Name of taxonomic group
        tree_files: List of paths to all tree files
        selected_indices: Indices of selected trees
        output_base_dir: Base output directory
    
    Returns:
        Tuple of (output directory, mapping from clean names to original names)
    """
    output_dir = output_base_dir / taxonomy_name
    output_dir.mkdir(parents=True, exist_ok=True)
    
    file_mapping = {}
    
    for i, idx in enumerate(selected_indices, 1):
        src_file = tree_files[idx]
        newick = src_file.read_text()
        dst_file = output_dir / f"base_{i}.nwk"
        dst_file.write_text(newick)
        file_mapping[f"base_{i}"] = src_file.name
    
    return output_dir, file_mapping


def compute_diagnostic_metrics(
    distance_matrix: np.ndarray,
    selected_indices: List[int],
    n_leaves: int,
    metric: str
) -> Dict[str, Any]:
    """
    Compute diagnostic metrics for the selected trees.
    
    Args:
        distance_matrix: Full pairwise distance matrix
        selected_indices: Indices of selected trees
        n_leaves: Number of leaves in each tree
        metric: Name of the distance metric
    
    Returns:
        Dictionary of diagnostic metrics
    """
    upper_tri = distance_matrix[np.triu_indices_from(distance_matrix, k=1)]
    
    # All trees statistics
    all_mean = float(np.nanmean(upper_tri))
    all_max = float(np.nanmax(upper_tri))
    
    # Selected trees pairwise distances
    selected_pairs = []
    for i in range(len(selected_indices)):
        for j in range(i + 1, len(selected_indices)):
            selected_pairs.append(
                distance_matrix[selected_indices[i], selected_indices[j]]
            )
    
    sel_mean = float(np.mean(selected_pairs))
    sel_min = float(np.min(selected_pairs))
    
    # Selected trees pairwise matrix
    n_sel = len(selected_indices)
    selected_pairwise_matrix = [
        [float(distance_matrix[selected_indices[i], selected_indices[j]]) 
         for j in range(n_sel)]
        for i in range(n_sel)
    ]
    
    ratio = (sel_mean / all_mean) if all_mean > 0 else float('nan')
    
    # For RF metric, compute theoretical maximum
    theoretical_max = None
    if metric == 'rf':
        theoretical_max = 2 * n_leaves - 6
    
    return {
        f'mean_pairwise_{metric}_all': all_mean,
        f'max_pairwise_{metric}_all': all_max,
        f'mean_pairwise_{metric}_selected': sel_mean,
        f'min_pairwise_{metric}_selected': sel_min,
        f'selected_pairwise_{metric}_matrix': selected_pairwise_matrix,
        'spread_ratio': ratio,
        'theoretical_max': theoretical_max,
    }


# ─────────────────────────────────────────────────────────────────────────────
# Main workflow
# ─────────────────────────────────────────────────────────────────────────────

def process_taxonomy(
    taxonomy_name: str,
    nexus_file: Path,
    output_base_dir: Path,
    metric: str,
    n_select: int = 5
) -> Optional[Dict[str, Any]]:
    """
    Process a single taxonomic group.
    
    Args:
        taxonomy_name: Name of taxonomic group
        nexus_file: Path to NEXUS file
        output_base_dir: Base output directory
        metric: Distance metric to use
        n_select: Number of base trees to select
    
    Returns:
        Dictionary of results for this taxonomy, or None if processing failed
    """
    # 1. Extract trees from NEXUS
    temp_dir = output_base_dir / f"_temp_{taxonomy_name}"
    tree_files = extract_trees_to_files(taxonomy_name, nexus_file, temp_dir)
    
    if len(tree_files) < n_select:
        shutil.rmtree(temp_dir, ignore_errors=True)
        return None
    
    # 2. Load trees and compute distances
    ete_trees = load_ete3_trees(tree_files)
    n_leaves = len(ete_trees[0].get_leaf_names())
    
    distance_matrix = compute_pairwise_distance_matrix(ete_trees, metric=metric)
    
    # 3. Compute RF distances (for diagnostic purposes)
    if metric != "rf":
        rf_matrix = compute_pairwise_distance_matrix(ete_trees, metric="rf")
    else:
        rf_matrix = distance_matrix
    
    # 4. Greedy farthest-point selection
    selected_indices = greedy_farthest_point_selection(
        distance_matrix, 
        n_select=n_select
    )
    seed_idx = selected_indices[0]
    
    # 5. Compute diagnostics
    diag_metrics = compute_diagnostic_metrics(
        distance_matrix, 
        selected_indices,
        n_leaves,
        metric
    )
    rf_diag = compute_diagnostic_metrics(
        rf_matrix,
        selected_indices,
        n_leaves,
        'rf'
    )
    
    # 6. Save selected trees
    base_tree_dir, file_mapping = save_base_trees(
        taxonomy_name, 
        tree_files, 
        selected_indices, 
        output_base_dir
    )
    
    # 7. Clean up temporary directory
    shutil.rmtree(temp_dir, ignore_errors=True)
    
    # 8. Build results dictionary
    results = {
        'taxonomy': taxonomy_name,
        'total_trees': len(tree_files),
        'n_leaves': n_leaves,
        'metric': metric,
        'selected_indices': selected_indices,
        'seed_index': seed_idx,
        'selected_trees': list(file_mapping.values()),
        'base_tree_directory': str(base_tree_dir),
        **diag_metrics,
        'rf_diagnostics': {
            'theoretical_max': rf_diag['theoretical_max'],
            'mean_pairwise_rf_all': rf_diag.get('mean_pairwise_rf_all'),
            'max_pairwise_rf_all': rf_diag.get('max_pairwise_rf_all'),
            'mean_pairwise_rf_selected': rf_diag.get('mean_pairwise_rf_selected'),
            'min_pairwise_rf_selected': rf_diag.get('min_pairwise_rf_selected'),
            'selected_pairwise_rf_matrix': rf_diag.get('selected_pairwise_rf_matrix'),
            'rf_spread_ratio': rf_diag.get('spread_ratio'),
        }
    }
    
    return results


def main():
    """Main entry point."""
    parser = argparse.ArgumentParser(
        description="Select 5 maximally-divergent base trees per taxonomic group"
    )
    parser.add_argument(
        "--vertlife-dir",
        type=Path,
        default=Path("datasets/biological/vertlife"),
        help="VertLife datasets directory (default: datasets/biological/vertlife)"
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("outputs/eval_bio/base_trees"),
        help="Output directory for base trees (default: outputs/eval_bio/base_trees)"
    )
    parser.add_argument(
        "--metric",
        default="bsd",
        choices=["rf", "norm_rf", "bsd"],
        help="Distance metric for pairwise comparison (default: bsd)"
    )
    parser.add_argument(
        "--n-select",
        type=int,
        default=5,
        help="Number of base trees to select per group (default: 5)"
    )
    parser.add_argument(
        "--quiet",
        action="store_true",
        help="Suppress verbose output"
    )
    
    args = parser.parse_args()
    
    vertlife_dir = args.vertlife_dir
    output_base_dir = args.output_dir
    
    if not vertlife_dir.exists():
        print(f"Error: VertLife directory not found: {vertlife_dir}")
        print(f"Current working directory: {Path.cwd()}")
        sys.exit(1)
    
    # Define taxonomic groups
    taxonomies = {
        'Amphibians': 'AMPHIBIANS/output.nex',
        'Birds': 'BIRDS/output.nex',
        'Mammals': 'MAMMALS/output.nex',
        'Sharks': 'SHARKS/output.nex',
    }
    
    output_base_dir.mkdir(parents=True, exist_ok=True)
    
    if not args.quiet:
        print(f"\n{'='*80}")
        print(f"Phase 1: Base Tree Selection")
        print(f"Method: Greedy farthest-point sampling (max-min)")
        print(f"Metric: {args.metric}")
        print(f"Input:  {vertlife_dir}")
        print(f"Output: {output_base_dir}")
        print(f"{'='*80}\n")
    
    # Process each taxonomic group
    summary = {}
    
    for tax_name, rel_path in taxonomies.items():
        nexus_file = vertlife_dir / rel_path
        
        if not args.quiet:
            print(f"Processing: {tax_name}")
        
        if not nexus_file.exists():
            if not args.quiet:
                print(f"  Warning: File not found: {nexus_file}")
            continue
        
        results = process_taxonomy(
            taxonomy_name=tax_name,
            nexus_file=nexus_file,
            output_base_dir=output_base_dir,
            metric=args.metric,
            n_select=args.n_select
        )
        
        if results is None:
            if not args.quiet:
                print(f"  Warning: Insufficient trees (< {args.n_select})")
            continue
        
        summary[tax_name] = results
        
        if not args.quiet:
            print(f"  Selected {args.n_select} trees")
            print(f"    Spread ratio: {results['spread_ratio']:.2f}x")
            print(f"    Output: {results['base_tree_directory']}\n")
    
    # Save summary
    summary_file = output_base_dir / 'base_tree_selection_summary.json'
    with open(summary_file, 'w') as f:
        json.dump(summary, f, indent=2)
    
    if not args.quiet:
        print(f"{'='*80}")
        print(f"Summary")
        print(f"{'='*80}\n")
        for tax_name, info in summary.items():
            # Extract values first to avoid nested f-string complexity
            metric_name = info['metric']
            total_trees = info['total_trees']
            n_leaves = info['n_leaves']
            selected_indices = info['selected_indices']
            
            mean_all_key = f"mean_pairwise_{metric_name}_all"
            mean_all = info[mean_all_key]
            
            mean_selected_key = f"mean_pairwise_{metric_name}_selected"
            mean_selected = info[mean_selected_key]
            
            print(f"  {tax_name}:")
            print(f"    Trees in posterior: {total_trees}")
            print(f"    Leaves: {n_leaves}")
            print(f"    Selected indices: {selected_indices}")
            print(f"    Mean pairwise {metric_name} (all): {mean_all:.4f}")
            print(f"    Mean pairwise {metric_name} (selected): {mean_selected:.4f}")
            print()
        
        print(f"Summary saved to: {summary_file}")
        print(f"Base trees saved to: {output_base_dir}")
        print(f"\nNext steps:")
        print(f"  1. Run Phase 2: perturbation (phase2_generate_perturbed_trees.py)")
        print(f"  2. Run Phase 3: consensus tree generation")
        print(f"  3. Run Phase 4: evaluation and heatmaps")


if __name__ == '__main__':
    main()