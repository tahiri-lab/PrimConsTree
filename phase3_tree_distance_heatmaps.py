#!/usr/bin/env python3
"""
PHASE 3: Tree-to-Tree Distance Heatmaps

Generates 25×25 heatmaps of pairwise distances between all trees in a cluster.
Each heatmap shows:
    - DIAGONAL = within-cluster distances (consensus to same-cluster trees)
    - OFF-DIAGONAL = between-cluster distances (consensus to other-cluster trees)

For:
    - PrimConsTree V2 (pct_v1)
    - Frequency Difference (fdct)
    
Using KC_0.5 metric only.

Output:
    - PNG (300 DPI) for each method/taxonomy
    - PDF (vector) for each method/taxonomy

Usage:
    python phase3_tree_distance_heatmaps.py \
        --phase2-dir outputs/phase2_clusters_vertlife \
        --consensus-dir outputs/phase3_consensus_trees \
        --output-dir outputs/phase3_heatmaps
"""

import sys
import argparse
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns
import ete3
from pathlib import Path
from typing import Dict, List

# Repository paths
REPO = Path(__file__).resolve().parents[1]

if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

if str(REPO / "src") not in sys.path:
    sys.path.insert(0, str(REPO / "src"))

try:
    from scripts.utils.kcdist import KC_dist
except ImportError:
    print("Warning: KC_dist import failed, will attempt inline fallback")
    KC_dist = None

# ─────────────────────────────────────────────────────────────────────────────

TAXONOMIES = ["Amphibians", "Birds", "Mammals", "Sharks"]
METHODS = ["pct_v1", "fdct"]
METRIC = "KC_0.5"

# ─────────────────────────────────────────────────────────────────────────────
# KC distance computation
# ─────────────────────────────────────────────────────────────────────────────

def kc_distance(t1: ete3.Tree, t2: ete3.Tree, lam: float = 0.5) -> float:
    """Kendall-Colijn distance λ=0.5"""
    if KC_dist is None:
        raise RuntimeError("KC_dist not available")
    
    s1 = t1.write(format=1)
    s2 = t2.write(format=1)
    return KC_dist(s1, s2, lam=lam)

# ─────────────────────────────────────────────────────────────────────────────
# Load trees
# ─────────────────────────────────────────────────────────────────────────────

def load_cluster_trees(
    phase2_dir: Path,
    taxonomy: str,
    base_idx: int
) -> List[ete3.Tree]:
    """Load 5 perturbed trees from a cluster."""
    
    trees = []
    trees_dir = (
        phase2_dir
        / taxonomy
        / f"base_{base_idx}"
        / "trees"
    )
    
    tree_files = sorted(trees_dir.glob("sim_*.nwk"))
    
    for tree_file in tree_files[:5]:
        try:
            tree = ete3.Tree(str(tree_file), format=1)
            trees.append(tree)
        except Exception as e:
            print(f"    Warning: Could not load {tree_file}: {e}")
    
    return trees


def load_consensus_tree(
    consensus_dir: Path,
    method: str,
    taxonomy: str,
    base_idx: int
) -> ete3.Tree:
    """Load consensus tree."""
    
    tree_path = (
        consensus_dir
        / method
        / taxonomy
        / f"base_{base_idx}_consensus.nwk"
    )
    
    if not tree_path.exists():
        raise FileNotFoundError(f"Consensus tree not found: {tree_path}")
    
    return ete3.Tree(str(tree_path), format=1)

# ─────────────────────────────────────────────────────────────────────────────
# Compute distance matrices
# ─────────────────────────────────────────────────────────────────────────────

def compute_distance_matrix(
    consensus_trees: Dict[int, ete3.Tree],
    all_cluster_trees: Dict[int, List[ete3.Tree]],
) -> np.ndarray:
    """
    Compute 25×25 distance matrix of CONSENSUS-to-TREE distances.
    
    Rows: Consensus trees (repeated to match perturbed trees organization):
        cluster 1 consensus: rows 0-4 (same consensus, 5 times)
        cluster 2 consensus: rows 5-9
        cluster 3 consensus: rows 10-14
        cluster 4 consensus: rows 15-19
        cluster 5 consensus: rows 20-24
    
    Cols: Perturbed trees:
        cluster 1: cols 0-4
        cluster 2: cols 5-9
        cluster 3: cols 10-14
        cluster 4: cols 15-19
        cluster 5: cols 20-24
    
    Returns matrix[i, j] = distance(consensus_cluster_of_i, perturbed_tree_j)
    
    - Diagonal blocks: within-cluster distances (low values expected)
    - Off-diagonal blocks: between-cluster distances (high values expected)
    """
    
    # Build lists in order
    consensus_list = []
    consensus_cluster_map = []  # which cluster each consensus corresponds to
    
    perturbed_list = []
    perturbed_cluster_map = []
    
    for cluster_idx in sorted(consensus_trees.keys()):
        # Add consensus tree 5 times (once per perturbed tree in cluster)
        for _ in range(5):
            consensus_list.append(consensus_trees[cluster_idx])
            consensus_cluster_map.append(cluster_idx)
        
        # Add all perturbed trees
        for tree in all_cluster_trees[cluster_idx]:
            perturbed_list.append(tree)
            perturbed_cluster_map.append(cluster_idx)
    
    n_rows = len(consensus_list)
    n_cols = len(perturbed_list)
    
    assert n_rows == 25, f"Expected 25 consensus rows, got {n_rows}"
    assert n_cols == 25, f"Expected 25 perturbed cols, got {n_cols}"
    
    matrix = np.zeros((n_rows, n_cols))
    
    print(f"    Computing 25×25 consensus-to-tree distance matrix...")
    
    for i in range(n_rows):
        for j in range(n_cols):
            try:
                d = kc_distance(consensus_list[i], perturbed_list[j], lam=0.5)
                matrix[i, j] = d
            except Exception as e:
                print(f"      Warning: Distance({i}, {j}) failed: {e}")
                matrix[i, j] = np.nan
    
    return matrix, consensus_cluster_map

# ─────────────────────────────────────────────────────────────────────────────
# Create heatmap figures
# ─────────────────────────────────────────────────────────────────────────────

def create_combined_heatmap_figure(
    all_matrices: Dict[str, Dict[str, tuple]],
    output_dir: Path,
):
    """
    Create single figure with 2 rows (methods) × 4 columns (taxonomies).
    Each method uses a different colormap.
    
    all_matrices format: {method: {taxonomy: (matrix, cluster_map)}}
    """
    
    fig, axes = plt.subplots(
        len(METHODS), 
        len(TAXONOMIES), 
        figsize=(20, 10)
    )
    
    # Colormaps for each method
    colormaps = {
        "pct_v1": "Greens",      # Green for PrimConsTree V2
        "fdct": "Blues"           # Blue for Frequency Difference
    }
    
    # Find global min/max for consistent scaling
    all_vals = []
    for method in METHODS:
        for taxonomy in TAXONOMIES:
            if taxonomy in all_matrices.get(method, {}):
                matrix, _ = all_matrices[method][taxonomy]
                all_vals.extend(matrix[~np.isnan(matrix)].flatten())
    
    vmin, vmax = np.nanmin(all_vals), np.nanmax(all_vals)
    
    n_clusters = 5
    n_trees_per_cluster = 5
    
    for method_idx, method in enumerate(METHODS):
        for tax_idx, taxonomy in enumerate(TAXONOMIES):
            ax = axes[method_idx, tax_idx]
            
            if taxonomy not in all_matrices.get(method, {}):
                ax.text(0.5, 0.5, 'No data', ha='center', va='center',
                       transform=ax.transAxes, fontsize=12)
                ax.set_xticks([])
                ax.set_yticks([])
                continue
            
            matrix, cluster_map = all_matrices[method][taxonomy]
            
            # Create heatmap
            im = ax.imshow(
                matrix, 
                cmap=colormaps[method], 
                aspect='auto',
                vmin=vmin,
                vmax=vmax
            )
            
            # Set ticks - show cluster boundaries
            tick_positions = [i * n_trees_per_cluster + n_trees_per_cluster/2 - 0.5 
                            for i in range(n_clusters)]
            tick_labels = [f"{i+1}" for i in range(n_clusters)]
            
            ax.set_xticks(tick_positions)
            ax.set_yticks(tick_positions)
            ax.set_xticklabels(tick_labels, fontsize=9)
            ax.set_yticklabels(tick_labels, fontsize=9)
            
            # Add grid lines to show cluster boundaries
            for i in range(1, n_clusters):
                boundary = i * n_trees_per_cluster - 0.5
                ax.axhline(boundary, color='black', linewidth=1.5, alpha=0.4)
                ax.axvline(boundary, color='black', linewidth=1.5, alpha=0.4)
            
            # Set title only for top row
            if method_idx == 0:
                ax.set_title(taxonomy, fontsize=12, fontweight='bold')
            
            # Set ylabel only for left column
            if tax_idx == 0:
                method_name = "PrimConsTree V2" if method == "pct_v1" else "Frequency Difference"
                ax.set_ylabel(method_name, fontsize=11, fontweight='bold')
            else:
                ax.set_ylabel('')
            
            # Remove x-labels except bottom row
            if method_idx < len(METHODS) - 1:
                ax.set_xlabel('')
            else:
                ax.set_xlabel('Cluster', fontsize=10)
    
    # Add colorbar on the right
    cbar_ax = fig.add_axes([0.92, 0.15, 0.015, 0.7])
    cbar = fig.colorbar(im, cax=cbar_ax)
    cbar.set_label("KC distance (λ=0.5)", fontsize=11, fontweight='bold')
    
    fig.suptitle(
        "Tree-to-Tree Distance Heatmaps\n"
        "Diagonal: Within-cluster | Off-diagonal: Between-cluster",
        fontsize=14,
        fontweight='bold',
        y=0.98
    )
    
    plt.tight_layout(rect=[0, 0, 0.90, 0.96])
    
    # Save PNG
    output_png = output_dir / "heatmap_tree_distances_combined.png"
    plt.savefig(output_png, dpi=300, bbox_inches='tight')
    print(f"\n  ✓ Saved {output_png}")
    
    # Save PDF
    output_pdf = output_dir / "heatmap_tree_distances_combined.pdf"
    plt.savefig(output_pdf, format='pdf', bbox_inches='tight')
    print(f"  ✓ Saved {output_pdf}")
    
    plt.close()


# ─────────────────────────────────────────────────────────────────────────────
# Main
# ─────────────────────────────────────────────────────────────────────────────

def main():
    
    parser = argparse.ArgumentParser(
        description="Phase 3: Create tree-to-tree distance heatmaps"
    )
    parser.add_argument(
        "--phase2-dir",
        default="outputs/phase2_clusters_vertlife",
        help="Phase 2 clusters directory"
    )
    parser.add_argument(
        "--consensus-dir",
        default="outputs/phase3_consensus_trees",
        help="Consensus trees directory"
    )
    parser.add_argument(
        "--output-dir",
        default="outputs/phase3_heatmaps",
        help="Output directory for heatmaps"
    )
    
    args = parser.parse_args()
    
    phase2_dir = Path(args.phase2_dir)
    consensus_dir = Path(args.consensus_dir)
    output_dir = Path(args.output_dir)
    
    # Validate inputs
    if not phase2_dir.exists():
        print(f"❌ Phase 2 directory not found: {phase2_dir}")
        return
    
    if not consensus_dir.exists():
        print(f"❌ Consensus directory not found: {consensus_dir}")
        return
    
    output_dir.mkdir(parents=True, exist_ok=True)
    
    print(f"\n{'='*80}")
    print(f"🗺️  PHASE 3: Tree-to-Tree Distance Heatmaps (Combined Figure)")
    print(f"{'='*80}\n")
    
    print(f"Phase 2 dir:  {phase2_dir}")
    print(f"Consensus dir: {consensus_dir}")
    print(f"Output dir:    {output_dir}\n")
    
    # Collect all matrices
    all_matrices = {}
    
    # Process each method/taxonomy combination
    for method in METHODS:
        print(f"\n{'─'*80}")
        print(f"Method: {method}")
        print(f"{'─'*80}\n")
        
        all_matrices[method] = {}
        method_consensus_dir = consensus_dir / method
        
        if not method_consensus_dir.exists():
            print(f"❌ Method directory not found: {method_consensus_dir}")
            continue
        
        for taxonomy in TAXONOMIES:
            print(f"  {taxonomy}...", end=" ")
            
            tax_phase2_dir = phase2_dir / taxonomy
            tax_consensus_dir = method_consensus_dir / taxonomy
            
            if not tax_phase2_dir.exists():
                print(f"⚠️  Phase 2 dir not found")
                continue
            
            if not tax_consensus_dir.exists():
                print(f"⚠️  Consensus dir not found")
                continue
            
            try:
                # Load all trees
                consensus_trees = {}
                all_cluster_trees = {}
                
                for base_idx in range(1, 6):
                    # Load consensus tree
                    try:
                        consensus_tree = load_consensus_tree(
                            consensus_dir, method, taxonomy, base_idx
                        )
                        consensus_trees[base_idx] = consensus_tree
                    except FileNotFoundError:
                        continue
                    
                    # Load cluster trees
                    cluster_trees = load_cluster_trees(
                        phase2_dir, taxonomy, base_idx
                    )
                    
                    if not cluster_trees:
                        continue
                    
                    all_cluster_trees[base_idx] = cluster_trees
                
                if not consensus_trees or not all_cluster_trees:
                    print(f"❌ Failed to load data")
                    continue
                
                # Compute distance matrix
                matrix, consensus_cluster_map = compute_distance_matrix(
                    consensus_trees, all_cluster_trees
                )
                
                all_matrices[method][taxonomy] = (matrix, consensus_cluster_map)
                print(f"✓")
                
            except Exception as e:
                print(f"❌ Error: {e}")
                import traceback
                traceback.print_exc()
    
    # Create combined figure
    print(f"\n{'─'*80}")
    print(f"Creating combined figure...")
    print(f"{'─'*80}")
    
    create_combined_heatmap_figure(all_matrices, output_dir)
    
    print(f"\n{'='*80}")
    print(f"✅ Combined heatmap saved to: {output_dir}")
    print(f"{'='*80}\n")
    
    print("Generated files:")
    print(f"  📊 heatmap_tree_distances_combined.png")
    print(f"  📊 heatmap_tree_distances_combined.pdf")


if __name__ == "__main__":
    main()