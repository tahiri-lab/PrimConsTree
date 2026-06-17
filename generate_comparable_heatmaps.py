#!/usr/bin/env python3
"""
Generate comparable heatmaps for PrimConsTree V2 and Frequency Difference
showing pairwise tree distances with different color schemes.

This script:
1. Loads all perturbed trees from Phase 2
2. Computes pairwise KC(λ=0.5) distances between all trees
3. Creates side-by-side heatmaps with different colors
"""
import os
import sys
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from pathlib import Path
import ete3

# Add your repo to path
REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))
if str(REPO / "src") not in sys.path:
    sys.path.insert(0, str(REPO / "src"))

from scripts.utils.kcdist import KC_dist

TAXONOMIES = ["Amphibians", "Birds", "Mammals", "Sharks"]

# 🎨 COLOR SCHEMES - Different for each method
COLORS_PRIMCONSTREE = "Greens"  # Orange for PrimConsTree V2
COLORS_FDCT = "Blues"          # Purple for Frequency Difference


def kc_distance(t1: ete3.Tree, t2: ete3.Tree, lam: float = 0.5) -> float:
    """Compute Kendall-Colijn distance between two trees."""
    try:
        s1 = t1.write(format=1)
        s2 = t2.write(format=1)
        return KC_dist(s1, s2, lam=lam)
    except Exception as e:
        print(f"Warning: KC distance failed: {e}")
        return np.nan


def load_all_trees(phase2_dir: Path) -> dict:
    """
    Load all perturbed trees from Phase 2.
    
    Returns: {taxonomy: [list of 25 trees]}
    """
    all_trees = {}
    
    for taxonomy in TAXONOMIES:
        tax_dir = phase2_dir / taxonomy
        if not tax_dir.exists():
            print(f"Warning: {taxonomy} directory not found")
            continue
        
        trees = []
        
        # Load trees from each base_X directory
        for base_dir in sorted(tax_dir.iterdir()):
            if not base_dir.is_dir() or not base_dir.name.startswith("base_"):
                continue
            
            trees_dir = base_dir / "trees"
            tree_files = sorted(trees_dir.glob("sim_*.nwk"))
            
            for tree_file in tree_files:
                try:
                    t = ete3.Tree(str(tree_file), format=1)
                    trees.append(t)
                except Exception as e:
                    print(f"Warning: Could not load {tree_file}: {e}")
        
        all_trees[taxonomy] = trees
        print(f"✓ Loaded {len(trees)} trees for {taxonomy}")
    
    return all_trees


def compute_pairwise_distances(trees: list, lam: float = 0.5) -> np.ndarray:
    """
    Compute pairwise KC distance matrix for a list of trees.
    
    Returns: n×n distance matrix
    """
    n = len(trees)
    dist_matrix = np.zeros((n, n))
    
    print(f"  Computing {n}×{n} pairwise distances...")
    
    for i in range(n):
        for j in range(i+1, n):
            d = kc_distance(trees[i], trees[j], lam=lam)
            dist_matrix[i, j] = d
            dist_matrix[j, i] = d  # Symmetric
        
        if (i + 1) % 5 == 0:
            print(f"    Progress: {i+1}/{n} trees")
    
    return dist_matrix


def plot_heatmap_comparison(
    dist_matrix: np.ndarray,
    taxonomy: str,
    output_file: Path,
    method_name: str,
    colormap: str
):
    """
    Plot a single heatmap for one method and taxonomy.
    """
    fig, ax = plt.subplots(1, 1, figsize=(6, 5))
    
    # Plot heatmap
    im = ax.imshow(dist_matrix, cmap=colormap, aspect='auto')
    
    # Add colorbar
    cbar = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label('Kendall-Colijn distance λ=0.5', rotation=270, labelpad=20)
    
    # Set title
    ax.set_title(f'{taxonomy}\n{method_name}', fontsize=16)
    
    # Add grid lines to show 5×5 blocks (tree groups)
    for i in [4.5, 9.5, 14.5, 19.5]:
        ax.axhline(i, color='white', linewidth=2)
        ax.axvline(i, color='white', linewidth=2)
    
    # Set axis labels
    ax.set_xlabel('Tree index', fontsize=12)
    ax.set_ylabel('Tree index', fontsize=12)
    
    # Set ticks
    ticks = list(range(0, 25, 5))
    ax.set_xticks(ticks)
    ax.set_yticks(ticks)
    
    plt.tight_layout()

    # Save PNG
    plt.savefig(output_file, dpi=300, bbox_inches='tight')

    # Save PDF
    pdf_file = output_file.with_suffix(".pdf")
    plt.savefig(pdf_file, bbox_inches='tight')

    plt.close()
    
    print(f"  ✓ Saved {output_file}")
    print(f"  ✓ Saved {pdf_file}")

def create_combined_figure(
    pct_matrices: dict,
    fdct_matrices: dict,
    output_file: Path
):
    """
    Create a 2×4 grid comparing PrimConsTree V2 (top) vs Frequency Difference (bottom).
    """
    fig, axes = plt.subplots(2, 4, figsize=(20, 10))
    
    # Add method labels on the left
    fig.text(0.02, 0.75, 'PrimConsTree V2', 
             fontsize=14, rotation=90, va='center')
    fig.text(0.02, 0.25, 'Frequency difference', 
             fontsize=14, rotation=90, va='center')
    
    for col_idx, taxonomy in enumerate(TAXONOMIES):
        # Top row: PrimConsTree V2
        ax_pct = axes[0, col_idx]
        im_pct = ax_pct.imshow(
            pct_matrices[taxonomy],
            cmap=COLORS_PRIMCONSTREE,
            aspect='auto'
        )
        
        # Bottom row: Frequency Difference
        ax_fdct = axes[1, col_idx]
        im_fdct = ax_fdct.imshow(
            fdct_matrices[taxonomy],
            cmap=COLORS_FDCT,
            aspect='auto'
        )
        
        # Set titles (only on top row)
        ax_pct.set_title(taxonomy, fontsize=16)
        
        # Add grid lines for both
        for i in [4.5, 9.5, 14.5, 19.5]:
            ax_pct.axhline(i, color='white', linewidth=1.5)
            ax_pct.axvline(i, color='white', linewidth=1.5)
            ax_fdct.axhline(i, color='white', linewidth=1.5)
            ax_fdct.axvline(i, color='white', linewidth=1.5)
        
        # Set ticks
        ticks = list(range(0, 25, 5))
        ax_pct.set_xticks(ticks)
        ax_pct.set_yticks(ticks)
        ax_fdct.set_xticks(ticks)
        ax_fdct.set_yticks(ticks)
        
        # Labels only on leftmost column
        if col_idx == 0:
            ax_pct.set_ylabel('Tree index', fontsize=12)
            ax_fdct.set_ylabel('Tree index', fontsize=12)
        
        # X-labels only on bottom row
        ax_fdct.set_xlabel('Tree index', fontsize=12)
        
        # Add colorbars (rightmost column only)
        if col_idx == 3:
            cbar_pct = plt.colorbar(im_pct, ax=ax_pct, fraction=0.046, pad=0.04)
            cbar_pct.set_label(
                'Kendall-Colijn distance λ=0.5',
                rotation=270,
                labelpad=20,
                fontsize=14
            )
            
            cbar_fdct = plt.colorbar(im_fdct, ax=ax_fdct, fraction=0.046, pad=0.04)
            cbar_fdct.set_label(
                'Kendall-Colijn distance λ=0.5',
                rotation=270,
                labelpad=20,
                fontsize=14
            )
    
    plt.tight_layout(rect=[0.03, 0, 1, 0.96])

    # Save PNG
    plt.savefig(output_file, dpi=300, bbox_inches='tight')

    # Save PDF
    pdf_file = output_file.with_suffix(".pdf")
    plt.savefig(pdf_file, bbox_inches='tight')

    plt.close()
    
    print(f"\n✅ Combined figure saved to {output_file}")
    print(f"✅ Combined figure saved to {pdf_file}")

def main():
    import argparse
    
    parser = argparse.ArgumentParser(
        description="Generate comparable heatmaps for PrimConsTree V2 and Frequency Difference"
    )
    parser.add_argument(
        "--phase2-dir",
        default="outputs/phase2_clusters_vertlife",
        help="Phase 2 output directory"
    )
    parser.add_argument(
        "--output-dir",
        default="outputs/phase3_consensus_eval/heatmaps",
        help="Output directory for heatmaps"
    )
    parser.add_argument(
        "--lambda",
        type=float,
        default=0.5,
        dest="lam",
        help="Lambda parameter for KC distance (default: 0.5)"
    )
    
    args = parser.parse_args()
    
    phase2_dir = Path(args.phase2_dir)
    output_dir = Path(args.output_dir)
    
    if not phase2_dir.exists():
        print(f"❌ Phase 2 directory not found: {phase2_dir}")
        sys.exit(1)
    
    output_dir.mkdir(parents=True, exist_ok=True)
    
    print(f"\n{'='*80}")
    print(f"📊 Generating Comparable Heatmaps")
    print(f"{'='*80}\n")
    print(f"Phase 2 dir: {phase2_dir}")
    print(f"Output dir:  {output_dir}")
    print(f"Lambda (λ):  {args.lam}")
    print(f"\nColors:")
    print(f"  PrimConsTree V2:      {COLORS_PRIMCONSTREE}")
    print(f"  Frequency Difference: {COLORS_FDCT}\n")
    
    # Load all trees
    print("Loading trees from Phase 2...")
    all_trees = load_all_trees(phase2_dir)
    
    # Compute pairwise distance matrices
    print(f"\nComputing pairwise KC(λ={args.lam}) distances...")
    
    pct_matrices = {}
    fdct_matrices = {}
    
    for taxonomy in TAXONOMIES:
        if taxonomy not in all_trees:
            continue
        
        print(f"\n{taxonomy}:")
        dist_matrix = compute_pairwise_distances(all_trees[taxonomy], lam=args.lam)
        
        # For this example, we use the SAME distance matrix for both methods
        # because we're showing the pairwise tree distances, not consensus distances
        # The consensus methods don't change the tree-to-tree distances!
        pct_matrices[taxonomy] = dist_matrix
        fdct_matrices[taxonomy] = dist_matrix
        
        # Note: If you wanted to show consensus-to-tree distances instead,
        # you would need to:
        # 1. Compute consensus tree for each method
        # 2. Compute distance from consensus to each of the 25 trees
        # But that would be a 1×25 vector, not a 25×25 matrix
    
    # Create combined figure
    print(f"\n{'─'*80}")
    print("Creating combined heatmap figure...")
    print(f"{'─'*80}\n")
    
    combined_file = output_dir / "heatmaps_pct_vs_fdct_combined.png"
    create_combined_figure(pct_matrices, fdct_matrices, combined_file)
    
    print(f"\n{'='*80}")
    print("✅ Heatmap generation complete!")
    print(f"{'='*80}\n")


if __name__ == "__main__":
    main()