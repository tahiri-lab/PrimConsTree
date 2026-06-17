#!/usr/bin/env python3
"""
PHASE 3: Consensus-to-Tree Heatmaps

Generates heatmaps showing distances between:
    consensus(base_i) vs its 5 perturbed trees

ONLY for:
    - Kendall-Colijn distance λ=0.5

ONLY comparing:
    - PrimConsTree V2 (pct_v1)
    - FDCT (fdct)

Figure layout:
    Rows    -> methods
    Columns -> taxonomies

Each panel:
    5 × 5 heatmap

Rows:
    consensus from base_i

Columns:
    perturbed trees from that same cluster

Usage:
    python phase3_generate_heatmaps_consensus_trees.py \
        --phase2-dir outputs/phase2_clusters_vertlife \
        --consensus-dir outputs/phase3_consensus_trees \
        --output-dir outputs/phase3_consensus_heatmaps
"""

import os
import sys
import argparse
from pathlib import Path
from typing import Dict, List

import numpy as np
import matplotlib.pyplot as plt
import ete3

# ---------------------------------------------------------------------
# Repository paths
# ---------------------------------------------------------------------

REPO = Path(__file__).resolve().parents[1]

if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

if str(REPO / "src") not in sys.path:
    sys.path.insert(0, str(REPO / "src"))

from scripts.utils.kcdist import KC_dist

# ---------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------

TAXONOMIES = [
    "Amphibians",
    "Birds",
    "Mammals",
    "Sharks"
]

METHODS = [
    "pct_v1",
    "fdct"
]

METHOD_LABELS = {
    "pct_v1": "PrimConsTree V2",
    "fdct": "Frequency Difference"
}

METHOD_CMAPS = {
    "pct_v1": "Oranges",
    "fdct": "Purples"
}

# ---------------------------------------------------------------------
# KC distance
# ---------------------------------------------------------------------

def kc_distance(
    t1: ete3.Tree,
    t2: ete3.Tree,
    lam: float = 0.5
) -> float:
    """
    Kendall-Colijn distance λ=0.5
    """

    s1 = t1.write(format=1)
    s2 = t2.write(format=1)

    return KC_dist(s1, s2, lam=lam)

# ---------------------------------------------------------------------
# Load perturbed trees
# ---------------------------------------------------------------------

def load_cluster_trees(
    phase2_dir: Path,
    taxonomy: str,
    base_idx: int
) -> List[ete3.Tree]:
    """
    Load the 5 perturbed trees for one cluster.
    """

    trees = []

    trees_dir = (
        phase2_dir
        / taxonomy
        / f"base_{base_idx}"
        / "trees"
    )

    tree_files = sorted(
        trees_dir.glob("sim_*.nwk")
    )

    for tree_file in tree_files[:5]:

        tree = ete3.Tree(
            str(tree_file),
            format=1
        )

        trees.append(tree)

    return trees

# ---------------------------------------------------------------------
# Load consensus tree
# ---------------------------------------------------------------------

def load_consensus_tree(
    consensus_dir: Path,
    method: str,
    taxonomy: str,
    base_idx: int
) -> ete3.Tree:
    """
    Load consensus tree.
    """

    tree_path = (
        consensus_dir
        / method
        / taxonomy
        / f"base_{base_idx}_consensus.nwk"
    )

    if not tree_path.exists():

        raise FileNotFoundError(
            f"Missing consensus tree:\n{tree_path}"
        )

    return ete3.Tree(
        str(tree_path),
        format=1
    )

# ---------------------------------------------------------------------
# Compute heatmap matrix
# ---------------------------------------------------------------------

def compute_consensus_matrix(
    consensus_dir: Path,
    phase2_dir: Path,
    method: str,
    taxonomy: str
) -> np.ndarray:
    """
    Create a 5×5 matrix.

    Rows:
        consensus(base_i)

    Columns:
        perturbed trees from same cluster

    matrix[i,j] =
        distance(
            consensus(base_i),
            tree_j from base_i
        )
    """

    matrix = np.zeros((5, 5))

    for base_idx in range(1, 6):

        consensus_tree = load_consensus_tree(
            consensus_dir,
            method,
            taxonomy,
            base_idx
        )

        perturbed_trees = load_cluster_trees(
            phase2_dir,
            taxonomy,
            base_idx
        )

        for tree_idx, tree in enumerate(perturbed_trees):

            dist = kc_distance(
                consensus_tree,
                tree,
                lam=0.5
            )

            matrix[base_idx - 1, tree_idx] = dist

    return matrix

# ---------------------------------------------------------------------
# Create figure
# ---------------------------------------------------------------------

def create_heatmap_figure(
    phase2_dir: Path,
    consensus_dir: Path,
    output_dir: Path
):

    print("\nGenerating heatmaps...\n")

    plt.rcParams.update({
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "font.size": 11,
    })

    fig, axes = plt.subplots(
        nrows=2,
        ncols=4,
        figsize=(20, 8)
    )

    for method_idx, method in enumerate(METHODS):

        for tax_idx, taxonomy in enumerate(TAXONOMIES):

            ax = axes[method_idx, tax_idx]

            print(f"{method} - {taxonomy}")

            matrix = compute_consensus_matrix(
                consensus_dir,
                phase2_dir,
                method,
                taxonomy
            )

            # ---------------------------------------------------------
            # Heatmap
            # ---------------------------------------------------------

            im = ax.imshow(
                matrix,
                aspect='auto',
                cmap=METHOD_CMAPS[method],
                interpolation='nearest'
            )

            # ---------------------------------------------------------
            # Titles
            # ---------------------------------------------------------

            if method_idx == 0:

                ax.set_title(
                    taxonomy,
                    fontsize=16
                )

            # ---------------------------------------------------------
            # Method labels
            # ---------------------------------------------------------

            if tax_idx == 0:

                ax.set_ylabel(
                    METHOD_LABELS[method],
                    fontsize=15,
                    labelpad=20
                )

            # ---------------------------------------------------------
            # Axis labels
            # ---------------------------------------------------------

            if method_idx == 1:

                ax.set_xlabel(
                    "Perturbed tree index",
                    fontsize=12
                )

            # ---------------------------------------------------------
            # Ticks
            # ---------------------------------------------------------

            ax.set_xticks(range(5))
            ax.set_xticklabels(
                [1, 2, 3, 4, 5],
                fontsize=10
            )

            ax.set_yticks(range(5))
            ax.set_yticklabels(
                [1, 2, 3, 4, 5],
                fontsize=10
            )

            # ---------------------------------------------------------
            # Grid
            # ---------------------------------------------------------

            ax.set_xticks(
                np.arange(-0.5, 5, 1),
                minor=True
            )

            ax.set_yticks(
                np.arange(-0.5, 5, 1),
                minor=True
            )

            ax.grid(
                which='minor',
                color='white',
                linestyle='-',
                linewidth=2
            )

            ax.tick_params(
                which='minor',
                bottom=False,
                left=False
            )

            # ---------------------------------------------------------
            # Colorbar
            # ---------------------------------------------------------

            if tax_idx == 3:

                cbar = fig.colorbar(
                    im,
                    ax=ax,
                    fraction=0.046,
                    pad=0.04
                )

                cbar.ax.tick_params(
                    labelsize=8
                )

    plt.tight_layout()

    # -----------------------------------------------------------------
    # Save outputs
    # -----------------------------------------------------------------

    output_png = (
        output_dir
        / "phase3_consensus_heatmaps.png"
    )

    output_pdf = (
        output_dir
        / "phase3_consensus_heatmaps.pdf"
    )

    plt.savefig(
        output_png,
        dpi=300,
        bbox_inches='tight'
    )

    plt.savefig(
        output_pdf,
        format='pdf',
        bbox_inches='tight'
    )

    plt.close()

    print("\nSaved:")
    print(f"  {output_png}")
    print(f"  {output_pdf}")

# ---------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------

def main():

    parser = argparse.ArgumentParser(
        description="Consensus-to-tree heatmaps"
    )

    parser.add_argument(
        "--phase2-dir",
        default="outputs/phase2_clusters_vertlife",
        help="Phase 2 directory"
    )

    parser.add_argument(
        "--consensus-dir",
        default="outputs/phase3_consensus_trees",
        help="Consensus tree directory"
    )

    parser.add_argument(
        "--output-dir",
        default="outputs/phase3_consensus_heatmaps",
        help="Output directory"
    )

    args = parser.parse_args()

    phase2_dir = Path(args.phase2_dir)
    consensus_dir = Path(args.consensus_dir)
    output_dir = Path(args.output_dir)

    output_dir.mkdir(
        parents=True,
        exist_ok=True
    )

    print("\n" + "="*80)
    print("PHASE 3: CONSENSUS-TO-TREE HEATMAPS")
    print("="*80)

    create_heatmap_figure(
        phase2_dir,
        consensus_dir,
        output_dir
    )

    print("\n" + "="*80)
    print("DONE")
    print("="*80)

if __name__ == "__main__":
    main()