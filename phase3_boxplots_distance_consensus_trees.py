#!/usr/bin/env python3
"""
PHASE 3: Consensus-to-Tree Distance Boxplots

Creates publication-quality boxplots comparing:
    - PrimConsTree V2
    - FDCT

using:
    - Kendall-Colijn distance λ=0.5

Each boxplot shows:
    consensus(base_i) vs its 5 perturbed trees

for all 5 clusters in each taxonomy.

Output:
    - PNG (300 DPI)
    - PDF (vector)

Usage:
    python phase3_consensus_distance_boxplots.py \
        --phase2-dir outputs/phase2_clusters_vertlife \
        --consensus-dir outputs/phase3_consensus_trees \
        --output-dir outputs/phase3_boxplots
"""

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

METHODS = {
    "pct_v1": {
        "label": "PrimConsTree V2",
        "color": "#F28E2B"
    },
    "fdct": {
        "label": "FDCT",
        "color": "#7B6FD0"
    }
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

    tree_path = (
        consensus_dir
        / method
        / taxonomy
        / f"base_{base_idx}_consensus.nwk"
    )

    return ete3.Tree(
        str(tree_path),
        format=1
    )

# ---------------------------------------------------------------------
# Collect distances
# ---------------------------------------------------------------------

def collect_distances(
    phase2_dir: Path,
    consensus_dir: Path
) -> Dict:
    """
    Collect all consensus-to-tree distances.

    Returns:
        {
            method: {
                taxonomy: [distances]
            }
        }
    """

    results = {}

    for method in METHODS:

        results[method] = {}

        for taxonomy in TAXONOMIES:

            distances = []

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

                for tree in perturbed_trees:

                    d = kc_distance(
                        consensus_tree,
                        tree,
                        lam=0.5
                    )

                    distances.append(d)

            results[method][taxonomy] = distances

    return results

# ---------------------------------------------------------------------
# Create figure
# ---------------------------------------------------------------------

def create_boxplot_figure(
    results: Dict,
    output_dir: Path
):

    plt.rcParams.update({
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "font.size": 11,
    })

    fig, axes = plt.subplots(
        1,
        4,
        figsize=(18, 5),
        sharey=True
    )

    for idx, taxonomy in enumerate(TAXONOMIES):

        ax = axes[idx]

        data = [
            results["pct_v1"][taxonomy],
            results["fdct"][taxonomy]
        ]

        bp = ax.boxplot(
            data,
            patch_artist=True,
            widths=0.6,
            showfliers=True
        )

        # -------------------------------------------------------------
        # Colors
        # -------------------------------------------------------------

        colors = [
            METHODS["pct_v1"]["color"],
            METHODS["fdct"]["color"]
        ]

        for patch, color in zip(bp['boxes'], colors):
            patch.set_facecolor(color)
            patch.set_alpha(0.8)

        # -------------------------------------------------------------
        # Median lines
        # -------------------------------------------------------------

        for median in bp['medians']:
            median.set_color('black')
            median.set_linewidth(2)

        # -------------------------------------------------------------
        # Labels
        # -------------------------------------------------------------

        ax.set_title(
            taxonomy,
            fontsize=15
        )

        ax.set_xticks([1, 2])

        ax.set_xticklabels([
            "PrimConsTree V2",
            "FDCT"
        ], rotation=10)

        if idx == 0:

            ax.set_ylabel(
                "KC distance (λ=0.5)",
                fontsize=13
            )

        # -------------------------------------------------------------
        # Grid
        # -------------------------------------------------------------

        ax.grid(
            axis='y',
            linestyle='--',
            alpha=0.5
        )

        # -------------------------------------------------------------
        # Mean annotations
        # -------------------------------------------------------------

        pct_mean = np.mean(results["pct_v1"][taxonomy])
        fdct_mean = np.mean(results["fdct"][taxonomy])

        ymax = max(
            max(results["pct_v1"][taxonomy]),
            max(results["fdct"][taxonomy])
        )

        ax.text(
            1,
            ymax * 1.03,
            f"μ={pct_mean:.1f}",
            ha='center',
            fontsize=9
        )

        ax.text(
            2,
            ymax * 1.03,
            f"μ={fdct_mean:.1f}",
            ha='center',
            fontsize=9
        )

    fig.suptitle(
        "Consensus-to-Tree Distances Using Kendall-Colijn λ=0.5",
        fontsize=16,
        y=1.02
    )

    plt.tight_layout()

    # -----------------------------------------------------------------
    # Save outputs
    # -----------------------------------------------------------------

    output_png = (
        output_dir
        / "phase3_consensus_distance_boxplots.png"
    )

    output_pdf = (
        output_dir
        / "phase3_consensus_distance_boxplots.pdf"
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
        description="Consensus-to-tree boxplots"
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
        default="outputs/phase3_boxplots",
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
    print("PHASE 3: CONSENSUS-TO-TREE BOXPLOTS")
    print("="*80)

    results = collect_distances(
        phase2_dir,
        consensus_dir
    )

    create_boxplot_figure(
        results,
        output_dir
    )

    print("\n" + "="*80)
    print("DONE")
    print("="*80)

if __name__ == "__main__":
    main()
