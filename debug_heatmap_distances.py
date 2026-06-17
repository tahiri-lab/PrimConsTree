#!/usr/bin/env python3
"""
Debug: Trace what trees are being loaded and what distances are computed
"""

import sys
import ete3
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))
if str(REPO / "src") not in sys.path:
    sys.path.insert(0, str(REPO / "src"))

try:
    from scripts.utils.kcdist import KC_dist
except ImportError:
    print("Warning: KC_dist import failed")
    KC_dist = None

def kc_distance(t1: ete3.Tree, t2: ete3.Tree, lam: float = 0.5) -> float:
    """Kendall-Colijn distance λ=0.5"""
    if KC_dist is None:
        raise RuntimeError("KC_dist not available")
    s1 = t1.write(format=1)
    s2 = t2.write(format=1)
    return KC_dist(s1, s2, lam=lam)

def debug_single_method_taxonomy(
    phase2_dir: Path,
    consensus_dir: Path,
    method: str,
    taxonomy: str,
):
    """Debug computation for a single method/taxonomy."""
    
    print(f"\n{'='*80}")
    print(f"DEBUG: {method} - {taxonomy}")
    print(f"{'='*80}\n")
    
    # Load consensus trees
    consensus_trees = {}
    
    for base_idx in range(1, 6):
        tree_path = (
            consensus_dir
            / method
            / taxonomy
            / f"base_{base_idx}_consensus.nwk"
        )
        
        if not tree_path.exists():
            print(f"  ❌ Consensus tree not found: {tree_path}")
            continue
        
        tree = ete3.Tree(str(tree_path), format=1)
        consensus_trees[base_idx] = tree
        
        # Get tree info
        n_leaves = len(tree.get_leaves())
        n_branches = len(tree.get_descendants())
        newick = tree.write(format=1)[:60]
        
        print(f"  Cluster {base_idx} consensus:")
        print(f"    Path: {tree_path}")
        print(f"    Leaves: {n_leaves}, Branches: {n_branches}")
        print(f"    Newick: {newick}...")
    
    print(f"\n  Loaded {len(consensus_trees)} consensus trees")
    
    # Load perturbed trees
    all_cluster_trees = {}
    
    for base_idx in range(1, 6):
        trees_dir = (
            phase2_dir
            / taxonomy
            / f"base_{base_idx}"
            / "trees"
        )
        
        tree_files = sorted(trees_dir.glob("sim_*.nwk"))[:5]
        
        trees = []
        for tree_file in tree_files:
            tree = ete3.Tree(str(tree_file), format=1)
            trees.append(tree)
        
        all_cluster_trees[base_idx] = trees
        print(f"  Cluster {base_idx}: {len(trees)} perturbed trees")
    
    # Now compute a few sample distances
    print(f"\n{'─'*80}")
    print(f"Sample Distances (Consensus → Perturbed):")
    print(f"{'─'*80}\n")
    
    # Consensus 1 to its own perturbed trees
    print(f"Consensus 1 → Cluster 1 trees (WITHIN):")
    for j, tree in enumerate(all_cluster_trees[1]):
        d = kc_distance(consensus_trees[1], tree, lam=0.5)
        print(f"  Distance to tree {j}: {d:.2f}")
    
    # Consensus 1 to different cluster trees
    print(f"\nConsensus 1 → Cluster 2 trees (BETWEEN):")
    for j, tree in enumerate(all_cluster_trees[2][:2]):  # just first 2
        d = kc_distance(consensus_trees[1], tree, lam=0.5)
        print(f"  Distance to tree {j}: {d:.2f}")
    
    # Consensus 2 to its own perturbed trees
    print(f"\nConsensus 2 → Cluster 2 trees (WITHIN):")
    for j, tree in enumerate(all_cluster_trees[2]):
        d = kc_distance(consensus_trees[2], tree, lam=0.5)
        print(f"  Distance to tree {j}: {d:.2f}")
    
    print(f"\n{'─'*80}")

def main():
    phase2_dir = Path("outputs/phase2_clusters_vertlife")
    consensus_dir = Path("outputs/phase3_consensus_trees")
    
    if not phase2_dir.exists():
        print(f"❌ Phase 2 directory not found: {phase2_dir}")
        return
    
    if not consensus_dir.exists():
        print(f"❌ Consensus directory not found: {consensus_dir}")
        return
    
    # Debug both methods for Amphibians
    for method in ["pct_v1", "fdct"]:
        debug_single_method_taxonomy(
            phase2_dir,
            consensus_dir,
            method,
            "Amphibians"
        )

if __name__ == "__main__":
    main()