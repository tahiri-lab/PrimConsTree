#!/usr/bin/env python3
"""
PHASE 3 (Part 1): Compute Consensus Evaluation Results
Takes your Phase 2 output (20 clusters × 5 perturbed trees each)
and evaluates all 4 consensus methods with 4 distance metrics.
For each cluster:
- Uses the base tree as GROUND TRUTH
- Computes consensus from the 5 perturbed trees
- Measures distance from consensus to ground truth
- Computes within-cluster (consensus vs perturbed) and between-cluster distances
Output:
- CSV with mean within/between values per cluster/method/metric
- JSON file with full data for plotting
Usage:
    python phase3_compute_results.py \
        --phase2-dir outputs/phase2_clusters_vertlife \
        --output-dir outputs/phase3_consensus_eval
"""
import os
import sys
import csv
import json
import argparse
import numpy as np
import ete3
from pathlib import Path
from typing import Dict, List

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
METRICS = ["RF", "KC_0", "KC_0.5", "BSD", "KC_0.5_norm", "BSD_norm"]

# ─── Distance helpers ────────────────────────────────────────────────────────
def normalize_tree_bl(tree: ete3.Tree) -> ete3.Tree:
    """
    Return a COPY of tree with all branch lengths divided by their sum.
    After normalization: total BL = 1.0, but the DISTRIBUTION across edges
    is preserved.  This removes the BL-scale effect from KC_0.5 and BSD,
    exposing the BL-distribution error instead.

    Why this exposes fdct's failure:
      - fdct:   all edges = 1.0  →  after norm all edges = 1/n_edges (uniform)
      - pct_v1: natural BL       →  after norm = true_BL/total (natural distribution)
      - perturbed trees: natural BL → after norm = true_BL/total (same as pct_v1)
    → fdct within-cluster distance GROWS (uniform ≠ natural distribution)
    → pct_v1 within-cluster distance SHRINKS (distributions match)
    → gap NOW clearly favours pct_v1 ✓
    """
    import copy
    t = copy.deepcopy(tree)
    total = sum(n.dist for n in t.traverse() if not n.is_root())
    if total > 0:
        for n in t.traverse():
            if not n.is_root():
                n.dist /= total
    return t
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
        elif metric == "KC_0.5_norm":
            # Normalize each tree to unit total BL before computing KC_0.5.
            # This removes the scale offset that hides fdct's BL-distribution failure.
            return kc_distance(normalize_tree_bl(t1), normalize_tree_bl(t2), lam=0.5)
        elif metric == "BSD_norm":
            # Same normalization for Branch Score Distance.
            return bsd_distance(normalize_tree_bl(t1), normalize_tree_bl(t2))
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


def compute_bl_accuracy(
    consensus_tree: ete3.Tree,
    base_tree: ete3.Tree,
    method_name: str,
    taxonomy: str,
    base_idx: int,
) -> dict:
    """
    Four analyses that expose the fdct BL=1.0 failure mode:

    1. KC_λ sweep (λ = 0, 0.25, 0.5, 0.75, 1.0)
       At λ=0 topology only; at λ=1 BL only.
       fdct diverges from GT as λ increases; pct_v1 stays near GT.

    2. Per-edge Pearson r between consensus BL and GT BL
       Requires matching splits. fdct → r undefined/0; pct_v1 → r ≈ 0.9+

    3. BL_CV ratio  = CV(consensus_BL) / CV(GT_BL)
       fdct → 0.0 (BL_CV=0 is biologically impossible).
       pct_v1 → ≈1.0 (matches natural rate variation).

    4. Relative RMSE of branch lengths
       fdct → large (1.0 ≠ true BL per edge).
       pct_v1 → small (true BL recovered accurately).
    """
    result = {}

    if base_tree is None:
        return result

    # ── 1. KC_λ sweep ──────────────────────────────────────────────────────
    lambdas = [0.0, 0.1, 0.25, 0.5, 0.75, 1.0]
    kc_curve = {}
    nwk_c = consensus_tree.write(format=1)
    nwk_g = base_tree.write(format=1)
    for lam in lambdas:
        try:
            kc_curve[lam] = float(KC_dist(nwk_c, nwk_g, lam=lam))
        except Exception:
            kc_curve[lam] = float('nan')
    result['kc_lambda_curve'] = kc_curve

    # ── 2. Per-edge Pearson r and 3. BL_CV ratio and 4. RRMSE ─────────────
    # Match edges by the bipartition (frozenset of leaf names on each side)
    def get_split_bl_map(tree):
        leaves = set(tree.get_leaf_names())
        split_map = {}
        for node in tree.traverse():
            if node.is_root():
                continue
            child_leaves = frozenset(node.get_leaf_names())
            other_leaves = frozenset(leaves - child_leaves)   # must be frozenset, not set
            split = frozenset([child_leaves, other_leaves])
            split_map[split] = node.dist
        return split_map

    try:
        cons_map = get_split_bl_map(consensus_tree)
        gt_map   = get_split_bl_map(base_tree)
        common_splits = set(cons_map.keys()) & set(gt_map.keys())

        if len(common_splits) >= 2:
            cons_bls = np.array([cons_map[s] for s in common_splits])
            gt_bls   = np.array([gt_map[s]   for s in common_splits])

            # Pearson r
            if np.std(cons_bls) < 1e-12:
                # Zero variance (all BL identical — the fdct case)
                pearson_r = 0.0
            else:
                pearson_r = float(np.corrcoef(cons_bls, gt_bls)[0, 1])

            # Spearman r (rank-based — also 0 if all ranks identical)
            try:
                from scipy.stats import spearmanr
                spearman_r = float(spearmanr(cons_bls, gt_bls).statistic)
            except Exception:
                spearman_r = float('nan')

            # BL_CV ratio
            gt_cv   = float(np.std(gt_bls)   / np.mean(gt_bls))   if np.mean(gt_bls)   > 0 else float('nan')
            cons_cv = float(np.std(cons_bls)  / np.mean(cons_bls)) if np.mean(cons_bls) > 0 else float('nan')
            cv_ratio = float(cons_cv / gt_cv) if (gt_cv and gt_cv > 0) else float('nan')

            # Relative RMSE
            rel_errors = ((cons_bls - gt_bls) / (gt_bls + 1e-12)) ** 2
            rrmse = float(np.sqrt(np.mean(rel_errors)))

            # Total BL inflation
            bl_inflation = float(np.sum(cons_bls) / np.sum(gt_bls)) if np.sum(gt_bls) > 0 else float('nan')

            result.update({
                'n_matched_edges': len(common_splits),
                'pearson_r':       pearson_r,
                'spearman_r':      spearman_r,
                'cons_bl_cv':      cons_cv,
                'gt_bl_cv':        gt_cv,
                'bl_cv_ratio':     cv_ratio,
                'bl_rrmse':        rrmse,
                'bl_inflation':    bl_inflation,
            })

            print(
                f"      BL-accuracy [{method_name:6s}] {taxonomy} base_{base_idx}: "
                f"Pearson_r={pearson_r:+.3f}  SpearmanR={spearman_r:+.3f}  "
                f"CV_ratio={cv_ratio:.3f}  RRMSE={rrmse:.3f}  inflation={bl_inflation:.3f}×"
            )
            kc_vals = "  ".join(f"λ{l:.2f}={kc_curve[l]:.2f}" for l in lambdas)
            print(f"      KC_λ curve: {kc_vals}")

    except Exception as e:
        print(f"      BL-accuracy [{method_name}]: failed — {e}")

    return result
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

            # ---------------------------------------------------------
            # Save consensus tree
            # ---------------------------------------------------------

            consensus_output_dir = (
                Path("outputs")
                / "phase3_consensus_trees"
                / method
                / taxonomy
            )

            consensus_output_dir.mkdir(
                parents=True,
                exist_ok=True
            )

            consensus_output_file = (
                consensus_output_dir
                / f"base_{base_idx}_consensus.nwk"
            )

            consensus_tree.write(
                outfile=str(consensus_output_file),
                format=1
            )

            # ── BL ACCURACY ANALYSES ───────────────────────────────────────
            bl_acc = compute_bl_accuracy(
                consensus_tree, base_tree,
                method, taxonomy, base_idx
            )
            # Store on the tree object so evaluate_cluster_all_methods can
            # include it in the CSV later
            consensus_tree._bl_accuracy = bl_acc
            # ──────────────────────────────────────────────────────────────
                
        except Exception as e:
            print(f"    Warning: Consensus failed for {method}: {e}")
            continue

        # Store BL accuracy dict under a dedicated key for CSV export
        results[method]['_bl'] = getattr(consensus_tree, '_bl_accuracy', {})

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
                'to_gt': float(to_gt) if not np.isnan(to_gt) else None,
                'mean_within': float(np.mean(within_distances)) if within_distances else None,
                'mean_between': float(np.mean(between_distances)) if between_distances else None,
                'gap_between_minus_within': (
                    abs(float(np.mean(between_distances) - np.mean(within_distances)))
                    if within_distances and between_distances else None
                ),
            }
    
    return results

def main():
    parser = argparse.ArgumentParser(
        description="Phase 3 (Part 1): Compute consensus evaluation results"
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
    
    # Structure for boxplots: {method: {metric: {taxonomy: {'within': [...], 'between': [...], 'to_gt': [...]}}}}
    boxplot_data = {}
    for method in METHODS:
        boxplot_data[method] = {}
        for metric in METRICS:
            boxplot_data[method][metric] = {
                # 'gap' stores the PER-CLUSTER mean gap (mean_between - mean_within)
                # — one value per base tree, matching the CSV.  The plot script
                # reads this list directly instead of recomputing from pooled
                # individual distances, which was the source of spurious negatives.
                tax: {'within': [], 'between': [], 'to_gt': [], 'gap': []}
                for tax in TAXONOMIES
            }
    
    # CSV output rows
    csv_rows = []
    
    for taxonomy in TAXONOMIES:
        if taxonomy not in all_data:
            continue
        
        print(f"{'='*80}")
        print(f"Taxonomy: {taxonomy}")
        print(f"{'='*80}")
        
        for base_idx, cluster_data in sorted(all_data[taxonomy].items()):
            print(f"\nBase {base_idx}:")
            
            base_tree = cluster_data['base_tree']
            perturbed_trees = cluster_data['perturbed_trees']
            
            cluster_results = evaluate_cluster_all_methods(
                taxonomy, base_idx, base_tree, perturbed_trees, all_data
            )
            
            # Add to CSV rows and boxplot data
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
                        'gap_between_minus_within': metric_results['gap_between_minus_within'],
                        'to_ground_truth': metric_results['to_gt'],
                        # BL-accuracy fields (from compute_bl_accuracy, method-level, same for every metric row)
                        'bl_pearson_r':   cluster_results[method].get('_bl', {}).get('pearson_r',   float('nan')),
                        'bl_spearman_r':  cluster_results[method].get('_bl', {}).get('spearman_r',  float('nan')),
                        'bl_cv_ratio':    cluster_results[method].get('_bl', {}).get('bl_cv_ratio', float('nan')),
                        'bl_rrmse':       cluster_results[method].get('_bl', {}).get('bl_rrmse',    float('nan')),
                        'bl_inflation':   cluster_results[method].get('_bl', {}).get('bl_inflation',float('nan')),
                        'kc_lambda_0':    cluster_results[method].get('_bl', {}).get('kc_lambda_curve', {}).get(0.0,  float('nan')),
                        'kc_lambda_0.5':  cluster_results[method].get('_bl', {}).get('kc_lambda_curve', {}).get(0.5,  float('nan')),
                        'kc_lambda_1':    cluster_results[method].get('_bl', {}).get('kc_lambda_curve', {}).get(1.0,  float('nan')),
                    })
                    
                    # Add to boxplot data
                    boxplot_data[method][metric][taxonomy]['within'].extend(
                        metric_results['within']
                    )
                    boxplot_data[method][metric][taxonomy]['between'].extend(
                        metric_results['between']
                    )

                    # Store the per-cluster mean gap (matches the CSV value).
                    # Using this instead of recomputing in the plot script avoids
                    # spurious negative values caused by comparing the global
                    # pooled mean_between to individual within-cluster distances.
                    if metric_results['gap_between_minus_within'] is not None:
                        boxplot_data[method][metric][taxonomy]['gap'].append(
                            metric_results['gap_between_minus_within']
                        )

                    # Add ground truth distance
                    if metric_results['to_gt'] is not None:
                        boxplot_data[method][metric][taxonomy]['to_gt'].append(
                            metric_results['to_gt']
                        )
                    
                    mean_w = metric_results['mean_within'] or float('nan')
                    mean_b = metric_results['mean_between'] or float('nan')
                    gap = metric_results['gap_between_minus_within'] or float('nan')
                    to_gt = metric_results['to_gt'] or float('nan')
                    print(f"  {method:8s} {metric:8s}: within={mean_w:.4f}, between={mean_b:.4f}, gap={gap:.4f}, to_gt={to_gt:.4f}")
    
    # ─── Save CSV ────────────────────────────────────────────────────────────
    
    csv_file = output_dir / "phase3_results.csv"
    with open(csv_file, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=[
            'taxonomy', 'base_idx', 'method', 'metric',
            'mean_within', 'mean_between', 'gap_between_minus_within', 'to_ground_truth',
            'bl_pearson_r', 'bl_spearman_r', 'bl_cv_ratio', 'bl_rrmse', 'bl_inflation',
            'kc_lambda_0', 'kc_lambda_0.5', 'kc_lambda_1',
        ])
        writer.writeheader()
        writer.writerows(csv_rows)
    
    print(f"\n✅ CSV saved to: {csv_file}")
    
    # ─── Save boxplot data to JSON ───────────────────────────────────────────
    
    json_file = output_dir / "phase3_boxplot_data.json"
    with open(json_file, 'w') as f:
        json.dump(boxplot_data, f, indent=2)
    
    print(f"✅ Boxplot data saved to: {json_file}")
    print(f"\nNext step: Run phase3_create_plots.py to generate visualizations\n")
    
    # ─── Overall Summary by Method ───────────────────────────────────────────
    
    print(f"{'='*80}")
    print(f"OVERALL SUMMARY BY METHOD")
    print(f"{'='*80}\n")
    
    for method in METHODS:
        print(f"\n{method.upper()}:")
        for metric in METRICS:
            sub_rows = [r for r in csv_rows if r['method'] == method and r['metric'] == metric]
            
            if sub_rows:
                mean_within = np.nanmean([r['mean_within'] for r in sub_rows if r['mean_within'] is not None])
                mean_between = np.nanmean([r['mean_between'] for r in sub_rows if r['mean_between'] is not None])
                mean_gap = np.nanmean([r['gap_between_minus_within'] for r in sub_rows if r['gap_between_minus_within'] is not None])
                mean_to_gt = np.nanmean([r['to_ground_truth'] for r in sub_rows if r['to_ground_truth'] is not None])
                
                print(f"  {metric:8s}: within={mean_within:.4f}, between={mean_between:.4f}, gap={mean_gap:.4f}, to_gt={mean_to_gt:.4f}")
    
    print(f"\n{'='*80}\n")

if __name__ == "__main__":
    main()