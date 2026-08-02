#!/usr/bin/env python3
"""
Phase 2: Perturbation and Cluster Generation

This script implements the perturbation protocol described in:
" A Graph-Based Approach for Constructing Phylogenetic Consensus Trees 
Using Maximum Spanning Trees" (Chenoweth Galaz et al., 2026)

For each base tree selected in Phase 1, this script generates 5 perturbed
replicates using NNI topology modifications and branch length scaling.

The perturbation follows the protocol described in Section 5.2.2 of the paper:
- 2 Nearest-Neighbor Interchange (NNI) operations
- Internal branch lengths scaled using a lognormal model
- Pendant edges (to leaves) remain unchanged

Usage:
    python scripts/biological/phase2_generate_perturbed_trees.py [--output-dir OUTPUT_DIR]
"""

import os
import sys
import json
import yaml
import subprocess
import argparse
from pathlib import Path
from typing import Dict, List, Optional, Any


# ============================================================================
# PERTURBATION CONFIGURATION
# ============================================================================

PERTURBATION_CONFIG = {
    "topology_noise": "nni",
    "nni_moves": 2,
    "protect_anchors_in_noise": False,
    "length_scaling": "internal_only_jitter",
    "length_scale_params": {
        "mu": -0.5,
        "sigma": 0.01
    },
    "renormalize_root_height": "none",
    "emit_metadata": True,
    "filename_template": "sim_{:03d}.nwk",
}

TAXONOMIES = ["Amphibians", "Birds", "Mammals", "Sharks"]


# ============================================================================
# Seed generation
# ============================================================================

def generate_seed(taxonomy_idx: int, base_idx: int, perturb_idx: int) -> int:
    """
    Generate a deterministic random seed for reproducibility.
    
    Args:
        taxonomy_idx: Index of taxonomic group (0-3)
        base_idx: Index of base tree (0-4)
        perturb_idx: Index of perturbed replicate (0-4)
    
    Returns:
        Integer seed value
    """
    taxonomy_codes = {0: 42, 1: 43, 2: 44, 3: 45}
    base = int(f"{taxonomy_codes[taxonomy_idx]}{base_idx + 1:02d}{perturb_idx + 1:02d}")
    return base + 1000


# ============================================================================
# Base-tree topology sanity check
# ============================================================================

def sanity_check_base_trees(base_trees_dir: Path, taxonomy: str) -> Dict[str, Any]:
    """
    Check whether the 5 base trees for a taxonomy have topological variation.
    
    If all base trees are topologically identical, perturbations will not
    produce meaningful between-cluster differences.
    
    Args:
        base_trees_dir: Directory containing base trees
        taxonomy: Name of taxonomic group
    
    Returns:
        Dictionary with sanity check results
    """
    try:
        import ete3
        import numpy as np
    except ImportError:
        return {"checked": False, "reason": "ete3 or numpy not available"}

    tax_dir = base_trees_dir / taxonomy
    files = sorted(tax_dir.glob("base_*.nwk"))
    
    if len(files) < 2:
        return {"checked": False, "reason": f"only {len(files)} base trees found"}

    trees = []
    for fp in files:
        try:
            nwk = fp.read_text().strip()
            if not nwk.endswith(';'):
                nwk += ';'
            trees.append(ete3.Tree(nwk, format=1))
        except Exception as e:
            return {"checked": False, "reason": f"failed to load {fp.name}: {e}"}

    n = len(trees)
    rf_values = []
    
    for i in range(n):
        for j in range(i + 1, n):
            try:
                rf = trees[i].compare(trees[j], unrooted=True)['rf']
                rf_values.append(rf)
            except Exception:
                pass

    if not rf_values:
        return {"checked": False, "reason": "all comparisons failed"}

    mean_rf = float(np.mean(rf_values))
    max_rf = float(np.max(rf_values))
    
    return {
        "checked": True,
        "n_trees": n,
        "mean_pairwise_rf": mean_rf,
        "max_pairwise_rf": max_rf,
        "all_identical": (max_rf == 0.0),
    }


# ============================================================================
# Configuration file generation
# ============================================================================

def create_config_yaml(
    base_tree_path: str,
    output_dir: str,
    random_seed: int,
    n_perturbed_trees: int = 5,
    perturbation_params: Optional[Dict] = None
) -> str:
    """
    Create a YAML configuration file for gen_noisy_trees.py.
    
    Args:
        base_tree_path: Path to base tree file
        output_dir: Directory for output
        random_seed: Random seed for reproducibility
        n_perturbed_trees: Number of perturbed trees to generate
        perturbation_params: Dictionary of perturbation parameters
    
    Returns:
        Path to created config file
    """
    if perturbation_params is None:
        perturbation_params = PERTURBATION_CONFIG

    config = {
        "base_tree_path": base_tree_path,
        "out_dir": output_dir,
        "random_seed": random_seed,
        "n_trees": n_perturbed_trees,
        "topology_noise": perturbation_params.get("topology_noise", "nni"),
        "nni_moves": perturbation_params.get("nni_moves", 2),
        "protect_anchors_in_noise": perturbation_params.get("protect_anchors_in_noise", False),
        "length_scaling": perturbation_params.get("length_scaling", "internal_only_jitter"),
        "length_scale_params": perturbation_params.get("length_scale_params", {
            "mu": -0.5,
            "sigma": 0.01
        }),
        "renormalize_root_height": perturbation_params.get("renormalize_root_height", "none"),
        "emit_metadata": perturbation_params.get("emit_metadata", True),
        "length_scale_clip_sigma": perturbation_params.get("length_scale_clip_sigma", 3.0),
        "filename_template": perturbation_params.get("filename_template", "sim_{:03d}.nwk"),
    }

    config_path = Path(output_dir) / "config.yaml"
    config_path.parent.mkdir(parents=True, exist_ok=True)
    
    with open(config_path, 'w') as f:
        yaml.dump(config, f, default_flow_style=False, sort_keys=False)

    return str(config_path)


# ============================================================================
# Main perturbation runner
# ============================================================================

def run_gen_noisy_trees(config_path: str, gen_script: str, cluster_dir: str) -> bool:
    """
    Execute gen_noisy_trees.py with full error capture.
    
    Args:
        config_path: Path to YAML configuration file
        gen_script: Path to gen_noisy_trees.py script
        cluster_dir: Directory for output logs
    
    Returns:
        True if successful, False otherwise
    """
    cmd = ["python3", gen_script, "--config", config_path]

    # Save the exact command for manual debugging
    cmd_file = Path(cluster_dir) / "gen_noisy_trees.cmd.sh"
    with open(cmd_file, 'w') as f:
        f.write("#!/usr/bin/env bash\n")
        f.write(" ".join(cmd) + "\n")

    try:
        result = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            timeout=300
        )

        # Always persist logs
        stdout_log = Path(cluster_dir) / "gen_noisy_trees.stdout.log"
        stderr_log = Path(cluster_dir) / "gen_noisy_trees.stderr.log"
        
        stdout_log.write_text(result.stdout or "")
        stderr_log.write_text(result.stderr or "")

        if result.returncode != 0:
            print(f"\n    Error: gen_noisy_trees.py failed (exit code {result.returncode})")
            print(f"    Command: {' '.join(cmd)}")
            print(f"    Full stderr: {stderr_log}")
            
            # Show first part of stderr for context
            stderr_str = result.stderr or "(empty)"
            print("\n    stderr (first 1500 characters):")
            print("    " + stderr_str[:1500].replace("\n", "\n    "))
            if len(stderr_str) > 1500:
                print(f"    ... (truncated; {len(stderr_str) - 1500} more characters in log)")
            return False
        
        return True
        
    except subprocess.TimeoutExpired:
        print(f"\n    Error: gen_noisy_trees.py timed out (>5 minutes)")
        return False
    except Exception as e:
        print(f"\n    Error: {e}")
        return False


# ============================================================================
# Process a single base tree
# ============================================================================

def process_single_base_tree(
    taxonomy_name: str,
    taxonomy_idx: int,
    base_tree_idx: int,
    base_tree_path: str,
    output_base_dir: Path,
    gen_script: Path,
    perturbation_params: Optional[Dict] = None
) -> Dict[str, Any]:
    """
    Generate perturbed trees for a single base tree.
    
    Args:
        taxonomy_name: Name of taxonomic group
        taxonomy_idx: Index of taxonomic group
        base_tree_idx: Index of base tree (0-4)
        base_tree_path: Path to base tree file
        output_base_dir: Base output directory
        gen_script: Path to gen_noisy_trees.py
        perturbation_params: Dictionary of perturbation parameters
    
    Returns:
        Dictionary with results
    """
    if perturbation_params is None:
        perturbation_params = PERTURBATION_CONFIG

    cluster_dir = output_base_dir / taxonomy_name / f"base_{base_tree_idx + 1}"
    cluster_dir.mkdir(parents=True, exist_ok=True)

    seed = generate_seed(taxonomy_idx, base_tree_idx, 0)
    
    config_path = create_config_yaml(
        base_tree_path=base_tree_path,
        output_dir=str(cluster_dir),
        random_seed=seed,
        n_perturbed_trees=5,
        perturbation_params=perturbation_params,
    )

    nni = perturbation_params.get("nni_moves", 2)
    sigma = perturbation_params.get("length_scale_params", {}).get("sigma", 0.01)
    bl_mode = perturbation_params.get("length_scaling", "internal_only_jitter")

    print(f"  {nni} NNIs, sigma={sigma}, {bl_mode}...", end=" ")

    success = run_gen_noisy_trees(config_path, str(gen_script), str(cluster_dir))

    if success:
        trees_dir = cluster_dir / "trees"
        tree_files = list(trees_dir.glob("sim_*.nwk"))
        print(f"OK ({len(tree_files)} trees)")
        return {
            "success": True,
            "n_trees": len(tree_files),
            "seed": seed,
            "config": perturbation_params
        }
    else:
        print("FAILED")
        return {
            "success": False,
            "n_trees": 0,
            "seed": seed,
            "config": perturbation_params
        }


# ============================================================================
# Main entry point
# ============================================================================

def main():
    """Main entry point."""
    parser = argparse.ArgumentParser(
        description="Phase 2: Generate perturbed trees from base trees"
    )
    parser.add_argument(
        "--base-trees-dir",
        type=Path,
        default=Path("outputs/eval_bio/base_trees"),
        help="Directory containing base trees (default: outputs/eval_bio/base_trees)"
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("outputs/eval_bio/perturbed_trees"),
        help="Output directory for perturbed trees (default: outputs/eval_bio/perturbed_trees)"
    )
    parser.add_argument(
        "--gen-script",
        type=Path,
        default=Path("scripts/generator_real_data/gen_noisy_trees.py"),
        help="Path to gen_noisy_trees.py (default: scripts/generator_real_data/gen_noisy_trees.py)"
    )
    parser.add_argument(
        "--taxonomy",
        type=str,
        default=None,
        help="Process only this taxonomy (default: process all)"
    )
    parser.add_argument(
        "--nni-moves",
        type=int,
        default=2,
        help="Number of NNI moves per perturbation (default: 2)"
    )
    parser.add_argument(
        "--sigma",
        type=float,
        default=0.01,
        help="Sigma parameter for lognormal branch length scaling (default: 0.01)"
    )
    parser.add_argument(
        "--length-scaling",
        type=str,
        default="internal_only_jitter",
        choices=["edgewise_lognormal", "global", "internal_only_jitter"],
        help="Branch length scaling mode (default: internal_only_jitter)"
    )
    parser.add_argument(
        "--mu",
        type=float,
        default=-0.5,
        help="Mu parameter for lognormal branch length scaling (default: -0.5)"
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Print what would be done without executing"
    )
    parser.add_argument(
        "--skip-flat-taxonomies",
        action="store_true",
        help="Skip taxonomies whose base trees are all topologically identical"
    )
    parser.add_argument(
        "--stop-on-first-error",
        action="store_true",
        help="Stop after first failed base tree"
    )
    parser.add_argument(
        "--quiet",
        action="store_true",
        help="Suppress verbose output"
    )

    args = parser.parse_args()

    base_trees_dir = args.base_trees_dir
    output_dir = args.output_dir
    gen_script = args.gen_script

    # Validate inputs
    if not base_trees_dir.exists():
        print(f"Error: Base trees directory not found: {base_trees_dir}")
        sys.exit(1)
    
    if not gen_script.exists():
        print(f"Error: gen_noisy_trees.py not found: {gen_script}")
        sys.exit(1)

    output_dir.mkdir(parents=True, exist_ok=True)

    # Configure perturbation parameters from command line
    perturbation_params = {
        "topology_noise": "nni",
        "nni_moves": args.nni_moves,
        "protect_anchors_in_noise": False,
        "length_scaling": args.length_scaling,
        "length_scale_params": {
            "mu": args.mu,
            "sigma": args.sigma
        },
        "renormalize_root_height": "none",
        "emit_metadata": True,
        "filename_template": "sim_{:03d}.nwk",
    }

    # Determine which taxonomies to process
    taxonomies_to_process = [args.taxonomy] if args.taxonomy else TAXONOMIES

    if not args.quiet:
        print(f"\n{'='*80}")
        print(f"Phase 2: Perturbation and Cluster Generation")
        print(f"Protocol: {args.nni_moves} NNIs, sigma={args.sigma}, {args.length_scaling}")
        print(f"{'='*80}")
        print(f"\nBase trees:  {base_trees_dir}")
        print(f"Output:      {output_dir}")
        print(f"Generator:   {gen_script}")
        print(f"Dry run:     {args.dry_run}")

    # Sanity check: topological variation across base trees
    if not args.quiet:
        print(f"\n{'─'*80}")
        print("Sanity check: Topological variation across base trees")
        print(f"{'─'*80}")

    sanity = {}
    flat_taxonomies = []

    for tax in taxonomies_to_process:
        info = sanity_check_base_trees(base_trees_dir, tax)
        sanity[tax] = info
        
        if not info.get("checked"):
            if not args.quiet:
                print(f"  {tax}: (unable to check: {info.get('reason')})")
        else:
            tag = "WARNING: FLAT" if info["all_identical"] else "OK"
            if info["all_identical"]:
                flat_taxonomies.append(tax)
            
            if not args.quiet:
                print(f"  {tax}: mean RF={info['mean_pairwise_rf']:.2f}, "
                      f"max RF={info['max_pairwise_rf']:.2f}  {tag}")

    if flat_taxonomies and not args.quiet:
        print(f"\n  Warning: These taxonomies have zero topological variation: {flat_taxonomies}")
        print("  Perturbations cannot create meaningful cluster structure from identical topologies.")
        
        if args.skip_flat_taxonomies:
            print("  --skip-flat-taxonomies set -> skipping these taxonomies.")
            taxonomies_to_process = [t for t in taxonomies_to_process if t not in flat_taxonomies]
        else:
            print("  Use --skip-flat-taxonomies to skip them, or proceed anyway.")

    # Process each taxonomy
    summary = {
        "perturbation_strategy": perturbation_params,
        "sanity": sanity,
        "taxonomies": {}
    }

    for tax_idx, taxonomy_name in enumerate(TAXONOMIES):
        if taxonomy_name not in taxonomies_to_process:
            continue

        if not args.quiet:
            print(f"\n{'─'*80}")
            print(f"Taxonomy: {taxonomy_name}")
            print(f"{'─'*80}")

        tax_base_dir = base_trees_dir / taxonomy_name
        
        if not tax_base_dir.exists():
            if not args.quiet:
                print(f"  Warning: Directory not found: {tax_base_dir}")
            continue

        base_tree_files = sorted(tax_base_dir.glob("base_*.nwk"))
        
        if not base_tree_files:
            if not args.quiet:
                print(f"  Warning: No base trees found")
            continue

        if not args.quiet:
            print(f"  Found {len(base_tree_files)} base trees")

        tax_summary = {}
        any_failed = False

        for base_idx, base_tree_path in enumerate(base_tree_files):
            if args.dry_run:
                if not args.quiet:
                    print(f"  [DRY RUN] base_{base_idx+1}: would generate 5 perturbed trees")
                continue

            base_results = process_single_base_tree(
                taxonomy_name=taxonomy_name,
                taxonomy_idx=tax_idx,
                base_tree_idx=base_idx,
                base_tree_path=str(base_tree_path),
                output_base_dir=output_dir,
                gen_script=gen_script,
                perturbation_params=perturbation_params,
            )
            
            tax_summary[f"base_{base_idx + 1}"] = base_results
            
            if not base_results["success"]:
                any_failed = True
                if args.stop_on_first_error:
                    if not args.quiet:
                        print("\n  --stop-on-first-error set; stopping.")
                    summary["taxonomies"][taxonomy_name] = tax_summary
                    summary_file = output_dir / "phase2_summary.json"
                    with open(summary_file, 'w') as f:
                        json.dump(summary, f, indent=2)
                    sys.exit(2)

        summary["taxonomies"][taxonomy_name] = tax_summary

    # Save summary
    if not args.dry_run:
        summary_file = output_dir / "phase2_summary.json"
        with open(summary_file, 'w') as f:
            json.dump(summary, f, indent=2)

    if not args.quiet:
        print(f"\n{'='*80}")
        print("Phase 2 Complete")
        print(f"{'='*80}\n")
        
        if not args.dry_run:
            print(f"Summary saved to: {summary_file}")
            print("\nIf any cluster failed, check:")
            print("  <output>/<taxonomy>/base_N/gen_noisy_trees.stderr.log")
            print("  <output>/<taxonomy>/base_N/gen_noisy_trees.cmd.sh  (for manual re-run)")


if __name__ == "__main__":
    main()