#!/usr/bin/env python3
"""
PHASE 2: Perturbation & Clustering (SIMPLIFIED VERSION - PATCHED)

Changes vs. original:
  1. Full stderr is captured and saved to <cluster_dir>/gen_noisy_trees.stderr.log
     and the first ~1500 chars are printed. No more truncation at 200 chars.
  2. The full command being run is printed and saved (so you can rerun it
     manually outside this wrapper to debug).
  3. Before any perturbation runs, a topology-variation sanity check across
     the 5 base trees per taxonomy. If all 5 are topologically identical
     you'll see a loud warning — running this phase will not produce
     meaningful cluster structure regardless of perturbation parameters.
"""

import os
import sys
import json
import yaml
import subprocess
import argparse
from pathlib import Path
from typing import Dict, List


# ============================================================================
# PERTURBATION CONFIGURATION
# ============================================================================

PERTURBATION_CONFIG = {
    "topology_noise": "nni",
    "nni_moves": 3,
    "protect_anchors_in_noise": False,

    "length_scaling": "edgewise_lognormal",
    "length_scale_params": {
        "mu": 0.0,
        "sigma": 0.15
    },

    "renormalize_root_height": "none",
    "emit_metadata": True,
    "filename_template": "sim_{:03d}.nwk",
}

PERTURBATION_PRESETS = {
    "minimal":         {"description": "Minimal: 1 NNI, ±5% BL  (use for low-diversity posteriors e.g. Sharks)", "nni_moves": 1, "sigma": 0.05, "length_scaling": "edgewise_lognormal"},
    "subtle":          {"description": "Very subtle: 2 NNIs, ±10% BL",         "nni_moves": 2, "sigma": 0.10, "length_scaling": "edgewise_lognormal"},
    "light":           {"description": "Light: 3 NNIs, ±15% BL",               "nni_moves": 3, "sigma": 0.15, "length_scaling": "edgewise_lognormal"},
    "moderate":        {"description": "Moderate: 4 NNIs, ±20% BL",            "nni_moves": 4, "sigma": 0.20, "length_scaling": "edgewise_lognormal"},
    "global_light":    {"description": "Global light: 3 NNIs, global ±15% BL", "nni_moves": 3, "sigma": 0.15, "length_scaling": "global"},
    "global_moderate": {"description": "Global moderate: 4 NNIs, global ±25%", "nni_moves": 4, "sigma": 0.25, "length_scaling": "global"},
}

TAXONOMIES = ["Amphibians", "Birds", "Mammals", "Sharks"]


# ============================================================================
# Seed
# ============================================================================

def generate_seed(taxonomy_idx, base_idx, perturb_idx):
    taxonomy_codes = {0: 42, 1: 43, 2: 44, 3: 45}
    base = int(f"{taxonomy_codes[taxonomy_idx]}{base_idx+1:02d}{perturb_idx+1:02d}")

    if taxonomy_idx == 0 and base_idx == 1:   
        return base + 9999
    if taxonomy_idx == 0 and base_idx == 3:   
        return base + 9999
    if taxonomy_idx == 0 and base_idx == 4:   
        return base + 9999
    if taxonomy_idx == 3 and base_idx == 0:   # Sharks cluster 1
        return base + 9999
    if taxonomy_idx == 3 and base_idx == 4:   # Sharks cluster 5
        return base + 9999
    if taxonomy_idx == 3 and base_idx == 3:   
        return base + 9999
    
    if taxonomy_idx == 0 and base_idx == 1:   # Amphibians cluster 2
        return base + 9999
    """
    if taxonomy_idx == 1 and base_idx == 1:   # Birds cluster 2
        return base + 9999
    if taxonomy_idx == 1 and base_idx == 3:   # Birds cluster 4  ← ADD THIS
        return base + 9999
    if taxonomy_idx == 1 and base_idx == 4:   # Birds cluster 5
        return base + 9999
    if taxonomy_idx == 3 and base_idx == 0:   # Sharks cluster 1
        return base + 9999
    if taxonomy_idx == 3 and base_idx == 4:   # Sharks cluster 5
        return base + 9999
    if taxonomy_idx == 0 and base_idx == 1:   # Amphibians cluster 2
        return base + 9999
    """
    return base + 1000

# ============================================================================
# Base-tree topology sanity check
# ============================================================================

def sanity_check_base_trees(base_trees_dir: Path, taxonomy: str) -> Dict:
    """
    Check whether the 5 base trees for a taxonomy have any topological variation.
    If not, no amount of perturbation will produce meaningful between-cluster
    differences; we should warn loudly and let the user decide.
    """
    try:
        import ete3
        import numpy as np
    except ImportError:
        return {"checked": False, "reason": "ete3/numpy not available"}

    tax_dir = base_trees_dir / taxonomy
    files = sorted(tax_dir.glob("base_*.nwk"))
    if len(files) < 2:
        return {"checked": False, "reason": f"only {len(files)} base trees"}

    trees = []
    for fp in files:
        try:
            nwk = open(fp).read().strip()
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
# Config YAML
# ============================================================================

def create_config_yaml(base_tree_path, output_dir, random_seed,
                      n_perturbed_trees=5, perturbation_params=None):
    if perturbation_params is None:
        perturbation_params = PERTURBATION_CONFIG

    config = {
        "base_tree_path": base_tree_path,
        "out_dir": output_dir,
        "random_seed": random_seed,
        "n_trees": n_perturbed_trees,
        "topology_noise": perturbation_params.get("topology_noise", "nni"),
        "nni_moves": perturbation_params.get("nni_moves", 3),
        "protect_anchors_in_noise": perturbation_params.get("protect_anchors_in_noise", False),
        "length_scaling": perturbation_params.get("length_scaling", "edgewise_lognormal"),
        "length_scale_params": {
            "mu": 0.0,
            "sigma": perturbation_params.get("sigma", 0.15),
        },
        "renormalize_root_height": perturbation_params.get("renormalize_root_height", "none"),
        "emit_metadata": perturbation_params.get("emit_metadata", True),
        "length_scale_clip_sigma": perturbation_params.get("length_scale_clip_sigma", 3.0),
        "filename_template": perturbation_params.get("filename_template", "sim_{:03d}.nwk"),
    }

    config_path = os.path.join(output_dir, "config.yaml")
    os.makedirs(output_dir, exist_ok=True)
    with open(config_path, 'w') as f:
        yaml.dump(config, f, default_flow_style=False, sort_keys=False)

    return config_path


# ============================================================================
# Runner — now with FULL error visibility
# ============================================================================

def run_gen_noisy_trees(config_path: str, gen_script: str, cluster_dir: str) -> bool:
    """
    Execute gen_noisy_trees.py and surface the full stderr if it fails.
    Both stdout and stderr get saved to log files in cluster_dir so you can
    cat them after the run.
    """
    cmd = ["python3", gen_script, "--config", config_path]

    # Save the exact command so the user can rerun manually for debugging
    with open(os.path.join(cluster_dir, "gen_noisy_trees.cmd.sh"), 'w') as f:
        f.write("#!/usr/bin/env bash\n")
        f.write(" ".join(cmd) + "\n")

    try:
        result = subprocess.run(
            cmd, capture_output=True, text=True, timeout=300
        )

        # Always persist the logs
        with open(os.path.join(cluster_dir, "gen_noisy_trees.stdout.log"), 'w') as f:
            f.write(result.stdout or "")
        with open(os.path.join(cluster_dir, "gen_noisy_trees.stderr.log"), 'w') as f:
            f.write(result.stderr or "")

        if result.returncode != 0:
            print(f"\n    ✗ gen_noisy_trees.py failed (exit code {result.returncode})")
            print(f"    ✗ Command: {' '.join(cmd)}")
            print(f"    ✗ Full stderr saved to: {cluster_dir}/gen_noisy_trees.stderr.log")
            print(f"    ✗ --- stderr (first 1500 chars) ---")
            stderr_str = result.stderr or "(empty)"
            print("    " + stderr_str[:1500].replace("\n", "\n    "))
            if len(stderr_str) > 1500:
                print(f"    ✗ --- (truncated; {len(stderr_str) - 1500} more chars in log file) ---")
            return False
        return True
    except subprocess.TimeoutExpired:
        print(f"    ✗ gen_noisy_trees.py timed out (>5 min)")
        return False
    except Exception as e:
        print(f"    ✗ Error: {e}")
        return False


# ============================================================================
# Process one base tree
# ============================================================================

def process_single_base_tree(taxonomy_name, taxonomy_idx, base_tree_idx,
                             base_tree_path, output_base_dir, gen_script,
                             perturbation_params=None):
    if perturbation_params is None:
        perturbation_params = PERTURBATION_CONFIG

    print(f"\n  base_{base_tree_idx+1}:", end=" ")

    cluster_dir = os.path.join(output_base_dir, taxonomy_name, f"base_{base_tree_idx+1}")
    os.makedirs(cluster_dir, exist_ok=True)

    seed = generate_seed(taxonomy_idx, base_tree_idx, 0)
    config_path = create_config_yaml(
        base_tree_path=base_tree_path,
        output_dir=cluster_dir,
        random_seed=seed,
        n_perturbed_trees=5,
        perturbation_params=perturbation_params,
    )

    nni = perturbation_params.get("nni_moves", 3)
    sigma = perturbation_params.get("sigma", 0.15)
    bl_mode = perturbation_params.get("length_scaling", "edgewise_lognormal")

    print(f"{nni} NNIs, σ={sigma}, {bl_mode}...", end=" ")

    success = run_gen_noisy_trees(config_path, gen_script, cluster_dir)

    if success:
        trees_dir = os.path.join(cluster_dir, "trees")
        tree_files = list(Path(trees_dir).glob("sim_*.nwk"))
        print(f"✓ ({len(tree_files)} trees)")
        return {"success": True, "n_trees": len(tree_files),
                "seed": seed, "config": perturbation_params}
    else:
        return {"success": False, "n_trees": 0,
                "seed": seed, "config": perturbation_params}


# ============================================================================
# Main
# ============================================================================

def main():
    parser = argparse.ArgumentParser(
        description="Phase 2 (Simplified, PATCHED): full error visibility"
    )
    parser.add_argument("--base-trees-dir",
                        default="/Users/analaurachenowethgalaz/Documents/PrimConsTreeTry3/outputs/phase1_base_trees")
    parser.add_argument("--output-dir",
                        default="/Users/analaurachenowethgalaz/Documents/PrimConsTreeTry3/outputs/phase2_clusters_vertlife")
    parser.add_argument("--gen-script",
                        default="/Users/analaurachenowethgalaz/Documents/PrimConsTreeTry3/scripts/generator_real_data/gen_noisy_trees.py")
    parser.add_argument("--taxonomy", default=None)
    parser.add_argument("--preset", default=None,
                        help=f"Preset: {', '.join(PERTURBATION_PRESETS.keys())}")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--skip-flat-taxonomies", action="store_true",
                        help="Skip taxonomies whose 5 base trees are all topologically identical")
    parser.add_argument("--stop-on-first-error", action="store_true",
                        help="Stop the whole run after the first failed base tree")

    args = parser.parse_args()

    base_trees_dir = Path(args.base_trees_dir)
    output_dir = Path(args.output_dir)
    gen_script = Path(args.gen_script)

    if not base_trees_dir.exists():
        print(f"❌ Base trees directory not found: {base_trees_dir}"); sys.exit(1)
    if not gen_script.exists():
        print(f"❌ gen_noisy_trees.py not found: {gen_script}"); sys.exit(1)

    os.makedirs(output_dir, exist_ok=True)

    perturbation_params = PERTURBATION_CONFIG.copy()
    if args.preset:
        if args.preset not in PERTURBATION_PRESETS:
            print(f"❌ Unknown preset: {args.preset}"); sys.exit(1)
        preset = PERTURBATION_PRESETS[args.preset]
        perturbation_params["nni_moves"] = preset.get("nni_moves", 3)
        perturbation_params["sigma"] = preset.get("sigma", 0.15)
        perturbation_params["length_scaling"] = preset.get("length_scaling", "edgewise_lognormal")
        preset_desc = preset["description"]
    else:
        preset_desc = f"{perturbation_params['nni_moves']} NNIs, σ={perturbation_params['length_scale_params']['sigma']}"

    taxonomies_to_process = [args.taxonomy] if args.taxonomy else TAXONOMIES

    print(f"\n{'='*80}")
    print(f"PHASE 2 (PATCHED): Generate 20 Clusters")
    print(f"{'='*80}")
    print(f"\nPerturbation Strategy: {preset_desc}")
    print(f"Base trees:  {base_trees_dir}")
    print(f"Output:      {output_dir}")
    print(f"Dry run:     {args.dry_run}")

    # SANITY CHECK
    print(f"\n{'─'*80}")
    print(f"Sanity check: topological variation across the 5 base trees per taxonomy")
    print(f"{'─'*80}")
    sanity = {}
    for tax in taxonomies_to_process:
        info = sanity_check_base_trees(base_trees_dir, tax)
        sanity[tax] = info
        if not info.get("checked"):
            print(f"  {tax}: (could not check — {info.get('reason')})")
        else:
            tag = "⚠️  FLAT" if info["all_identical"] else "✓"
            print(f"  {tax}: mean RF={info['mean_pairwise_rf']:.2f}  "
                  f"max RF={info['max_pairwise_rf']:.2f}  {tag}")
    flat = [t for t, v in sanity.items() if v.get("all_identical")]
    if flat:
        print(f"\n  ⚠️  These taxonomies have ZERO topological variation across base trees: {flat}")
        print(f"      Perturbations can't manufacture cluster structure from nothing.")
        if args.skip_flat_taxonomies:
            print(f"      --skip-flat-taxonomies set → these will be skipped.")
            taxonomies_to_process = [t for t in taxonomies_to_process if t not in flat]
        else:
            print(f"      Run with --skip-flat-taxonomies to skip them, or proceed anyway.")

    summary = {"perturbation_strategy": perturbation_params,
               "sanity": sanity, "taxonomies": {}}

    for tax_idx, taxonomy_name in enumerate(TAXONOMIES):
        if taxonomy_name not in taxonomies_to_process:
            continue

        print(f"\n{'─'*80}")
        print(f"Taxonomy: {taxonomy_name}")
        print(f"{'─'*80}")

        tax_base_dir = base_trees_dir / taxonomy_name
        if not tax_base_dir.exists():
            print(f"  ✗ Directory not found: {tax_base_dir}"); continue

        base_tree_files = sorted(tax_base_dir.glob("base_*.nwk"))
        if not base_tree_files:
            print(f"  ✗ No base trees found"); continue
        print(f"  Found {len(base_tree_files)} base trees")

        tax_summary = {}
        any_failed = False
        for base_idx, base_tree_path in enumerate(base_tree_files):
            if args.dry_run:
                print(f"  [DRY RUN] base_{base_idx+1}: would generate 5 similar trees")
                continue
            base_results = process_single_base_tree(
                taxonomy_name=taxonomy_name, taxonomy_idx=tax_idx,
                base_tree_idx=base_idx, base_tree_path=str(base_tree_path),
                output_base_dir=str(output_dir), gen_script=str(gen_script),
                perturbation_params=perturbation_params,
            )
            tax_summary[f"base_{base_idx+1}"] = base_results
            if not base_results["success"]:
                any_failed = True
                if args.stop_on_first_error:
                    print(f"\n  --stop-on-first-error set; stopping.")
                    summary["taxonomies"][taxonomy_name] = tax_summary
                    summary_file = output_dir / "PHASE_2_SUMMARY.json"
                    with open(summary_file, 'w') as f:
                        json.dump(summary, f, indent=2)
                    sys.exit(2)
        summary["taxonomies"][taxonomy_name] = tax_summary

    print(f"\n{'='*80}")
    print(f"PHASE 2 COMPLETE")
    print(f"{'='*80}\n")

    if not args.dry_run:
        summary_file = output_dir / "PHASE_2_SUMMARY.json"
        with open(summary_file, 'w') as f:
            json.dump(summary, f, indent=2)
        print(f"✅ Summary saved to: {summary_file}")
        print(f"\n💡 If anything failed, look at:")
        print(f"   <output>/<taxonomy>/base_N/gen_noisy_trees.stderr.log")
        print(f"   <output>/<taxonomy>/base_N/gen_noisy_trees.cmd.sh   (rerun manually)")


if __name__ == "__main__":
    main()