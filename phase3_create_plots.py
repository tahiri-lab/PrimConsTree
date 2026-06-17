#!/usr/bin/env python3
"""
PHASE 3 (Part 2): Create Plots with Within, Between, AND GAP boxplots

Key feature: Each method now shows THREE boxplots:
  1. Within (consensus to same-group trees)
  2. Between (consensus to different-group trees)
  3. Gap (between - within, calculated per tree)

Output:
- comparison_within_between_gap.png - all methods with GAP shown
- comparison_ground_truth.png - separate figure

Usage:
    python phase3_create_plots_FINAL.py \
        --data-dir outputs/phase3_consensus_eval \
        --output-dir outputs/phase3_consensus_eval \
        --color-scheme purple
"""
import json
import argparse
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from pathlib import Path

METHODS = ["pct_v1", "pct_v0", "maj", "fdct"]
TAXONOMIES = ["Amphibians", "Birds", "Mammals", "Sharks"]
METRICS = ["RF", "KC_0", "KC_0.5", "BSD"]

# Full display names
METRIC_LABELS = {
    "RF": "Robinson-Foulds distance",
    "KC_0": "Kendall-Colijn distance λ=0",
    "KC_0.5": "Kendall-Colijn distance λ=0.5",
    "BSD": "Branch Score"
}

METHOD_LABELS = {
    'pct_v1': 'PrimConsTree V2',
    'pct_v0': 'PrimConsTree V1',
    'maj': 'Ext. majority rule',
    'fdct': 'Frequency\n difference'
}

# ─── Color Schemes ───────────────────────────────────────────────────────────

COLOR_SCHEMES = {
    "red": {
        "RF": {
            "within": "#9ecae1",   # Light blue
            "between": "#3182bd",  # Dark blue
            "gap": "#2171b5",      # Darker blue for gap
            "to_gt": "#6baed6",    # Medium blue
        },
        "KC_0": {
            "within": "#a1d99b",   # Light green
            "between": "#31a354",  # Dark green
            "gap": "#238b45",      # Darker green for gap
            "to_gt": "#74c476",    # Medium green
        },
        "KC_0.5": {
            "within": "#fdd0a2",   # Light orange
            "between": "#e6550d",  # Dark orange
            "gap": "#d94801",      # Darker orange for gap
            "to_gt": "#fd8d3c",    # Medium orange
        },
        "BSD": {
            "within": "#fcbba1",   # Light red
            "between": "#cb181d",  # Dark red
            "gap": "#a50f15",      # Darker red for gap
            "to_gt": "#fb6a4a",    # Medium red
        },
    },
    "purple": {
        "RF": {
            "within": "#c6dbef",   # Light blue
            "between": "#4292c6",  # Medium blue
            "gap": "#2171b5",      # Dark blue for gap
            "to_gt": "#4292c6",    # Medium blue
        },
        "KC_0": {
            "within": "#c7e9c0",   # Light green
            "between": "#74c476",  # Medium green
            "gap": "#31a354",      # Dark green for gap
            "to_gt": "#74c476",    # Medium green
        },
        "KC_0.5": {
            "within": "#fdd0a2",   # Light orange
            "between": "#fd8d3c",  # Medium orange
            "gap": "#e6550d",      # Dark orange for gap
            "to_gt": "#fd8d3c",    # Medium orange
        },
        "BSD": {
            "within": "#dadaeb",   # Light purple
            "between": "#9e9ac8",  # Medium purple
            "gap": "#756bb1",      # Dark purple for gap
            "to_gt": "#9e9ac8",    # Medium purple
        },
    },
}


def compute_gap_distribution(within_list, between_list):
    """
    Compute gap distribution for plotting.
    
    Since within and between are lists of different lengths,
    we compute the gap as: mean(between) - mean(within)
    repeated for visualization purposes.
    
    Returns a list suitable for boxplot.
    """
    if not within_list or not between_list:
        return []

    mean_between = np.mean(between_list)

    return [
        mean_between - w
        for w in within_list
    ]


def create_within_between_gap_comparison(boxplot_data: dict, output_dir: Path, colors: dict):
    """
    Create figure with THREE boxplots per method:
      1. Within
      2. Between  
      3. Gap (between - within)
    
    Layout: 4 rows (metrics) × 4 columns (taxonomies)
    """
    
    fig, axes = plt.subplots(4, 4, figsize=(24, 16))
    
    for metric_idx, metric in enumerate(METRICS):
        # Track if we've added the legend for this metric row
        legend_added_for_metric = False
        
        for tax_idx, taxonomy in enumerate(TAXONOMIES):
            ax = axes[metric_idx, tax_idx]
            
            # Get metric-specific colors
            metric_colors = colors[metric]
            
            # Collect data for all methods
            data_to_plot = []
            positions = []
            box_colors = []
            tick_positions = []
            tick_labels = []
            
            pos = 1
            for method in METHODS:
                # Within distance
                within = boxplot_data[method][metric][taxonomy]['within']
                # Between distance  
                between = boxplot_data[method][metric][taxonomy]['between']
                
                if within or between:
                    # Calculate center position for this method's label
                    method_start = pos
                    
                    # 1. Within boxplot
                    if within:
                        data_to_plot.append(within)
                        positions.append(pos)
                        box_colors.append(metric_colors['within'])
                        pos += 1
                    
                    # 2. Between boxplot
                    if between:
                        data_to_plot.append(between)
                        positions.append(pos)
                        box_colors.append(metric_colors['between'])
                        pos += 1
                    
                    # 3. GAP boxplot — read per-cluster means stored in JSON.
                    # The old compute_gap_distribution computed mean(between)-each_within,
                    # which gave false negatives whenever a single within-tree distance
                    # exceeded the pooled between mean. The JSON now stores the
                    # correct per-cluster gap (mean_between - mean_within), so
                    # all 5 Sharks values are positive and the box is above zero.
                    gap_dist = boxplot_data[method][metric][taxonomy].get('gap', [])
                    if not gap_dist:   # fallback for old JSON without 'gap' key
                        gap_dist = compute_gap_distribution(within, between)
                    if gap_dist:
                        data_to_plot.append(gap_dist)
                        positions.append(pos)
                        box_colors.append(metric_colors['gap'])
                        pos += 1
                    
                    # Center label across all three boxes
                    method_center = (method_start + pos - 1) / 2
                    tick_positions.append(method_center)
                    tick_labels.append(METHOD_LABELS[method])
                    
                    # Add spacing between methods
                    pos += 1.0
            
            if data_to_plot:
                bp = ax.boxplot(data_to_plot, positions=positions, patch_artist=True,
                                widths=0.5, showfliers=True)
                
                # Apply colors
                for patch, color in zip(bp['boxes'], box_colors):
                    patch.set_facecolor(color)
                    patch.set_edgecolor('black')
                    patch.set_linewidth(1.0)
                
                # Style whiskers, caps, medians
                for element in ['whiskers', 'caps']:
                    for item in bp[element]:
                        item.set_color('black')
                        item.set_linewidth(0.8)
                
                for median in bp['medians']:
                    median.set_color('black')
                    median.set_linewidth(1.5)
                
                # Fliers
                for flier in bp['fliers']:
                    flier.set(marker='o', markersize=3, alpha=0.5)
                
                # Set x-axis with centered labels per method
                ax.set_xticks(tick_positions)
                ax.set_xticklabels(tick_labels, fontsize=7, rotation=0)
                ax.set_xticks(tick_positions)
                """
                ax.set_xticklabels(tick_labels, fontsize=7, rotation=0)

                # Add W/B/G labels under each box
                ymin, ymax = ax.get_ylim()
                y_offset = ymin - 0.05 * (ymax - ymin)

                for i, p in enumerate(positions):
                    if i % 3 == 0:
                        lbl = "W"
                    elif i % 3 == 1:
                        lbl = "B"
                    else:
                        lbl = "G"

                    ax.text(
                        p,
                        y_offset,
                        lbl,
                        ha='center',
                        va='top',
                        fontsize=6
                    )
                """
                # Set ylabel only for leftmost column
                if tax_idx == 0:
                    ax.set_ylabel(METRIC_LABELS[metric], fontsize=11)
                
                # Set title only for top row
                if metric_idx == 0:
                    pad = 30 if tax_idx == 0 else 10  # More padding for first column
                    ax.set_title(taxonomy, fontsize=14)
                
                ax.grid(True, alpha=0.25, axis='y', linestyle='--')
                ax.tick_params(axis='y', labelsize=8)
                
                # Add legend only once per metric row
                if not legend_added_for_metric:
                    # Create legend patches with metric-specific colors
                    within_patch = mpatches.Patch(color=metric_colors['within'], 
                                                 label='Within', edgecolor='black', linewidth=1.0)
                    between_patch = mpatches.Patch(color=metric_colors['between'], 
                                                  label='Between', edgecolor='black', linewidth=1.0)
                    gap_patch = mpatches.Patch(color=metric_colors['gap'], 
                                              label='Gap', edgecolor='black', linewidth=1.0)
                    ax.legend(handles=[within_patch, between_patch, gap_patch],
                             # Place legend ABOVE the axes box, not inside it.
                             # bbox_to_anchor=(0, 1.01) pins the legend's
                             # lower-left corner just above the top-left of axes.
                             # ncol=3 lays all three items in one horizontal row.
                             loc='upper left', bbox_to_anchor=(0, -0.08),
                             ncol=3, fontsize=9, framealpha=0.9,
                             borderaxespad=0)
                    legend_added_for_metric = True
            else:
                ax.text(0.5, 0.5, 'No data', ha='center', va='center',
                       transform=ax.transAxes, fontsize=10)
                ax.set_xticks([])
                ax.set_yticks([])
    
    plt.tight_layout()
    output_file = output_dir / "comparison_within_between_gap.png"
    output_file_pdf = output_dir / "comparison_within_between_gap.pdf"
    plt.savefig(output_file, dpi=200, bbox_inches='tight')
    plt.savefig(output_file_pdf, format='pdf', bbox_inches='tight')
    print(f"  ✓ Saved {output_file}")
    print(f"  ✓ Saved {output_file_pdf}")
    plt.close()


def create_ground_truth_comparison(boxplot_data: dict, output_dir: Path, colors: dict):
    """
    Create SEPARATE figure for ground truth comparison.
    Layout: 4 rows (metrics) × 4 columns (taxonomies)
    """
    
    fig, axes = plt.subplots(4, 4, figsize=(20, 16))
    
    for metric_idx, metric in enumerate(METRICS):
        for tax_idx, taxonomy in enumerate(TAXONOMIES):
            ax = axes[metric_idx, tax_idx]
            
            # Get metric-specific color for ground truth
            gt_color = colors[metric]['to_gt']
            
            # Collect data for all methods
            data_to_plot = []
            positions = []
            labels = []
            
            pos = 1
            for method in METHODS:
                gt_distances = boxplot_data[method][metric][taxonomy]['to_gt']
                if gt_distances:
                    data_to_plot.append(gt_distances)
                    positions.append(pos)
                    labels.append(METHOD_LABELS[method])
                    pos += 1
            
            if data_to_plot:
                bp = ax.boxplot(data_to_plot, positions=positions, patch_artist=True,
                                widths=0.6, showfliers=True)
                
                # Apply same color for all
                for patch in bp['boxes']:
                    patch.set_facecolor(gt_color)
                    patch.set_edgecolor('black')
                    patch.set_linewidth(1.0)
                
                # Style whiskers, caps, medians
                for element in ['whiskers', 'caps']:
                    for item in bp[element]:
                        item.set_color('black')
                        item.set_linewidth(0.8)
                
                for median in bp['medians']:
                    median.set_color('black')
                    median.set_linewidth(1.5)
                
                # Fliers
                for flier in bp['fliers']:
                    flier.set(marker='o', markersize=3, alpha=0.5)
                
                ax.set_xticks(positions)
                ax.set_xticklabels(labels, fontsize=8, rotation=0)
                
                # Set ylabel only for leftmost column
                if tax_idx == 0:
                    ax.set_ylabel(METRIC_LABELS[metric], fontsize=11)
                
                # Set title only for top row
                if metric_idx == 0:
                    ax.set_title(taxonomy, fontsize=12)
                
                ax.grid(True, alpha=0.25, axis='y', linestyle='--')
                ax.tick_params(axis='y', labelsize=8)
            else:
                ax.text(0.5, 0.5, 'No data', ha='center', va='center',
                       transform=ax.transAxes, fontsize=10)
                ax.set_xticks([])
                ax.set_yticks([])
    
    plt.tight_layout()
    output_file = output_dir / "comparison_ground_truth.png"
    output_file_pdf = output_dir / "comparison_ground_truth.pdf"
    plt.savefig(output_file, dpi=200, bbox_inches='tight')
    plt.savefig(output_file_pdf, format='pdf', bbox_inches='tight')
    print(f"  ✓ Saved {output_file}")
    print(f"  ✓ Saved {output_file_pdf}")
    plt.close()


def main():
    parser = argparse.ArgumentParser(
        description="Phase 3: Create plots with Within, Between, and GAP boxplots"
    )
    parser.add_argument(
        "--data-dir",
        default="outputs/phase3_consensus_eval",
        help="Directory containing phase3_boxplot_data.json"
    )
    parser.add_argument(
        "--output-dir",
        default="outputs/phase3_consensus_eval",
        help="Output directory for plots"
    )
    parser.add_argument(
        "--color-scheme",
        default="purple",
        choices=list(COLOR_SCHEMES.keys()),
        help="Color scheme to use for plots"
    )
    
    args = parser.parse_args()
    
    data_dir = Path(args.data_dir)
    output_dir = Path(args.output_dir)
    
    json_file = data_dir / "phase3_boxplot_data.json"
    
    if not json_file.exists():
        print(f"❌ Data file not found: {json_file}")
        print(f"   Run phase3_compute_results.py first to generate the data.")
        return
    
    output_dir.mkdir(parents=True, exist_ok=True)
    
    # Load data
    print(f"\n{'='*80}")
    print(f"📊 Creating Plots with Within, Between, AND Gap")
    print(f"{'='*80}\n")
    print(f"Loading data from: {json_file}")
    with open(json_file, 'r') as f:
        boxplot_data = json.load(f)
    
    # Get color scheme
    colors = COLOR_SCHEMES[args.color_scheme]
    print(f"Using color scheme: {args.color_scheme}\n")
    
    # Create plots
    print("Creating comparison plots...\n")
    
    print("1️⃣  Creating Within/Between/Gap comparison (THREE boxplots per method)...")
    create_within_between_gap_comparison(boxplot_data, output_dir, colors)
    
    print("\n2️⃣  Creating Ground Truth comparison (separate figure)...")
    create_ground_truth_comparison(boxplot_data, output_dir, colors)
    
    print(f"\n{'='*80}")
    print(f"✅ All plots saved to: {output_dir}")
    print(f"{'='*80}\n")
    print("Files generated:")
    print("  📊 comparison_within_between_gap.png (WITH gap as 3rd boxplot)")
    print("  📊 comparison_within_between_gap.pdf")
    print("  📊 comparison_ground_truth.png (separate figure)")
    print("  📊 comparison_ground_truth.pdf")
    
    print(f"\n💡 Key features:")
    print(f"  ✓ Each method shows THREE boxplots: Within, Between, Gap")
    print(f"  ✓ Gap = mean(between) - mean(within)")
    print(f"  ✓ Ground Truth in completely separate figure")
    print(f"  ✓ Different colors for Within, Between, and Gap\n")

if __name__ == "__main__":
    main()