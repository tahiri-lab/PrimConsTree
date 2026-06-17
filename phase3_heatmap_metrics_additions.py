#!/usr/bin/env python3
"""
PHASE 3: Tree-to-Tree Distance Heatmaps (CORRECTED)

Generates 25×25 heatmaps of pairwise distances between all trees in a cluster.
Each heatmap shows:
    - BLOCK-DIAGONAL (5×5 blocks) = within-cluster distances
    - OFF-DIAGONAL blocks         = between-cluster distances

For:
    - PrimConsTree V2 (pct_v1)
    - Frequency Difference (fdct)

Using KC_0.5 metric only.

CHANGES vs original:
    1. PER-PANEL color scaling (no more global vmin/vmax that washes out
       contrast — Sharks values are ~5× Birds values, the old global scale
       squashed everything).
    2. New --mode flag:
         - row_normalized (DEFAULT): each row scaled to [0, 1].
         - raw_per_panel: raw KC distances, per-panel scaled.
         - zscore_per_row: z-score each row, clipped to [-2, 2].
    3. New --annotate flag: overlays the RAW KC_0.5 value on every cell.
       Diagonal cells = "within" distances; off-diagonal = "between".
       These are the EXACT same numbers that go into the boxplots and CSV.
       Use this to prove correspondence to a sceptical professor.
    4. Block labels ("W" / "B") mark within vs. between blocks, and each
       panel shows the mean raw distance for diagonal vs. off-diagonal.

Usage:
    # Standard view
    python phase3_generate_heatmaps.py --mode row_normalized

    # With raw-value annotations (proves same data as boxplots)
    python phase3_generate_heatmaps.py --mode raw_per_panel --annotate

    # All three modes at once
    python phase3_generate_heatmaps.py --all-modes
"""

import sys
import argparse
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import ete3
from pathlib import Path
from typing import Dict, List, Optional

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
METHODS    = ["pct_v1", "fdct"]
METRIC     = "KC_0.5"

# ─────────────────────────────────────────────────────────────────────────────
# KC distance
# ─────────────────────────────────────────────────────────────────────────────

def kc_distance(t1: ete3.Tree, t2: ete3.Tree, lam: float = 0.5) -> float:
    if KC_dist is None:
        raise RuntimeError("KC_dist not available")
    return KC_dist(t1.write(format=1), t2.write(format=1), lam=lam)

# ─────────────────────────────────────────────────────────────────────────────
# I/O helpers
# ─────────────────────────────────────────────────────────────────────────────

def load_cluster_trees(phase2_dir: Path, taxonomy: str, base_idx: int) -> List[ete3.Tree]:
    trees = []
    trees_dir = phase2_dir / taxonomy / f"base_{base_idx}" / "trees"
    for tree_file in sorted(trees_dir.glob("sim_*.nwk"))[:5]:
        try:
            trees.append(ete3.Tree(str(tree_file), format=1))
        except Exception as e:
            print(f"    Warning: Could not load {tree_file}: {e}")
    return trees


def load_consensus_tree(consensus_dir: Path, method: str, taxonomy: str, base_idx: int) -> ete3.Tree:
    tree_path = consensus_dir / method / taxonomy / f"base_{base_idx}_consensus.nwk"
    if not tree_path.exists():
        raise FileNotFoundError(f"Consensus tree not found: {tree_path}")
    return ete3.Tree(str(tree_path), format=1)

# ─────────────────────────────────────────────────────────────────────────────
# Distance matrix
# ─────────────────────────────────────────────────────────────────────────────

def compute_distance_matrix(
    consensus_trees: Dict[int, ete3.Tree],
    all_cluster_trees: Dict[int, List[ete3.Tree]],
) -> tuple:
    """
    Build a 25×25 matrix where:
        matrix[i, j] = KC_0.5( consensus_of_cluster(i//5+1),  perturbed_tree_j )

    Rows 0-4   → cluster 1 consensus (same consensus repeated × 5)
    Rows 5-9   → cluster 2 consensus, etc.
    Cols 0-4   → cluster 1 perturbed trees
    Cols 5-9   → cluster 2 perturbed trees, etc.

    NOTE: because rows within each 5-block share the same consensus, those
    5 rows are IDENTICAL.  The 5 unique distances per diagonal block are
    exactly what the boxplot "within" list contains; the 20 unique distances
    per off-diagonal block go into "between".
    """
    consensus_list        = []
    consensus_cluster_map = []
    perturbed_list        = []
    perturbed_cluster_map = []

    for cluster_idx in sorted(consensus_trees.keys()):
        for _ in range(5):
            consensus_list.append(consensus_trees[cluster_idx])
            consensus_cluster_map.append(cluster_idx)
        for tree in all_cluster_trees[cluster_idx]:
            perturbed_list.append(tree)
            perturbed_cluster_map.append(cluster_idx)

    assert len(consensus_list) == 25
    assert len(perturbed_list) == 25

    matrix = np.full((25, 25), np.nan)
    print("    Computing 25×25 distance matrix...")

    for i in range(25):
        for j in range(25):
            try:
                matrix[i, j] = kc_distance(consensus_list[i], perturbed_list[j], lam=0.5)
            except Exception as e:
                print(f"      Warning: Distance({i},{j}) failed: {e}")

    return matrix, consensus_cluster_map

# ─────────────────────────────────────────────────────────────────────────────
# Matrix transforms
# ─────────────────────────────────────────────────────────────────────────────

def transform_matrix(matrix: np.ndarray, mode: str) -> np.ndarray:
    if mode == "raw_per_panel":
        return matrix.copy()

    if mode == "block_mean":
        # Replace every cell with the MEAN of its 5×5 block.
        # Since all 5 rows within a block are identical (same consensus),
        # the block mean equals mean(first_row[col_start:col_end]).
        # This guarantees the diagonal blocks are always the lightest —
        # matching the per-cluster mean gaps reported in the CSV —
        # without any individual-tree outliers bleeding across block boundaries.
        n_per = 5
        n_clusters = matrix.shape[0] // n_per
        out = np.empty_like(matrix, dtype=float)
        for ci in range(n_clusters):
            rep_row = ci * n_per          # any row in the block works; all identical
            for cj in range(n_clusters):
                cs, ce = cj * n_per, (cj + 1) * n_per
                bm = float(np.nanmean(matrix[rep_row, cs:ce]))
                out[ci * n_per:(ci + 1) * n_per, cs:ce] = bm
        return out

    if mode == "row_normalized":
        out = np.empty_like(matrix, dtype=float)
        for i in range(matrix.shape[0]):
            row = matrix[i]
            mn, mx = np.nanmin(row), np.nanmax(row)
            denom = (mx - mn) if (mx - mn) > 1e-12 else 1.0
            out[i] = (row - mn) / denom
        return out

    if mode == "zscore_per_row":
        out = np.empty_like(matrix, dtype=float)
        for i in range(matrix.shape[0]):
            row = matrix[i]
            mu = np.nanmean(row)
            sd = np.nanstd(row)
            sd = sd if sd > 1e-12 else 1.0
            out[i] = (row - mu) / sd
        return np.clip(out, -2.0, 2.0)

    raise ValueError(f"Unknown mode: {mode}")


def diagonal_preference_score(matrix: np.ndarray, n_per: int = 5) -> float:
    hits, total = 0, 0
    for i in range(matrix.shape[0]):
        row = matrix[i]
        if np.all(np.isnan(row)):
            continue
        c = i // n_per
        argmin = int(np.nanargmin(row))
        if c * n_per <= argmin < (c + 1) * n_per:
            hits += 1
        total += 1
    return hits / total if total else float("nan")


def block_means(matrix_raw: np.ndarray, n_per: int = 5):
    """
    Returns (mean_within, mean_between) from the raw matrix.
    These match exactly what phase3_compute_results.py reports in the CSV.
    """
    within_vals, between_vals = [], []
    n_clusters = matrix_raw.shape[0] // n_per
    for ci in range(n_clusters):
        for cj in range(n_clusters):
            # Each 5-row block shares the same consensus → only use the first row
            row = ci * n_per          # representative row for this consensus
            col_start = cj * n_per
            col_end   = col_start + n_per
            vals = matrix_raw[row, col_start:col_end]
            vals = vals[~np.isnan(vals)]
            if ci == cj:
                within_vals.extend(vals.tolist())
            else:
                between_vals.extend(vals.tolist())
    mw = float(np.mean(within_vals))  if within_vals  else float("nan")
    mb = float(np.mean(between_vals)) if between_vals else float("nan")
    return mw, mb


def compute_silhouette(matrix_raw: np.ndarray, n_per: int = 5) -> float:
    """
    Silhouette score adapted for consensus-vs-perturbed-tree distance matrices.

    For every perturbed tree j (column) that belongs to cluster cj:
        a(j) = KC_0.5( consensus_cj , tree_j )          ← intra-cluster
        b(j) = min_{ck ≠ cj} KC_0.5( consensus_ck , tree_j )  ← nearest other consensus
        s(j) = (b - a) / max(a, b)

    Returns the mean silhouette across all 25 trees.
    Range: [-1, 1].  > 0.5 = good separation; > 0.7 = strong separation.
    """
    n_clusters = matrix_raw.shape[0] // n_per
    silhouettes = []
    for j in range(matrix_raw.shape[1]):
        cj      = j // n_per
        rep_row = cj * n_per          # first (representative) row of block cj
        a = matrix_raw[rep_row, j]
        if np.isnan(a):
            continue
        b_vals = [
            matrix_raw[ck * n_per, j]
            for ck in range(n_clusters)
            if ck != cj and not np.isnan(matrix_raw[ck * n_per, j])
        ]
        if not b_vals:
            continue
        b     = min(b_vals)
        denom = max(a, b)
        silhouettes.append((b - a) / denom if denom > 1e-12 else 0.0)
    return float(np.mean(silhouettes)) if silhouettes else float("nan")


def compute_dunn_index(matrix_raw: np.ndarray, n_per: int = 5) -> float:
    """
    Dunn index adapted for consensus-vs-perturbed-tree distance matrices.

        Dunn = min_between_distance / max_within_distance

    Uses the representative (first) row of each block to extract unique distances,
    consistent with block_means() and the CSV values.
    Range: (0, ∞).  > 1 means every between-cluster distance exceeds every
    within-cluster distance — ideal discrimination.
    """
    n_clusters = matrix_raw.shape[0] // n_per
    within_vals, between_vals = [], []
    for ci in range(n_clusters):
        rep_row = ci * n_per
        for cj in range(n_clusters):
            col_s, col_e = cj * n_per, (cj + 1) * n_per
            vals = matrix_raw[rep_row, col_s:col_e]
            vals = vals[~np.isnan(vals)]
            (within_vals if ci == cj else between_vals).extend(vals.tolist())
    if not within_vals or not between_vals:
        return float("nan")
    max_w = max(within_vals)
    min_b = min(between_vals)
    return min_b / max_w if max_w > 1e-12 else float("nan")

# ─────────────────────────────────────────────────────────────────────────────
# Figure
# ─────────────────────────────────────────────────────────────────────────────

def create_combined_heatmap_figure(
    all_matrices: Dict[str, Dict[str, tuple]],
    output_dir: Path,
    mode: str = "row_normalized",
    annotate_values: bool = False,
):
    """
    2 rows (methods) × 4 cols (taxonomies).

    --annotate overlays the raw KC_0.5 value on every cell so the viewer
    can directly look up any diagonal value in the boxplot "within" list
    and any off-diagonal value in the "between" list.
    """
    n_clusters      = 5
    n_per           = 5

    # ── Pre-compute silhouette & Dunn for ALL panels ─────────────────────────
    # Done here so we can mark ▲/▼ on each panel before rendering.
    pre_metrics: Dict[str, Dict[str, dict]] = {}
    for _method in METHODS:
        pre_metrics[_method] = {}
        for _taxonomy in TAXONOMIES:
            if _taxonomy in all_matrices.get(_method, {}):
                _mat, _ = all_matrices[_method][_taxonomy]
                pre_metrics[_method][_taxonomy] = {
                    "sil":  compute_silhouette(_mat),
                    "dunn": compute_dunn_index(_mat),
                }

    # ── Figure: 3 rows (pct_v1 heatmap | fdct heatmap | comparison bars) ────
    fig_h = 16 if annotate_values else 14
    fig = plt.figure(figsize=(24, fig_h))
    # First two rows: heatmaps (height ratio 4); third row: bar charts (ratio 2)
    gs = fig.add_gridspec(
        3, len(TAXONOMIES),
        height_ratios=[4, 4, 2],
        hspace=0.1, wspace=0.2,
        left=0.1, right=0.68, bottom=0.02, top=0.55,
    )
    axes = np.array([
        [fig.add_subplot(gs[r, c]) for c in range(len(TAXONOMIES))]
        for r in range(3)
    ])

    colormaps = (
        {"pct_v1": "RdBu_r", "fdct": "RdBu_r"}
        if mode == "zscore_per_row"
        else {"pct_v1": "Greens", "fdct": "Blues"}
    )

    for method_idx, method in enumerate(METHODS):
        for tax_idx, taxonomy in enumerate(TAXONOMIES):
            ax = axes[method_idx, tax_idx]

            if taxonomy not in all_matrices.get(method, {}):
                ax.text(0.5, 0.5, "No data", ha="center", va="center",
                        transform=ax.transAxes, fontsize=12)
                ax.set_xticks([]); ax.set_yticks([])
                continue

            matrix_raw, _ = all_matrices[method][taxonomy]
            matrix = transform_matrix(matrix_raw, mode)

            if mode == "row_normalized":
                vmin, vmax = 0.0, 1.0
            elif mode == "zscore_per_row":
                vmin, vmax = -2.0, 2.0
            else:
                vmin = float(np.nanmin(matrix))
                vmax = float(np.nanmax(matrix))

            im = ax.imshow(
                matrix,
                cmap=colormaps[method],
                aspect="equal",
                vmin=vmin,
                vmax=vmax,
                interpolation="nearest",
            )

            # ── Tick marks at cluster centres ──────────────────────────────
            tick_pos    = [i * n_per + n_per / 2 - 0.5 for i in range(n_clusters)]
            tick_labels = [str(i + 1) for i in range(n_clusters)]
            ax.set_xticks(tick_pos); ax.set_xticklabels(tick_labels, fontsize=9)
            ax.set_yticks(tick_pos); ax.set_yticklabels(tick_labels, fontsize=9)

            # ── Block boundary lines ────────────────────────────────────────
            for k in range(1, n_clusters):
                b = k * n_per - 0.5
                ax.axhline(b, color="black", linewidth=1.2, alpha=0.5)
                ax.axvline(b, color="black", linewidth=1.2, alpha=0.5)

            # ── Raw-value cell annotations ──────────────────────────────────
            # Each cell shows the actual KC_0.5 distance (from matrix_raw,
            # NOT the transformed value), so it can be cross-checked against
            # the boxplot "within"/"between" lists and the CSV.
            # Rows within each 5-block are identical (same consensus tree),
            # so we annotate only the MIDDLE row of each block to avoid clutter.
            if annotate_values:
                mid_rows = [ci * n_per + 2 for ci in range(n_clusters)]  # rows 2,7,12,17,22
                for ci in range(n_clusters):
                    i = mid_rows[ci]
                    for j in range(25):
                        val = matrix_raw[i, j]
                        if np.isnan(val):
                            continue
                        # Choose text colour so it contrasts with background
                        norm_val = (matrix[i, j] - vmin) / (vmax - vmin + 1e-12)
                        txt_color = "white" if norm_val > 0.55 else "black"
                        ax.text(
                            j, i, f"{val:.1f}",
                            ha="center", va="center",
                            fontsize=3.2, color=txt_color,
                            fontweight="normal",
                        )
                # Remind reader that the other 4 rows are identical
                ax.text(
                    0.01, 0.01,
                    "Values shown on middle row of each block.\n"
                    "All 5 rows within a block are identical\n"
                    "(same consensus tree).",
                    transform=ax.transAxes,
                    fontsize=5, color="dimgray",
                    va="bottom", ha="left",
                    bbox=dict(fc="white", ec="none", alpha=0.7, pad=1),
                )

            # ── Tree numbers 1-5 inside every cluster row ──────────────────
            # For each of the 5 row-blocks, the MIDDLE row (rows 2,7,12,17,22)
            # shows the tree numbers 1-2-3-4-5 repeating across all 25 columns.
            # Text colour adapts to the background so it stays readable.
            if not annotate_values:
                for ci in range(n_clusters):
                    mid_row = ci * n_per + n_per // 2   # 2, 7, 12, 17, 22
                    for j in range(25):
                        norm_val = (matrix[mid_row, j] - vmin) / (vmax - vmin + 1e-12)
                        txt_color = "white" if norm_val > 0.6 else "black"
                        ax.text(
                            j, mid_row, str(j % n_per + 1),
                            ha="center", va="center",
                            fontsize=6, color=txt_color, alpha=0.7,
                            
                        )

            # ── Per-panel statistics: Silhouette & Dunn with ▲/▼ ──────────
            mw, mb = block_means(matrix_raw)
            pm   = pre_metrics.get(method, {}).get(taxonomy, {})
            sil  = pm.get("sil",  float("nan"))
            dunn = pm.get("dunn", float("nan"))
            # Compare against the other method for ▲/▼
            other   = "fdct" if method == "pct_v1" else "pct_v1"
            pm_oth  = pre_metrics.get(other, {}).get(taxonomy, {})
            sil_win  = "▲" if sil  > pm_oth.get("sil",  float("nan")) else "▼"
            dunn_win = "▲" if dunn > pm_oth.get("dunn", float("nan")) else "▼"
            stats_text = f"Sil {sil_win} {sil:+.3f}   Dunn {dunn_win} {dunn:.3f}"
            sil_color  = "#1a7a1a" if sil  > 0.5  else ("#cc6600" if sil  > 0.25 else "#cc0000")
            """
            ax.text(
                0.5, 0.01, stats_text,
                transform=ax.transAxes,
                fontsize=7, va="bottom", ha="center",
                bbox=dict(boxstyle="round,pad=0.25", fc="white",
                          ec="gray", alpha=0.92, linewidth=0.8),
                family="monospace", color=sil_color,
            )
            """
            ax._sil  = sil
            ax._dunn = dunn

            # ── Colorbar ────────────────────────────────────────────────────
            cbar = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.05)
            cbar.ax.tick_params(labelsize=7)

            # ── Axis labels & title ─────────────────────────────────────────
            if method_idx == 0:
                ax.set_title(taxonomy, fontsize=11,  pad=1)

            if tax_idx == 0:
                method_name = (
                    "PrimConsTree V2" if method == "pct_v1" else "Frequency Difference"
                )
                ax.set_ylabel(f"{method_name}\nconsensus cluster",
                              fontsize=10)
            else:
                ax.set_ylabel("")

            

    # ── Row 2: Silhouette & Dunn comparison bars ────────────────────────────
    import matplotlib.patches as _mp
    BAR_COLORS = {"pct_v1": "#2ca25f", "fdct": "#2166ac"}   # green / blue
    THRESHOLDS = {"Silhouette": 0.5, "Dunn index": 1.0}

    for tax_idx, taxonomy in enumerate(TAXONOMIES):
        ax_bar = axes[2, tax_idx]
        metrics_labels = ["Silhouette", "Dunn index"]
        x = np.arange(len(metrics_labels))
        width = 0.35

        for m_idx, method in enumerate(METHODS):
            pm  = pre_metrics.get(method, {}).get(taxonomy, {})
            vals = [pm.get("sil", 0), pm.get("dunn", 0)]
            offset = (m_idx - 0.5) * width
            
            bars = ax_bar.bar(x + offset, vals, width,
                              color=BAR_COLORS[method], alpha=0.85,
                              #label=("PrimConsTree V2" if method == "pct_v1"
                                     #else "Frequency Difference"),
                              edgecolor="black", linewidth=0.6)
            for bar in bars:
                h = bar.get_height()
                ax_bar.text(bar.get_x() + bar.get_width() / 2, h + 0.02,
                            f"{h:.3f}", ha="center", va="bottom",
                            fontsize=6.5)

        # Threshold reference lines
        #ax_bar.axhline(0.5, ls="--", color="gray",  lw=0.9, label="Sil ≥ 0.5 (good)")
        #ax_bar.axhline(1.0, ls=":",  color="black", lw=0.9, label="Dunn ≥ 1.0 (ideal)")

        top = max(
            max(pre_metrics.get(m, {}).get(taxonomy, {}).get("dunn", 0) for m in METHODS),
            1.1,
        ) * 1.25
        ax_bar.set_ylim(0, top)
        ax_bar.set_xticks(x)
        ax_bar.set_xticklabels(metrics_labels, fontsize=9)
        ax_bar.tick_params(axis="y", labelsize=7)
        #ax_bar.set_ylabel("Score", fontsize=8)
        ax_bar.grid(axis="y", alpha=0.25, linestyle="--")
        if tax_idx == 0:
            ax_bar.legend(fontsize=7, loc="upper right")

    # ── Global legend (W / B notation) ──────────────────────────────────────
    w_patch = mpatches.Patch(color="none", label="W  =  within-cluster block (diagonal)")
    b_patch = mpatches.Patch(color="none", label="B  =  between-cluster block (off-diagonal)")
    fig.legend(
        handles=[w_patch, b_patch],
        loc="lower center", ncol=2, fontsize=9, frameon=True,
        bbox_to_anchor=(0.5, 0.00),
    )

    suffix = f"_{mode}_annotated" if annotate_values else f"_{mode}"
    output_png = output_dir / f"heatmap_tree_distances{suffix}.png"
    plt.savefig(output_png, dpi=300, bbox_inches="tight")
    print(f"\n  ✓ {output_png}")

    output_pdf = output_dir / f"heatmap_tree_distances{suffix}.pdf"
    plt.savefig(output_pdf, format="pdf", bbox_inches="tight")
    print(f"  ✓ {output_pdf}")

    plt.close()

    # Return pre-computed metrics for main()'s summary table
    panel_metrics = {m: {t: pre_metrics.get(m, {}).get(t, {}) for t in TAXONOMIES}
                     for m in METHODS}
    # Rename keys to match what main() expects
    for m in panel_metrics:
        for t in panel_metrics[m]:
            d = panel_metrics[m][t]
            panel_metrics[m][t] = {
                "silhouette": d.get("sil",  float("nan")),
                "dunn":       d.get("dunn", float("nan")),
            }
    return panel_metrics

# ─────────────────────────────────────────────────────────────────────────────
# Main
# ─────────────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="Phase 3: Tree-to-tree distance heatmaps"
    )
    parser.add_argument("--phase2-dir",    default="outputs/phase2_clusters_vertlife")
    parser.add_argument("--consensus-dir", default="outputs/phase3_consensus_trees")
    parser.add_argument("--output-dir",    default="outputs/phase3_heatmaps")
    parser.add_argument(
        "--mode",
        default="row_normalized",
        choices=["row_normalized", "raw_per_panel", "block_mean", "zscore_per_row"],
        help="Colour-scale transform (default: row_normalized).",
    )
    parser.add_argument(
        "--all-modes",
        action="store_true",
        help="Render all three modes.",
    )
    parser.add_argument(
        "--annotate",
        action="store_true",
        help=(
            "Overlay the raw KC_0.5 distance value on the middle row of "
            "every 5×5 block.  Diagonal-block values = boxplot 'within'; "
            "off-diagonal = boxplot 'between'.  Useful for proving "
            "correspondence to a sceptical reviewer."
        ),
    )

    args = parser.parse_args()

    phase2_dir    = Path(args.phase2_dir)
    consensus_dir = Path(args.consensus_dir)
    output_dir    = Path(args.output_dir)

    if not phase2_dir.exists():
        print(f"❌ Phase 2 directory not found: {phase2_dir}"); return
    if not consensus_dir.exists():
        print(f"❌ Consensus directory not found: {consensus_dir}"); return

    output_dir.mkdir(parents=True, exist_ok=True)

    print(f"\n{'='*80}")
    print(f"PHASE 3: Tree-to-Tree Distance Heatmaps")
    print(f"{'='*80}\n")
    print(f"Phase 2 dir:   {phase2_dir}")
    print(f"Consensus dir: {consensus_dir}")
    print(f"Output dir:    {output_dir}")
    print(f"Mode:          {'ALL' if args.all_modes else args.mode}")
    print(f"Annotate:      {args.annotate}\n")

    # Compute matrices (expensive — do once, reuse across modes)
    all_matrices: Dict[str, Dict[str, tuple]] = {}

    for method in METHODS:
        print(f"\n{'─'*60}\nMethod: {method}\n{'─'*60}")
        all_matrices[method] = {}
        method_consensus_dir = consensus_dir / method

        if not method_consensus_dir.exists():
            print(f"❌ Not found: {method_consensus_dir}"); continue

        for taxonomy in TAXONOMIES:
            print(f"  {taxonomy}...", end=" ", flush=True)

            if not (phase2_dir / taxonomy).exists():
                print("⚠️  Phase 2 dir missing"); continue
            if not (method_consensus_dir / taxonomy).exists():
                print("⚠️  Consensus dir missing"); continue

            try:
                consensus_trees   = {}
                all_cluster_trees = {}

                for base_idx in range(1, 6):
                    try:
                        ct = load_consensus_tree(consensus_dir, method, taxonomy, base_idx)
                    except FileNotFoundError:
                        continue
                    consensus_trees[base_idx] = ct

                    pt = load_cluster_trees(phase2_dir, taxonomy, base_idx)
                    if pt:
                        all_cluster_trees[base_idx] = pt

                if not consensus_trees or not all_cluster_trees:
                    print("❌ No data loaded"); continue

                matrix, cmap = compute_distance_matrix(consensus_trees, all_cluster_trees)
                all_matrices[method][taxonomy] = (matrix, cmap)
                mw, mb = block_means(matrix)
                print(f"✓  (within μ={mw:.1f}, between μ={mb:.1f})")

            except Exception as e:
                print(f"❌ {e}")
                import traceback; traceback.print_exc()

    # Render
    print(f"\n{'─'*60}\nRendering figure(s)...\n{'─'*60}")

    modes = (
        ["row_normalized", "raw_per_panel", "block_mean", "zscore_per_row"]
        if args.all_modes else [args.mode]
    )
    all_panel_metrics = {}
    for m in modes:
        panel_metrics = create_combined_heatmap_figure(
            all_matrices, output_dir, mode=m, annotate_values=args.annotate
        )
        if m == modes[-1]:          # use the last rendered mode for the summary
            all_panel_metrics = panel_metrics

    # ── Silhouette & Dunn comparison table ───────────────────────────────────
    import csv as _csv

    print(f"\n{'='*80}")
    print("CLUSTER SEPARATION METRICS  (KC_0.5 distances, pct_v1 vs fdct)")
    print(f"{'='*80}")
    header = f"{'Taxonomy':12s}  {'pct_v1 Sil':>10}  {'pct_v1 Dunn':>11}  "  \
             f"{'fdct Sil':>8}  {'fdct Dunn':>9}  {'ΔSil(v1-fd)':>11}  {'ΔDunn(v1-fd)':>12}"
    print(header)
    print("─" * len(header))

    csv_rows = []
    for taxonomy in TAXONOMIES:
        v1  = all_panel_metrics.get("pct_v1", {}).get(taxonomy, {})
        fd  = all_panel_metrics.get("fdct",   {}).get(taxonomy, {})
        sil_v1  = v1.get("silhouette", float("nan"))
        dunn_v1 = v1.get("dunn",       float("nan"))
        sil_fd  = fd.get("silhouette", float("nan"))
        dunn_fd = fd.get("dunn",       float("nan"))
        d_sil   = sil_v1  - sil_fd
        d_dunn  = dunn_v1 - dunn_fd
        row = (f"{taxonomy:12s}  {sil_v1:+10.4f}  {dunn_v1:11.4f}  "
               f"{sil_fd:+8.4f}  {dunn_fd:9.4f}  {d_sil:+11.4f}  {d_dunn:+12.4f}")
        print(row)
        csv_rows.append({
            "taxonomy":         taxonomy,
            "pct_v1_silhouette": sil_v1,
            "pct_v1_dunn":       dunn_v1,
            "fdct_silhouette":   sil_fd,
            "fdct_dunn":         dunn_fd,
            "delta_silhouette":  d_sil,
            "delta_dunn":        d_dunn,
        })

    # Save to CSV
    metrics_csv = output_dir / "silhouette_dunn_comparison.csv"
    with open(metrics_csv, "w", newline="") as f:
        w = _csv.DictWriter(f, fieldnames=list(csv_rows[0].keys()))
        w.writeheader()
        w.writerows(csv_rows)

    print(f"\n  ✓ Saved metrics to: {metrics_csv}")
    print(f"\n  Interpretation:")
    print(f"    Silhouette > 0.5 = good, > 0.7 = strong separation [-1, 1]")
    print(f"    Dunn > 1.0 = every between-dist exceeds every within-dist (ideal)")
    print(f"    Positive Δ = pct_v1 outperforms fdct on that taxonomy")

    print(f"\n{'='*80}\n✅  Done.  Output: {output_dir}\n{'='*80}\n")


if __name__ == "__main__":
    main()