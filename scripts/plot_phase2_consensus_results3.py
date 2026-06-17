import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from pathlib import Path

REPO = Path("outputs/phase2_clusters_bio_provisional")

METRICS = {
    "rf": {
        "title": "RF",
        "label": "Normalized RF distance",
        "cmap": "Blues",
        "colors": ("#9ecae1", "#3182bd"),
    },
    "triplet": {
        "title": "Triplet",
        "label": "Triplet distance",
        "cmap": "Greens",
        "colors": ("#a1d99b", "#31a354"),
    },
    "quartet": {
        "title": "Quartet",
        "label": "Quartet distance",
        "cmap": "Oranges",
        "colors": ("#fdd0a2", "#e6550d"),
    },
    "bsd": {
        "title": "BSD",
        "label": "BSD distance",
        "cmap": "Reds",
        "colors": ("#fcbba1", "#cb181d"),
    },
}

fig, axes = plt.subplots(
    nrows=4, ncols=2, figsize=(12, 18),
    gridspec_kw={"width_ratios": [1.45, 0.8]}
)

for row, (metric, cfg) in enumerate(METRICS.items()):
    metric_dir = REPO / f"{metric}_cluster_eval"
    matrix_path = metric_dir / f"{metric}_matrix.csv"
    pairs_path = metric_dir / f"{metric}_pairs.csv"

    mat = pd.read_csv(matrix_path, index_col=0)
    pairs = pd.read_csv(pairs_path)

    ax_heat = axes[row, 0]
    ax_box = axes[row, 1]

    # -------- heatmap --------
    im = ax_heat.imshow(mat.values, aspect="auto", cmap=cfg["cmap"])
    n = len(mat)
    labels = [str(i) for i in range(1, n + 1)]

    ax_heat.set_title(f"({chr(97 + 2*row)}) {cfg['title']} heatmap", fontsize=13)
    ax_heat.set_xlabel("Tree index")
    ax_heat.set_ylabel("Tree index")
    ax_heat.set_xticks(range(n))
    ax_heat.set_xticklabels(labels, rotation=90, fontsize=8)
    ax_heat.set_yticks(range(n))
    ax_heat.set_yticklabels(labels, fontsize=8)

    for boundary in [4.5, 9.5, 14.5]:
        ax_heat.axhline(boundary, color="white", lw=2)
        ax_heat.axvline(boundary, color="white", lw=2)

    cbar = fig.colorbar(im, ax=ax_heat, fraction=0.046, pad=0.04)
    cbar.set_label(cfg["label"])

    # -------- boxplot --------
    pair_col = "pair_type"
    dist_col = metric

    within = pairs[pairs[pair_col] == "within"][dist_col].tolist()
    between = pairs[pairs[pair_col] == "between"][dist_col].tolist()

    bp = ax_box.boxplot(
        [within, between],
        patch_artist=True,
        tick_labels=["within", "between"],
        widths=0.5
    )

    for patch, color in zip(bp["boxes"], cfg["colors"]):
        patch.set_facecolor(color)
        patch.set_edgecolor("black")
        patch.set_linewidth(1.2)

    for element in ["whiskers", "caps", "medians"]:
        for item in bp[element]:
            item.set_color("black")
            item.set_linewidth(1.2)

    ax_box.set_title(f"({chr(98 + 2*row)}) {cfg['title']} within vs between", fontsize=13)
    ax_box.set_ylabel(cfg["label"])
    ax_box.grid(axis="y", alpha=0.25)

    legend_handles = [
        mpatches.Patch(facecolor=cfg["colors"][0], edgecolor="black", label="within"),
        mpatches.Patch(facecolor=cfg["colors"][1], edgecolor="black", label="between"),
    ]
    ax_box.legend(handles=legend_handles, loc="upper left", frameon=True)

fig.suptitle("Phase 2 tree-group validation across multiple distance metrics", fontsize=18, y=0.995)
plt.tight_layout(rect=[0, 0, 1, 0.985])

out_path = REPO / "multi_metric_tree_group_panel.png"
plt.savefig(out_path, dpi=300, bbox_inches="tight")
plt.show()

print(f"Saved figure to: {out_path}")