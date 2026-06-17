import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# ── article style ────────────────────────────────────────────────────────────
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Liberation Sans"],
    "mathtext.fontset": "cm",
    "font.size": 7,
    "axes.titlesize": 13,
    "axes.labelsize": 12,
    "xtick.labelsize": 11,
    "ytick.labelsize": 11,
    "legend.fontsize": 11,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "axes.edgecolor": "black",
    "axes.linewidth": 0.8,
    "xtick.color": "black",
    "ytick.color": "black",
})

csv_path = Path("outputs/phase2_clusters_bio_provisional/consensus_eval/phase2_consensus_results.csv")
out_dir  = Path("outputs/phase2_clusters_bio_provisional/consensus_eval/plots_panels")
out_dir.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(csv_path)

method_labels = {
    "pct_v0": "PCT V2",
    "maj":    "Ext. maj.\nrule",
    "fdct":   "Freq.\ndifference",
    "pct_v1": "PCT V1",
}
method_order = ["pct_v0", "maj", "fdct", "pct_v1"]
box_colors   = ["tab:blue", "tab:orange", "tab:green", "tab:red"]
labels       = [method_labels[m] for m in method_order]

# ── collect data per method ───────────────────────────────────────────────────
within_data  = []
between_data = []
gap_data     = []
kc05_data    = []   # ← NEW  panel (d)

for method in method_order:
    sub = df[df["method"] == method].sort_values("group")
    within_data.append(sub["mean_within_rf"].tolist())
    between_data.append(sub["mean_between_rf"].tolist())
    gap_data.append(sub["gap_between_minus_within"].tolist())
    kc05_data.append(sub["kc05_to_gt"].tolist())   # ← NEW

# ── 4-panel figure ────────────────────────────────────────────────────────────
fig, axes = plt.subplots(1, 4, figsize=(15.0, 3.1))   # wider to fit 4 panels

panel_cfg = [
    ("(a) Within-group RF",   within_data,  "Mean normalized RF distance"),
    ("(b) Between-group RF",  between_data, "Mean normalized RF distance"),
    ("(c) Separation gap",    gap_data,     "Between − within RF distance"),
    ("(d) KC(λ=0.5) to GT",  kc05_data,    "KC distance (λ=0.5) to ground truth"),  # ← NEW
]

for ax, (title, data, ylabel) in zip(axes, panel_cfg):
    bp = ax.boxplot(
        data,
        patch_artist=True,
        widths=0.48,
        medianprops=dict(color="black", linewidth=1.0),
        whiskerprops=dict(color="black", linewidth=0.8),
        capprops=dict(color="black", linewidth=0.8),
        boxprops=dict(color="black", linewidth=0.8),
        flierprops=dict(
            marker="o",
            markerfacecolor="white",
            markeredgecolor="black",
            markeredgewidth=0.7,
            markersize=3.8,
            linestyle="none",
        ),
    )
    for patch, color in zip(bp["boxes"], box_colors):
        patch.set_facecolor(color)
        patch.set_alpha(0.78)

    ax.set_title(title, pad=4)
    ax.set_ylabel(ylabel)
    ax.set_xticks(range(1, len(labels) + 1))
    ax.set_xticklabels(labels, rotation=0)
    ax.spines["top"].set_visible(True)
    ax.spines["right"].set_visible(True)
    ax.grid(False)
    ax.margins(y=0.05)

    # ── panel (d): annotate FDCT with explanation note ────────────────────────
    if "KC" in title:
        # FDCT is index 2 (zero-based) in method_order
        fdct_vals = kc05_data[2]
        fdct_max  = max(fdct_vals)
        """
        ax.annotate(
            "FDCT: branch\nlengths fixed = 1",
            xy=(3, fdct_max),           # box position for fdct (1-indexed = 3)
            xytext=(2.3, fdct_max * 0.85),
            fontsize=5.5,
            color="dimgray",
            arrowprops=dict(arrowstyle="->", color="dimgray", lw=0.7),
        )
        """

plt.tight_layout(w_pad=1.4, pad=0.6)

pdf_path = out_dir / "phase2_methods_four_panel_article_style.pdf"
png_path = out_dir / "phase2_methods_four_panel_article_style.png"

plt.savefig(pdf_path, bbox_inches="tight")
plt.savefig(png_path, dpi=500, bbox_inches="tight")
plt.close()

print(f"Saved PDF: {pdf_path}")
print(f"Saved PNG: {png_path}")

# ── quick console summary ─────────────────────────────────────────────────────
print("\nKC(λ=0.5) to GT — mean across groups:")
for method in method_order:
    sub  = df[df["method"] == method]
    mean = sub["kc05_to_gt"].mean()
    print(f"  {method_labels[method].replace(chr(10), ' '):20s}  {mean:.4f}")