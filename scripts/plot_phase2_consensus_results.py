import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from pathlib import Path

# =========================
# Rutas
# =========================
base_dir = Path("outputs/phase2_clusters_bio_provisional/rf_cluster_eval")
matrix_path = base_dir / "rf_matrix.csv"
pairs_path = base_dir / "rf_pairs.csv"

out_dir = base_dir / "plots_panels"
out_dir.mkdir(parents=True, exist_ok=True)

# =========================
# Cargar datos
# =========================
mat = pd.read_csv(matrix_path, index_col=0)
pairs = pd.read_csv(pairs_path)

# Detectar columnas
pair_col = None
for c in ["relation", "category", "type", "pair_type"]:
    if c in pairs.columns:
        pair_col = c
        break
if pair_col is None:
    raise ValueError(f"No encontré columna within/between en {pairs.columns.tolist()}")

dist_col = None
for c in ["rf", "distance", "normalized_rf", "rf_distance"]:
    if c in pairs.columns:
        dist_col = c
        break
if dist_col is None:
    raise ValueError(f"No encontré columna de distancia en {pairs.columns.tolist()}")

within = pairs[pairs[pair_col] == "within"][dist_col].tolist()
between = pairs[pairs[pair_col] == "between"][dist_col].tolist()

# =========================
# Figura panel
# =========================
fig = plt.figure(figsize=(12, 5.5))
gs = fig.add_gridspec(1, 2, width_ratios=[1.45, 0.8], wspace=0.28)

# -------- Panel (a): heatmap --------
ax1 = fig.add_subplot(gs[0, 0])
im = ax1.imshow(mat.values, aspect="auto", cmap="Blues")

n = len(mat)
labels = [str(i) for i in range(1, n + 1)]

ax1.set_title("(a) RF distance heatmap", fontsize=15)
ax1.set_xlabel("Tree index")
ax1.set_ylabel("Tree index")
ax1.set_xticks(range(n))
ax1.set_xticklabels(labels, rotation=90)
ax1.set_yticks(range(n))
ax1.set_yticklabels(labels)

# Líneas de separación entre tree groups (5 árboles por grupo)
for boundary in [4.5, 9.5, 14.5]:
    ax1.axhline(boundary, color="white", lw=2)
    ax1.axvline(boundary, color="white", lw=2)

cbar = fig.colorbar(im, ax=ax1, fraction=0.046, pad=0.04)
cbar.set_label("Normalized RF distance")

# -------- Panel (b): boxplot --------
ax2 = fig.add_subplot(gs[0, 1])

bp = ax2.boxplot(
    [within, between],
    patch_artist=True,
    labels=["within", "between"],
    widths=0.5
)

colors = ["#9ecae1", "#3182bd"]
for patch, color in zip(bp["boxes"], colors):
    patch.set_facecolor(color)
    patch.set_edgecolor("black")
    patch.set_linewidth(1.2)

for element in ["whiskers", "caps", "medians"]:
    for item in bp[element]:
        item.set_color("black")
        item.set_linewidth(1.2)

ax2.set_title("(b) Within-group vs between-group", fontsize=15)
ax2.set_ylabel("Normalized RF distance")
ax2.grid(axis="y", alpha=0.25)

legend_handles = [
    mpatches.Patch(facecolor="#9ecae1", edgecolor="black", label="within"),
    mpatches.Patch(facecolor="#3182bd", edgecolor="black", label="between"),
]
ax2.legend(handles=legend_handles, loc="upper left", frameon=True)

# -------- Título general --------
fig.suptitle("Phase 2 tree-group validation using normalized RF distance", fontsize=19, y=0.98)

plt.tight_layout(rect=[0, 0, 1, 0.95])
plt.savefig(out_dir / "phase2_rf_heatmap_boxplot_panel.png", dpi=300, bbox_inches="tight")
plt.show()

print(f"Guardado en: {out_dir / 'phase2_rf_heatmap_boxplot_panel.png'}")