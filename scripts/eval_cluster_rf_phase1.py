from pathlib import Path
import csv
from itertools import combinations

import ete3
import numpy as np
import matplotlib.pyplot as plt


REPO = Path(__file__).resolve().parents[1]

TREES_DIR = REPO / "scripts" / "generator_real_data" / "output_noisy_trees" / "trees"
GROUPS_CSV = REPO / "outputs" / "cluster_eval" / "data" / "tree_groups.csv"

OUT_MATRIX_CSV = REPO / "outputs" / "cluster_eval" / "rf_matrix.csv"
OUT_PAIRS_CSV = REPO / "outputs" / "cluster_eval" / "rf_pairs.csv"
OUT_HEATMAP = REPO / "outputs" / "cluster_eval" / "plots" / "rf_heatmap_phase1.png"
OUT_BOXPLOT = REPO / "outputs" / "cluster_eval" / "plots" / "rf_boxplot_phase1.png"


def load_grouped_trees():
    rows = []
    with GROUPS_CSV.open("r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            tree_path = TREES_DIR / row["filename"]
            if not tree_path.exists():
                raise FileNotFoundError(f"Missing tree file: {tree_path}")

            t = ete3.Tree(str(tree_path), format=1)
            rows.append({
                "tree_id": int(row["tree_id"]),
                "filename": row["filename"],
                "group": int(row["group"]),
                "tree": t,
            })
    return rows


def normalized_rf(t1, t2):
    rf, max_rf = t1.robinson_foulds(t2, unrooted_trees=True)[:2]
    return rf / max_rf if max_rf else 0.0


def compute_rf_matrix(items):
    n = len(items)
    mat = np.zeros((n, n), dtype=float)

    for i in range(n):
        for j in range(i + 1, n):
            d = normalized_rf(items[i]["tree"], items[j]["tree"])
            mat[i, j] = d
            mat[j, i] = d

    return mat


def save_matrix_csv(items, mat, out_csv):
    headers = [item["filename"] for item in items]
    with out_csv.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["tree"] + headers)
        for i, item in enumerate(items):
            writer.writerow([item["filename"]] + list(mat[i]))


def extract_within_between(items, mat):
    pairs = []
    within = []
    between = []

    for i, j in combinations(range(len(items)), 2):
        d = mat[i, j]
        same_group = items[i]["group"] == items[j]["group"]
        pair_type = "within" if same_group else "between"

        row = {
            "tree_i": items[i]["filename"],
            "tree_j": items[j]["filename"],
            "group_i": items[i]["group"],
            "group_j": items[j]["group"],
            "rf": d,
            "pair_type": pair_type,
        }
        pairs.append(row)

        if same_group:
            within.append(d)
        else:
            between.append(d)

    return pairs, within, between


def save_pairs_csv(pairs, out_csv):
    if not pairs:
        return
    with out_csv.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(pairs[0].keys()))
        writer.writeheader()
        writer.writerows(pairs)


def plot_heatmap(items, mat, out_png):
    labels = [f"{item['tree_id']}" for item in items]

    plt.figure(figsize=(8, 7))
    plt.imshow(mat, interpolation="nearest", aspect="auto")
    plt.colorbar(label="Normalized RF distance")
    plt.xticks(range(len(labels)), labels, rotation=90)
    plt.yticks(range(len(labels)), labels)
    plt.xlabel("Tree index")
    plt.ylabel("Tree index")
    plt.title("RF distance heatmap (Phase 1)")
    plt.tight_layout()
    plt.savefig(out_png, dpi=200)
    plt.close()


def plot_boxplot(within, between, out_png):
    plt.figure(figsize=(6, 5))
    plt.boxplot([within, between], tick_labels=["within", "between"])
    plt.ylabel("Normalized RF distance")
    plt.title("Within vs Between RF distances (Phase 1)")
    plt.tight_layout()
    plt.savefig(out_png, dpi=200)
    plt.close()


def main():
    items = load_grouped_trees()
    print(f"Loaded {len(items)} trees")

    mat = compute_rf_matrix(items)
    save_matrix_csv(items, mat, OUT_MATRIX_CSV)

    pairs, within, between = extract_within_between(items, mat)
    save_pairs_csv(pairs, OUT_PAIRS_CSV)

    plot_heatmap(items, mat, OUT_HEATMAP)
    plot_boxplot(within, between, OUT_BOXPLOT)

    print("Saved matrix:", OUT_MATRIX_CSV)
    print("Saved pairs:", OUT_PAIRS_CSV)
    print("Saved heatmap:", OUT_HEATMAP)
    print("Saved boxplot:", OUT_BOXPLOT)
    print(f"Within pairs: {len(within)}")
    print(f"Between pairs: {len(between)}")
    if within:
        print(f"Mean within RF: {sum(within)/len(within):.6f}")
    if between:
        print(f"Mean between RF: {sum(between)/len(between):.6f}")


if __name__ == "__main__":
    main()