from pathlib import Path
import csv
from itertools import combinations

import ete3
import numpy as np
import matplotlib.pyplot as plt


REPO = Path(__file__).resolve().parents[1]

# Phase 2 paths
TREES_DIR = REPO / "outputs" / "phase2_clusters" / "trees"
GROUPS_CSV = REPO / "outputs" / "phase2_clusters" / "metadata" / "tree_groups.csv"

OUT_DIR = REPO / "outputs" / "phase2_clusters" / "cluster_eval"
OUT_MATRIX_CSV = OUT_DIR / "rf_matrix.csv"
OUT_PAIRS_CSV = OUT_DIR / "rf_pairs.csv"
OUT_HEATMAP = OUT_DIR / "plots" / "rf_heatmap.png"
OUT_BOXPLOT = OUT_DIR / "plots" / "rf_boxplot.png"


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


def normalized_rf(t1: ete3.Tree, t2: ete3.Tree) -> float:
    rf, max_rf = t1.robinson_foulds(t2, unrooted_trees=True)[:2]
    if max_rf == 0:
        print("WARNING: max_rf == 0")
        print("t1:", t1.write(format=9))
        print("t2:", t2.write(format=9))
        return float("nan")
    return rf / max_rf


def compute_rf_matrix(items):
    n = len(items)
    mat = np.zeros((n, n), dtype=float)

    for i in range(n):
        for j in range(i + 1, n):
            d = normalized_rf(items[i]["tree"], items[j]["tree"])
            mat[i, j] = d
            mat[j, i] = d

    return mat


def save_matrix_csv(items, mat):
    headers = [item["filename"] for item in items]

    with OUT_MATRIX_CSV.open("w", newline="", encoding="utf-8") as f:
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


def save_pairs_csv(pairs):
    with OUT_PAIRS_CSV.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=["tree_i", "tree_j", "group_i", "group_j", "rf", "pair_type"]
        )
        writer.writeheader()
        writer.writerows(pairs)


def plot_heatmap(items, mat):
    labels = [f"{item['tree_id']}" for item in items]

    plt.figure(figsize=(8, 7))
    plt.imshow(mat, interpolation="nearest", aspect="auto")
    plt.colorbar(label="Normalized RF distance")

    plt.xticks(range(len(labels)), labels, rotation=90)
    plt.yticks(range(len(labels)), labels)

    plt.xlabel("Tree index")
    plt.ylabel("Tree index")
    plt.title("RF distance heatmap (Phase 2)")

    plt.tight_layout()
    plt.savefig(OUT_HEATMAP, dpi=200)
    plt.close()


def plot_boxplot(within, between):
    plt.figure(figsize=(6, 5))
    plt.boxplot([within, between], labels=["within", "between"])

    plt.ylabel("Normalized RF distance")
    plt.title("Within vs Between RF distances (Phase 2)")

    plt.tight_layout()
    plt.savefig(OUT_BOXPLOT, dpi=200)
    plt.close()


def main():
    # create dirs
    (OUT_DIR / "plots").mkdir(parents=True, exist_ok=True)

    items = load_grouped_trees()
    print(f"Loaded {len(items)} trees")

    mat = compute_rf_matrix(items)
    save_matrix_csv(items, mat)

    pairs, within, between = extract_within_between(items, mat)
    save_pairs_csv(pairs)

    plot_heatmap(items, mat)
    plot_boxplot(within, between)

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