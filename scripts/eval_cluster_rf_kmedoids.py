from pathlib import Path
from itertools import combinations
import csv
import os

import ete3
import matplotlib.pyplot as plt
import numpy as np
import statistics as st


REPO = Path(__file__).resolve().parents[1]

GROUP_FILES = {
    1: REPO / "datasets/kmedoids/cluster1.txt",
    2: REPO / "datasets/kmedoids/cluster2.txt",
    3: REPO / "datasets/kmedoids/cluster3.txt",
    4: REPO / "datasets/kmedoids/cluster4.txt",
    5: REPO / "datasets/kmedoids/cluster5.txt",
}

OUT_DIR = REPO / "outputs/cluster_eval_kmedoids"
PLOTS_DIR = OUT_DIR / "plots"


def read_trees_from_file(path: Path):
    if not path.exists():
        return []
    text = path.read_text(encoding="utf-8").strip()
    if not text:
        return []
    lines = [x.strip() for x in text.splitlines() if x.strip()]
    trees = []
    for i, s in enumerate(lines, start=1):
        if not s.endswith(";"):
            s += ";"
        trees.append((f"{path.stem}_{i:03d}", ete3.Tree(s, format=1)))
    return trees


def normalized_rf(t1: ete3.Tree, t2: ete3.Tree) -> float:
    rf, max_rf = t1.robinson_foulds(t2, unrooted_trees=True)[:2]
    return rf / max_rf if max_rf else 0.0


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    PLOTS_DIR.mkdir(parents=True, exist_ok=True)

    all_items = []
    for gid, path in GROUP_FILES.items():
        trees = read_trees_from_file(path)
        print(f"Group {gid}: {len(trees)} trees")
        for name, tree in trees:
            all_items.append({
                "name": name,
                "group": gid,
                "tree": tree,
            })

    n = len(all_items)
    print(f"Total trees: {n}")

    names = [x["name"] for x in all_items]
    groups = [x["group"] for x in all_items]

    matrix = np.zeros((n, n), dtype=float)
    pair_rows = []
    within_vals = []
    between_vals = []

    for i in range(n):
        for j in range(i + 1, n):
            d = normalized_rf(all_items[i]["tree"], all_items[j]["tree"])
            matrix[i, j] = d
            matrix[j, i] = d

            pair_type = "within" if groups[i] == groups[j] else "between"
            pair_rows.append({
                "tree_i": names[i],
                "tree_j": names[j],
                "group_i": groups[i],
                "group_j": groups[j],
                "rf": d,
                "pair_type": pair_type,
            })

            if pair_type == "within":
                within_vals.append(d)
            else:
                between_vals.append(d)

    matrix_csv = OUT_DIR / "rf_matrix.csv"
    with matrix_csv.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["tree"] + names)
        for i, row in enumerate(matrix):
            writer.writerow([names[i]] + list(row))

    pairs_csv = OUT_DIR / "rf_pairs.csv"
    with pairs_csv.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=["tree_i", "tree_j", "group_i", "group_j", "rf", "pair_type"]
        )
        writer.writeheader()
        writer.writerows(pair_rows)

    plt.figure(figsize=(10, 8))
    plt.imshow(matrix, aspect="auto")
    plt.colorbar(label="Normalized RF distance")
    plt.xticks(range(n), names, rotation=90, fontsize=6)
    plt.yticks(range(n), names, fontsize=6)
    plt.xlabel("Tree index")
    plt.ylabel("Tree index")
    plt.title("RF heatmap - kmedoids exploratory")
    plt.tight_layout()
    heatmap_path = PLOTS_DIR / "rf_heatmap.png"
    plt.savefig(heatmap_path, dpi=200)
    plt.close()

    plt.figure(figsize=(6, 5))
    plt.boxplot([within_vals, between_vals], tick_labels=["within", "between"])
    plt.ylabel("Normalized RF distance")
    plt.title("Within vs between RF - kmedoids exploratory")
    plt.tight_layout()
    boxplot_path = PLOTS_DIR / "rf_boxplot.png"
    plt.savefig(boxplot_path, dpi=200)
    plt.close()

    print(f"Saved matrix: {matrix_csv}")
    print(f"Saved pairs: {pairs_csv}")
    print(f"Saved heatmap: {heatmap_path}")
    print(f"Saved boxplot: {boxplot_path}")
    print(f"Within pairs: {len(within_vals)}")
    print(f"Between pairs: {len(between_vals)}")

    if within_vals:
        print(f"Mean within RF: {sum(within_vals)/len(within_vals):.6f}")
    if between_vals:
        print(f"Mean between RF: {sum(between_vals)/len(between_vals):.6f}")

    print(f"Median within RF: {st.median(within_vals):.6f}")
    print(f"Median between RF: {st.median(between_vals):.6f}")


if __name__ == "__main__":
    main()