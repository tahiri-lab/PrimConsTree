from pathlib import Path
import csv
from itertools import combinations
from utils.distances import bsd
import argparse
import subprocess
import math

import ete3
import numpy as np
import matplotlib.pyplot as plt


REPO = Path(__file__).resolve().parents[1]

# ========= METRICS CONFIG =========
METRIC_CONFIG = {
    "rf": {
        "label": "Normalized RF distance",
        "short": "rf",
        "cmap": "Blues",
        "colors": ("#9ecae1", "#3182bd"),
    },
    "triplet": {
        "label": "Triplet distance",
        "short": "triplet",
        "cmap": "Greens",
        "colors": ("#a1d99b", "#31a354"),
    },
    "quartet": {
        "label": "Quartet distance",
        "short": "quartet",
        "cmap": "Oranges",
        "colors": ("#fdd0a2", "#e6550d"),
    },
    "bsd": {
        "label": "BSD distance",
        "short": "bsd",
        "cmap": "Reds",
        "colors": ("#fcbba1", "#cb181d"),
    },
}


def load_grouped_trees(trees_dir: Path, groups_csv: Path):
    rows = []
    with groups_csv.open("r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            tree_path = trees_dir / row["filename"]

            if not tree_path.exists():
                raise FileNotFoundError(f"Missing tree file: {tree_path}")

            t = ete3.Tree(str(tree_path), format=1)

            rows.append({
                "tree_id": int(row["tree_id"]),
                "filename": row["filename"],
                "group": int(row["group"]),
                "tree": t,
                "path": tree_path,
            })
    return rows


# ========= DISTANCES =========

def normalized_rf(t1: ete3.Tree, t2: ete3.Tree) -> float:
    rf, max_rf = t1.robinson_foulds(t2, unrooted_trees=True)[:2]
    return rf / max_rf if max_rf else 0.0


def triplet_distance(t1: ete3.Tree, t2: ete3.Tree) -> float:
    cmd = [
        "./scripts/tools/tqdist.sh",
        "triplet_dist",
        t1.write(format=9),
        t2.write(format=9),
    ]
    result = subprocess.run(cmd, capture_output=True, text=True)

    if result.returncode != 0:
        raise RuntimeError(
            f"triplet_dist failed.\n"
            f"stderr: {result.stderr.strip()}\n"
            f"stdout: {result.stdout.strip()}"
        )

    out = result.stdout.strip()
    if not out:
        raise RuntimeError("Empty stdout from triplet_dist")

    raw = float(out)
    max_dist = 2 * math.comb(len(t1.get_leaves()), 3)
    return raw / max_dist


def quartet_distance(t1: ete3.Tree, t2: ete3.Tree) -> float:
    cmd = [
        "./scripts/tools/tqdist.sh",
        "quartet_dist",
        t1.write(format=9),
        t2.write(format=9),
    ]
    result = subprocess.run(cmd, capture_output=True, text=True)

    if result.returncode != 0:
        raise RuntimeError(
            f"quartet_dist failed.\n"
            f"stderr: {result.stderr.strip()}\n"
            f"stdout: {result.stdout.strip()}"
        )

    out = result.stdout.strip()
    if not out:
        raise RuntimeError("Empty stdout from quartet_dist")

    raw = float(out)
    max_dist = 2 * math.comb(len(t1.get_leaves()), 4)
    return raw / max_dist


def bsd_distance(t1: ete3.Tree, t2: ete3.Tree) -> float:
    return bsd(t1, t2, normalize=True)


def compute_distance(metric: str, t1: ete3.Tree, t2: ete3.Tree) -> float:
    if metric == "rf":
        return normalized_rf(t1, t2)
    elif metric == "triplet":
        return triplet_distance(t1, t2)
    elif metric == "quartet":
        return quartet_distance(t1, t2)
    elif metric == "bsd":
        return bsd_distance(t1, t2)
    else:
        raise ValueError(f"Unsupported metric: {metric}")


def compute_matrix(items, metric: str):
    n = len(items)
    mat = np.zeros((n, n), dtype=float)

    for i in range(n):
        for j in range(i + 1, n):
            try:
                d = compute_distance(metric, items[i]["tree"], items[j]["tree"])
            except Exception as e:
                print(f"WARNING: failed computing {metric} for pair ({i}, {j}): {e}")
                d = float("nan")

            mat[i, j] = d
            mat[j, i] = d

    return mat


def extract_within_between(items, mat, metric_name: str):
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
            metric_name: d,
            "pair_type": pair_type,
        }
        pairs.append(row)

        if not np.isnan(d):
            if same_group:
                within.append(d)
            else:
                between.append(d)

    return pairs, within, between


def save_matrix_csv(items, mat, out_csv):
    headers = [item["filename"] for item in items]

    with out_csv.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["tree"] + headers)

        for i, item in enumerate(items):
            writer.writerow([item["filename"]] + list(mat[i]))


def save_pairs_csv(pairs, out_csv):
    if not pairs:
        return
    with out_csv.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(pairs[0].keys()))
        writer.writeheader()
        writer.writerows(pairs)


def plot_heatmap(items, mat, metric: str, out_png):
    cfg = METRIC_CONFIG[metric]
    labels = [str(item["tree_id"]) for item in items]

    plt.figure(figsize=(8, 7))
    plt.imshow(mat, interpolation="nearest", aspect="auto", cmap=cfg["cmap"])
    plt.colorbar(label=cfg["label"])

    plt.xticks(range(len(labels)), labels, rotation=90)
    plt.yticks(range(len(labels)), labels)

    # boundaries based on changes in group label
    groups = [item["group"] for item in items]
    for i in range(len(groups) - 1):
        if groups[i] != groups[i + 1]:
            boundary = i + 0.5
            plt.axhline(boundary, color="white", lw=2)
            plt.axvline(boundary, color="white", lw=2)

    plt.xlabel("Tree index")
    plt.ylabel("Tree index")
    plt.title(f"{cfg['short'].upper()} distance heatmap")

    plt.tight_layout()
    plt.savefig(out_png, dpi=250)
    plt.close()


def plot_boxplot(within, between, metric: str, out_png):
    cfg = METRIC_CONFIG[metric]
    light, dark = cfg["colors"]

    plt.figure(figsize=(6, 5))
    bp = plt.boxplot([within, between], patch_artist=True, labels=["within", "between"])

    for patch, color in zip(bp["boxes"], [light, dark]):
        patch.set_facecolor(color)
        patch.set_edgecolor("black")
        patch.set_linewidth(1.2)

    for element in ["whiskers", "caps", "medians"]:
        for item in bp[element]:
            item.set_color("black")
            item.set_linewidth(1.2)

    plt.ylabel(cfg["label"])
    plt.title(f"Within vs Between {cfg['short'].upper()} distances")
    plt.tight_layout()
    plt.savefig(out_png, dpi=250)
    plt.close()


def save_summary_csv(metric: str, within, between, out_csv: Path):
    mean_within = float(np.mean(within)) if within else float("nan")
    mean_between = float(np.mean(between)) if between else float("nan")
    gap = mean_between - mean_within if not np.isnan(mean_within) and not np.isnan(mean_between) else float("nan")
    ratio = mean_between / mean_within if within and mean_within != 0 else float("nan")

    with out_csv.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=[
                "metric",
                "n_within",
                "n_between",
                "mean_within",
                "mean_between",
                "gap_between_minus_within",
                "ratio_between_over_within",
            ],
        )
        writer.writeheader()
        writer.writerow({
            "metric": metric,
            "n_within": len(within),
            "n_between": len(between),
            "mean_within": mean_within,
            "mean_between": mean_between,
            "gap_between_minus_within": gap,
            "ratio_between_over_within": ratio,
        })


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--metric", required=True, choices=list(METRIC_CONFIG.keys()))
    parser.add_argument(
        "--dataset-dir",
        required=True,
        help="Path relative to repo root, e.g. outputs/phase2_clusters_bio_provisional",
    )
    args = parser.parse_args()

    metric = args.metric
    cfg = METRIC_CONFIG[metric]

    dataset_dir = REPO / args.dataset_dir
    trees_dir = dataset_dir / "trees"
    groups_csv = dataset_dir / "metadata" / "tree_groups.csv"

    if not dataset_dir.exists():
        raise FileNotFoundError(f"Dataset dir not found: {dataset_dir}")
    if not trees_dir.exists():
        raise FileNotFoundError(f"Trees dir not found: {trees_dir}")
    if not groups_csv.exists():
        raise FileNotFoundError(f"Groups CSV not found: {groups_csv}")

    out_dir = dataset_dir / f"{cfg['short']}_cluster_eval"
    plots_dir = out_dir / "plots"
    plots_dir.mkdir(parents=True, exist_ok=True)

    out_matrix_csv = out_dir / f"{cfg['short']}_matrix.csv"
    out_pairs_csv = out_dir / f"{cfg['short']}_pairs.csv"
    out_summary_csv = out_dir / f"{cfg['short']}_summary.csv"
    out_heatmap = plots_dir / f"{cfg['short']}_heatmap.png"
    out_boxplot = plots_dir / f"{cfg['short']}_boxplot.png"

    items = load_grouped_trees(trees_dir, groups_csv)
    print(f"Loaded {len(items)} trees")
    print(f"Metric: {metric}")
    print(f"Dataset: {dataset_dir}")

    mat = compute_matrix(items, metric)
    save_matrix_csv(items, mat, out_matrix_csv)

    pairs, within, between = extract_within_between(items, mat, cfg["short"])
    save_pairs_csv(pairs, out_pairs_csv)
    save_summary_csv(cfg["short"], within, between, out_summary_csv)

    plot_heatmap(items, mat, metric, out_heatmap)
    plot_boxplot(within, between, metric, out_boxplot)

    print("Saved matrix:", out_matrix_csv)
    print("Saved pairs:", out_pairs_csv)
    print("Saved summary:", out_summary_csv)
    print("Saved heatmap:", out_heatmap)
    print("Saved boxplot:", out_boxplot)

    print(f"Within pairs: {len(within)}")
    print(f"Between pairs: {len(between)}")

    if within:
        print(f"Mean within {cfg['short']}: {sum(within)/len(within):.6f}")
    if between:
        print(f"Mean between {cfg['short']}: {sum(between)/len(between):.6f}")


if __name__ == "__main__":
    main()