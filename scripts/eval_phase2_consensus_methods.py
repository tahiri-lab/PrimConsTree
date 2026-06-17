from pathlib import Path
import csv
import sys
import math
import argparse
import subprocess
import ete3
import numpy as np

REPO = Path(__file__).resolve().parents[1]

if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))
if str(REPO / "src") not in sys.path:
    sys.path.insert(0, str(REPO / "src"))

from scripts.utils.consensus import consensus
from utils.distances import bsd
from scripts.utils.kcdist import KC_dist  # ← NEW

METHODS = {
    "pct_v1": {"alg": "pct", "kwargs": {}},
    "pct_v0": {"alg": "pct", "kwargs": {"old_prim": True}},
    "maj":    {"alg": "maj", "kwargs": {}},
    "fdct":   {"alg": "fdct", "kwargs": {}},
}

# ─── distance helpers ────────────────────────────────────────────────────────

def normalized_rf(t1: ete3.Tree, t2: ete3.Tree) -> float:
    rf, max_rf = t1.robinson_foulds(t2, unrooted_trees=True)[:2]
    return rf / max_rf if max_rf else 0.0

def bsd_distance(t1: ete3.Tree, t2: ete3.Tree) -> float:
    return bsd(t1, t2, normalize=True)

def kc_distance(t1: ete3.Tree, t2: ete3.Tree, lam: float) -> float:
    """Kendall-Colijn distance via the existing kcdist implementation."""
    s1 = t1.write(format=1)
    s2 = t2.write(format=1)
    return KC_dist(s1, s2, lam=lam)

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
            f"triplet_dist failed.\nstderr: {result.stderr.strip()}\nstdout: {result.stdout.strip()}"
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
            f"quartet_dist failed.\nstderr: {result.stderr.strip()}\nstdout: {result.stdout.strip()}"
        )
    out = result.stdout.strip()
    if not out:
        raise RuntimeError("Empty stdout from quartet_dist")
    raw = float(out)
    max_dist = 2 * math.comb(len(t1.get_leaves()), 4)
    return raw / max_dist

# ─── I/O helpers ─────────────────────────────────────────────────────────────

def load_group_assignments(groups_csv: Path):
    groups = {}
    with groups_csv.open("r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            gid = int(row["group"])
            fname = row["filename"]
            groups.setdefault(gid, []).append(fname)
    return groups

def write_group_file(group_id: int, filenames: list, trees_dir: Path, out_dir: Path) -> Path:
    out_file = out_dir / f"group_{group_id}.txt"
    with out_file.open("w", encoding="utf-8") as f:
        for fname in filenames:
            path = trees_dir / fname
            s = path.read_text(encoding="utf-8").strip()
            if not s.endswith(";"):
                s += ";"
            f.write(s + "\n")
    return out_file

def load_all_trees(group_map, trees_dir: Path):
    all_rows = []
    for gid, filenames in group_map.items():
        for fname in filenames:
            path = trees_dir / fname
            t = ete3.Tree(str(path), format=1)
            all_rows.append({"filename": fname, "group": gid, "tree": t})
    return all_rows

def load_ground_truths(metadata_dir: Path):
    gts = {}
    for gid in [1, 2, 3, 4]:
        gt_path = metadata_dir / f"group_{gid}_ground_truth.nwk"
        if gt_path.exists():
            gts[gid] = ete3.Tree(str(gt_path), format=1)
    return gts

def compute_consensus(method_name: str, group_file: Path) -> ete3.Tree:
    spec = METHODS[method_name]
    cons, _ = consensus(
        filename=str(group_file),
        alg=spec["alg"],
        coal=1.0,
        **spec["kwargs"],
    )
    return cons

# ─── main ────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--dataset-dir",
        required=True,
        help="Path relative to repo root, e.g. outputs/phase2_clusters_bio_provisional",
    )
    args = parser.parse_args()

    dataset_dir = REPO / args.dataset_dir
    trees_dir   = dataset_dir / "trees"
    metadata_dir = dataset_dir / "metadata"
    groups_csv  = metadata_dir / "tree_groups.csv"
    out_dir     = dataset_dir / "consensus_eval"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_csv = out_dir / "phase2_consensus_results.csv"

    group_map    = load_group_assignments(groups_csv)
    all_trees    = load_all_trees(group_map, trees_dir)
    ground_truths = load_ground_truths(metadata_dir)

    FIELDNAMES = [
        "group", "method",
        "n_within", "n_between",
        "mean_within_rf", "mean_between_rf", "gap_between_minus_within",
        "consensus_file", "gt_file",
        "rf_to_gt", "bsd_to_gt",
        "kc0_to_gt",   # ← NEW  λ=0  (topology only)
        "kc05_to_gt",  # ← NEW  λ=0.5 (topology + branch length)
        "triplet_to_gt", "quartet_to_gt",
    ]

    rows = []

    for gid, filenames in sorted(group_map.items()):
        print(f"\nProcessing group {gid} ({len(filenames)} trees)")
        group_file = write_group_file(gid, filenames, trees_dir, out_dir)
        gt_tree = ground_truths.get(gid, None)
        if gt_tree is None:
            print(f"  WARNING: missing ground truth for group {gid}")

        for method in METHODS:
            print(f"  Method: {method}")
            cons = compute_consensus(method, group_file)

            out_tree_file = out_dir / f"{method}_group_{gid}.nwk"
            cons.write(format=1, outfile=str(out_tree_file))

            within_rf, between_rf = [], []
            for item in all_trees:
                d = normalized_rf(cons, item["tree"])
                (within_rf if item["group"] == gid else between_rf).append(d)

            row = {
                "group":   gid,
                "method":  method,
                "n_within":  len(within_rf),
                "n_between": len(between_rf),
                "mean_within_rf":  float(np.mean(within_rf))  if within_rf  else float("nan"),
                "mean_between_rf": float(np.mean(between_rf)) if between_rf else float("nan"),
                "gap_between_minus_within": (
                    float(np.mean(between_rf) - np.mean(within_rf))
                    if within_rf and between_rf else float("nan")
                ),
                "consensus_file": out_tree_file.name,
                "gt_file": f"group_{gid}_ground_truth.nwk" if gt_tree is not None else "",
                "rf_to_gt":      float("nan"),
                "bsd_to_gt":     float("nan"),
                "kc0_to_gt":     float("nan"),   # ← NEW
                "kc05_to_gt":    float("nan"),   # ← NEW
                "triplet_to_gt": float("nan"),
                "quartet_to_gt": float("nan"),
            }

            if gt_tree is not None:
                for metric_name, fn in [
                    ("rf_to_gt",      lambda c, g: normalized_rf(c, g)),
                    ("bsd_to_gt",     lambda c, g: bsd_distance(c, g)),
                    ("kc0_to_gt",     lambda c, g: kc_distance(c, g, lam=0.0)),    # ← NEW
                    ("kc05_to_gt",    lambda c, g: kc_distance(c, g, lam=0.5)),    # ← NEW
                    ("triplet_to_gt", lambda c, g: triplet_distance(c, g)),
                    ("quartet_to_gt", lambda c, g: quartet_distance(c, g)),
                ]:
                    try:
                        row[metric_name] = fn(cons, gt_tree)
                    except Exception as e:
                        print(f"    WARNING {metric_name} failed: {e}")

            rows.append(row)
            print(
                f"    within_rf={row['mean_within_rf']:.6f} "
                f"between_rf={row['mean_between_rf']:.6f} "
                f"gap={row['gap_between_minus_within']:.6f} "
                f"rf_to_gt={row['rf_to_gt']:.6f} "
                f"bsd_to_gt={row['bsd_to_gt']:.6f} "
                f"kc0_to_gt={row['kc0_to_gt']:.6f} "        # ← NEW
                f"kc05_to_gt={row['kc05_to_gt']:.6f}"       # ← NEW
            )

    with out_csv.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDNAMES)
        writer.writeheader()
        writer.writerows(rows)

    print(f"\nSaved summary: {out_csv}")
    print("\nOverall summary by method:")

    for method in METHODS:
        sub = [r for r in rows if r["method"] == method]
        mean_within  = np.mean([r["mean_within_rf"]  for r in sub])
        mean_between = np.mean([r["mean_between_rf"] for r in sub])
        mean_gap     = np.mean([r["gap_between_minus_within"] for r in sub])

        def _mean(key):
            vals = [r[key] for r in sub if not np.isnan(r[key])]
            return np.mean(vals) if vals else float("nan")

        print(
            f"{method}: "
            f"within_rf={mean_within:.6f} "
            f"between_rf={mean_between:.6f} "
            f"gap={mean_gap:.6f} "
            f"mean_rf_to_gt={_mean('rf_to_gt'):.6f} "
            f"mean_bsd_to_gt={_mean('bsd_to_gt'):.6f} "
            f"mean_kc0_to_gt={_mean('kc0_to_gt'):.6f} "       # ← NEW
            f"mean_kc05_to_gt={_mean('kc05_to_gt'):.6f}"      # ← NEW
        )

if __name__ == "__main__":
    main()