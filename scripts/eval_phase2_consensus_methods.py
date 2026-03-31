from pathlib import Path
import csv
import os
import sys

import ete3
import numpy as np

REPO = Path(__file__).resolve().parents[1]

# Para poder importar scripts.utils.consensus y el paquete de src
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))
if str(REPO / "src") not in sys.path:
    sys.path.insert(0, str(REPO / "src"))

from scripts.utils.consensus import consensus


TREES_DIR = REPO / "outputs" / "phase2_clusters" / "trees"
GROUPS_CSV = REPO / "outputs" / "phase2_clusters" / "metadata" / "tree_groups.csv"

OUT_DIR = REPO / "outputs" / "phase2_clusters" / "consensus_eval"
OUT_DIR.mkdir(parents=True, exist_ok=True)

OUT_CSV = OUT_DIR / "phase2_consensus_results.csv"


METHODS = {
    "pct_v1": {"alg": "pct", "kwargs": {}},
    "pct_v0": {"alg": "pct", "kwargs": {"old_prim": True}},
    "maj": {"alg": "maj", "kwargs": {}},
    #"fdct": {"alg": "fdct", "kwargs": {}},
}


def normalized_rf(t1: ete3.Tree, t2: ete3.Tree) -> float:
    rf, max_rf = t1.robinson_foulds(t2, unrooted_trees=True)[:2]
    return rf / max_rf if max_rf else 0.0


def load_group_assignments():
    groups = {}
    with GROUPS_CSV.open("r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            gid = int(row["group"])
            fname = row["filename"]
            groups.setdefault(gid, []).append(fname)
    return groups


def write_group_file(group_id: int, filenames: list[str]) -> Path:
    out_file = OUT_DIR / f"group_{group_id}.txt"
    with out_file.open("w", encoding="utf-8") as f:
        for fname in filenames:
            path = TREES_DIR / fname
            s = path.read_text(encoding="utf-8").strip()
            if not s.endswith(";"):
                s += ";"
            f.write(s + "\n")
    return out_file


def load_all_phase2_trees():
    groups = load_group_assignments()
    all_rows = []

    for gid, filenames in groups.items():
        for fname in filenames:
            path = TREES_DIR / fname
            t = ete3.Tree(str(path), format=1)
            all_rows.append({
                "filename": fname,
                "group": gid,
                "tree": t,
            })

    return all_rows


def compute_consensus(method_name: str, group_file: Path) -> ete3.Tree:
    spec = METHODS[method_name]
    alg = spec["alg"]
    kwargs = spec["kwargs"]

    cons, _ = consensus(
        filename=str(group_file),
        alg=alg,
        coal=1.0,
        **kwargs
    )
    return cons


def main():
    group_map = load_group_assignments()
    all_trees = load_all_phase2_trees()

    rows = []

    for gid, filenames in sorted(group_map.items()):
        print(f"\nProcessing group {gid} ({len(filenames)} trees)")
        group_file = write_group_file(gid, filenames)

        for method in METHODS:
            print(f"  Method: {method}")
            cons = compute_consensus(method, group_file)

            out_tree_file = OUT_DIR / f"{method}_group_{gid}.nwk"
            cons.write(format=1, outfile=str(out_tree_file))

            within = []
            between = []

            for item in all_trees:
                d = normalized_rf(cons, item["tree"])
                if item["group"] == gid:
                    within.append(d)
                else:
                    between.append(d)

            row = {
                "group": gid,
                "method": method,
                "n_within": len(within),
                "n_between": len(between),
                "mean_within_rf": float(np.mean(within)) if within else float("nan"),
                "mean_between_rf": float(np.mean(between)) if between else float("nan"),
                "gap_between_minus_within": (
                    float(np.mean(between) - np.mean(within))
                    if within and between else float("nan")
                ),
                "consensus_file": out_tree_file.name,
            }
            rows.append(row)

            print(
                f"    within={row['mean_within_rf']:.6f} "
                f"between={row['mean_between_rf']:.6f} "
                f"gap={row['gap_between_minus_within']:.6f}"
            )

    with OUT_CSV.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=[
                "group",
                "method",
                "n_within",
                "n_between",
                "mean_within_rf",
                "mean_between_rf",
                "gap_between_minus_within",
                "consensus_file",
            ],
        )
        writer.writeheader()
        writer.writerows(rows)

    print(f"\nSaved summary: {OUT_CSV}")

    print("\nOverall summary by method:")
    for method in METHODS:
        sub = [r for r in rows if r["method"] == method]
        mean_within = np.mean([r["mean_within_rf"] for r in sub])
        mean_between = np.mean([r["mean_between_rf"] for r in sub])
        mean_gap = np.mean([r["gap_between_minus_within"] for r in sub])

        print(
            f"{method}: "
            f"within={mean_within:.6f} "
            f"between={mean_between:.6f} "
            f"gap={mean_gap:.6f}"
        )


if __name__ == "__main__":
    main()