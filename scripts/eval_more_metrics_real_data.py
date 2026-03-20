# scripts/eval_more_metrics_real_data.py
import json
import os
from pathlib import Path
import ete3

REPO = Path(__file__).resolve().parents[1]

# Inputs
ALL_TREES = REPO / "scripts/generator_real_data/output_noisy_trees/all_trees.txt"

# Consensi produced by your pipeline
METHODS = {
    "pct_v1": REPO / "outputs/eval/consensus_pct.nwk",
    "pct_v0": REPO / "outputs/eval/consensus_pct[old_prim=True].nwk",
    "maj": REPO / "outputs/eval/consensus_maj.nwk",
    "fdct": REPO / "outputs/eval/consensus_fdct.nwk",
}

OUT_JSON = REPO / "outputs/eval/real_data_more_metrics.json"
OUT_CSV = REPO / "outputs/eval/real_data_more_metrics.csv"

# Import metrics
import sys
SCRIPTS_DIR = str(REPO / "scripts")
if SCRIPTS_DIR not in sys.path:
    sys.path.insert(0, SCRIPTS_DIR)

from utils.distances import distance  # rf, bsd, tdist, qdist, kcdist


def read_input_trees(path: Path) -> list[ete3.Tree]:
    lines = [l.strip() for l in path.read_text().splitlines() if l.strip()]
    trees = []
    for s in lines:
        if not s.endswith(";"):
            s += ";"
        trees.append(ete3.Tree(s, format=1))
    return trees


def load_consensus(path: Path) -> ete3.Tree:
    t = ete3.Tree(str(path), format=1)
    return t


def main():
    if not ALL_TREES.exists():
        raise FileNotFoundError(f"Missing input trees file: {ALL_TREES}")

    input_trees = read_input_trees(ALL_TREES)
    results = {}

    # Choose a small KC set for reporting (you already do fine sweeps elsewhere)
    kc_lambdas = [0.0, 0.5, 1.0]

    for name, cpath in METHODS.items():
        if not cpath.exists():
            print(f"[skip] {name}: missing {cpath}")
            continue

        #print(f"Running method: {name} -> {cpath}")
        cons = load_consensus(cpath)

        res = {}
        res["avg_rf"] = distance(input_trees, cons, "rf")
        res["avg_bsd"] = distance(input_trees, cons, "bsd")

        # Triplet/quartet can be slower; but n=50 is fine.
        # If tqdist isn't working on a machine, you'll see WARNINGs.
        res["avg_tdist"] = distance(input_trees, cons, "tdist")
        res["avg_qdist"] = distance(input_trees, cons, "qdist")

        res["avg_kc"] = {str(lam): distance(input_trees, cons, "kcdist", lamb=lam) for lam in kc_lambdas}

        results[name] = res

    OUT_JSON.write_text(json.dumps(results, indent=2))
    print("Wrote:", OUT_JSON)

    # CSV (flat)
    rows = []
    for name, res in results.items():
        row = {
            "method": name,
            "avg_rf": res["avg_rf"],
            "avg_bsd": res["avg_bsd"],
            "avg_tdist": res["avg_tdist"],
            "avg_qdist": res["avg_qdist"],
            "avg_kc_lam0": res["avg_kc"]["0.0"],
            "avg_kc_lam0.5": res["avg_kc"]["0.5"],
            "avg_kc_lam1": res["avg_kc"]["1.0"],
        }
        rows.append(row)

    # Write CSV without pandas
    import csv
    with OUT_CSV.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    print("Wrote:", OUT_CSV)


if __name__ == "__main__":
    main()