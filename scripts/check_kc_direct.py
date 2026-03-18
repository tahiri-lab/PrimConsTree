# scripts/check_kc_direct.py
import os
import sys
import ete3
import numpy as np

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
SCRIPTS_DIR = os.path.join(REPO_ROOT, "scripts")
if SCRIPTS_DIR not in sys.path:
    sys.path.insert(0, SCRIPTS_DIR)

from utils.kcdist import KC_dist

GT = "scripts/generator_real_data/output_noisy_trees/base_tree.nwk"

PCT_V1 = "outputs/eval/consensus_pct.nwk"
PCT_V0 = "outputs/eval/consensus_pct[old_prim=True].nwk"
MAJ = "outputs/eval/consensus_maj.nwk"
FDCT = "outputs/eval/consensus_fdct.nwk"


def load_newick(path: str) -> str:
    t = ete3.Tree(path, format=1)
    return t.write(format=1)


def sweep_lambda(nwk_a: str, nwk_b: str, step: float = 0.05, max_lam: float = 1.0):
    lams = np.round(np.arange(0.0, max_lam + 1e-12, step), 10)
    return [(float(lam), KC_dist(nwk_a, nwk_b, float(lam))) for lam in lams]

def main(step: float = 0.05, max_lam: float = 1.0):
    # Load GT and methods (if present)
    gt = load_newick(GT)

    methods = [
        ("pct_v1", PCT_V1),
        ("pct_v0", PCT_V0),
        ("maj", MAJ),
    ]

    if os.path.exists(FDCT):
        methods.append(("fdct", FDCT))
    else:
        print(f"[skip] fdct: file not found -> {FDCT}")

    # Preload trees
    trees = {}
    for name, path in methods:
        if not os.path.exists(path):
            print(f"[skip] {name}: file not found -> {path}")
            continue
        trees[name] = load_newick(path)

    if "pct_v1" not in trees:
        raise FileNotFoundError(f"pct_v1 not available at {PCT_V1}")

    # Curves vs GT
    curves = {name: sweep_lambda(nwk, gt, step=step, max_lam=max_lam) for name, nwk in trees.items()}

    # Print per-method KC curves (CSV)
    print("\n=== KC vs GT ===")
    header = ["lambda"] + [f"KC_{name}" for name in curves.keys()]
    print(",".join(header))

    # assume all have same lambda grid
    lams = [lam for lam, _ in next(iter(curves.values()))]
    for i, lam in enumerate(lams):
        row = [f"{lam:.2f}"]
        for name in curves.keys():
            row.append(f"{curves[name][i][1]:.6f}")
        print(",".join(row))

    # If FDCT exists, compute crossover PCT vs FDCT
    if "fdct" in curves:
        print("\n=== PCT vs FDCT crossover ===")
        crossover = None
        for (lam, kc_pct), (_, kc_fdct) in zip(curves["pct_v1"], curves["fdct"]):
            if crossover is None and kc_pct <= kc_fdct:
                crossover = lam
                break
        print("Approx crossover (first λ where PCT <= FDCT):", crossover)


if __name__ == "__main__":
    main(step=0.001, max_lam=0.01)