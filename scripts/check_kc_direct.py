import os
import sys
import ete3

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
SCRIPTS_DIR = os.path.join(REPO_ROOT, "scripts")
if SCRIPTS_DIR not in sys.path:
    sys.path.insert(0, SCRIPTS_DIR)

from utils.kcdist import KC_dist


GT = "scripts/generator_real_data/output_noisy_trees/base_tree.nwk"
FDCT = "scripts/outputs/eval/consensus_fdct_nobrlen.nwk"

PCT_V1 = "outputs/pct_v1_real_noisy.nwk"
PCT_V0 = "outputs/pct_v0_real_noisy.nwk"

# optional
MAJ = "outputs/eval/consensus_maj.nwk"


def load_newick(path: str) -> str:
    t = ete3.Tree(path, format=1)
    return t.write(format=1)


def main():
    gt = load_newick(GT)

    pairs = [
        ("pct_v1", PCT_V1),
        ("pct_v0", PCT_V0),
        ("maj", MAJ),
        ("fdct", FDCT),
    ]

    if os.path.exists(MAJ):
        pairs.append(("maj", MAJ))

    for name, fpath in pairs:
        if not os.path.exists(fpath):
            print(f"[skip] {name}: file not found -> {fpath}")
            continue

        nwk = load_newick(fpath)
        print(f"\n== {name} ==")
        for lam in [0.0, 0.5, 1.0]:
            d = KC_dist(nwk, gt, lam)
            print(f"KC_to_GT lambda={lam}: {d}")


if __name__ == "__main__":
    main()
