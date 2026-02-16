import json
import os
import ete3

from utils.consensus import consensus
from utils.distances import distance
from utils.trees import read_trees
from utils.kcdist import KC_dist


# -------------------------
# Paths 
# -------------------------
DATA_DIR = "scripts/generator_real_data/output_noisy_trees"
INPUT_TREES_TXT = os.path.join(DATA_DIR, "all_trees.txt")
GROUND_TRUTH_NWK = os.path.join(DATA_DIR, "base_tree.nwk")

OUT_DIR = "outputs/eval"
OUT_JSON = os.path.join(OUT_DIR, "real_data_kc.json")


ALGS = [
    ("pct", {}),                  # PCT v1 (latest)
    ("pct", {"old_prim": True}),  # PCT v0 (old)
    ("maj", {}),                  # extended majority (python)
]

# KC lambdas to report
LAMBDAS = [0.0, 0.5, 1.0]


def alg_id(name: str, kwargs: dict) -> str:
    # compact stable key
    if not kwargs:
        return f"{name}"
    # sorted for reproducibility
    items = ",".join([f"{k}={kwargs[k]}" for k in sorted(kwargs.keys())])
    return f"{name}[{items}]"


def main():
    os.makedirs(OUT_DIR, exist_ok=True)

    # Read noisy trees (inputs to consensus)
    input_trees = read_trees(INPUT_TREES_TXT)

    # Load ground-truth tree
    gt = ete3.Tree(GROUND_TRUTH_NWK, format=1)

    results = {
        "input_file": INPUT_TREES_TXT,
        "ground_truth_file": GROUND_TRUTH_NWK,
        "ground_truth_newick": gt.write(format=1),
        "n_input_trees": len(input_trees),
        "methods": {},
        "notes": {
            "KC_to_GT": "KC_dist(consensus, ground_truth)",
            "AvgKC_to_inputs": "average KC_dist(consensus, input_tree_i) over all inputs",
            "fact2": "FACT2-based methods (fdct/maj_plus) not run here because scripts/tools/fact2 is Linux x86-64",
        },
    }

    # coalescence rate used only by some modes; keep default 1.0 for real data
    coal = 1.0

    for alg_name, alg_kwargs in ALGS:
        key = alg_id(alg_name, alg_kwargs)
        print(f"Running {key} ...")

        cons_tree, _tm = consensus(INPUT_TREES_TXT, alg_name, coal, **alg_kwargs)

        # Save consensus tree as .nwk too (handy for debugging/paper)
        out_cons_path = os.path.join(OUT_DIR, f"consensus_{key}.nwk".replace("/", "_"))
        cons_tree.write(format=1, outfile=out_cons_path)

        method_res = {
            "consensus_file": out_cons_path,
            "consensus_newick": cons_tree.write(format=1),
            "metrics": {},
        }

        for lam in LAMBDAS:
            # What the paper wants:
            method_res["metrics"][f"KC_to_GT_lambda={lam}"] = KC_dist(
                cons_tree.write(format=1),
                gt.write(format=1),
                lam,
            )

            # Sanity metric (how close consensus is to the *inputs* on average):
            method_res["metrics"][f"AvgKC_to_inputs_lambda={lam}"] = distance(
                input_trees, cons_tree, "kcdist", lamb=lam
            )

        results["methods"][key] = method_res

    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)

    print("Saved:", OUT_JSON)


if __name__ == "__main__":
    main()
