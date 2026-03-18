import os
import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import ete3

import os
import sys

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
SCRIPTS_DIR = os.path.join(REPO_ROOT, "scripts")
if SCRIPTS_DIR not in sys.path:
    sys.path.insert(0, SCRIPTS_DIR)

from utils.kcdist import KC_dist

GT_DEFAULT = "scripts/generator_real_data/output_noisy_trees/base_tree.nwk"
METHODS_DEFAULT = {
    "pct_v1": "outputs/eval/consensus_pct.nwk",
    "pct_v0": "outputs/eval/consensus_pct[old_prim=True].nwk",
    "maj": "outputs/eval/consensus_maj.nwk",
    "fdct": "outputs/eval/consensus_fdct.nwk",
}

def load_newick(path: str) -> str:
    t = ete3.Tree(path, format=1)
    return t.write(format=1)

def compute_table(gt_path: str, methods: dict, step: float, max_lam: float):
    gt = load_newick(gt_path)
    lams = np.round(np.arange(0.0, max_lam + 1e-12, step), 10)

    rows = []
    for lam in lams:
        row = {"lambda": float(lam)}
        for name, path in methods.items():
            if not os.path.exists(path):
                row[f"KC_{name}"] = np.nan
                continue
            nwk = load_newick(path)
            row[f"KC_{name}"] = KC_dist(nwk, gt, float(lam))
        rows.append(row)

    return pd.DataFrame(rows)

def plot_df(df: pd.DataFrame, out_png: str, title: str):
    plt.figure()
    x = df["lambda"].values

    for col in df.columns:
        if col == "lambda":
            continue
        plt.plot(x, df[col].values, label=col.replace("KC_", ""))

    plt.xlabel("lambda")
    plt.ylabel("KC distance to GT")
    plt.title(title)
    plt.legend()
    plt.tight_layout()
    plt.savefig(out_png, dpi=200)
    plt.close()

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gt", default=GT_DEFAULT)
    ap.add_argument("--step", type=float, default=0.05)
    ap.add_argument("--max", dest="max_lam", type=float, default=1.0)
    ap.add_argument("--outdir", default="outputs/plots")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    # filter methods that exist (so the script doesn’t crash if fdct missing)
    methods = {k: v for k, v in METHODS_DEFAULT.items() if os.path.exists(v)}

    df = compute_table(args.gt, methods, args.step, args.max_lam)

    csv_path = os.path.join(args.outdir, "kc_table.csv")
    df.to_csv(csv_path, index=False)

    plot_df(df, os.path.join(args.outdir, "kc_vs_lambda.png"),
            f"KC vs lambda (step={args.step}, max={args.max_lam})")

    # zoomed plot 0..0.1 if applicable
    df_zoom = df[df["lambda"] <= 0.10].copy()
    if len(df_zoom) > 1:
        plot_df(df_zoom, os.path.join(args.outdir, "kc_vs_lambda_zoom_0_0.1.png"),
                "KC vs lambda (zoom: 0 to 0.10)")

    print("Wrote:")
    print(" -", csv_path)
    print(" -", os.path.join(args.outdir, "kc_vs_lambda.png"))
    if len(df_zoom) > 1:
        print(" -", os.path.join(args.outdir, "kc_vs_lambda_zoom_0_0.1.png"))

if __name__ == "__main__":
    main()