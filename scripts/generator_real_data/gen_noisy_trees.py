#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
    python gen_noisy_trees.py --config config.yaml

Requirements
------------
  - ete3
  - pyyaml

CHANGE vs original: lognormal branch-length multipliers are now CLIPPED to
[exp(-N*sigma), exp(+N*sigma)] where N = length_scale_clip_sigma (default 3.0).
This is applied to EVERY branch at generation time (after NNI), so there are
no unclipped NNI-rearranged internal branches. A confirmation line is printed
to stderr so you can verify the clip is active.
"""
from __future__ import annotations
import argparse
import csv
import json
import math
import os
import random
import ete3
import shutil
import sys
from typing import Dict, List, Optional, Set
try:
    import yaml
except Exception as e:
    print("ERROR: pyyaml is required. Install with: pip install pyyaml", file=sys.stderr)
    raise
try:
    from ete3 import Tree
except Exception as e:
    print("ERROR: ete3 is required. Install with: pip install ete3", file=sys.stderr)
    raise

# Basic I/O helpers
def ensure_dir(p: str):
    os.makedirs(p, exist_ok=True)
def copy_if_needed(src: str, dst: str):
    if os.path.abspath(src) != os.path.abspath(dst):
        shutil.copy2(src, dst)
def read_yaml(path: str) -> dict:
    with open(path, "r", encoding="utf-8") as f:
        return yaml.safe_load(f) or {}
def write_yaml(obj: dict, path: str):
    with open(path, "w", encoding="utf-8") as f:
        yaml.safe_dump(obj, f, sort_keys=False)
def write_jsonl(rows: List[dict], path: str):
    with open(path, "w", encoding="utf-8") as f:
        for r in rows:
            f.write(json.dumps(r) + "\n")
def write_csv(header: List[str], rows: List[List], path: str):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)

# Tree structure helper functions
def positive(x: Optional[float], eps: float = 1e-8) -> float:
    if x is None or x <= 0:
        return eps
    return x
def load_tree_with_positive_lengths(path: str, eps: float = 1e-8) -> Tree:
    t = Tree(path, format=1)
    for n in t.traverse():
        n.dist = positive(getattr(n, "dist", None), eps)
    return t
def get_leaf_names(t: Tree) -> List[str]:
    return [lf.name for lf in t.iter_leaves()]
def root_height(t: Tree) -> float:
    return max(t.get_distance(leaf) for leaf in t.iter_leaves())
def scale_all_edges(t: Tree, factor: float, protected: Optional[Set[Tree]] = None):
    protected = protected or set()
    for n in t.traverse():
        if n in protected:
            continue
        n.dist = positive(n.dist * factor)
def collect_internal_clades(t: Tree):
    out = []
    for n in t.traverse("postorder"):
        if not n.is_leaf():
            leaves = {lf.name for lf in n.iter_leaves()}
            out.append((n, leaves))
    return out
def contract_unary_nodes(t: Tree):
    changed = True
    while changed:
        changed = False
        for n in list(t.traverse("postorder")):
            if n.is_root():
                continue
            if (not n.is_leaf()) and len(n.children) == 1:
                child = n.children[0]
                child.dist = positive(child.dist + n.dist)
                parent = n.up
                child.detach()
                parent.add_child(child)
                n.detach()
                changed = True
    return t
def contract_node_keep_children(n: Tree):
    if n.is_root() or n.is_leaf():
        return False
    parent = n.up
    if parent is None:
        return False
    children = list(n.children)
    for ch in children:
        ch.detach()
        ch.dist = positive(ch.dist + n.dist)
        parent.add_child(ch)
    n.detach()
    return True
def apply_contractions(t: Tree, cfg: dict):
    contr = cfg.get("contraction")
    if not contr:
        return
    mode = str(contr.get("mode", "uniform")).lower()
    if mode == "none":
        return
    depths, maxd = node_depths(t)
    nodes = [n for n in t.traverse("postorder") if (not n.is_root()) and (not n.is_leaf())]
    for n in nodes:
        if n.up is None:
            continue
        qv = q_for_node(n, cfg, depths, maxd)
        if random.random() < qv:
            contract_node_keep_children(n)
    contract_unary_nodes(t)

def choose_anchor_taxa(base_leaves: List[str], k: int) -> Set[str]:
    if k <= 0:
        return set()
    if k > len(base_leaves):
        k = len(base_leaves)
    return set(random.sample(base_leaves, k))

# Topology noise
def apply_topology_noise(t: Tree, cfg: dict, anchors: Set[str]):
    mode = str(cfg.get("topology_noise", "none") or "none").lower()
    if mode == "none":
        return
    protect = bool(cfg.get("protect_anchors_in_noise", True))
    if mode == "swap_labels":
        frac = float(cfg.get("swap_fraction", 0.0))
        swap_leaf_labels_with_lengths(t, frac=frac, anchors=anchors, protect_anchors=protect)
        return
    if mode == "nni":
        n_leaves = len(list(t.iter_leaves()))
        moves = parse_nni_moves(cfg, n_leaves)
        nni_perturb(t, moves=moves, anchors=anchors, protect_anchors=protect)
        return
    raise ValueError(f"Unknown topology_noise mode: {mode}")
def swap_leaf_labels_with_lengths(t: Tree, frac: float, anchors: Set[str], protect_anchors: bool = True):
    if frac <= 0.0:
        return
    leaves = list(t.iter_leaves())
    if protect_anchors and anchors:
        leaves = [lf for lf in leaves if lf.name not in anchors]
    n = len(leaves)
    if n < 2:
        return
    k = int(round(frac * n))
    k = max(2, min(k, n))
    if k % 2 == 1:
        k -= 1
    if k < 2:
        return
    chosen = random.sample(leaves, k)
    random.shuffle(chosen)
    for i in range(0, k, 2):
        a = chosen[i]
        b = chosen[i + 1]
        a.name, b.name = b.name, a.name
        a.dist, b.dist = b.dist, a.dist
def parse_nni_moves(cfg: dict, n_leaves: int) -> int:
    val = cfg.get("nni_moves", 0)
    val = float(val)
    if val <= 0:
        return 0
    if val < 1.0:
        return max(1, int(round(val * n_leaves)))
    return int(round(val))
def node_depths(tree: ete3.Tree):
    depths = {}
    for n in tree.traverse("preorder"):
        depths[n] = 0 if n.is_root() else depths[n.up] + 1
    maxd = max(depths.values()) if depths else 0
    return depths, maxd
def q_for_node(node, cfg, depths, maxd):
    contr = cfg.get("contraction", {}) or {}
    mode = str(contr.get("mode", "uniform")).lower()
    if mode == "uniform":
        return float(contr.get("q", 0.0))
    qmin = float(contr.get("q_min", 0.0))
    qmax = float(contr.get("q_max", 0.0))
    if maxd == 0:
        return qmin
    x = depths[node] / maxd
    if mode == "depth_linear":
        return qmin + (qmax - qmin) * x
    if mode == "depth_linear_inv":
        return qmax - (qmax - qmin) * x
    raise ValueError(f"Unknown contraction.mode={mode}")
def nni_perturb(t: Tree, moves: int, anchors: Set[str], protect_anchors: bool = True):
    if moves <= 0:
        return
    def contains_anchor(node: Tree) -> bool:
        return any((lf.name in anchors) for lf in node.iter_leaves())
    for _ in range(moves):
        candidates = []
        for v in t.traverse("preorder"):
            u = v.up
            if u is None:
                continue
            if len(u.children) != 2 or len(v.children) != 2:
                continue
            a = u.children[0] if u.children[1] is v else u.children[1]
            b, c = v.children[0], v.children[1]
            if protect_anchors and anchors:
                if contains_anchor(a) or contains_anchor(b) or contains_anchor(c):
                    continue
            candidates.append((u, v, a, b, c))
        if not candidates:
            return
        u, v, a, b, c = random.choice(candidates)
        swap_with = b if random.random() < 0.5 else c
        a_dist = float(getattr(a, "dist", 0.0) or 0.0)
        sw_dist = float(getattr(swap_with, "dist", 0.0) or 0.0)
        a.detach()
        swap_with.detach()
        u.add_child(swap_with)
        v.add_child(a)
        swap_with.dist = positive(a_dist)
        a.dist = positive(sw_dist)

# Branch-length noise
def _protected_nodes_on_anchor_paths(t: Tree, anchors: Set[str]) -> Set[Tree]:
    if len(anchors) < 2:
        return set()
    anchor_leaves = [lf for lf in t.iter_leaves() if lf.name in anchors]
    if len(anchor_leaves) < 2:
        return set()
    protected: Set[Tree] = set()
    def add_path_nodes(leaf: Tree, lca: Tree):
        n = leaf
        while n is not None and n is not lca:
            protected.add(n)
            n = n.up
    for i in range(len(anchor_leaves)):
        for j in range(i + 1, len(anchor_leaves)):
            a = anchor_leaves[i]
            b = anchor_leaves[j]
            lca = t.get_common_ancestor(a, b)
            add_path_nodes(a, lca)
            add_path_nodes(b, lca)
    return protected

def apply_length_scaling(t: Tree, cfg: dict, anchors: Set[str], base_height: float):
    mode = str(cfg.get("length_scaling", "none") or "none").lower()
    if mode == "none":
        return
    params = cfg.get("length_scale_params", {}) or {}
    mu = float(params.get("mu", 0.0))
    sigma = float(params.get("sigma", 0.2))
    preserve_paths = bool(cfg.get("preserve_paths_between_anchors", False))
    protected_nodes: Set[Tree] = set()
    if preserve_paths:
        protected_nodes = _protected_nodes_on_anchor_paths(t, anchors)

    def is_internal_edge(n: Tree) -> bool:
        return (not n.is_leaf()) and (not n.is_root())

    # ── CLIP: applied to EVERY branch at generation time (covers NNI-orphans) ──
    clip_sigma_n = float(cfg.get("length_scale_clip_sigma", 3.0))
    _log_clip = clip_sigma_n * sigma if clip_sigma_n > 0 else None

    def lognormal_scale() -> float:
        raw = random.gauss(mu, sigma)
        if _log_clip is not None:
            raw = max(-_log_clip, min(_log_clip, raw))
        return math.exp(raw)

    if mode == "global":
        s = lognormal_scale()
        scale_all_edges(t, s, protected=protected_nodes)
    elif mode == "global_uniform":
        low = float(params.get("low", 1.0))
        high = float(params.get("high", 1.0))
        if high < low:
            low, high = high, low
        s = random.uniform(low, high)
        scale_all_edges(t, s, protected=protected_nodes)
    elif mode == "edgewise_lognormal":
        for n in t.traverse():
            if n in protected_nodes:
                continue
            n.dist = positive(n.dist * lognormal_scale())
    elif mode == "pendant_only_jitter":
        for n in t.iter_leaves():
            if n in protected_nodes:
                continue
            n.dist = positive(n.dist * lognormal_scale())
    elif mode == "internal_only_jitter":
        for n in t.traverse():
            if is_internal_edge(n):
                if n in protected_nodes:
                    continue
                n.dist = positive(n.dist * lognormal_scale())
    elif mode == "clade_local":
        clades = collect_internal_clades(t)
        if not clades:
            return
        random.shuffle(clades)
        k = random.randint(1, min(3, len(clades)))
        for node, _ in clades[:k]:
            s = lognormal_scale()
            for n in node.traverse():
                if n in protected_nodes:
                    continue
                n.dist = positive(n.dist * s)
    else:
        raise ValueError(f"Unknown length_scaling mode: {mode}")

    renorm = str(cfg.get("renormalize_root_height", "none") or "none").lower()
    if renorm == "to_base":
        h = root_height(t)
        if h > 0:
            scale_all_edges(t, base_height / h, protected=protected_nodes)

# Output and metadata
def write_outputs(base_tree_path: str, base_tree: Tree, cfg: dict, anchors: Set[str]):
    out_dir = cfg["out_dir"]
    trees_dir = os.path.join(out_dir, "trees")
    meta_dir = os.path.join(out_dir, "metadata")
    ensure_dir(out_dir)
    ensure_dir(trees_dir)
    ensure_dir(meta_dir)
    copy_if_needed(base_tree_path, os.path.join(out_dir, "base_tree.nwk"))
    write_yaml(cfg, os.path.join(meta_dir, "config.yaml"))
    base_leaves = get_leaf_names(base_tree)
    base_h = root_height(base_tree)
    n_trees = int(cfg["n_trees"])
    fn_template = cfg.get("filename_template", "sim_{:03d}.nwk")
    contract_degree2 = bool(cfg.get("contract_degree2", False))
    combined_newicks: List[str] = []
    summary_rows: List[List] = []
    removed_rows: List[dict] = []
    for i in range(n_trees):
        t = base_tree.copy(method="deepcopy")
        if contract_degree2:
            contract_unary_nodes(t)
        apply_contractions(t, cfg)
        apply_topology_noise(t, cfg, anchors)
        apply_length_scaling(t, cfg, anchors, base_h)
        fname = fn_template.format(i + 1)
        out_path = os.path.join(trees_dir, fname)
        t.write(format=1, outfile=out_path)
        nwk_str = t.write(format=1).strip()
        combined_newicks.append(nwk_str)
        summary_rows.append([
            fname,
            len(base_leaves),
            cfg.get("topology_noise", "none"),
            int(cfg.get("nni_moves", 0)),
            float(cfg.get("swap_fraction", 0.0)),
            cfg.get("length_scaling", "none"),
            json.dumps(cfg.get("length_scale_params", {}) or {}),
            cfg.get("renormalize_root_height", "none"),
            float(root_height(t)),
        ])
        removed_rows.append({
            "tree_file": fname,
            "kept_leaves": list(base_leaves),
            "removed_leaves": [],
            "construction": "full_tree_copy",
            "anchors": sorted(list(anchors)),
        })
    combined_path = cfg.get("combined_output_file")
    if combined_path:
        combined_path = os.path.join(out_dir, combined_path)
        fmt = str(cfg.get("combined_output_format", "newick") or "newick").lower()
        if fmt == "nexus":
            with open(combined_path, "w", encoding="utf-8") as f:
                f.write("#NEXUS\nBegin trees;\n")
                for i, nwk in enumerate(combined_newicks, 1):
                    tree_name = os.path.splitext(fn_template.format(i))[0]
                    f.write(f"  Tree {tree_name} = {nwk}\n")
                f.write("End;\n")
        else:
            with open(combined_path, "w", encoding="utf-8") as f:
                for nwk in combined_newicks:
                    f.write(nwk + "\n")
    if bool(cfg.get("emit_metadata", True)):
        write_csv(
            ["tree_file", "n_leaves", "topology_noise", "nni_moves", "swap_fraction",
             "length_scaling", "length_scale_params", "renormalize_root_height", "tree_height"],
            summary_rows,
            os.path.join(meta_dir, "summary.csv"),
        )
        cov_rows = [[leaf, n_trees] for leaf in sorted(base_leaves)]
        write_csv(["leaf", "count"], cov_rows, os.path.join(meta_dir, "leaf_coverage.csv"))
        write_jsonl(removed_rows, os.path.join(meta_dir, "removed_items.jsonl"))
    if bool(cfg.get("zip_output", False)):
        zip_base = os.path.abspath(out_dir).rstrip(os.sep)
        shutil.make_archive(zip_base, "zip", out_dir)

# Config defaults
def resolve_defaults(cfg_in: dict) -> dict:
    cfg = dict(cfg_in)
    if "base_tree_path" not in cfg:
        raise ValueError("config missing 'base_tree_path'")
    if "out_dir" not in cfg:
        raise ValueError("config missing 'out_dir'")
    cfg.setdefault("random_seed", 7)
    cfg.setdefault("n_trees", 30)
    cfg.setdefault("anchor_taxa_count", 0)
    cfg.setdefault("anchors_explicit", None)
    cfg.setdefault("topology_noise", "none")
    cfg.setdefault("swap_fraction", 0.0)
    cfg.setdefault("nni_moves", 0)
    cfg.setdefault("protect_anchors_in_noise", True)
    cfg.setdefault("length_scaling", "none")
    cfg.setdefault("length_scale_params", {"mu": 0.0, "sigma": 0.2})
    cfg.setdefault("preserve_paths_between_anchors", False)
    cfg.setdefault("renormalize_root_height", "none")
    cfg.setdefault("length_scale_clip_sigma", 3.0)   # NEW: clip lognormal at +/- N*sigma
    cfg.setdefault("filename_template", "sim_{:03d}.nwk")
    cfg.setdefault("combined_output_file", None)
    cfg.setdefault("combined_output_format", "newick")
    cfg.setdefault("emit_metadata", True)
    cfg.setdefault("zip_output", False)
    cfg.setdefault("contract_degree2", False)
    cfg["n_trees"] = int(cfg["n_trees"])
    if cfg["n_trees"] <= 0:
        raise ValueError("n_trees must be > 0")
    cfg["random_seed"] = int(cfg["random_seed"])
    cfg["swap_fraction"] = float(cfg["swap_fraction"])
    cfg["nni_moves"] = float(cfg["nni_moves"])
    cfg["anchor_taxa_count"] = int(cfg["anchor_taxa_count"])
    if cfg["swap_fraction"] < 0.0:
        raise ValueError("swap_fraction must be >= 0")
    return cfg

def main():
    ap = argparse.ArgumentParser(description="Generate noisy trees (same leaves) from a base tree.")
    ap.add_argument("--config", required=True, help="Path to YAML config file.")
    args = ap.parse_args()
    cfg_raw = read_yaml(args.config)
    cfg = resolve_defaults(cfg_raw)
    random.seed(cfg["random_seed"])

    # Visible confirmation that the clip is active
    _cs = float(cfg.get("length_scale_clip_sigma", 3.0))
    _sg = float((cfg.get("length_scale_params", {}) or {}).get("sigma", 0.2))
    if _cs > 0:
        lo, hi = math.exp(-_cs*_sg), math.exp(_cs*_sg)
        print(f"[gen_noisy_trees] CLIP ACTIVE: multipliers limited to [{lo:.3f}, {hi:.3f}] "
              f"(clip_sigma={_cs}, sigma={_sg})", file=sys.stderr)
    else:
        print(f"[gen_noisy_trees] CLIP DISABLED (length_scale_clip_sigma=0)", file=sys.stderr)

    ensure_dir(cfg["out_dir"])
    ensure_dir(os.path.join(cfg["out_dir"], "trees"))
    ensure_dir(os.path.join(cfg["out_dir"], "metadata"))
    base_tree_path = cfg["base_tree_path"]
    base_tree = load_tree_with_positive_lengths(base_tree_path, eps=1e-8)
    base_leaves = get_leaf_names(base_tree)
    if len(base_leaves) < 2:
        raise ValueError(f"Base tree has too few leaves ({len(base_leaves)}).")
    anchors_explicit = cfg.get("anchors_explicit")
    if anchors_explicit:
        anchors = set(map(str, anchors_explicit))
        missing = anchors - set(base_leaves)
        if missing:
            raise ValueError(f"anchors_explicit contains taxa not in base tree: {sorted(missing)}")
    else:
        anchors = choose_anchor_taxa(base_leaves, cfg.get("anchor_taxa_count", 0))
    cfg["anchors_explicit"] = sorted(list(anchors))
    write_outputs(base_tree_path, base_tree, cfg, anchors)
    print(f"Done. Wrote {cfg['n_trees']} trees to: {os.path.join(cfg['out_dir'], 'trees')}")
    if cfg.get("emit_metadata", True):
        print(f"Metadata written to: {os.path.join(cfg['out_dir'], 'metadata')}")

if __name__ == "__main__":
    main()