"""Implementation of metrics to compare trees"""

import math
import subprocess
from io import StringIO
from itertools import combinations
from math import sqrt

import ete3
from Bio.Phylo._io import read

from .kcdist import KC_dist


def per_tree_tqd(input_trees, consensus, exec_name):
    vals = []
    max_dist = 2 * math.comb(
        len(consensus.get_leaves()), 3 if exec_name == "triplet_dist" else 4
    )

    for i, tree in enumerate(input_trees, 1):
        cmd = [
            "./scripts/tools/tqdist.sh",
            exec_name,
            tree.write(format=9),
            consensus.write(format=9),
        ]
        result = subprocess.run(cmd, capture_output=True, text=True)

        if result.returncode != 0:
            vals.append((i, None, None, result.stderr.strip()))
            continue

        out = result.stdout.strip()
        raw = float(out)
        norm = raw / max_dist
        vals.append((i, raw, norm, ""))

    return vals

def average_rf(input_trees: list[ete3.Tree], consensus: ete3.Tree) -> float:
    """Compute the average normalized Robinson and Foulds distance between the input trees and the consensus

    Args:
        input_trees (list[ete3.Tree]): the list of input trees
        consensus (ete3.Tree): the consensus computed with any algorithm

    Return:
        float: the average normalized rf distance
    """
    rf_sum = 0
    for tree in input_trees:
        rf, max_rf = tree.robinson_foulds(consensus, unrooted_trees=True)[:2]
        rf_sum += rf / max_rf
    return rf_sum / len(input_trees)


def average_kc(
    input_trees: list[ete3.Tree], consensus: ete3.Tree, lamb: float
) -> float:
    dist = 0
    cons = consensus.write()
    for t in input_trees:
        dist += KC_dist(cons, t.write(), lamb)
    return dist / len(input_trees)


def average_tqd(input_trees: list[ete3.Tree], consensus: ete3.Tree, exec: str) -> float:
    """Compute the average triplet/quartet distance between the input trees and the consensus

    Args:
        input_trees (list[ete3.Tree]): the list of input trees
        consensus (ete3.Tree): the consensus computed with any algorithm
        exec (str): quartet_dist | triplet_dist

    Return:
        float: the average triplet/quartet distance
    """
    dist = 0.0
    minus = 0
    max_dist = 2 * math.comb(
        len(consensus.get_leaves()), 3 if exec == "triplet_dist" else 4
    )

    print(f"[{exec}] consensus head:", consensus.write(format=9)[:120])
    
    for tree in input_trees:
        cmd = [
            "./scripts/tools/tqdist.sh",
            exec,
            tree.write(format=9),
            consensus.write(format=9),
        ]
        result = subprocess.run(cmd, capture_output=True, text=True)

        try:
            if result.returncode != 0:
                raise RuntimeError(result.stderr.strip())

            out = result.stdout.strip()
            if not out:
                raise ValueError("Empty stdout from tqdist executable")

            dist += float(out) / max_dist

        except Exception:
            print(
                f"WARNING error computing the {exec} distance metric !!!!\n"
                f"executable stderr: '{result.stderr.strip()}'\n"
                f"stdout: '{result.stdout.strip()}'"
            )
            print("Consensus:", consensus.write())
            print("Tree:", tree.write())
            print()
            minus += 1

    valid = len(input_trees) - minus
    if valid == 0:
        print(f"WARNING: all {exec} computations failed; returning NaN")
        return float("nan")
    
    return dist / valid

def average_td(input_trees: list[ete3.Tree], consensus: ete3.Tree) -> float:
    """Compute the average triplet distance between the input trees and the consensus

    Args:
        input_trees (list[ete3.Tree]): the list of input trees
        consensus (ete3.Tree): the consensus computed with any algorithm

    Return:
        float: the average triplet distance
    """
    return average_tqd(input_trees, consensus, "triplet_dist")


def average_qd(input_trees: list[ete3.Tree], consensus: ete3.Tree) -> float:
    """Compute the average quartet distance between the input trees and the consensus

    Args:
        input_trees (list[ete3.Tree]): the list of input trees
        consensus (ete3.Tree): the consensus computed with any algorithm

    Return:
        float: the average quartet distance
    """
    return average_tqd(input_trees, consensus, "quartet_dist")


def bsd(t1: ete3.Tree, t2: ete3.Tree, normalize: bool = True) -> float:
    """Compute the Branch Score Distance between two trees with branch length

    Args:
        t1 (ete3.Tree): tree to compare
        t2 (ete3.Tree): tree to compare
        normalize (bool): if True, the distance between each bipartition is normalized with respect to the lenght of its tree

    Return:
        float: the bsd between t1 and t2
    """
    # Get distance of each bipartition in each tree
    dist_t1 = {}
    for node in t1.traverse():
        if node.up:
            clade = frozenset(node.get_leaf_names())
            dist_t1[clade] = node.dist
    size_t1 = sum(dist_t1.values()) if normalize else 1

    dist_t2 = {}
    for node in t2.traverse():
        if node.up:
            clade = frozenset(node.get_leaf_names())
            dist_t2[clade] = node.dist
    size_t2 = sum(dist_t2.values()) if normalize else 1

    # Fill the bipartition missing in one tree with 0
    for n in dist_t1:
        if n not in dist_t2:
            dist_t2[n] = 0
    for n in dist_t2:
        if n not in dist_t1:
            dist_t1[n] = 0

    # Compute the distance
    diffs = [((dist_t1[n] / size_t1) - (dist_t2[n] / size_t2)) ** 2 for n in dist_t1]
    return sqrt(sum(diffs))


def average_bsd(
    input_trees: list[ete3.Tree], consensus: ete3.Tree, normalize: bool = True
) -> float:
    """Compute the average Branch Score Distance between the input trees and the consensus

    Args:
        input_trees (list[ete3.Tree]): the list of input trees
        consensus (ete3.Tree): the consensus computed with any algorithm
        normalize (bool): if True, distance between 2 trees is normalized with respect to the total length of each tree

    Return:
        float: the average normalized bsd distance
    """
    total = 0
    for tree in input_trees:
        total += bsd(tree, consensus, normalize)
    return total / len(input_trees)


def distance(
    input_trees: list[ete3.Tree], consensus: ete3.Tree, metric: str, **args
) -> float:
    """Compute the average for a given metric

    Args:
        input_trees (list[ete3.Tree]): the list of input trees
        consensus (ete3.Tree): the consensus computed with any algorithm
        metric (str): the desired distance measure

    Return:
        float: the value for the metric
    """
    if metric == "rf":
        return average_rf(input_trees, consensus)

    if metric == "bsd":
        return average_bsd(input_trees, consensus)

    if metric == "tdist":
        return average_td(input_trees, consensus)

    if metric == "qdist":
        return average_qd(input_trees, consensus)

    if metric == "kcdist":
        if "lamb" in args:
            return average_kc(input_trees, consensus, args["lamb"])
        else:
            raise Exception("Missing lambda parameter <lamb> for kc distance")

    raise NotImplementedError()
