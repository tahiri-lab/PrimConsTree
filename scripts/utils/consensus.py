import platform
import subprocess
import timeit

import ete3
from Bio import Phylo
from Bio.Phylo.Consensus import majority_consensus

from primconstree import primconstree

from .trees import map_from_fact, phylo_to_ete3, read_trees, set_cst_length

# FACT (Linux binaries)
# Path to fdct (from fact repo) compiled binaries
PATH_TO_FACT1 = "scripts/tools/fact"  # FACT compiled binary
PATH_TO_FACT2 = "scripts/tools/fact2"  # FACT2 compiled binary

# FDCT_new (source repo as submodule) For macOS
FDCT_NEW_DIR = "scripts/tools/external/FDCT_new"
FDCT_NEW_BIN = f"{FDCT_NEW_DIR}/fdct_new:"

def fdct(input_file, cst):
    sysname = platform.system()
    if sysname == "Darwin":
        cmd = [FDCT_NEW_BIN, input_file]
        result = subprocess.run(cmd, capture_output=True, text=True, check=True)

        out = result.stdout.strip()
        cons = ete3.Tree(out if out.endswith(";") else out + ";", format=1)
        return set_cst_length(cons, cst)
    else:
        cmd = [PATH_TO_FACT2, "freq", input_file]
        result = subprocess.run(cmd, capture_output=True, text=True)
        cons = ete3.Tree(map_from_fact(result.stdout.replace("\n", ";")))
        return set_cst_length(cons, cst)


def maj_plus(input_file, cst):
    if platform.system() == "Darwin":
        raise RuntimeError("maj_plus depends on FACT1 script/binary (Linux). Run on Linux or provide a mac build.")
    cmd = ["./scripts/tools/fact1.sh", PATH_TO_FACT1, input_file, "100000000"]
    result = subprocess.run(cmd, capture_output=True, text=True)
    cons = ete3.Tree(map_from_fact(result.stdout.replace("\n", ";")))
    return set_cst_length(cons, cst)


def pct(input_trees, **args):
    if args.get("old_prim") == True:
        args.pop("old_prim", None)
        return primconstree(input_trees, ["min_avg_len", "max_edge_freq"], **args)
    else:
        args.pop("old_prim", None)
        return primconstree(
            input_trees,
            ["max_edge_freq", "max_nfreq_out", "max_nfreq_in"],
            **args,
        )


def consensus(
    filename: str, alg: str, coal: float, **args
) -> tuple[ete3.Tree, timeit.Timer]:
    """Compute the consensus tree from a list of input trees using the specified algorithm

    Args:
        filename (str): appropriate input file for the consensus method
        alg (str): algorithm to use (pct, old_pct, maj)
        coal (float): coalescence rate, used to attache average edge length
        args: additional parameters relevant to the algorithm

    Returns:
        tuple: consensus, timit timer for benchmark
    """
    if alg == "pct":
        input_trees = read_trees(filename)
        cons = pct(input_trees, **args)
        tm = timeit.Timer(lambda: pct(input_trees, **args))
        return cons, tm

    if alg == "maj":
        input_trees = list(Phylo.parse(filename, "newick"))
        bio_cons = majority_consensus(input_trees, 0)
        cons = phylo_to_ete3(bio_cons)
        tm = timeit.Timer(lambda: majority_consensus(input_trees, 0))
        return cons, tm

    if alg == "fdct":
        tm = timeit.Timer(lambda: fdct(filename, 1))
        if args.get("avg") == True:
            return fdct(filename, 1 / coal), tm
        else:
            return fdct(filename, args.get("cst", 1)), tm

    if alg == "maj_plus":
        tm = timeit.Timer(lambda: maj_plus(filename, 1))
        if args.get("avg") == True:
            return maj_plus(filename, 1 / coal), tm
        else:
            return maj_plus(filename, args.get("cst", 1)), tm

    raise ValueError(f"Unknown algorithm {alg}")
