import cmd
import platform
import subprocess
import timeit
import tempfile
import json
import re
import ete3

from pathlib import Path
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
FDCT_NEW_BIN = f"{FDCT_NEW_DIR}/fdct_new"

def strip_internal_labels_and_lengths(t: ete3.Tree) -> ete3.Tree:
    tc = t.copy(method="deepcopy")
    for node in tc.traverse():
        if not node.is_leaf():
            node.name = ""
        node.dist = 0.0
    return tc


def make_numeric_nexus_from_newick_file(input_file: str):
    lines = [l.strip() for l in Path(input_file).read_text().splitlines() if l.strip()]

    taxa = set()
    trees = []
    for nwk in lines:
        if not nwk.endswith(";"):
            nwk += ";"
        t = ete3.Tree(nwk, format=1)
        for leaf in t.iter_leaves():
            taxa.add(leaf.name)
        trees.append(t)

    taxa = sorted(taxa)
    name_to_id = {name: str(i + 1) for i, name in enumerate(taxa)}
    id_to_name = {v: k for k, v in name_to_id.items()}

    tmpdir = Path(tempfile.mkdtemp(prefix="fdct_"))
    nexus_path = tmpdir / "input_numeric.nexus"
    map_path = tmpdir / "taxon_map.json"

    with nexus_path.open("w", encoding="utf-8") as f:
        f.write("#NEXUS\n")
        f.write("BEGIN TREES;\n")
        f.write("TRANSLATE\n")
        for i, taxon in enumerate(taxa, 1):
            comma = "," if i < len(taxa) else ""
            f.write(f"  {i} {taxon}{comma}\n")
        f.write(";\n")

        for i, t in enumerate(trees, 1):
            tc = strip_internal_labels_and_lengths(t)

            for leaf in tc.iter_leaves():
                leaf.name = name_to_id[leaf.name]

            nwk_num = tc.write(format=9).strip()
            if not nwk_num.endswith(";"):
                nwk_num += ";"

            f.write(f"  TREE t{i} = {nwk_num}\n")

        f.write("END;\n")

    map_path.write_text(
        json.dumps({"name_to_id": name_to_id, "id_to_name": id_to_name}, indent=2)
    )
    return nexus_path, id_to_name, tmpdir

def remap_numeric_tree_labels(newick_str: str, id_to_name: dict[str, str]) -> str:
    """
    Replace numeric taxon labels in a Newick string with original names.
    Only leaf labels should be numeric in this workflow.
    """
    for num in sorted(id_to_name.keys(), key=lambda x: int(x), reverse=True):
        newick_str = re.sub(rf'(?<=[(,]){re.escape(num)}(?=[:),;])', id_to_name[num], newick_str)
    return newick_str

def fdct(input_file, cst):
    sysname = platform.system()

    if Path(FDCT_NEW_BIN).exists():
        nexus_path, id_to_name, tmpdir = make_numeric_nexus_from_newick_file(input_file)

        fdct_dir = Path(FDCT_NEW_DIR).resolve()
        fdct_bin = (fdct_dir / "fdct_new").resolve()
        oup_path = fdct_dir / "oup.txt"

        if oup_path.exists():
            oup_path.unlink()

        cmd = [str(fdct_bin), "freq", str(nexus_path.resolve())]
        result = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            check=True,
            cwd=str(fdct_dir),   # <- clave
        )

        if not oup_path.exists():
            raise RuntimeError(
                f"FDCT_new did not create {oup_path}. "
                f"stdout={result.stdout!r}, stderr={result.stderr!r}"
            )

        out = oup_path.read_text(encoding="utf-8").strip()
        if not out:
            raise RuntimeError(
                f"FDCT_new produced empty oup.txt. "
                f"stdout={result.stdout!r}, stderr={result.stderr!r}"
            )

        lines = [line.strip() for line in out.splitlines() if line.strip()]
        out = lines[-1]

        if not out.endswith(";"):
            out += ";"

        out = remap_numeric_tree_labels(out, id_to_name)

        if "(" not in out or ")" not in out:
            raise RuntimeError(
                "FDCT_new oup.txt did not contain a valid Newick tree. "
                f"oup.txt={out!r}, stdout={result.stdout!r}, stderr={result.stderr!r}"
            )

        cons = ete3.Tree(out, format=1)
        return set_cst_length(cons, cst)

    else:
        cmd = [PATH_TO_FACT2, "freq", input_file]
        result = subprocess.run(cmd, capture_output=True, text=True)
        cons = ete3.Tree(map_from_fact(result.stdout.replace("\n", ";")))
        return set_cst_length(cons, cst)
    
def maj_plus(input_file, cst):
    if Path(FDCT_NEW_BIN).exists():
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
    print("\n[consensus] --------------------------------")
    print(f"[consensus] filename = {filename}")
    print(f"[consensus] alg = {alg}")
    print(f"[consensus] coal = {coal}")
    print(f"[consensus] args = {args}")
    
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
