#!/usr/bin/env python3
"""Copy the reference set and subclass profiles of a finished tree project into this repository.

Usage: import_reference.py nrdj|nrdd PROJECT_DIR

Copies the trimmed alignment, tree, IQ-TREE report and taxonomy to trees/<name>/ and the subclass
profiles to hmm/, and prints the source commit for the README.
Alignment names, tree leaves and taxonomy names must be identical.
The two top levels of the taxonomy are added here.
"""

import pathlib
import shutil
import subprocess
import sys

from Bio import Phylo, SeqIO

REPO = pathlib.Path(__file__).resolve().parent.parent
TOP = {"nrdj": "RNR+GRE;NrdABJ;", "nrdd": "RNR+GRE;NrdD+GRE;"}


def main():
    name, project = sys.argv[1], pathlib.Path(sys.argv[2])
    if name not in ("nrdj", "nrdd"):
        sys.exit("name must be nrdj or nrdd")
    data = project / "data"
    out = REPO / "trees" / name
    out.mkdir(exist_ok=True)

    tree = Phylo.read(data / "seqtree/lgr10.treefile", "newick")
    leaves = {leaf.name for leaf in tree.get_terminals()}
    aln = {r.id for r in SeqIO.parse(data / "seqtree/trimmed.faa", "fasta")}
    taxonomy = {line.split("\t")[0] for line in (data / f"{name}.taxonomy.tsv").read_text().splitlines()}
    if not leaves == aln == taxonomy:
        sys.exit("Alignment, tree and taxonomy names differ")

    shutil.copy(data / "seqtree/trimmed.faa", out / f"{name}.alnfaa")
    shutil.copy(data / "seqtree/lgr10.treefile", out / f"{name}.newick")
    shutil.copy(data / "seqtree/lgr10.iqtree", out / f"{name}.iqtree")
    with open(out / f"{name}.taxonomy.tsv", "w") as f:
        for line in (data / f"{name}.taxonomy.tsv").read_text().splitlines():
            leaf, label = line.split("\t")
            f.write(f"{leaf}\t{TOP[name]}{label}\n")
    for hmm in sorted((data / "profiles").glob("*.hmm")):
        shutil.copy(hmm, REPO / "hmm" / hmm.name)

    commit = subprocess.check_output(["git", "-C", str(project), "rev-parse", "HEAD"], text=True).strip()
    print(f"{len(leaves)} leaves, source commit {commit}")


if __name__ == "__main__":
    main()
