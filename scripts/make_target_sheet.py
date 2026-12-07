#!/usr/bin/env python3
"""Write the nf-core/phyloplace target sheet to stdout.

Usage: make_target_sheet.py [--local] [REF]

REF is the git branch or tag the sheet's URLs point to (default: master).
With --local the sheet points to the files of this working copy instead.
"""

import argparse
import csv
import pathlib
import re
import sys

REPO = pathlib.Path(__file__).resolve().parent.parent
URL = "https://raw.githubusercontent.com/erikrikarddaniel/rnr-subclassification"

NRDAB = (
    ["NrdA"] + [f"NrdA{x}" for x in "eghiknqrz"] + ["NrdE"]
    + ["NrdB"] + [f"NrdB{x}" for x in "eg"] + [f"NrdBh{i}" for i in range(1, 5)]
    + [f"NrdB{x}" for x in "iknqrz"] + ["NrdF"]
)
DECOYS = ["R2lox"]

COLUMNS = ["target", "hmm", "refseqfile", "refphylogeny", "model", "alignmethod", "taxonomy", "reftreename"]


def epa_model(report):
    """LG+R10+I with IQ-TREE's fitted values, in the parameterisation of RAxML-NG and EPA-NG."""
    text = report.read_text()
    pinv = float(re.search(r"Proportion of invariable sites: ([\d.]+)", text)[1])
    line = re.search(r"Site proportion and rates: (.+)", text)[1]
    categories = [(float(p), float(r)) for p, r in re.findall(r"\(([\d.]+),([\d.]+)\)", line)]
    # IQ-TREE's proportions include the invariable sites and its rates are per site overall;
    # RAxML-NG wants both relative to the variable sites only
    total = sum(p for p, _ in categories)
    weights = "/".join(f"{p / total:.6f}" for p, _ in categories)
    rates = "/".join(f"{r * (1 - pinv):.6f}" for _, r in categories)
    return f"LG+R{len(categories)}{{{rates}}}{{{weights}}}+IU{{{pinv}}}"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("ref", nargs="?", default="master")
    parser.add_argument("--local", action="store_true")
    args = parser.parse_args()
    base = str(REPO) if args.local else f"{URL}/{args.ref}"

    def path(relative):
        if not (REPO / relative).is_file():
            sys.exit(f"Missing file: {relative}")
        return f"{base}/{relative}"

    nrdab = {
        "refseqfile": path("trees/nrdab/nrdab.alnfaa"),
        "refphylogeny": path("trees/nrdab/nrdab.newick"),
        "model": epa_model(REPO / "trees/nrdab/nrdab.iqtree"),
        "alignmethod": "hmmer",
        "taxonomy": path("trees/nrdab/nrdab.taxonomy.tsv"),
        "reftreename": "NrdAB",
    }

    out = csv.DictWriter(sys.stdout, COLUMNS, lineterminator="\n")
    out.writeheader()
    for target in NRDAB:
        out.writerow({"target": target, "hmm": path(f"hmm/{target}.hmm"), **nrdab})
    for target in DECOYS:
        out.writerow({"target": target, "hmm": path(f"hmm/{target}.hmm")})


if __name__ == "__main__":
    main()
