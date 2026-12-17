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
NRDJ = ["NrdJ"] + [f"NrdJ{x}" for x in ("m", "n", "d", "k", "o", "ab", "g")]
NRDD = ["NrdD"] + [f"NrdD{x}" for x in "cdfhknop"]
DECOYS = ["R2lox", "GRE"]

COLUMNS = ["target", "hmm", "refseqfile", "refphylogeny", "model", "alignmethod", "taxonomy", "reftreename"]


def epa_model(report):
    """LG+R10 (+I if fitted) with IQ-TREE's fitted values, in the parameterisation of RAxML-NG and EPA-NG."""
    text = report.read_text()
    found = re.search(r"Proportion of invariable sites: ([\d.]+)", text)
    pinv = float(found[1]) if found else 0.0
    line = re.search(r"Site proportion and rates: (.+)", text)[1]
    categories = [(float(p), float(r)) for p, r in re.findall(r"\(([\d.]+),([\d.]+)\)", line)]
    # IQ-TREE's proportions include the invariable sites and its rates are per site overall;
    # RAxML-NG wants both relative to the variable sites only
    total = sum(p for p, _ in categories)
    weights = "/".join(f"{p / total:.6f}" for p, _ in categories)
    rates = "/".join(f"{r * (1 - pinv):.6f}" for _, r in categories)
    invariable = f"+IU{{{pinv}}}" if found else ""
    return f"LG+R{len(categories)}{{{rates}}}{{{weights}}}{invariable}"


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

    def tree(name, reftreename, alignmethod="hmmer"):
        return {
            "refseqfile": path(f"trees/{name}/{name}.alnfaa"),
            "refphylogeny": path(f"trees/{name}/{name}.newick"),
            "model": epa_model(REPO / f"trees/{name}/{name}.iqtree"),
            "alignmethod": alignmethod,
            "taxonomy": path(f"trees/{name}/{name}.taxonomy.tsv"),
            "reftreename": reftreename,
        }

    sets = [(NRDAB, tree("nrdab", "NrdAB")), (NRDJ, tree("nrdj", "NrdJ")), (NRDD, tree("nrdd", "NrdD"))]

    out = csv.DictWriter(sys.stdout, COLUMNS, lineterminator="\n")
    out.writeheader()
    for targets, columns in sets:
        for target in targets:
            out.writerow({"target": target, "hmm": path(f"hmm/{target}.hmm"), **columns})
    for target in DECOYS:
        out.writerow({"target": target, "hmm": path(f"hmm/{target}.hmm")})


if __name__ == "__main__":
    main()
