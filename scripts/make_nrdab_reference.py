#!/usr/bin/env python3
"""Build trees/nrdab/ from a run directory in rnr_concat_phylo.

Usage: make_nrdab_reference.py SOURCE_DIR OUT_DIR
"""

import collections
import re
import sys

TOP = "RNR+GRE;NrdABJ;"
PREFIX = "nrdab_consistent_200_0.75_NrdAB_concat_plus_NrdArBr_plus_NrdJ.co.BLOSUM30.bmge"
AB_NAME = re.compile(r"^(.+?)_[ABHIR]+_([A-Za-z]+)__(GC[AF]_.+)$")
J_NAME = re.compile(r"^(.+?)_(NrdJ(?:k|o|a_b))_(GC[AF]_.+)$")


def parse(name):
    """Return (name without classification, old classification)."""
    if m := J_NAME.match(name):
        return f"{m[1]}_{m[3]}", m[2].replace("a_b", "a+b")
    if m := AB_NAME.match(name):
        # Capitals H, I and R stand for other genes next to nrdA and nrdB
        return f"{m[1]}_{m[3]}", re.sub("[HIR]", "", m[2])
    sys.exit(f"Unrecognised sequence name: {name}")


def subclass(old):
    """Subclass if the A and B labels agree, otherwise None."""
    if old in ("EF", "FE"):
        return "EF"
    m = re.fullmatch(r"A([a-z])B([a-z])|B([a-z])A([a-z])", old)
    if not m:
        sys.exit(f"Unrecognised classification: {old}")
    first, second = [g for g in m.groups() if g]
    return first if first == second else None


def clades(newick):
    leaves, found, starts = [], [], []
    for token in re.finditer(r"\(|\)[^,():;]*|([^,():;]+):|:[^,();]+|,|;", newick):
        if token[0] == "(":
            starts.append(len(leaves))
        elif token[0].startswith(")"):
            found.append(frozenset(leaves[starts.pop() :]))
        elif token[1]:
            leaves.append(token[1])
    return frozenset(leaves), found


def main(source, out):
    with open(f"{source}/{PREFIX}.alnfaa") as f:
        alignment = f.read()
    with open(f"{source}/{PREFIX}.iqtree.LGR10I.treefile") as f:
        newick = f.read()
    with open(f"{source}/{PREFIX}.iqtree.LGR10I.iqtree") as f:
        report = f.read()

    # IQ-TREE writes "@" and "+" as "_"
    raw = {re.sub(r"[@+]", "_", n): n for n in re.findall(r"^>(.+)$", alignment, re.M)}
    leaves, found = clades(newick)
    assert leaves == set(raw), "alignment and tree names differ"

    new, old = {}, {}
    for name in raw:
        new[name], old[name] = parse(name)
    assert len(set(new.values())) == len(new), "names are not unique without classification"

    outgroup = {n for n in leaves if old[n].startswith("NrdJ")}
    # Rooted on the outgroup
    rooted = [leaves - c if c & outgroup else c for c in found]
    rooted = [c for c in rooted if not c & outgroup]

    taxonomy = {n: f"{TOP}NrdJ;{old[n].replace('NrdJa+b', 'NrdJab')}" for n in outgroup}
    labelled = collections.defaultdict(set)
    for n in leaves - outgroup:
        labelled[subclass(old[n])].add(n)
    labelled.pop(None, None)

    for x, members in labelled.items():
        # z is not monophyletic, so only the sequences already labelled z get it
        if x != "z":
            members = min((c for c in rooted if members <= c), key=len)
        for n in members:
            assert n not in taxonomy, f"subclass clades overlap at {n}"
            taxonomy[n] = f"{TOP}NrdAB;NrdEF" if x == "EF" else f"{TOP}NrdAB;NrdAB{x}"

    for n in leaves - set(taxonomy):
        taxonomy[n] = f"{TOP}NrdAB"

    renamed = {raw[n]: new[n] for n in leaves}
    alignment = re.sub(r"^>(.+)$", lambda m: ">" + renamed[m[1]], alignment, flags=re.M)
    newick = re.sub(r"(?<=[(,])[^(),:;]+(?=:)", lambda m: new[m[0]], newick)
    longest_first = sorted({**{raw[n]: new[n] for n in leaves}, **new}.items(), key=lambda p: -len(p[0]))
    for before, after in longest_first:
        report = report.replace(before, after)

    with open(f"{out}/nrdab.alnfaa", "w") as f:
        f.write(alignment)
    with open(f"{out}/nrdab.newick", "w") as f:
        f.write(newick)
    with open(f"{out}/nrdab.iqtree", "w") as f:
        f.write(report)
    with open(f"{out}/nrdab.taxonomy.tsv", "w") as f:
        f.writelines(f"{new[n]}\t{taxonomy[n]}\n" for n in sorted(leaves, key=new.get))

    for label, count in sorted(collections.Counter(taxonomy.values()).items()):
        print(f"{count:5d}  {label}")


if __name__ == "__main__":
    main(*sys.argv[1:])
