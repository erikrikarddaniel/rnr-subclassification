#!/usr/bin/env python3
"""Give the NrdE/NrdF sequences of trees/nrdab a group (NrdEF1, NrdEF2, NrdEF3) in the taxonomy.

Usage: assign_nrdef_groups.py SOURCE_DIR PROFILE_DIR OUT_DIR
Run after make_nrdab_reference.py; running it again gives the same result.

The NrdB part of each NrdE/NrdF sequence is searched with the NrdF1, NrdF2, NrdF2q, NrdF2v and NrdF3 profiles.
The best scoring profile decides the group, with NrdF2q and NrdF2v counted as NrdF2.
NrdE has only one group, so the NrdF group names the pair.
NrdF2q and NrdF2v (class Ie) are also named, as `NrdEF2;NrdEF2q` and `NrdEF2;NrdEF2v`.
The script stops unless every group and NrdF2v are clades of the tree, and unless the NrdF2q sequences carry QSK and the NrdF2v sequences VPK
where the other groups have a conserved glutamate.
"""

import collections
import importlib.util
import pathlib
import re
import subprocess
import sys
import tempfile

source, profiles, out = (pathlib.Path(a) for a in sys.argv[1:4])
spec = importlib.util.spec_from_file_location("ref", pathlib.Path(__file__).with_name("make_nrdab_reference.py"))
ref = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ref)

PROFILES = ["NrdF1", "NrdF2", "NrdF2q", "NrdF2v", "NrdF3"]
taxonomy = dict(line.rstrip("\n").split("\t") for line in open(out / "nrdab.taxonomy.tsv"))
ef = {n for n, t in taxonomy.items() if t.startswith(ref.TOP + "NrdAB;NrdEF")}

sequences, name = {}, None
for line in open(source / "s250_add_missing_subclasses.d" / "nrdab_consistent_200_0.75_NrdB.co.alnfaa"):
    if line.startswith(">"):
        name = ref.parse(re.sub(r"[@+]", "_", line[1:].strip()))[0]
        sequences[name] = []
    else:
        sequences[name].append(line.strip().replace("-", ""))
assert ef <= set(sequences), "NrdB sequences are missing for some NrdE/NrdF leaves"

best = {}
with tempfile.TemporaryDirectory() as tmp:
    faa = pathlib.Path(tmp) / "nrdb.faa"
    faa.write_text("".join(f">{n}\n{''.join(sequences[n])}\n" for n in sorted(ef)))
    for profile in PROFILES:
        tbl = pathlib.Path(tmp) / f"{profile}.tbl"
        subprocess.run(["hmmsearch", "--tblout", str(tbl), str(profiles / f"{profile}.hmm"), str(faa)], stdout=subprocess.DEVNULL, check=True)
        for line in open(tbl):
            if not line.startswith("#"):
                fields = line.split()
                if fields[0] not in best or float(fields[5]) > best[fields[0]][1]:
                    best[fields[0]] = (profile, float(fields[5]))
assert set(best) == ef, "some NrdE/NrdF leaves match no NrdF profile"
group = {n: "NrdEF" + re.match(r"NrdF(\d)", best[n][0])[1] for n in ef}
subgroup = {n: best[n][0] for n in ef if best[n][0] in ("NrdF2q", "NrdF2v")}

# Ie motif: columns where NrdF1, plain NrdF2 and NrdF3 are conserved glutamates and every NrdF2q and NrdF2v sequence differs
with tempfile.TemporaryDirectory() as tmp:
    faa, sto = pathlib.Path(tmp) / "nrdb.faa", pathlib.Path(tmp) / "nrdb.sto"
    faa.write_text("".join(f">{n}\n{''.join(sequences[n])}\n" for n in sorted(ef)))
    subprocess.run(["hmmalign", "--amino", "--trim", "-o", str(sto), str(profiles / "NrdF.hmm"), str(faa)], check=True)
    aligned, name = {}, None
    for line in open(sto):
        if line.strip() and not line.startswith(("#", "//")):
            n, s = line.split()
            aligned[n] = aligned.get(n, "") + s.upper()
plain = [n for n in ef if n not in subgroup]
motif_columns = [
    i
    for i in range(len(next(iter(aligned.values()))))
    if all(
        sum(aligned[n][i] == "E" for n in members) >= 0.9 * len(members)
        for members in ([n for n in plain if group[n] == g] for g in ("NrdEF1", "NrdEF2", "NrdEF3"))
    )
    and all(aligned[n][i] != "E" for n in subgroup)
]
motif = {g: {"".join(aligned[n][i] for i in motif_columns) for n in subgroup if subgroup[n] == g} for g in ("NrdF2q", "NrdF2v")}
assert motif == {"NrdF2q": {"QSK"}, "NrdF2v": {"VPK"}}, motif

# Group clades, from the tree with its sides listed once
leaves, found = ref.clades(open(out / "nrdab.newick").read())
for g in sorted(set(group.values())):
    members = frozenset(n for n in ef if group[n] == g)
    assert any(members == c or members == leaves - c for c in found), f"{g} is not a clade"

v_members = frozenset(n for n in ef if subgroup.get(n) == "NrdF2v")
assert any(v_members == c or v_members == leaves - c for c in found), "NrdF2v is not a clade"
label = {n: group[n] + (";NrdE" + subgroup[n][3:] if n in subgroup else "") for n in ef}

with open(out / "nrdef_groups.tsv", "w") as f:
    f.write("leaf\tgroup\tprofile\tscore\n")
    f.writelines(f"{n}\t{group[n]}\t{best[n][0]}\t{best[n][1]}\n" for n in sorted(ef))
with open(out / "nrdab.taxonomy.tsv", "w") as f:
    f.writelines(f"{n}\t{ref.TOP + 'NrdAB;NrdEF;' + label[n] if n in ef else t}\n" for n, t in taxonomy.items())
for g, c in sorted(collections.Counter(label.values()).items()):
    print(g, c)
