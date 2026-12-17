# NrdA + NrdB concatenated reference tree

## Origin

Repository `rnr_concat_phylo`, commit 5f04dc2debc4db72a1d2dbe3ee48665fa1e0e802, directory
`iqtree.d/nrdab_consistent_200_0.75_NrdAB_concat_plus_NrdArBr_plus_NrdJ.co.BLOSUM30.bmge.short_names.iqtree.d/`.

The files are made with `scripts/make_nrdab_reference.py <source directory> trees/nrdab`.
It removes the old classification from the sequence names in the alignment, tree and IQ-TREE report, and writes the taxonomy.

## Classification

Labels follow the tree, and are the same for NrdA and NrdB.
Every label starts with the two top levels `RNR+GRE;NrdABJ`, shared with the NrdJ tree, so a subclass label is e.g. `RNR+GRE;NrdABJ;NrdAB;NrdABg`.
The tables below leave the top levels out.
For each subclass except z, all sequences in the smallest clade holding every sequence with agreeing old A and B labels get that subclass.
z is not monophyletic in this tree, so only sequences with agreeing z labels get `NrdABz`.
Other sequences are labelled `NrdAB` only.

The 178 `NrdEF` sequences also get a group, `NrdEF1`, `NrdEF2` or `NrdEF3`, from `scripts/assign_nrdef_groups.py` (run after `make_nrdab_reference.py`).
Each NrdB part is given the group of its best scoring NrdF1, NrdF2 (with NrdF2q and NrdF2v) or NrdF3 profile.
NrdE has a single group, so the NrdF group names the pair.
All three groups are clades of the tree with UFBoot 100, and the assignments are in `nrdef_groups.tsv`.
NrdF2q (9) and NrdF2v (41) are class Ie and get a fourth level, `NrdAB;NrdEF;NrdEF2;NrdEF2q` and `NrdAB;NrdEF;NrdEF2;NrdEF2v` (without the top levels); the 23 other NrdEF2 stop at `NrdEF2`.
NrdF2v is a clade of the tree (UFBoot 100).
NrdF2q is not: eight of its sequences form a clade (UFBoot 100) and the ninth sits next to the NrdF2v sequences, so, as for NrdABz, the label follows the profile.
The script checks the defining motif at the three glutamates that are conserved in NrdEF1, NrdEF2 and NrdEF3: all nine NrdF2q have QSK and all 41 NrdF2v have VPK there.

A placed sequence gets a label for the NrdA+NrdB pair, so the label does not tell which component the query is.
To find that, combine the `hmmrank` output (`NrdA` or `NrdB`) with the placement classification.

The tree has 1637 concatenated NrdAB sequences and a 49 sequence NrdJ outgroup.
It was inferred with `-m LG+R10+I -B 1000 -nm 10000`.

## Model for placement

The target sheet gives EPA-ng the fitted values from `nrdab.iqtree`, converted by `scripts/make_target_sheet.py`.
RAxML-NG 0.9.0 gives the tree a log-likelihood of -680305.31 with them (IQ-TREE: -680305.35), and -681227.69 with a bare `LG+R10+I`.

## Choice of tree

The choice of model was guided by the resulting topology, which is a degree of cherry-picking.

Trees were inferred under five models.
The 13 NrdAr/Br sequences are monophyletic in all of them, but their position differs:

| Model | NrdAr/Br | BIC |
| --- | --- | --- |
| LG+C10+I | sister to the rest of the NrdAB ingroup (UFBoot of the rest: 38) | 1385711 |
| LG+C20+I | inside the NrdAB ingroup | 1372419 |
| LG+C30+I | inside the NrdAB ingroup | 1367068 |
| LG+C40+I | sister to the rest of the NrdAB ingroup (UFBoot of the rest: 86) | 1364597 |
| LG+R10+I (used) | inside the NrdAB ingroup | 1382209 |

LG+C40+I has the best (lowest) BIC of the five.
In AU tests (10000 replicates) of the five trees under LG+C40+I, the LG+R10+I tree is rejected (p-AU 0.0066).

The C models are not available in EPA-ng, so a tree used for placement with nf-core/phyloplace cannot be placed on under them.
Of the trees inferred here, LG+R10+I is the one whose model EPA-ng supports.
It is expected to work well for protein classification, and is simpler to explain than taking another topology and reoptimising its branch lengths under a model EPA-ng supports.
