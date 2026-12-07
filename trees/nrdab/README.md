# NrdA + NrdB concatenated reference tree

## Origin

Repository `rnr_concat_phylo`, commit 5f04dc2debc4db72a1d2dbe3ee48665fa1e0e802, directory
`iqtree.d/nrdab_consistent_200_0.75_NrdAB_concat_plus_NrdArBr_plus_NrdJ.co.BLOSUM30.bmge.short_names.iqtree.d/`.

The files are made with `scripts/make_nrdab_reference.py <source directory> trees/nrdab`.
It removes the old classification from the sequence names in the alignment, tree and IQ-TREE report, and writes the taxonomy.

## Classification

Labels follow the tree, and are the same for NrdA and NrdB.
For each subclass except z, all sequences in the smallest clade holding every sequence with agreeing old A and B labels get that subclass.
z is not monophyletic in this tree, so only sequences with agreeing z labels get `NrdABz`.
Other sequences are labelled `NrdAB` only.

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
