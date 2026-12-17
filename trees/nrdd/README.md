# NrdD reference tree

## Origin

Project `rnr-subclassification-nrdd` (remote `git-sequoia:rnr-subclassification-nrdd`), commit 17c76fb25fdf4651dbd1ac9914e494d69ed8ce7e.
The files are copied by `scripts/import_reference.py nrdd <project directory>`:

| File | Source in the project |
| --- | --- |
| `nrdd.alnfaa` | `data/seqtree/trimmed.faa` |
| `nrdd.newick` | `data/seqtree/lgr10.treefile` |
| `nrdd.iqtree` | `data/seqtree/lgr10.iqtree` |
| `nrdd.taxonomy.tsv` | `data/nrdd.taxonomy.tsv` |
| `hmm/NrdD{c,h,k,n,o,p}.hmm` | `data/profiles/` |

The 524 sequences were collected from structure-guided backbone sequences and sequence searches, curated for inteins, aligned and trimmed (BMGE, BLOSUM30, `-h 0.7 -g 0.8`) to 399 columns.
The tree was inferred with IQ-TREE 2.3.4, `-m LG+R10 -B 1000 -nm 10000`, which is a model EPA-ng supports.
RAxML-NG gives it a log-likelihood of -223033.44 with the model of the sheet (IQ-TREE: -223033.44).
The tree is unrooted.

## Classification

Every label starts with the two top levels `RNR+GRE;NrdD+GRE`, e.g. `RNR+GRE;NrdD+GRE;NrdD;NrdDk`.

Labels follow the clades of the tree, not the older profile-based labels of the sequences, which include unclassified (`uc`) and class-level `NrdD` assignments.
The six subclasses are NrdDc (89 sequences), NrdDk (146), NrdDn (44), NrdDh (53), NrdDp (112) and NrdDo (71).
NrdDc, NrdDk, NrdDn, NrdDh and NrdDp are clades with UFBoot 94-100 in a LG+C20+G4 tree.
NrdDo is the smallest clade holding the 58 sequences that were first proposed for it, and has UFBoot 97 in the C20 tree and 66 in the LG+R10 tree.
Nine sequences are outside the subclass clades and get `NrdD`.
`NrdDp` is a new subclass name: it has no profile in the `profiles` repository.

Support for the arrangement of NrdDh, NrdDo and NrdDp is low.
NrdDc, NrdDk and NrdDn form a clade (UFBoot 99-100), and NrdDc+NrdDk is a clade only at 76 in the C20 tree.

The subclass profiles in `hmm/` are built from the sequences of each clade (MAFFT `--localpair`, `hmmbuild`).
All 524 sequences have their own subclass profile as best hit; the nine plain `NrdD` sequences best match six NrdDo and three NrdDp.
`NrdD.hmm` is the class-level profile from the `profiles` repository.
`NrdDd.hmm` and `NrdDf.hmm` are the old subclass profiles, copied unchanged: no sequence of the tree belongs to them.
The labelling and profile-building steps are in the project's `scripts/`.
