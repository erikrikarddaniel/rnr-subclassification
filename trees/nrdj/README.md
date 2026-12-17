# NrdJ reference tree

## Origin

Project `rnr-subclassification-nrdj` (remote `git-sequoia:rnr-subclassification-nrdj`), commit 191fffced6d3a49dff010c687f4cb00be255c2dc.
The files are copied by `scripts/import_reference.py nrdj <project directory>`:

| File | Source in the project |
| --- | --- |
| `nrdj.alnfaa` | `data/seqtree/trimmed.faa` |
| `nrdj.newick` | `data/seqtree/lgr10.treefile` |
| `nrdj.iqtree` | `data/seqtree/lgr10.iqtree` |
| `nrdj.taxonomy.tsv` | `data/nrdj.taxonomy.tsv` |
| `hmm/NrdJ{m,n,d,k,o,ab,g}.hmm` | `data/profiles/` |

The 529 sequences were collected from structure-guided backbone sequences and sequence searches, curated for inteins, aligned and trimmed (BMGE, BLOSUM30, `-h 0.7 -g 0.8`) to 470 columns.
The tree was inferred with IQ-TREE 2.3.4, `-m LG+R10 -B 1000 -nm 10000`, which is a model EPA-ng supports.
RAxML-NG gives it a log-likelihood of -213465.68 with the model of the sheet (IQ-TREE: -213465.68).
The tree is unrooted.

## Classification

Every label starts with the two top levels `RNR+GRE;NrdABJ`, e.g. `RNR+GRE;NrdABJ;NrdJ;NrdJk`.

Labels follow the clades of the tree, not the older profile-based labels of the sequences.
Each of the seven subclasses is a clade with UFBoot 84-100 in the LG+R10 tree and in a LG+C20+G4 tree: NrdJm (83 sequences), NrdJn (15), NrdJd (144), NrdJk (111), NrdJo (44), NrdJab (110) and NrdJg (21).
One sequence is outside the subclass clades and gets `NrdJ`.
The arrangement of the subclasses relative to each other is not reliable: NrdJg groups with NrdJm, NrdJn and NrdJd in some analyses, but only when both NrdJm+NrdJn and NrdJd are present, which is consistent with long-branch attraction.

The subclass profiles in `hmm/` are built from the sequences of each clade (MAFFT `--localpair`, `hmmbuild`).
All 529 sequences have their own subclass profile as best hit.
`NrdJ.hmm` is the class-level profile from the `profiles` repository.
The labelling and profile-building steps are in the project's `scripts/`.
