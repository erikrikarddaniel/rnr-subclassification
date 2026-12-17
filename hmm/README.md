# HMM profiles

Copied unchanged from the `profiles` repository, directory `profiles/`, commit b23de584561542eada013bcc06a47609a91bae46, except the NrdD and NrdJ subclass profiles.
Those are built from the clades of the NrdD and NrdJ reference trees, and are copied from the tree projects (see `trees/nrdd/README.md` and `trees/nrdj/README.md`).
They replace the old `NrdDc`, `NrdDh`, `NrdDk`, `NrdDn`, `NrdDo`, `NrdJa+b`, `NrdJd`, `NrdJg`, `NrdJk`, `NrdJm` and `NrdJo`, and add `NrdDp`, `NrdJab` and `NrdJn`.

`R2lox.hmm` and `GRE.hmm` are decoys: they have no tree, and take sequences that would otherwise be hits to NrdB or NrdD profiles.
`GRE.hmm` is Pfam's PF02901 (`pfam/PF02901.hmm` in `profiles`), which Pfam distributes under CC0.
