# CLAUDE.md

## Purpose

Collect HMM profiles, reference alignments and reference phylogenies for ribonucleotide reductases (RNRs), so that one target sheet from this repository can be given to [nf-core/phyloplace](https://nf-co.re/phyloplace) in phylosearch mode.

```bash
nextflow run nf-core/phyloplace --phylosearch_input <sheet.csv> --search_fasta <seqs.faa> --outdir <dir> -profile <profile>
```

## Sources

- HMM profiles: `~/projects/profiles/profiles/*.hmm`, with their hierarchy and versions in `hmm_profile_hierarchy.tsv` in the same directory.
- Reference phylogenies and alignments: spread over several repositories under `~/projects/`.
  Ask which tree is the current one instead of picking by name or date.
- `~/projects/phyloplace_search/profiles.csv` is an existing search-only sheet (profiles without references).

The source repositories are read-only from here.
Copy profiles and trees into this repository, do not symlink them.

## Which profiles

The profiles only direct a sequence to the right tree, so include the class and subclass levels (`prank` in `hmm_profile_hierarchy.tsv`) and leave out groups and subgroups.
Class is e.g. `NrdA`, subclass e.g. `NrdAe`; `NrdE` and `NrdF` are subclasses.
There is no `NrdBh` profile, so the group profiles `NrdBh1` to `NrdBh4` stand in for it.
Only the reductase classes `NrdA`, `NrdB`, `NrdD` and `NrdJ` are included.
`R2lox` and `GRE` are included as decoys, in rows without a tree.
Skip every `*uc*` ("unclassified") profile: those proteins are hard to tell apart with profiles, so their placement in the tree classifies them.

## Target sheet

`rnr_phylosearch.csv` is generated: edit `scripts/make_target_sheet.py` and run `python3 scripts/make_target_sheet.py [REF] > rnr_phylosearch.csv`.
For a tagged release, give the tag as `REF` and commit the sheet before tagging.
The authoritative format is `assets/schema_phylosearch_input.json` in nf-core/phyloplace (local checkout: `~/dev/nf-core-phyloplace`; it can lag, so read `origin/dev` or newer).

- `target` and `hmm` are required.
  A row without `refseqfile`, `refphylogeny` and `model` is searched but not placed.
- All rows placing onto the same tree share a `reftreename`, so the user gets one classification per tree; for `trees/nrdab/` that is every NrdA and NrdB row, including NrdE and NrdF.
  Such rows must have the same `refphylogeny` and `taxonomy`.
- Pipeline runs point to the sheet by URL, so every file named in it is a `https://raw.githubusercontent.com/erikrikarddaniel/rnr-subclassification/<ref>/...` URL, not a relative path.
  The URLs only work while the repository is public.
- The `hmm` column is used for the search only.
  With `alignmethod` `hmmer`, the pipeline builds a separate profile from `refseqfile` to align the queries; an empty `alignmethod` means `clustalo`.
- Placement classifies the protein (e.g. subclass), not the organism: reference organisms are too mixed for taxonomy.
  The classification follows the clades of the reference tree, so NrdA and NrdB get the same labels.
  Reference sequence names carry no classification.

## Consistency of a reference set

An alignment, its phylogeny, model and taxonomy belong together and are updated together.
The sequence names in the alignment must be exactly the leaf names of the tree, and `model` must be the one the tree was inferred with, with its fitted parameter values.
Check a model string with `raxml-ng --evaluate --opt-model off --opt-branches off`: the log-likelihood should match IQ-TREE's.
Record where each file came from (repository, commit, path).

## Git

`.gitignore` excludes `*.faa` and `*.gz`, so name alignments `*.alnfaa` and check `git status` after adding data.
