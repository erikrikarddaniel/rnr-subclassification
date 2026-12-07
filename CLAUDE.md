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

## Target sheet

The authoritative format is `assets/schema_phylosearch_input.json` in nf-core/phyloplace (local checkout: `~/dev/nf-core-phyloplace`).

- `target` and `hmm` are required.
  A row without `refseqfile`, `refphylogeny` and `model` is searched but not placed.
- Subclass profiles placing onto a class-level tree share a `reftreename`.
  Such rows must have the same `refphylogeny` and `taxonomy`.
- Pipeline runs point to the sheet by URL, so every file named in it is a `https://raw.githubusercontent.com/erikrikarddaniel/rnr-subclassification/<ref>/...` URL, not a relative path.
  The URLs only work while the repository is public.

## Consistency of a reference set

An alignment, its phylogeny, model and taxonomy belong together and are updated together.
The sequence names in the alignment must be exactly the leaf names of the tree, and `model` must be the one the tree was inferred with.
Record where each file came from (repository, commit, path).

## Git

`.gitignore` excludes `*.faa` and `*.gz`, so name alignments `*.alnfaa` and check `git status` after adding data.
