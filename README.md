# rnr-subclassification

Tools to phylogenetically classify ribonucleotide reductase (RNR) proteins.

## Usage

```bash
nextflow run nf-core/phyloplace -r 2.4.0 \
    --phylosearch_input https://raw.githubusercontent.com/erikrikarddaniel/rnr-subclassification/master/rnr_phylosearch.csv \
    --search_fasta <proteins.faa> --outdir <dir> -profile <profile>
```

The sheet covers NrdA and NrdB (including NrdE and NrdF), NrdJ and NrdD, with `R2lox` and `GRE` as decoys.
Each reference tree has its own README in `trees/` with its origin and classification.

## License

Code is licensed under the MIT license (`LICENSE`).
Data (HMM profiles, alignments, phylogenies, taxonomies and target sheets) is licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) (`LICENSE-data`).
Copyright (c) 2026 Daniel Lundin.
