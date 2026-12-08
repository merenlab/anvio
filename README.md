<p align="center"><img src="https://github.com/merenlab/anvio/raw/master/anvio/data/interactive/images/logo-fancy.png" height="256" /></p>

[![Daily Component Tests and Migrations](https://github.com/merenlab/anvio/actions/workflows/daily-component-tests-and-migrations.yaml/badge.svg)](https://github.com/merenlab/anvio/actions/workflows/daily-component-tests-and-migrations.yaml)

## Changes for Phylogenize2 protein annotation

This is a fork of [MerenLab/anvi'o](https://github.com/merenlab/anvio).
The `allow_amino_acids` branch lets the
[Phylogenize2 database-preparation workflow](https://github.com/pbradleylab/phylogenize-db-prep)
build contigs databases from previously translated proteins for KOfam
annotation. The implementation is in
[commit 8192584ab2](https://github.com/Kekananen/anvio/commit/8192584ab236e049a03cb6c6e142cec86ad9cb39);
the branch also includes subsequent merges from upstream.

### Differences from upstream

- Adds the opt-in `--allow-amino-acid-contig-db` flag to
  `anvi-gen-contigs-database`. The flag is disabled by default.
- In [anvio/dbops.py](anvio/dbops.py), the flag bypasses the nucleotide-alphabet
  check on the input FASTA and suppresses warnings about failed codon-position
  assignments. It does not disable all input validation or gene prediction.
- Exposes the flag in the contigs workflow's `anvi_gen_contigs_database`
  parameters. This branch also removes `--ignore-internal-stop-codons` from
  that workflow's accepted parameters; the standalone command still accepts it.
- Adds a protein-input example to the
  [anvi-gen-contigs-database documentation](anvio/docs/programs/anvi-gen-contigs-database.md).

### Using protein input

Provide an amino-acid FASTA with one protein per entry and a matching
[external gene calls table](anvio/docs/artifacts/external-gene-calls.md).
Include the proteins in the table's `aa_sequence` column so that anvi'o uses
the supplied amino-acid sequences rather than trying to translate the input.
Supplying external gene calls avoids Prodigal gene prediction; the new flag
alone does not skip that step.

```bash
anvi-gen-contigs-database \
  -f proteins.faa \
  -o proteins.db \
  --external-gene-calls external-gene-calls.tsv \
  --allow-amino-acid-contig-db
```

The database-preparation workflow shows how to
[construct the external gene calls table](https://github.com/pbradleylab/phylogenize-db-prep/blob/main/workflow/scripts/make_external_gene_calls.sh)
and [run database creation and KOfam annotation](https://github.com/pbradleylab/phylogenize-db-prep/blob/main/workflow/rules/annotation.smk).
The fork uses the existing `anvi-run-kegg-kofams` implementation; this patch
does not alter KOfam scoring or annotation thresholds. These databases are
used for protein functional annotation, and nucleotide-based analyses should
use databases built from nucleotide sequences.

### Releases

Github [releases page](https://github.com/merenlab/anvio/releases) lists all the stable releases of anvi'o.

### Installation and tutorials

The [anvi'o project page](https://anvio.org) gives access to installation manuals, user tutorials, and other sweets.

### Help on anvi'o programs and artifacts

[The anvi'o help pages](https://anvio.org/help) describe individual anvi'o programs as well as artifacts they consume or produce.

### Coding style considerations

Please see [relevant discussions](https://github.com/merenlab/anvio/issues?q=label%3A%22coding+style%22+).

### Community chat

Click [this link](https://discord.gg/C6He6mSNY4) to join the anvi'o Discord channel.

### Others on anvi'o

Read our [user testimonials](http://merenlab.org/2017/07/12/testimonials/).
