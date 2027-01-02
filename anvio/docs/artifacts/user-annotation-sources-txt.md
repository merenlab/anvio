A tab-delimited text file that describes one or more custom annotation databases to be set up by %(anvi-setup-user-annotation-db)s.

## Format

Each row defines one database. An optional header and comment lines beginning with `#`
are accepted. Required columns:

| Column | Description |
|--------|-------------|
| `name` | Unique database name: ASCII letters, digits, underscores; must not start with a digit |
| `path` | Absolute or relative path to the HMM file (`.hmm`, `.hmm.gz`) or protein FASTA (`.faa`, `.fasta`, `.fa`, `.fas`, optionally gzip-compressed) |

Optional third column:

| Column | Description |
|--------|-------------|
| `companion_fasta` | Path to a protein FASTA containing the sequences used to build an HMM database. When provided, %(anvi-setup-user-annotation-db)s also builds indices for its selected `--fasta-program` (`diamond`, `blastp`, or `both`); the annotation runner produces a second source `<name>_DIAMOND` or `<name>_BLASTP` in the `gene_functions` table. |

## Example

|**`name`**|**`path`**|**`companion_fasta`**|
|:--|:--|:--|
|MyHMMs|/path/to/models.hmm||
|MyProteins|/path/to/proteins.faa||
|HydDB|/path/to/HydDB.hmm|/path/to/HydDB.faa|

Both the source TSV and trusted-cutoff TSV are read with anvi'o's standard tab-delimited
reader. Setup and annotation use the same `--annotation-db-dir` flag.

The example is displayed as a Markdown table; save the input as TAB-delimited text. Blank
`companion_fasta` fields can be omitted. A companion is valid only for an HMM entry.
The input has no `type` or `db` column: setup detects HMM versus protein FASTA from file
extension and content. The `database` column belongs to the separate custom trusted-cutoff
TSV accepted by %(anvi-run-user-annotation)s through `--cut-tc`.

The runner selects one FASTA engine per invocation with `--fasta-program diamond` (default)
or `--fasta-program blastp`. This applies to standalone FASTA entries and enabled companions.
HMM searches remain independent. Prepare `both` during setup to allow either engine later.

New HMM entries use GA by default. Choose another source-wide policy through setup's
`--hmm-cutoff`, or individual model policies through
%(user-annotation-hmm-cutoff-overrides-txt)s. The source TSV retains its existing two/three-column
format; model cutoff choices belong in the separate override file.
