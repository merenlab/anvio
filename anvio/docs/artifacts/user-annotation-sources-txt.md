A tab-delimited text file that describes one or more custom annotation databases to be set up by %(anvi-setup-user-annotation-db)s.

## Format

Each row defines one database. Required columns:

| Column | Description |
|--------|-------------|
| `name` | Unique database name: ASCII letters, digits, underscores; must not start with a digit |
| `path` | Absolute or relative path to the HMM file (`.hmm`, `.hmm.gz`) or protein FASTA (`.faa`, `.fasta`, `.fa`) |

Optional columns:

| Column | Description |
|--------|-------------|
| `companion_fasta` | Path to a protein FASTA containing the sequences used to build an HMM database. When provided, %(anvi-setup-user-annotation-db)s also builds a DIAMOND database; the annotation runner produces a second source `<name>_DIAMOND` in the `gene_functions` table. |

## Example

```
name	path	companion_fasta
MyHMMs	/path/to/models.hmm
MyProteins	/path/to/proteins.faa
HydDB	/path/to/HydDB.hmm	/path/to/HydDB.faa
```

Both the source TSV and trusted-cutoff TSV are read with anvi'o's standard tab-delimited
reader. Setup and annotation use the same `--annotation-db-dir` flag.

## Produced by

User (manually created)

## Consumed by

%(anvi-setup-user-annotation-db)s
