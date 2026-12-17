A directory created by %(anvi-setup-user-annotation-db)s that contains one or more
custom functional annotation databases prepared from user-provided HMM profiles or
protein FASTA files.

## Structure

```
<annotation_db_dir>/
├── manifest.json          # database registry consumed by anvi-run-user-annotation
├── hmm/
│   └── <db_name>/         # standard anvi'o HMM source directory per HMM database
│       ├── genes.hmm.gz
│       ├── genes.txt
│       ├── kind.txt
│       ├── noise_cutoff_terms.txt
│       ├── reference.txt
│       └── target.txt
└── diamond/
    └── <db_name>.dmnd     # binary DIAMOND database per FASTA-based database
                           # (also present when a companion_fasta was set for an HMM entry)
```

## Contents

`manifest.json` is a JSON file that maps each database name to its metadata:

```json
{
  "MyHMMs": {
    "type": "hmm",
    "path_format": "relative",
    "source_path": "/original/path/to/models.hmm",
    "hmm_dir": "hmm/MyHMMs",
    "num_models": 42,
    "noise_cutoff_terms": "--cut_tc",
    "added_on": "2026-05-20",
    "companion_diamond": {
      "type": "fasta",
      "path_format": "relative",
      "source_path": "/original/path/to/sequences.faa",
      "dmnd_path": "diamond/MyHMMs.dmnd",
      "num_sequences": 300,
      "added_on": "2026-05-20"
    }
  },
  "MyProteins": {
    "type": "fasta",
    "path_format": "relative",
    "source_path": "/original/path/to/proteins.faa",
    "dmnd_path": "diamond/MyProteins.dmnd",
    "dmnd_base": "diamond/MyProteins",
    "num_sequences": 1000,
    "added_on": "2026-05-20"
  }
}
```

Prepared paths (`hmm_dir`, `dmnd_path`, `dmnd_base`, `id_mapping_path`) are relative to
this directory when `path_format` is `relative`. The whole directory can be moved and used
from another working directory. Keep its internal layout unchanged. `source_path` records
the original input for provenance and is not required at run time. Legacy manifests using
the standard `hmm/` and `diamond/` layout are also resolved at the new location.

The `companion_diamond` sub-entry is only present when a `companion_fasta` column was supplied
in the input TSV for an HMM database. When present, %(anvi-run-user-annotation)s runs both
an HMM search and a DIAMOND search, producing two sources in the `gene_functions` table:
`MyHMMs_HMM` and `MyHMMs_DIAMOND`.

Pass `--skip-companion` to the runner to omit the companion search while keeping selected
standalone DIAMOND databases active. The copied HMM header and `genes.txt` contain the same
clean accession, with numeric version suffixes preserved; the original HMM model name is retained.

## Produced by

%(anvi-setup-user-annotation-db)s

## Consumed by

%(anvi-run-user-annotation)s

New manifests describe input types as `hmm` or `fasta`. Legacy `diamond` entries are
accepted as FASTA sources. DIAMOND logs are stored in temporary directories, rather than
inside this directory; successful runs remove them unless `--debug` is requested.
