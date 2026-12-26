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
    ├── <db_name>.dmnd             # binary DIAMOND database
    └── <db_name>_id_mapping.json  # accessions and descriptions from FASTA headers
                                  # both files also exist for an HMM companion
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
    "num_models": 3,
    "noise_cutoff_terms": "-E 1e-15",
    "cutoff_groups": {
      "--cut_tc": ["ModelA"],
      "--cut_ga": ["ModelB"],
      "-E 1e-15": ["ModelC"]
    },
    "added_on": "2026-05-20",
    "companion_diamond": {
      "type": "fasta",
      "path_format": "relative",
      "source_path": "/original/path/to/sequences.faa",
      "dmnd_path": "diamond/MyHMMs.dmnd",
      "dmnd_base": "diamond/MyHMMs",
      "id_mapping_path": "diamond/MyHMMs_id_mapping.json",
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
    "id_mapping_path": "diamond/MyProteins_id_mapping.json",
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

New manifests describe input types as `hmm` or `fasta`. Legacy `diamond` entries are
accepted as FASTA sources. Annotation logs and intermediates are stored in one temporary
workspace per invocation, with a folder per source and cutoff group. Successful runs remove
it unless `--debug` is requested; failed runs retain it. These files are not stored inside
the prepared database directory.

## Inspecting model cutoffs

For each HMM entry, `cutoff_groups` maps a search flag to the exact HMM `NAME` values assigned
to it. Setup chooses independently for every model: TC first, then GA, then NC, then an
E-value fallback if none is present. A common GA or NC annotation across the database does
not override a higher-priority cutoff in an individual model. The numerical scores for TC,
GA, and NC are taken from the corresponding lines in the copied HMM profiles.

In the example above, `ModelA` is searched with its TC scores, `ModelB` with its GA scores,
and `ModelC` with the illustrative fallback `-E 1e-15`. That fallback is selected during
setup with `--min-e-value`, whose default comes from anvi'o's shared argument definition.
Models are searched in groups but all results share the source `MyHMMs_HMM`.

To inspect the assignment for every model:

{{ codestart }}
python -m json.tool %(user-annotation-db)s/manifest.json
{{ codestop }}

To see model names and the numerical cutoffs in a prepared HMM source:

{{ codestart }}
gzip -cd %(user-annotation-db)s/hmm/MyHMMs/genes.hmm.gz | grep -E '^(NAME|TC|GA|NC)[[:space:]]'
{{ codestop }}

Replace `MyHMMs` with your database name. `genes.txt` maps model names to accessions and
source labels, but does not record cutoff groups. For a uniform source, `noise_cutoff_terms.txt`
contains its shared flag. For a mixed source, it contains the E-value fallback needed to keep
the directory a valid %(hmm-source)s; the runner uses `cutoff_groups` for the actual per-model
assignment instead.

During annotation, an explicit `--min-e-value` overrides fallback groups, and `--cut-tc`
assigns the named models to custom TC searches. Neither rewrites this prepared manifest.
The runner automatically writes a %(user-annotation-hmm-cutoffs-txt)s with the effective
flag, numerical thresholds, and provenance for every searched model, including runtime
overrides and models without hits. DIAMOND searches have a separate
%(user-annotation-diamond-cutoffs-txt)s with their thresholds and search parameters. Reports
are stored in a new run directory under `<contigs-db>.cutoffs/`, or under the parent folder
chosen with `--report-path`. Skipped sources have summary rows without claiming earlier
thresholds. Keep these reports and the invocation with your results. See
%(anvi-run-user-annotation)s for details and %(anvi-setup-user-annotation-db)s for rebuilding
older entries.
