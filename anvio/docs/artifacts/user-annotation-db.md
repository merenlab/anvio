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
├── blast/
│   └── <db_name>/                # present when BLASTP was selected
│       ├── database.*            # all native makeblastdb components
│       └── id_mapping.json       # safe internal IDs mapped to original headers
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
    "cutoff_policy": "ga",
    "model_cutoff_overrides": {"ModelA": "tc", "ModelC": "evalue"},
    "cutoff_groups": {
      "--cut_tc": ["ModelA"],
      "--cut_ga": ["ModelB"],
      "-E 1e-15": ["ModelC"]
    },
    "added_on": "2026-05-20",
    "companion_fasta": {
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

The `companion_fasta` sub-entry is only present when a `companion_fasta` column was supplied
in the input TSV for an HMM database. When present, %(anvi-run-user-annotation)s runs both
an HMM search and the selected FASTA search, producing two sources in the `gene_functions` table:
`MyHMMs_HMM` and either `MyHMMs_DIAMOND` or `MyHMMs_BLASTP`.

Pass `--skip-companion` to the runner to omit the companion search while keeping selected
standalone FASTA databases active. The copied HMM header and `genes.txt` contain the same
clean accession, with numeric version suffixes preserved; the original HMM model name is retained.

New manifests describe input types as `hmm` or `fasta`. Legacy `diamond` entries are
accepted as FASTA sources. Annotation logs and intermediates are stored in one temporary
workspace per invocation, with a folder per source and cutoff group. Successful runs remove
it unless `--debug` is requested; failed runs retain it. These files are not stored inside
the prepared database directory.

## FASTA engines and BLAST indices

The JSON above illustrates the default DIAMOND preparation. `--fasta-program blastp` during
setup instead adds `blast_dir`, `blast_db_prefix`, `blast_db_files`, and
`blast_id_mapping_path`, together with the sequence count. `blast_db_files` lists every
index component produced by the installed `makeblastdb`; their names and number may vary
with the BLAST database format. `--fasta-program both` records both sets of index fields.
All prepared BLAST paths are relative to the annotation directory. Keep every component and
the ID mapping when moving or sharing it. Original inputs are not needed during annotation.

BLAST's index is prepared from safe internal target IDs. Its ID mapping records `original_id`,
`clean_id`, and `description` for each one, restoring the original accession and description
on import. Internal IDs are never used as annotation accessions. A missing or invalid mapping
is an error. DIAMOND continues to use its existing header mapping and native `.dmnd` format.

The runner chooses `diamond` by default or `blastp` with `--fasta-program`. It verifies that
the selected sources and companions have that engine's index before searching; it never
creates indices at run time. Both engines import one best eligible hit per gene/source and can populate distinct sources in the same
%(contigs-db)s. Removing an entry deletes all its prepared indices and mappings, including
companions, and leaves contigs annotations unchanged.

Legacy manifests with `type: diamond` or the former `companion_diamond` key remain readable.
The current `companion_fasta` sub-entry is an engine-neutral prepared FASTA database;
it is distinct from the original input TSV's companion file path.

## Inspecting model cutoffs

For each HMM entry, `cutoff_groups` maps a search flag to exact HMM `NAME` values.
New sources default to GA. Setup's `--hmm-cutoff` chooses `ga`, `tc`, `nc`, `evalue`, or
`auto`; the current `auto` order is GA, TC, NC, then the E-value fallback. Explicit embedded
policies require the requested threshold in every affected model. Model policies from
%(user-annotation-hmm-cutoff-overrides-txt)s take precedence.

The example selects GA globally, TC for `ModelA`, and the E-value threshold for `ModelC`.
`cutoff_policy` and `model_cutoff_overrides` describe these setup choices; `cutoff_groups`
contains the resulting execution plan. The numerical scores remain in the copied profiles.
The fallback is selected with setup's `--min-e-value`, using anvi'o's shared default when omitted.

Legacy manifests may lack the policy fields. Their saved groups remain authoritative and are
not reinterpreted with GA as the new default. Remove and rebuild an entry to change its plan.
All HMM groups still produce the single `MyHMMs_HMM` functional source.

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
%(user-annotation-diamond-cutoffs-txt)s with their thresholds and search parameters. BLASTP
searches write %(user-annotation-blastp-cutoffs-txt)s instead. Reports
are stored in a new run directory under `<contigs-db>.cutoffs/`, or under the parent folder
chosen with `--report-path`. Skipped sources have summary rows without claiming earlier
thresholds. Keep these reports and the invocation with your results. See
%(anvi-run-user-annotation)s for details and %(anvi-setup-user-annotation-db)s for rebuilding
older entries.
