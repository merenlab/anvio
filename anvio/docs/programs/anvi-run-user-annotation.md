Runs functional annotation against a %(contigs-db)s using custom databases prepared by
%(anvi-setup-user-annotation-db)s and stores all results in the `gene_functions` table.

## Overview

`anvi-run-user-annotation` reads the `manifest.json` from a directory created by
%(anvi-setup-user-annotation-db)s and runs the appropriate search for each registered database.
All results are stored as %(functions)s in the `gene_functions` table, accessible through
%(anvi-search-functions)s, %(anvi-export-functions)s, and the interactive interface.
The prepared directory is a %(user-annotation-db)s artifact.

The annotation source name always encodes the search method used:

| Source type | Source name in gene_functions | Example |
|-------------|-------------------------------|---------|
| HMM profile | `{name}_HMM` | `MyHMMs_HMM` |
| Protein FASTA | `{name}_DIAMOND` | `MyProteins_DIAMOND` |

When an HMM database was set up with a companion FASTA, both `{name}_HMM` and `{name}_DIAMOND`
are populated in a single run.

Use `--skip-companion` to search the selected HMM profiles without their companion DIAMOND
databases. Standalone DIAMOND entries selected through `--database` are still searched.
This flag requires at least one selected HMM entry with a companion; otherwise a configuration
error explains that the flag has no effect. Existing companion annotations are left unchanged.

## Re-annotation behaviour

By default the program **skips** any database whose annotation source already exists in the
contigs database and prints a warning. The remaining databases in the same run are still
processed normally.

An existing HMM annotation does not prevent its companion from being evaluated: a companion
that has not yet been run is still searched. `--skip-companion` suppresses that search, while
`--force-overwrite` controls replacement independently for each source.

To replace an existing annotation, pass `--force-overwrite`. Existing results are kept until
all searches for that source complete successfully. A successful search with no hits replaces
the old results with an empty registered source. `--just-do-it` is not supported; use
`--force-overwrite` to request replacement. Each database is
evaluated independently, so you can safely run a mix of new and already-annotated databases
without the flag — only the ones that need overwriting require it.

## What is stored in gene_functions

### HMM sources

| Column | Content |
|--------|---------|
| `source` | `{db_name}_HMM` |
| `accession` | HMM model accession (ACC field, HMM file extensions removed); model name used when ACC is absent |
| `function` | `{model_name}` — original model NAME field, preserved to match custom cutoff files |
| `e_value` | Full-sequence E-value from HMMER |

### DIAMOND sources

| Column | Content |
|--------|---------|
| `source` | `{db_name}_DIAMOND` |
| `accession` | Database accession (e.g. UniProt `P12345`), with numeric version and isoform suffixes preserved |
| `function` | `{description}` from the FASTA header, or the normalized sequence ID |
| `e_value` | BLASTP E-value |

The `description` in the DIAMOND `function` field is taken from the FASTA header line built at
setup time (everything after the first space). If no description was present in the header the
normalized ID is used instead. The source suffix (`_HMM` or `_DIAMOND`) identifies the search
method; no `[HMM]` or `[DMND]` prefix is added to the function description.
`--qcov` filters DIAMOND hits by query coverage.

Malformed DIAMOND rows, non-finite scores, invalid identifiers, and invalid alignment lengths
raise a configuration error before results are stored. Blank lines are ignored. Every alignment reported by DIAMOND is imported without an additional best-hit filter,
including multiple targets per query and multiple HSPs when requested.

Accession cleanup for HMM sources happens at setup time in the copied profile, before HMMER
runs. Both prepared metadata and HMM headers carry the same accession. There is no SQL or
runtime rewrite of HMM accessions. Rebuild older prepared HMM sources to apply the new cleanup.
For standard DIAMOND IDs, legacy mapping files cannot override the accession with an entry-name
fragment or remove its version. Previously stored annotations require `--force-overwrite` to update.

## HMM cutoff groups

Per-model cutoff annotations (TC, GA, NC) embedded in HMM profiles are used **automatically** —
no flag is required. Setup selects the first available cutoff for each model in the priority
order **TC > GA > NC > E-value fallback**. For example, a model with TC and GA uses TC even
when all other models have GA; a model with GA and NC uses GA even when all others have NC.
The program groups models only after making these independent choices. "Best" means this
priority, not the largest or smallest numeric threshold across types.

When all selected cutoff types are the same, a single search is run. When types are mixed,
the program searches each group with its selected flag, then merges all hits under the
single `{name}_HMM` source. Every model belongs to one cutoff group.

To find the group assigned to a model, inspect its exact `NAME` in the database's
`cutoff_groups` mapping in `manifest.json`. The %(user-annotation-db)s page shows an example
and inspection commands. Numerical TC/GA/NC scores remain in the copied `genes.hmm.gz`.
The global `noise_cutoff_terms.txt` file alone does not describe mixed groups.

During a run, an explicit `--min-e-value` changes only E-value fallback groups. Models named
in `--cut-tc` are searched with the supplied TC scores; all other models retain their prepared
groups. The terminal reports the searched groups and the names with custom TC overrides.
Runtime overrides do not rewrite the manifest. Each invocation automatically writes a
%(user-annotation-hmm-cutoffs-txt)s for selected HMM databases, recording the effective
per-model flags, numerical thresholds, provenance, and source status, including models without hits.

## Automatic cutoff reports

No report flag is required. Each invocation creates a new persistent run directory under
`<contigs-db>.cutoffs/`, beside the contigs database. For example, `CONTIGS.db` produces a
folder called `CONTIGS.db.cutoffs/`. The timestamped run directories preserve reports from
previous invocations, including when `--force-overwrite` replaces annotations.

Two separate reports are generated, according to the engines selected:

| Report | Contents |
|--------|----------|
| %(user-annotation-hmm-cutoffs-txt)s (`hmm-cutoffs.tsv`) | One row per searched HMM model, with the effective flag, sequence/domain bit-score thresholds or E-value, provenance, and source status. |
| %(user-annotation-diamond-cutoffs-txt)s (`diamond-cutoffs.tsv`) | One row per DIAMOND source, including companions, with E-value, identity/coverage filters, target/HSP limits, sensitivity, and source status. |

A HMM-only selection produces only `hmm-cutoffs.tsv`; a FASTA-only selection produces only
`diamond-cutoffs.tsv`. A source skipped because its annotation already exists contributes
one `skipped_existing` summary row with blank threshold and program fields: the current
invocation did not search that source and cannot reconstruct its earlier parameters.

`completed` means that the source's results were stored successfully, including successful
searches with no hits. A source that fails before its results are stored has `failed` rows
for the parameters planned for that source. Completed sources retain their status if a later
source or companion fails. Sources not reached are absent; an error before a source's metadata
can be prepared may leave no rows for it. Keep the reports and the invocation with your results
when documenting your Methods.

Use `--report-path` to choose another parent folder for both reports:

{{ codestart }}
anvi-run-user-annotation --contigs-db %(contigs-db)s \
                         --annotation-db-dir %(user-annotation-db)s \
                         --report-path CUTOFF_REPORTS
{{ codestop }}

The folder is checked before any annotations change. Existing files are preserved, and every
invocation creates a separate run subdirectory. Reports are kept independently of temporary
workspace cleanup. The terminal prints the report directory and the files produced.

## HMM options

| Flag | Default | Description |
|------|---------|-------------|
| `--cut-tc` | none | Path to a TSV file for per-model custom trusted cutoff values (see below). |
| `--hmmer-program` | `hmmscan` | HMMER program to use (`hmmscan` or `hmmsearch`). |

### Custom trusted cutoffs (`--cut-tc`)

Override TC values for specific models without changing the rest of the database.
The first column **must** name the database from `manifest.json`. Use a tab-delimited file
with three or four columns. Global overrides and colon syntax are not supported.
An optional header and comment lines beginning with `#` are accepted:

|**`database`**|**`model`**|**`seq_tc`**|**`dom_tc`**|
|:--|:--|:--|:--|
|HydDB|[NiFe]|34.5|34.5|
|HydDB|[Fe]|54.4|54.4|
|HydDB|[FeFe]|15.9||

The table represents a TAB-delimited file. The fourth column defaults to the third when
omitted or blank, so `[FeFe]` uses 15.9 for both thresholds. Malformed rows, duplicate models
within a database, and non-finite cutoff values raise an error. Unknown database names
produce one warning; unknown models produce a warning for their named database. Overrides
for known databases outside `--database` selection are left unused without warnings.
Custom cutoff values retain their floating-point precision in extracted HMM headers.

Save the table as `custom-cutoffs.tsv`, then run:

{{ codestart }}
anvi-run-user-annotation --contigs-db %(contigs-db)s \
                         --annotation-db-dir %(user-annotation-db)s \
                         --cut-tc custom-cutoffs.tsv
{{ codestop }}

**seq_tc vs dom_tc** — HMMER3 `--cut_tc` applies two per-model thresholds:

| Threshold | Filters | Meaning |
|-----------|---------|---------|
| `seq_tc` | whole protein | full-sequence score must reach this value |
| `dom_tc` | individual domain | at least one domain hit within that protein must reach this value |

Both must pass for a hit to be reported. When you supply a single value (e.g. `HydDB<TAB>[FeFe]<TAB>15.9`),
`dom_tc` inherits the same value. Supply two values when your reference lists them separately:

|**`database`**|**`model`**|**`seq_tc`**|**`dom_tc`**|
|:--|:--|:--|:--|
|HydDB|[FeFe]|15.9|15.9|
|HydDB|ModelA|25.0|22.5|

Models listed here have their TC values injected into the HMM header section of the extracted
model file (before the `HMM` keyword, where HMMER3 requires them) and are searched with
`--cut_tc`. All other models in the same database continue using their embedded cutoffs or the
evalue fallback.

**Finding exact model names** — model names in the `--cut-tc` file must match the `NAME` field
in the HMM profiles exactly (case-sensitive). If a name does not match, a warning lists the
unmatched entries. To inspect the exact names in your HMM file:

{{ codestart }}
grep "^NAME" your_file.hmm
{{ codestop }}

Or look at the `genes.txt` file inside the HMM source directory created by
%(anvi-setup-user-annotation-db)s — the first column is the exact model name used throughout.

Unknown model names trigger a warning when their named database is selected. Overrides
for other known databases can remain in the same file for later runs with a different
`--database` selection.

## Basic usage

Run all databases in the default annotation directory:

{{ codestart }}
anvi-run-user-annotation --contigs-db %(contigs-db)s
{{ codestop }}

Run all databases from a specific directory:

{{ codestart }}
anvi-run-user-annotation --contigs-db %(contigs-db)s \
                          --annotation-db-dir %(user-annotation-db)s
{{ codestop }}

Run only selected databases (comma-separated):

{{ codestart }}
anvi-run-user-annotation --contigs-db %(contigs-db)s \
                          --database MyHMMs,MyProteins
{{ codestop }}

Run only the HMM profiles of a database that has a companion:

{{ codestart }}
anvi-run-user-annotation --contigs-db %(contigs-db)s \
                          --database MyHMMs --skip-companion
{{ codestop }}

Use multiple threads and a custom HMMER program:

{{ codestart }}
anvi-run-user-annotation --contigs-db %(contigs-db)s \
                          --num-threads 8 \
                          --hmmer-program hmmsearch
{{ codestop }}

Replace existing annotations after a successful search:

{{ codestart }}
anvi-run-user-annotation --contigs-db %(contigs-db)s \
                          --force-overwrite
{{ codestop }}

## DIAMOND options

| Flag | Default | Description |
|------|---------|-------------|
| `--min-e-value` / `-e` | Shared anvi'o default for FASTA; prepared fallback for HMM | E-value cutoff for DIAMOND and HMM fallback searches; embedded TC/GA/NC remain unchanged. |
| `--max-target-seqs` | `1` | Number of target sequences DIAMOND reports per query; `0` reports all targets. Every output alignment is stored. |
| `--min-pident` | none | Minimum percent identity (0–100). Hits below this threshold are discarded. |
| `--qcov` | none | Minimum query coverage (0–100%%). Hits where the aligned region covers less than this fraction of the query sequence are discarded. |
| `--max-hsps` | DIAMOND default | Maximum HSPs per target/query pair; `0` reports all alternative HSPs. |
| `--diamond-sensitivity` | DIAMOND default | Sensitivity mode: `fast`, `mid-sensitive`, `sensitive`, `very-sensitive`, `ultra-sensitive`. |

An explicit `--min-e-value` applies to DIAMOND searches and to HMM models using an E-value
fallback. When omitted, FASTA searches use the shared anvi'o default and HMM sources retain
the threshold saved during setup. Embedded TC/GA/NC cutoffs always take priority.

E-values must be finite and greater than zero; percent identity and query coverage must be
finite and between 0 and 100. Thread counts must be positive integers. `--max-target-seqs` and `--max-hsps` must be
nonnegative integers; zero requests all targets or HSPs, respectively.
DIAMOND-specific options require a selected DIAMOND source (including an enabled companion).
Likewise, `--hmmer-program` requires a selected HMM source. Inapplicable options and an empty
`--database` selection raise an error instead of being silently ignored.

## Checking what databases are available

{{ codestart }}
anvi-setup-user-annotation-db --list
{{ codestop }}

## Searching for results afterwards

Search for a model name within your HMM annotations (replace `ModelA` with your model):

{{ codestart }}
anvi-search-functions --contigs-db %(contigs-db)s \
                      --annotation-sources MyHMMs_HMM \
                      --search-terms ModelA
{{ codestop }}

{{ codestart }}
anvi-export-functions --contigs-db %(contigs-db)s --annotation-sources MyHMMs_HMM,MyProteins_DIAMOND
{{ codestop }}

## Notes

* `--annotation-db-dir` defaults to the anvio standard user-annotation data directory. Use
  `--annotation-db-dir` consistently between setup and run if you use a custom path.
* Prepared paths are relative to the annotation directory. Move or share the whole directory
  and pass its new location with `--annotation-db-dir`. Keep its internal layout unchanged.
  Legacy manifests using the standard `hmm/` and `diamond/` layout are also resolved at the
  new location. Original input paths are retained only as provenance.
* Each invocation creates one managed workspace. Protein sequences are exported once and
  shared by HMMER and DIAMOND searches. Source folders contain outputs and logs; mixed HMM
  sources have a subfolder per cutoff group. Successful runs remove the workspace unless
  `--debug` is requested. Failed runs retain it and print one root path. The persistent
  cutoff reports are preserved independently of workspace cleanup.
* `--max-target-seqs` defaults to 1. Increasing it preserves all reported targets; increasing
  `--max-hsps` also preserves alternative alignments for the same target. Some anvi'o views
  display only the best annotation even when multiple rows are stored.
* Use `--min-e-value` instead of the former `--evalue`. The old option and colon cutoff
  syntax are no longer accepted. Legacy manifest entries with type `diamond` remain readable.
