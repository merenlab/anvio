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
| Protein FASTA, DIAMOND | `{name}_DIAMOND` | `MyProteins_DIAMOND` |
| Protein FASTA, BLASTP | `{name}_BLASTP` | `MyProteins_BLASTP` |

When an HMM database was set up with a companion FASTA, `{name}_HMM` and the selected engine's FASTA source
are populated in a single run.

Use `--skip-companion` to search the selected HMM profiles without their companion FASTA
databases. Standalone FASTA entries selected through `--database` are still searched.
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

### FASTA sources

| Column | Content |
|--------|---------|
| `source` | `{db_name}_DIAMOND` or `{db_name}_BLASTP` |
| `accession` | Database accession (e.g. UniProt `P12345`), with numeric version and isoform suffixes preserved |
| `function` | `{description}` from the FASTA header, or the normalized sequence ID |
| `e_value` | BLASTP E-value |

The `description` in the FASTA `function` field is taken from the FASTA header line built at
setup time (everything after the first space). If no description was present in the header the
normalized ID is used instead. The source suffix (`_HMM`, `_DIAMOND`, or `_BLASTP`) identifies the search
method; no `[HMM]` or `[DMND]` prefix is added to the function description.
`--qcov` filters hits by query coverage using the selected engine's coverage option.

Malformed search rows, non-finite scores, invalid identifiers, and invalid alignment lengths
raise a configuration error before results are stored. Blank lines are ignored. For both FASTA engines, the standard anvi'o BLAST tabular helper selects **one best eligible
alignment per query gene and annotation source**. The lowest E-value wins; when E-values
are equal, the last reported eligible alignment wins, matching the existing helper.
Identity filtering is applied before selection, so an excluded top-scoring alignment does
not hide another eligible candidate. Multiple targets or HSPs may be searched, but only one
annotation is stored per gene/source. HMM sources can still assign multiple model annotations.

Accession cleanup for HMM sources happens at setup time in the copied profile, before HMMER
runs. Both prepared metadata and HMM headers carry the same accession. There is no SQL or
runtime rewrite of HMM accessions. Rebuild older prepared HMM sources to apply the new cleanup.
For standard DIAMOND IDs, legacy mapping files cannot override the accession with an entry-name
fragment or remove its version. Previously stored annotations require `--force-overwrite` to update.

## HMM cutoff groups

Annotation uses the cutoff choices saved by %(anvi-setup-user-annotation-db)s. Newly prepared
sources default to GA; setup accepts `--hmm-cutoff ga|tc|nc|evalue|auto` and model-specific
policies through %(user-annotation-hmm-cutoff-overrides-txt)s. In `auto`, the current priority
is **GA > TC > NC > E-value fallback**. Named model overrides take precedence over the
source-wide setup policy.

These are setup options, not annotation options. Existing sources retain their saved groups,
including legacy TC-first plans. The runner does not recalculate groups using a new default.
Rebuild an entry to change its prepared policy.

A uniform source is searched once. Mixed sources are searched in cutoff groups and their
hits are combined under the single `{name}_HMM` source. The manifest's `cutoff_groups` maps
each flag to the exact HMM `NAME` values searched with it. `cutoff_policy` and
`model_cutoff_overrides` record how a newly prepared plan was selected. Numerical embedded
scores remain in `genes.hmm.gz`; `noise_cutoff_terms.txt` alone does not describe mixed groups.

An explicit runtime `--min-e-value` changes only E-value groups. Models named in `--cut-tc`
use the supplied numerical TC thresholds, taking precedence over their saved policies.
Other models retain their prepared groups. Runtime overrides do not rewrite the prepared
source files or manifest. The terminal reports searched groups, and the automatic
%(user-annotation-hmm-cutoffs-txt)s records their effective flags, scores, provenance and
status, including models without hits.

## Automatic cutoff reports

No report flag is required. Each invocation creates a new persistent run directory under
`<contigs-db>.cutoffs/`, beside the contigs database. For example, `CONTIGS.db` produces a
folder called `CONTIGS.db.cutoffs/`. The timestamped run directories preserve reports from
previous invocations, including when `--force-overwrite` replaces annotations.

Separate reports are generated for the engines selected:

| Report | Contents |
|--------|----------|
| %(user-annotation-hmm-cutoffs-txt)s (`hmm-cutoffs.tsv`) | One row per searched HMM model, with the effective flag, sequence/domain bit-score thresholds or E-value, provenance, and source status. |
| %(user-annotation-diamond-cutoffs-txt)s (`diamond-cutoffs.tsv`) | One row per DIAMOND source, including companions, with E-value, identity/coverage filters, target/HSP limits, sensitivity, and source status. |
| %(user-annotation-blastp-cutoffs-txt)s (`blastp-cutoffs.tsv`) | One row per BLASTP source, including companions, with E-value, identity/coverage filters, target/HSP limits, and source status. |

A HMM-only selection produces only `hmm-cutoffs.tsv`; a FASTA-only selection produces only
`diamond-cutoffs.tsv` or `blastp-cutoffs.tsv`, according to `--fasta-program`. A source skipped because its annotation already exists contributes
one `skipped_existing` summary row with blank threshold and program fields: the current
invocation did not search that source and cannot reconstruct its earlier parameters.

`completed` means that the source's results were stored successfully, including successful
searches with no hits. A source that fails before its results are stored has `failed` rows
for the parameters planned for that source. Completed sources retain their status if a later
source or companion fails. Sources not reached are absent; an error before a source's metadata
can be prepared may leave no rows for it. Keep the reports and the invocation with your results
when documenting your Methods.

Use `--report-path` to choose another parent folder for all selected reports:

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

## FASTA search options

| Flag | Default | Description |
|------|---------|-------------|
| `--fasta-program` | `diamond` | Select `diamond` or NCBI `blastp` for standalone FASTA sources and enabled companions. The corresponding index must already be prepared. |
| `--min-e-value` / `-e` | Shared anvi'o default for FASTA; prepared fallback for HMM | E-value cutoff for FASTA and HMM fallback searches; embedded TC/GA/NC remain unchanged. |
| `--max-target-seqs` | `1` | Maximum candidate target sequences per query; `0` searches all targets. Only the best eligible hit per query/source is stored. |
| `--min-pident` | none | Minimum percent identity (0–100). Hits below this threshold are discarded. |
| `--qcov` | none | Minimum query coverage (0–100%%). Hits where the aligned region covers less than this fraction of the query sequence are discarded. |
| `--max-hsps` | Selected engine's default | Maximum candidate HSPs per target/query pair; `0` requests all HSPs. Only one eligible hit per query/source is imported. |
| `--diamond-sensitivity` | DIAMOND default | DIAMOND only. Sensitivity mode: `fast`, `mid-sensitive`, `sensitive`, `very-sensitive`, `ultra-sensitive`. |

An explicit `--min-e-value` applies to FASTA searches and to HMM models using an E-value
fallback. When omitted, FASTA searches use the shared anvi'o default and HMM sources retain
the threshold saved during setup. Embedded TC/GA/NC cutoffs always take priority.

E-values must be finite and greater than zero; percent identity and query coverage must be
finite and between 0 and 100. Thread counts must be positive integers. `--max-target-seqs` and `--max-hsps` must be
nonnegative integers; zero requests all targets or HSPs, respectively.
FASTA options require a selected FASTA source (including an enabled companion).
`--diamond-sensitivity` is rejected with `--fasta-program blastp`.
Likewise, `--hmmer-program` requires a selected HMM source. Inapplicable options and an empty
`--database` selection raise an error instead of being silently ignored.

### NCBI BLASTP behaviour

Prepare the BLASTP index with `--fasta-program blastp` or `both` during setup, then select it
explicitly during annotation. Prepared DIAMOND-only directories continue to work unchanged
with the default engine. There is no automatic engine fallback or index conversion.

{{ codestart }}
anvi-run-user-annotation --contigs-db %(contigs-db)s \
                         --annotation-db-dir %(user-annotation-db)s \
                         --database MyProteins --fasta-program blastp \
                         --max-target-seqs 10
{{ codestop }}

BLASTP runs NCBI's `blastp` task. `--max-target-seqs 0` is translated to the reference sequence
count, because NCBI requires a positive limit. Positive limits, including values above five,
are passed directly to BLASTP. For `--max-hsps`, omission keeps the native default and `0`
requests no HSP limit; BLASTP has no HSP limit by default. DIAMOND's existing defaults are unchanged.

`--qcov` uses BLASTP's per-HSP `-qcov_hsp_perc` filter. BLASTP has no native percent-identity
option for protein searches, so `--min-pident` filters its output before import, using the
exact identical-residue count divided by alignment length. BLASTP applies its target/HSP
limits before emitting candidates. The wrapper filters these candidates by identity and then
uses the standard helper to select the lowest E-value. Candidates excluded by BLASTP's own
limits cannot be recovered during this selection. DIAMOND continues to use its native identity filter.

The engines have different search algorithms, statistical estimates, tie handling, and native
defaults. Their results are not promised to be identical. Accessions and descriptions follow
the same normalization rules for both engines; BLASTP requires its setup-time ID mapping.
Annotations from both engines can coexist, and `--force-overwrite` replaces only the selected
engine's source. HMM annotations and other engine sources are retained.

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
  shared by HMMER and the selected FASTA engine. Source folders contain outputs and logs; mixed HMM
  sources have a subfolder per cutoff group. Successful runs remove the workspace unless
  `--debug` is requested. Failed runs retain it and print one root path. The persistent
  cutoff reports are preserved independently of workspace cleanup.
* `--max-target-seqs` defaults to 1. Increasing it or `--max-hsps` changes the search candidates,
  while import retains only one best eligible alignment per gene and FASTA source. This
  replaces the earlier user-annotation behaviour that imported every reported alignment.
  Already stored annotations are unchanged until the source is rerun with `--force-overwrite`.
* Use `--min-e-value` instead of the former `--evalue`. The old option and colon cutoff
  syntax are no longer accepted. Legacy manifest entries with type `diamond` and the former `companion_diamond` key remain readable.
