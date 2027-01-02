Prepares user-provided HMM profiles or protein FASTA files as custom functional annotation
databases and organises them in a structured output directory that %(anvi-run-user-annotation)s
can consume directly.

## Overview

Functional annotation in anvi'o is normally driven by curated collections such as KEGG KOfams,
Pfams, or COGs. `anvi-setup-user-annotation-db` lets you bring your own database — either a set
of HMM profiles (HMMER3 format) or a collection of protein sequences (FASTA format) — and
prepares everything needed to run annotation without manual intermediate steps.

The program reads a %(user-annotation-sources-txt)s that maps a unique name to a file path, then for each entry:

* **HMM profiles** — parses every model, extracts per-model cutoff annotations (TC, GA, NC),
  creates a standard anvi'o HMM source directory (genes.hmm.gz, genes.txt, kind.txt,
  noise_cutoff_terms.txt, reference.txt, target.txt). Models are grouped by their selected
  cutoff so each group is searched with the selected flag at run time. Missing `ACC` lines are
  detected at setup time: a single warning lists all affected models and the model name is used as
  the accession so downstream steps are never blocked. Clean accessions are written into both
  `genes.txt` and the copied HMM headers. Numeric version suffixes such as `PF00001.23` are preserved.

* **Protein FASTA files** — builds a DIAMOND index by default. `--fasta-program blastp` uses
  NCBI `makeblastdb`; `--fasta-program both` prepares separate indices for both engines.
  FASTA headers are parsed at setup time to build a per-sequence ID-normalization mapping stored
  alongside the selected search index. Common database formats are auto-detected and normalized without any
  user input (see *ID normalization* below).

All prepared databases and their metadata are recorded in a `manifest.json` file inside the
%(user-annotation-db)s directory so that %(anvi-run-user-annotation)s can find them later.

Configuration and file/path validation errors are reported per database; setup skips the affected
entry and continues with the remaining entries. Unexpected programming errors and I/O failures
propagate so they can be diagnosed instead of being hidden as skipped databases.

The program **validates file content** against the file extension. If a file claims to be an HMM
profile by extension but contains FASTA sequences (or vice versa), setup reports an error
and skips that database. The summary identifies failed entries; they are not added to the manifest.

## Input TSV format

The %(user-annotation-sources-txt)s input is a plain tab-delimited text file with two or three columns:

| Column | Required | Description |
|--------|----------|-------------|
| `name` | yes | A unique identifier for this database. Used as the base of the annotation source name inside the contigs database (see *Source naming* below). |
| `path` | yes | Absolute or relative path to the HMM profile file or protein FASTA file. |
| `companion_fasta` | no | Path to a protein FASTA file containing the sequences that were used to build the HMM profiles. When provided, setup also prepares this FASTA for the selected engine so that %(anvi-run-user-annotation)s runs both an HMM search and a DIAMOND or BLASTP search in a single call. Useful for cross-validating HMM hits against their source sequences. Only valid for HMM entries; supplying it for a FASTA-only entry raises an error. |

Database names are validated with anvi'o's standard database-name validator: use ASCII
letters, digits, and underscores, and do not start with a digit. Commas and spaces are invalid.

An optional header line and comment lines (starting with `#`) are allowed:

|**`name`**|**`path`**|**`companion_fasta`**|
|:--|:--|:--|
|MyHMMs|/data/my_models.hmm|/data/my_model_sequences.faa|
|MyProteins|/data/reference_proteins.faa||

The table represents a TAB-delimited file, not a Markdown input file. Leave the optional
`companion_fasta` field blank or omit it when there is no companion. No `type` or `db` column
is used: setup detects the input type from the file extension and content.

Each data row must contain exactly two or three columns. A header is recognized only on
the first data line, using a name-column label and `path` in the second column; a database
actually named `name`, `db_name`, or `database` is not skipped. FASTA identifiers must be
unique, and descriptions may be separated from the identifier by spaces or tabs. HMM models
must be terminated by `//`; a truncated final model is rejected rather than dropped.

Accepted extensions:

* HMM profiles: `.hmm`, `.hmm.gz`
* Protein FASTA: `.faa`, `.fasta`, `.fa`, `.fas` (also gzip-compressed)

If no recognised extension is found the program sniffs the file content (HMMER3/f header for
HMM; `>` prefix for FASTA). If the extension and content disagree, an error is raised.
The first ten FASTA sequences are checked for invalid protein characters and nucleotide-only
content (A, C, G, T, U, N). `.fna` and `.fna.gz` files are rejected. This is a sanity check,
not a proof of sequence type: very short proteins composed only of those letters may be
ambiguous, and errors beyond the sampled sequences may still be caught by the selected search engine.
The same checks apply to companion FASTA files.

## Source naming in the contigs database

%(anvi-run-user-annotation)s stores all results in the `gene_functions` table. To make the
search method immediately visible, the annotation source name carries a suffix:

| File type | Annotation source name |
|-----------|----------------------|
| HMM profile | `{name}_HMM` (e.g. `MyHMMs_HMM`) |
| Protein FASTA, DIAMOND | `{name}_DIAMOND` (e.g. `MyProteins_DIAMOND`) |
| Protein FASTA, BLASTP | `{name}_BLASTP` (e.g. `MyProteins_BLASTP`) |

When a companion FASTA is provided for an HMM entry, `{name}_HMM` and the selected engine's FASTA source
appear in the gene_functions table after running %(anvi-run-user-annotation)s.

## Noise cutoff strategy for HMM profiles

New HMM sources use **GA by default**. Use `--hmm-cutoff` to select a policy:

| Policy | Behaviour |
|--------|-----------|
| `ga` (default) | Use each model's embedded GA sequence and domain thresholds. |
| `tc` | Use each model's embedded TC thresholds. |
| `nc` | Use each model's embedded NC thresholds. |
| `evalue` | Use `--min-e-value` for every model. |
| `auto` | Independently choose GA, then TC, then NC, then the E-value fallback for each model. |

An explicit `ga`, `tc`, or `nc` policy requires that threshold in every affected model.
A missing requested threshold is a setup error: the affected source is skipped and is not
registered. Select `auto`, `evalue`, or supply a model override to handle those models explicitly.
There is no silent fallback from a requested GA policy. The `auto` order is a wrapper policy;
use database authors' recommendations to choose thresholds for your sources.

For example, prepare an HMM collection with different available annotations:

{{ codestart }}
anvi-setup-user-annotation-db --input-tsv %(user-annotation-sources-txt)s \
                               --annotation-db-dir %(user-annotation-db)s \
                               --hmm-cutoff auto
{{ codestop }}

Use `--hmm-cutoff-overrides` with a %(user-annotation-hmm-cutoff-overrides-txt)s to override
specific models. The TAB-delimited file has three required columns:

|**`database`**|**`model`**|**`cutoff`**|
|:--|:--|:--|
|MyHMMs|ModelA|tc|
|MyHMMs|ModelC|evalue|

Model names match the exact HMM `NAME`. These policies take precedence over `--hmm-cutoff`;
for example, `ModelA` uses TC even when GA is the source default. All five policies are allowed.
Unknown databases, unknown models, duplicate overrides and invalid policy names are errors.
The database must be listed in this invocation's source TSV. Overrides apply only to HMM entries.

{{ codestart }}
anvi-setup-user-annotation-db --input-tsv %(user-annotation-sources-txt)s \
                               --annotation-db-dir %(user-annotation-db)s \
                               --hmm-cutoff ga \
                               --hmm-cutoff-overrides %(user-annotation-hmm-cutoff-overrides-txt)s
{{ codestop }}

Setup stores `cutoff_policy`, `model_cutoff_overrides`, and the effective `cutoff_groups` in
`manifest.json`. Uniform sources store their selected flag in `noise_cutoff_terms.txt`.
Mixed sources store the E-value fallback in that file to remain valid anvi'o HMM sources;
the user-annotation runner searches the actual per-model groups from the manifest and combines
their hits under one source name. No other anvi'o program's cutoff handling is changed.

`--min-e-value` (`-e`) supplies the E-value policy and fallback threshold. During annotation,
an explicit `--min-e-value` overrides only E-value searches. The runner's `--cut-tc` TSV supplies
numeric TC scores for named models and takes precedence over their prepared policies.
The automatic %(user-annotation-hmm-cutoffs-txt)s records the effective flags and scores,
including runtime overrides and models without hits. `--report-path` chooses its destination.

Existing prepared entries retain their saved groups, including legacy TC-first assignments.
Changing the setup default does not reinterpret or rewrite them. Remove and rebuild a prepared
entry to change its policy; use `--force-overwrite` during annotation to replace existing
annotations after the new search succeeds. To use different source-wide policies, prepare
separate source TSVs in successive setup invocations, or use explicit model overrides.

## FASTA ID normalization

When setting up a protein FASTA database the program parses every FASTA header and auto-detects
the format to produce a clean, human-readable accession. No user configuration is required.

| Input sseqid format | Normalized accession | Example |
|---------------------|---------------------|---------|
| `sp\|P12345\|RECA_ECOLI` | UniProt accession | `P12345` |
| `tr\|A0A000\|GENE_SPECIES` | UniProt accession | `A0A000` |
| `ref\|NP_123456.1\|` | accession with version preserved | `NP_123456.1` |
| `WP_012345678.1` | unchanged, version preserved | `WP_012345678.1` |
| `PF00001.23` | unchanged, version preserved | `PF00001.23` |
| `lcl\|gene_name` | inner id | `gene_name` |
| `pdb\|4HHB\|A` | structure + chain | `4HHB_A` |
| plain `recA` | unchanged | `recA` |

The protein description (everything after the first space in the FASTA header) is stored in an
ID-mapping JSON file alongside the prepared database. At run time this description is used as the
`function` field in the gene_functions table, so results read as human-friendly text rather than
raw database identifiers.

UniProt entry names are not used as accessions: proteins from different species may share
an entry-name fragment while having distinct accessions. The description provides the readable
label. Numeric version suffixes and UniProt isoform suffixes are retained. The runner also
recomputes these standard accessions from reported sequence IDs when reading older ID mappings,
so cached entry-name fragments or stripped versions cannot override the accession.

## HMM accession normalization

At setup time, HMM file extensions are stripped from accessions and the clean values are
written into both `genes.txt` and the copied `genes.hmm.gz`, including for compressed inputs.
Missing or placeholder (`-`) accessions are filled from the model name. Pfam and TIGRFAM
version suffixes are preserved because they carry version information:

* `GT5.hmm` → `GT5`
* `GT5.hmm.gz` → `GT5`
* `PF00001.23` → `PF00001.23` (unchanged)
* `TIGR00001.1` → `TIGR00001.1` (unchanged)

The original HMM `NAME` is preserved, including any suffix: it identifies models in cutoff
groups and custom `--cut-tc` files. Input profiles are not modified. To apply this setup-time
normalization to an existing prepared HMM source, remove that source with `--remove NAME`
and prepare it again from the original profile. Existing contigs-database annotations are
only updated when annotation is run again with `--force-overwrite`.

Prepared cutoff groups are reused during annotation. If an older setup assigned GA or NC
to every model despite higher-priority annotations in some profiles, remove and set up that
HMM entry again to recompute the groups, then rerun annotation with `--force-overwrite`.

## Basic usage

Set up all databases listed in a TSV (output goes to the default directory):

{{ codestart }}
anvi-setup-user-annotation-db --input-tsv %(user-annotation-sources-txt)s
{{ codestop }}

Set up to a custom directory:

{{ codestart }}
anvi-setup-user-annotation-db --input-tsv %(user-annotation-sources-txt)s \
                               --annotation-db-dir %(user-annotation-db)s
{{ codestop }}

Reset an existing directory and rebuild from scratch:

{{ codestart }}
anvi-setup-user-annotation-db --input-tsv %(user-annotation-sources-txt)s \
                               --annotation-db-dir %(user-annotation-db)s \
                               --reset
{{ codestop }}

Use multiple threads for `diamond makedb`:

{{ codestart }}
anvi-setup-user-annotation-db --input-tsv %(user-annotation-sources-txt)s \
                               --num-threads 8
{{ codestop }}

## Choosing a FASTA search engine

The setup and runner both accept `--fasta-program`. Setup accepts `diamond` (the default),
`blastp`, or `both`; the runner accepts `diamond` (the default) or `blastp`. This choice applies
to every standalone FASTA and HMM companion in that invocation. HMM searches are unaffected.
For an HMM-only input without companions, omit this option.

Prepare both indices so either engine can be selected later:

{{ codestart }}
anvi-setup-user-annotation-db --input-tsv %(user-annotation-sources-txt)s \
                               --annotation-db-dir %(user-annotation-db)s \
                               --fasta-program both
anvi-run-user-annotation --contigs-db %(contigs-db)s \
                         --annotation-db-dir %(user-annotation-db)s \
                         --fasta-program blastp
{{ codestop }}

BLASTP uses NCBI's native protein database; DIAMOND uses its `.dmnd` database. A shared BLAST
index is supported only by DIAMOND builds compiled with BLAST-database support, which cannot
be assumed from the version number. This implementation therefore prepares separate indices.
`both` requires both toolchains and more disk space; `blastp` requires only `makeblastdb` and
`blastp` for FASTA preparation and annotation.

BLAST target IDs are replaced with internal identifiers during preparation and restored through
`blast/<name>/id_mapping.json` during annotation. This prevents NCBI's interpretation of FASTA
identifier syntax from changing accessions, version suffixes, isoforms, or descriptions.
The internal identifiers are never stored as functional annotations. Keep the mapping with the index.

Annotation uses only prepared files and never builds an index or writes logs into the prepared
database directory. Selecting an engine without its index raises an error before any searches.
To add another engine to an already registered name, remove that prepared entry and rebuild it
with `--fasta-program both`; existing annotations in the contigs database are retained.

## Adding databases to an existing directory

If the output directory already has a `manifest.json`, running setup again with a new `--input-tsv`
only processes entries whose names are **not yet in the manifest**. Already-registered databases
are skipped with a warning:

```
WARNING
'MyHMMs' is already in the manifest — skipping.
Use `--remove MyHMMs` first if you want to replace it.
```

The summary at the end reports how many databases were newly set up, how many were skipped, and
how many failed, so the outcome is always explicit. Use `--reset` to wipe the directory and
rebuild everything from scratch.

## Managing the manifest

Once an annotation directory exists you can inspect and modify it without re-running setup.
Use `--list` and `--remove` as **standalone** flags — they cannot be combined with `--input-tsv`
or `--reset`.

List all registered databases:

{{ codestart }}
anvi-setup-user-annotation-db --list
{{ codestop }}

Remove a single database and delete its prepared files (other databases are untouched):

{{ codestart }}
anvi-setup-user-annotation-db --remove MyOldHMMs
{{ codestop }}

Both commands use the default annotation directory unless `--annotation-db-dir` points elsewhere.
Removing or resetting prepared databases does not remove annotations already stored in a %(contigs-db)s.

`--fasta-program`, `--hmm-cutoff`, and `--hmm-cutoff-overrides` cannot be combined with
`--list` or `--remove`.
`--list` and `--remove` are mutually exclusive. Empty removal names and nonpositive thread
counts are rejected. Removal refuses paths outside the annotation directory, including
paths reached through symlinks. `--reset` refuses to proceed if it would delete the input TSV,
an input profile, a companion FASTA, or the HMM cutoff override TSV; move those inputs outside the output directory first.

## Output directory structure

```
annotation_dbs/
├── manifest.json                   # database registry
├── hmm/
│   └── MyHMMs/                    # standard anvi'o HMM source directory
│       ├── genes.hmm.gz           # HMM file (ACC lines injected for models that lacked them)
│       ├── genes.txt              # model name → normalized accession
│       ├── kind.txt
│       ├── noise_cutoff_terms.txt
│       ├── reference.txt
│       └── target.txt
├── blast/
│   └── MyProteins/               # present when BLASTP was selected
│       ├── database.*            # native makeblastdb index files
│       └── id_mapping.json       # internal ID → original accession and description
└── diamond/
    ├── MyProteins.dmnd            # binary DIAMOND database
    ├── MyProteins_id_mapping.json # sseqid → {clean_id, description}
    └── MyHMMs.dmnd                # companion DIAMOND database (if companion_fasta provided)
```

Prepared paths in `manifest.json` are relative to this output directory, so the complete
directory can be moved or shared and used from another working directory. Original input
paths are retained as provenance. Removing a database also deletes its ID mapping and,
for HMM entries, every prepared companion index and its mapping. BLAST source directories
contain all index components and are removed together; original FASTA inputs are retained.

## Requirements

* `diamond` must be installed and in `PATH` for `--fasta-program diamond` or `both`.
* NCBI `makeblastdb` and `blastp` must be installed and in `PATH` for `blastp` or `both`.
* `hmmscan` or `hmmsearch` must be available when later running %(anvi-run-user-annotation)s
  with HMM-based databases.

The setup and runner both use `--annotation-db-dir`; the former `--output-dir` setup option
is no longer accepted. New manifest entries use input type `fasta`; prepared binary files
use the selected engine's format. The runner also accepts legacy entries with type `diamond`
and the earlier `companion_diamond` manifest key.
Successful FASTA setup logs are removed from temporary storage; failed or `--debug`
runs retain their temporary directory and print its location.
