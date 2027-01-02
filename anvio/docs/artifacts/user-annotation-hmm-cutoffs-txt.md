A TAB-delimited report produced by %(anvi-run-user-annotation)s that records the effective
cutoffs for custom HMM annotation. `hmm-cutoffs.tsv` is generated automatically whenever
HMM databases are selected. A %(user-annotation-db)s manifest describes the
prepared grouping, while this report also accounts for `--cut-tc` and `--min-e-value` overrides.
New setup defaults to GA, with optional source and model policies; legacy prepared groups are
retained. See %(user-annotation-hmm-cutoff-overrides-txt)s for setup-time model choices.

## Format

Completed HMM sources have one row per searched model, including models that returned no hits.
No cutoff columns are added to the contigs database: annotations remain %(functions)s under
a single source name per HMM database.

| Column | Description |
|--------|-------------|
| `database` | Database name in the prepared manifest. |
| `source` | Functional annotation source, for example `MyHMMs_HMM`. |
| `model` | Exact HMM `NAME`, including any suffix. |
| `accession` | Accession reported by the prepared model; version and isoform suffixes are retained. |
| `program` | HMMER program used: `hmmscan` or `hmmsearch`. |
| `cutoff` | Effective flag: `--cut_tc`, `--cut_ga`, `--cut_nc`, or `-E`. |
| `sequence_bitscore` | Full-sequence bit-score threshold for TC/GA/NC searches; blank for E-value searches. |
| `domain_bitscore` | Domain bit-score threshold for TC/GA/NC searches; blank for E-value searches. |
| `e_value` | Effective E-value for fallback searches; blank for TC/GA/NC searches. |
| `origin` | `embedded`, `custom`, `setup_fallback`, or `runtime_fallback`. |
| `status` | `completed`, `failed`, or `skipped_existing`, as described below. |

`custom` identifies values supplied through `--cut-tc`, including the domain cutoff inherited
from the sequence cutoff when it was omitted. `runtime_fallback` identifies an explicit
`--min-e-value` override; `setup_fallback` uses the threshold stored during preparation.
TC/GA/NC numeric thresholds are read from the profiles actually searched. Scores retain their
floating-point precision, and E-values are written in a form that preserves small thresholds.

## Source status

A row is `completed` only after all cutoff groups for its HMM source have succeeded and the
combined annotations have been stored through anvi'o's database APIs. A model with no hits
still has a completed row. A failed source has `failed` rows describing its planned cutoffs;
these rows do not claim that every group finished or that new annotations were stored.

A source skipped because its annotation already exists has one `skipped_existing` summary row.
The model, accession, program, cutoff, threshold, and origin fields are blank: this invocation
did not search that source, and its previous thresholds are unknown. This includes registered
empty sources. Use `--force-overwrite` to run the source again; a new report directory is created automatically.

On an error, the report includes sources reached so far. A completed HMM source stays completed
if a later source or its FASTA companion fails. Sources not reached are absent. An error
before model metadata can be read may produce no rows for that source. FASTA searches do
not produce HMM model rows.

## Keeping the report

Each invocation creates a new persistent subdirectory under `<contigs-db>.cutoffs/`, beside
the contigs database. Use `--report-path DIR` to choose another parent folder. Existing
reports and other files are preserved, including with `--force-overwrite`. The output is
checked before annotations change, and the terminal prints the report path.

{{ codestart }}
anvi-run-user-annotation --contigs-db %(contigs-db)s \
                         --annotation-db-dir %(user-annotation-db)s \
                         --report-path CUTOFF_REPORTS
{{ codestop }}

FASTA sources, including HMM companions, have a separate
%(user-annotation-diamond-cutoffs-txt)s or %(user-annotation-blastp-cutoffs-txt)s in the same
run directory, according to the selected engine. Reports survive temporary
workspace cleanup. Keep them alongside your invocation and results for recording your Methods.

Searches share a single exported protein FASTA within one managed workspace. Successful runs
remove that workspace unless `--debug` is requested; errors retain it and print its root path.
These temporary files are separate from the persistent reports.
