A TAB-delimited report produced automatically by %(anvi-run-user-annotation)s for selected
DIAMOND databases and enabled HMM companions. `diamond-cutoffs.tsv` records one row per
DIAMOND annotation source, rather than one row per hit. HMM thresholds are recorded separately
in %(user-annotation-hmm-cutoffs-txt)s. With `--fasta-program blastp`, the runner produces
%(user-annotation-blastp-cutoffs-txt)s instead.

## Format

| Column | Description |
|--------|-------------|
| `database` | Database name in the prepared %(user-annotation-db)s manifest. |
| `source` | Functional annotation source, for example `MyProteins_DIAMOND`. |
| `program` | `diamond blastp` for a source searched during this invocation. |
| `e_value` | Effective E-value threshold used for DIAMOND. |
| `e_value_origin` | `runtime` for an explicit `--min-e-value`, otherwise `shared_default`. |
| `min_pident` | Requested minimum percent identity; blank when no additional identity filter was requested. |
| `qcov` | Requested minimum query coverage percentage; blank when no additional coverage filter was requested. |
| `max_target_seqs` | Maximum candidate targets per query; `0` requests all targets. Import retains one best eligible hit. |
| `max_hsps` | Requested maximum candidate HSPs per target/query pair; `0` requests all alternative HSPs. Blank uses DIAMOND's built-in default. |
| `sensitivity` | Explicitly requested sensitivity mode; blank uses DIAMOND's built-in default. |
| `status` | `completed`, `failed`, or `skipped_existing`. |

Identity and coverage values are percentages between 0 and 100. Blank optional fields mean
that the wrapper did not request an additional filter or override; they do not claim a
specific built-in default for the installed DIAMOND version. Keep the invocation and tool
version alongside the reports when documenting your Methods.

The target and HSP values describe the search, not the number of annotations imported.
For both FASTA engines, the native BLAST output helper retains one eligible hit per query
and source: the lowest E-value, with the last eligible alignment winning an equal-E-value tie.
Previously stored sources are unchanged until explicitly reannotated.

## Source status

A row is `completed` after the search output has been parsed and its annotations stored as
%(functions)s. A successful search with no hits still has a completed row and registers an
empty annotation source. A source that fails before storing its new results has a `failed`
row describing the parameters planned for that source.

A source skipped because its annotation already exists has one `skipped_existing` summary row.
The program, thresholds, origin, and search-parameter fields are blank: this invocation did
not run that source, and its earlier parameters are unknown. This also applies to previously
registered empty sources. Use `--force-overwrite` to search the source again.

If a later source fails, earlier completed rows remain completed. Sources not reached are
absent; a failure before a source can be prepared may leave no row for it. An HMM source and
its DIAMOND companion have independent statuses and are written to their respective reports.

## Keeping the report

Reports are generated automatically in a new persistent run directory under
`<contigs-db>.cutoffs/`, beside the contigs database. `--report-path DIR` chooses another
parent folder for all selected report types. Previous runs and existing files are preserved, including
with `--force-overwrite`. Only reports for the selected engines are generated.

{{ codestart }}
anvi-run-user-annotation --contigs-db %(contigs-db)s \
                         --annotation-db-dir %(user-annotation-db)s \
                         --report-path CUTOFF_REPORTS
{{ codestop }}

The report remains after the single temporary search workspace is cleaned up. Use `--debug`
to retain the shared query FASTA, source outputs, and logs in that workspace as well. Failed
runs retain the workspace automatically and print its root path.
