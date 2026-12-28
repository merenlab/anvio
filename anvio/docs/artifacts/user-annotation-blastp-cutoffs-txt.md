A TAB-delimited report produced automatically by %(anvi-run-user-annotation)s when
`--fasta-program blastp` selects standalone FASTA databases or enabled HMM companions.
`blastp-cutoffs.tsv` records one row per annotation source, including sources with no hits.
HMM model thresholds are recorded separately in %(user-annotation-hmm-cutoffs-txt)s;
DIAMOND invocations use %(user-annotation-diamond-cutoffs-txt)s instead.

## Format

| Column | Description |
|--------|-------------|
| `database` | Database name in the prepared %(user-annotation-db)s manifest. |
| `source` | Functional annotation source, for example `MyProteins_BLASTP`. |
| `program` | `blastp`; the NCBI `blastp` task is used. |
| `e_value` | Effective E-value threshold. |
| `e_value_origin` | `runtime` for an explicit `--min-e-value`, otherwise `shared_default`. |
| `min_pident` | Requested identity percentage; blank if no additional filter was requested. |
| `qcov` | Requested per-HSP query coverage percentage; blank if no additional filter was requested. |
| `max_target_seqs` | Requested maximum candidate targets per query; `0` is translated to the reference sequence count. Import retains one best eligible hit. |
| `max_hsps` | Requested maximum candidate HSPs per target/query pair; `0` and a blank field both use BLASTP's unlimited native setting. |
| `status` | `completed`, `failed`, or `skipped_existing`. |

Identity filtering uses exact identical-residue counts from BLASTP output and is applied before
best-hit selection, after BLASTP's target and HSP limits. Coverage uses native `-qcov_hsp_perc`. Blank
optional fields indicate that no override was requested. Preserve the command and installed
BLAST version alongside the report for your Methods.

The target and HSP values describe the search, not the number of annotations imported.
For both FASTA engines, the native BLAST output helper retains one eligible hit per query
and source: the lowest E-value, with the last eligible alignment winning an equal-E-value tie.
Previously stored sources are unchanged until explicitly reannotated.

## Source status

A row becomes `completed` after the search output has been parsed and stored as %(functions)s.
Successful searches with no hits register an empty source. Failed sources have `failed` rows
for their planned parameters; earlier completed sources keep their status. Sources not reached
are absent, and errors before source preparation may leave no row.

Sources skipped because their annotations already exist have `skipped_existing` summary rows
with blank program and parameter fields: the current run cannot reconstruct earlier settings.
Use `--force-overwrite` to search them again. BLASTP and DIAMOND annotations use distinct source
names; overwriting one does not remove the other.

## Keeping the report

Each invocation creates a new persistent run directory under `<contigs-db>.cutoffs/` by default.
Use `--report-path DIR` to choose another parent folder for all selected reports. Existing
reports are preserved, including with `--force-overwrite`.

{{ codestart }}
anvi-run-user-annotation --contigs-db %(contigs-db)s \
                         --annotation-db-dir %(user-annotation-db)s \
                         --fasta-program blastp --report-path CUTOFF_REPORTS
{{ codestop }}

The single temporary workspace contains the shared protein query, source outputs, and logs.
Successful runs remove it unless `--debug` was requested; failures retain it automatically.
The persistent report is kept in either case.
