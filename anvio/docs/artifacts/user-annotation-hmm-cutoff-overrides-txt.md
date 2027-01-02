A TAB-delimited input for %(anvi-setup-user-annotation-db)s that selects HMM cutoff policies
for individual models. Pass it with `--hmm-cutoff-overrides`. It does not contain numerical
cutoff scores; the annotation runner's separate `--cut-tc` TSV supplies custom TC numbers.

## Format

All three columns are required. An optional header and comment lines beginning with `#`
are accepted. Save the input as TAB-delimited text, not Markdown.

| Column | Description |
|--------|-------------|
| `database` | HMM database name in the source TSV for this setup invocation. |
| `model` | Exact HMM `NAME`, including any suffix; not the accession. |
| `cutoff` | One of `ga`, `tc`, `nc`, `evalue`, or `auto`. |

|**`database`**|**`model`**|**`cutoff`**|
|:--|:--|:--|
|MyHMMs|ModelA|tc|
|MyHMMs|ModelC|evalue|

## Priority and validation

Named model policies take precedence over setup's `--hmm-cutoff`, which defaults to GA.
`ga`, `tc`, and `nc` require the corresponding embedded sequence and domain thresholds.
`evalue` uses setup's `--min-e-value`; `auto` currently chooses GA, then TC, then NC, then
the E-value fallback. This automatic order is a wrapper policy rather than a recommendation
for every HMM database. Choose according to the source authors' guidance.

Unknown databases, unknown models, invalid policies, duplicate database/model pairs, and
missing requested thresholds are errors. Source-specific validation failures are reported
as setup failures; affected entries are not registered. Overrides apply only to HMM sources.
The source TSV remains %(user-annotation-sources-txt)s with its existing two/three-column format.

{{ codestart }}
anvi-setup-user-annotation-db --input-tsv %(user-annotation-sources-txt)s \
                               --annotation-db-dir %(user-annotation-db)s \
                               --hmm-cutoff ga \
                               --hmm-cutoff-overrides %(user-annotation-hmm-cutoff-overrides-txt)s
{{ codestop }}

Setup saves the policy, overrides, and resulting groups in %(user-annotation-db)s.
Existing prepared entries are skipped; remove and rebuild an entry to change its choices.
The new GA default does not alter legacy execution plans. `--reset` refuses to delete this
input file, and the policy options cannot be combined with `--list` or `--remove`.

During annotation, numerical `--cut-tc` overrides take precedence over the saved policies.
The effective flags and numerical thresholds appear in %(user-annotation-hmm-cutoffs-txt)s.
