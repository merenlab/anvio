# EcoPhylo test data

`anvi-self-test --suite workflow-ecophylo` runs `run_workflow_tests_for_ecophylo.sh`, which runs the
EcoPhylo workflow on the mock data in this directory and compares the results to `expected/`.

## mock_data/

Mock genomes and mock metagenomes built from 13 real pelagic genomes (accessions in
`build/accessions.tsv`). Every mock contig is one target gene (or a pair of tandem copies) with 400 nt
of real flanking sequence, and `provenance.tsv` gives the source genome, contig and coordinates of
every mock gene.

| mock | content |
|---|---|
| `G_HTCC1062`, `G_MED4`, `G_WH8102`, `G_DSS3`, `G_SCM1` | genomes: Ribosomal L16, every Amt copy, a RecA decoy |
| `MG_coastal` | HTCC1002 (clusters with HTCC1062), an exact copy of `G_DSS3` (a MAG), SAR116, MED4 mutated to 98% (clusters with MED4) |
| `MG_open_ocean` | MIT9515, MIT9312, HTCC7211, SAR86, MED4 mutated to 96% (does not cluster with MED4) |
| `MG_mesopelagic` | MGII (L16, no Amt), *Polaribacter* (tandem Amt copies), an exact copy of `G_SCM1`; gene calls by Prodigal |

The other mocks use the external gene calls in `external_gene_calls/`. The mutated MED4 copies only
carry synonymous changes, so their proteins (and SCG taxonomy) are those of MED4. One Amt copy of
*Ruegeria* DSS-3 is truncated by 10 codons, so it is a partial gene call.

The target families are Ribosomal L16 (`Bacteria_71`, compatible with `anvi-estimate-scg-taxonomy`)
and the ammonium transporter Amt (PF00909). `hmms/` has:

- `Amt`: PF00909 with Pfam's gathering cutoff, the external HMM case
- `Amt_<clade>_strict` and `Amt_<clade>_loose`: clade-specific Amt models (Alpha, Cyano, Archaea)
  built from the Amt copies of the source genomes, for the HMM group case. With strict bitscore
  cutoffs every gene is in at most one clade model; with loose ones most genes are in all of them.

`reads.tsv` describes the five samples the test generates with `anvi-script-gen-reads`. `S05_no_targets`
has reads from the decoys and from a stretch of SAR86 without any target gene, so no read maps to a
target.

`build/` has the tables and scripts that made all of the above from the source genomes, starting with
`01_download_and_annotate.sh` (NCBI datasets, then anvi'o).

## Checking results

`check_ecophylo_results.py report RUN_DIR REPORT_DIR` turns an EcoPhylo output directory into tables
that identify every sequence by its HMM source, mock contig and start position, so they do not depend
on how the workflow names its sequences: the sequences that entered clustering, the clusters, the tree
tips, the sequence counts after each step, misc data, SCG taxonomy, and in profile mode the coverage and
detection of every representative in every sample. `compare REPORT_DIR EXPECTED_DIR` compares two sets
of tables, with a tolerance for coverage and detection.

If a change to EcoPhylo changes its results on purpose, check the new tables against the mock data,
then record them with `ECOPHYLO_RECORD_EXPECTED=1 anvi-self-test --suite workflow-ecophylo`.
