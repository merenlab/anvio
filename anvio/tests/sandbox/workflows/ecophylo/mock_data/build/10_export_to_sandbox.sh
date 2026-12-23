#!/bin/bash
# Copies what the EcoPhylo test needs into the anvi'o sandbox:
#
#   mock_data/fasta/                 mock genomes and metagenomes
#   mock_data/external_gene_calls/   gene calls for the mocks that use external gene calls
#   mock_data/hmms/                  Amt HMM directories (Pfam, strict and loose clade models)
#   mock_data/reads.tsv              what the test generates reads from
#   mock_data/reads/                 extra sequence for read generation
#   mock_data/provenance.tsv         where every mock gene comes from
#   mock_data/build/                 the design tables and scripts that made all of the above
#
# usage: ./10_export_to_sandbox.sh /path/to/anvio/anvio/tests/sandbox/workflows/ecophylo

set -euo pipefail

DEST=${1:?give the sandbox ecophylo directory}
HERE="$(cd "$(dirname "$0")" && pwd)"
cd "$HERE"

MOCK="${DEST:?}/mock_data"
rm -rf "${MOCK:?}"
mkdir -p "$MOCK/build/scripts" "$MOCK/hmms"

cp -r 08_MOCK_DATA/fasta 08_MOCK_DATA/external_gene_calls 08_MOCK_DATA/reads 08_MOCK_DATA/provenance.tsv "$MOCK/"
cp 08_reads.tsv "$MOCK/reads.tsv"
cp -r 07_HMM_DIRS/Amt* "$MOCK/hmms/"

cp accessions.tsv mock_design.tsv amt_clades.tsv amt_clade_cutoffs.tsv 08_reads.tsv \
   01_download_and_annotate.sh 02_gene_identity.sh 03_build_amt_hmms.sh 04_make_hmm_dirs.sh \
   05_build_mock_data.py 06_check_mock_data.sh 10_export_to_sandbox.sh "$MOCK/build/"
cp scripts/*.py "$MOCK/build/scripts/"
