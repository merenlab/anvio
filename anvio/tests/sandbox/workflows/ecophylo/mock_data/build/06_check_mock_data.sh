#!/bin/bash
# Makes contigs databases from the mock data (08_MOCK_DATA), runs the SCG HMMs and the
# Amt HMM directories on them, and collects what the test expects to be true:
#
#   09_MOCK_CHECK/hits.tsv                  every L16 and Amt hit in every mock
#   09_MOCK_CHECK/<gene>/...                identity + mmseqs clusters across all mocks
#   09_MOCK_CHECK/scg_taxonomy.txt          SCG taxonomy of each mock (L16 only)

set -euo pipefail

THREADS=${THREADS:-4}
HERE="$(cd "$(dirname "$0")" && pwd)"
cd "$HERE"

source "$(conda info --base)/etc/profile.d/conda.sh"
set +u; conda activate anvio-dev; set -u

MOCK=08_MOCK_DATA
OUT=09_MOCK_CHECK
rm -rf "$OUT"
mkdir -p "$OUT/contigs" "$OUT/logs"

for fasta in $MOCK/fasta/*.fa; do
    mock=$(basename "$fasta" .fa)
    db="$OUT/contigs/${mock}.db"
    gene_calls=""
    [ -s "$MOCK/external_gene_calls/${mock}.tsv" ] && gene_calls="--external-gene-calls $MOCK/external_gene_calls/${mock}.tsv"
    anvi-gen-contigs-database -f "$fasta" -o "$db" -n "$mock" $gene_calls -T "$THREADS" > "$OUT/logs/${mock}-gen_contigs_db.log" 2>&1
    anvi-run-hmms -c "$db" -I Bacteria_71,Archaea_76 -T "$THREADS" > "$OUT/logs/${mock}-run_hmms.log" 2>&1
    for hmm_dir in 07_HMM_DIRS/Amt*; do
        anvi-run-hmms -c "$db" -H "$hmm_dir" -T "$THREADS" >> "$OUT/logs/${mock}-run_hmms.log" 2>&1
    done
    anvi-run-scg-taxonomy -c "$db" -T "$THREADS" > "$OUT/logs/${mock}-run_scg_taxonomy.log" 2>&1
done

echo -e "mock\tsource\tgene_name\tgene_callers_id\tcontig\tstart\tstop\tpartial" > "$OUT/hits.tsv"
for db in $OUT/contigs/*.db; do
    mock=$(basename "$db" .db)
    sqlite3 -separator $'\t' "$db" "SELECT h.source, h.gene_name, h.gene_callers_id, g.contig, g.start, g.stop, g.partial
                                    FROM hmm_hits h JOIN genes_in_contigs g USING (gene_callers_id)
                                    WHERE h.gene_name = 'Ribosomal_L16' OR h.source LIKE 'Amt%'" |
        awk -v m="$mock" '{print m "\t" $0}' >> "$OUT/hits.tsv"
done

echo -e "name\tcontigs_db_path" > "$OUT/mocks.txt"
for db in $OUT/contigs/*.db; do echo -e "$(basename "$db" .db)\t${HERE}/${db}" >> "$OUT/mocks.txt"; done
anvi-estimate-scg-taxonomy -e "$OUT/mocks.txt" -o "$OUT/scg_taxonomy.txt" > "$OUT/logs/estimate_scg_taxonomy.log" 2>&1
