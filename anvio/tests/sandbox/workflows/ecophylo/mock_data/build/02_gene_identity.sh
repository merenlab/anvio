#!/bin/bash
# Extracts every hit of one HMM (or every gene annotated with one function, when
# SOURCE is a functional annotation source such as Pfam) from all source contigs
# databases and reports
# pairwise identity (DNA and protein) plus the clusters mmseqs makes with the
# EcoPhylo workflow defaults (easy-cluster --min-seq-id 0.97 --cov-mode 1).
#
# usage: ./02_gene_identity.sh GENE SOURCE[,SOURCE]
# e.g.:  ./02_gene_identity.sh Ribosomal_L16 Bacteria_71,Archaea_76
#        ./02_gene_identity.sh PF00909 Pfam

set -euo pipefail

GENE=$1
SOURCES=$2
MIN_SEQ_ID=${MIN_SEQ_ID:-0.97}
COV_MODE=${COV_MODE:-1}

HERE="$(cd "$(dirname "$0")" && pwd)"
cd "$HERE"

source "$(conda info --base)/etc/profile.d/conda.sh"
set +u; conda activate anvio-dev; set -u

OUT="04_GENE_IDENTITY/${GENE}"
rm -rf "$OUT"
mkdir -p "$OUT/per_genome"

for kind in nt aa; do
    : > "$OUT/${GENE}-${kind}.fa"
done

tail -n +2 accessions.tsv | while IFS=$'\t' read -r name accession organism role; do
    for source in ${SOURCES//,/ }; do
        for kind in nt aa; do
            flag=""
            [ "$kind" == "aa" ] && flag="--get-aa-sequences"
            f="$OUT/per_genome/${name}-${source}-${kind}.fa"
            if [ "$source" == "Pfam" ]; then
                ids=$(sqlite3 "02_CONTIGS/${name}.db" "SELECT DISTINCT gene_callers_id FROM gene_functions WHERE source = 'Pfam' AND accession LIKE '${GENE}.%'" | paste -sd, -)
                if [ -n "$ids" ]; then
                    anvi-get-sequences-for-gene-calls -c "02_CONTIGS/${name}.db" \
                                                      --gene-caller-ids "$ids" \
                                                      $flag --wrap 0 \
                                                      -o "$f" > /dev/null 2>&1
                    # headers are bare gene caller ids: make them look like HMM hit headers
                    sed -i '' 's/^>\([0-9]*\).*/>gene_callers_id:\1|/' "$f"
                else
                    : > "$f"
                fi
            else
                anvi-get-sequences-for-hmm-hits -c "02_CONTIGS/${name}.db" \
                                                --hmm-sources "$source" \
                                                --gene-names "$GENE" \
                                                $flag --no-wrap \
                                                -o "$f" > /dev/null 2>&1 || : > "$f"
            fi
            # headers: <genome>|<source>|<gene_callers_id>
            awk -v n="$name" -v s="$source" '/^>/{split($0,a,"gene_callers_id:"); split(a[2],b,"|"); print ">" n "|" s "|" b[1]; next} {print}' \
                "$f" >> "$OUT/${GENE}-${kind}.fa"
        done
    done
done

for kind in nt aa; do
    python scripts/pairwise_identity.py "$OUT/${GENE}-${kind}.fa" "$kind" "$OUT/${GENE}-${kind}-identity.tsv"
done

mmseqs easy-cluster "$OUT/${GENE}-nt.fa" "$OUT/mmseqs" "$OUT/mmseqs_tmp" \
                    --min-seq-id "$MIN_SEQ_ID" --cov-mode "$COV_MODE" --threads 4 \
                    > "$OUT/mmseqs.log" 2>&1
rm -rf "$OUT/mmseqs_tmp"

echo "hits: $(grep -c '>' "$OUT/${GENE}-nt.fa")"
echo
echo "== nucleotide identity (%)"
column -t "$OUT/${GENE}-nt-identity.tsv"
echo
echo "== amino acid identity (%)"
column -t "$OUT/${GENE}-aa-identity.tsv"
echo
echo "== mmseqs clusters (--min-seq-id $MIN_SEQ_ID --cov-mode $COV_MODE), representative -> member"
sort "$OUT/mmseqs_cluster.tsv" | column -t
