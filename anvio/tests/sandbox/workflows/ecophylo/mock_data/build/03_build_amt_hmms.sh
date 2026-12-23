#!/bin/bash
# Builds the Amt HMMs for the EcoPhylo test from the source genomes:
#
#   - Amt: the Pfam model PF00909 itself (the 'external HMM' case)
#   - Amt_Alpha, Amt_Cyano, Amt_Archaea: clade-specific models (the 'group' case),
#     trained on the Amt copies of our own genomes listed in amt_clades.tsv
#
# The clade sequences are aligned to PF00909 with `hmmalign --trim`, and the clade
# models are built with `hmmbuild --hand` from the match columns hmmalign marks. So
# every clade model covers the Amt domain only (the SAR11 Amt-SpoIIE fusions do not
# leak the phosphatase domain into Amt_Alpha) and has the same match positions as
# PF00909. Without --hand, Amt_Archaea (two divergent sequences) gets extra match
# positions and its hits fall below the workflow's --min-model-coverage.
#
# Then every protein of every source genome is searched against all four models,
# to see which model each gene hits best and that nothing but Amt is hit.

set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
cd "$HERE"

source "$(conda info --base)/etc/profile.d/conda.sh"
set +u; conda activate anvio-dev; set -u

PFAM_HMM=$(python -c "import anvio, os; print(os.path.join(os.path.dirname(anvio.__file__), 'data/misc/Pfam/Pfam-A.hmm'))")
OUT=06_AMT_HMMS
rm -rf "$OUT"
mkdir -p "$OUT/models" "$OUT/clades" "$OUT/search"

# Pfam model ################################################################
awk '/^HMMER3/{buf=$0; keep=0; next} {buf=buf "\n" $0} /^ACC   PF00909\./{keep=1} /^\/\//{if(keep){print buf}; buf=""; keep=0}' \
    "$PFAM_HMM" > "$OUT/models/PF00909.hmm"
grep -c "^NAME" "$OUT/models/PF00909.hmm" > /dev/null

# all Amt proteins (from 02_gene_identity.sh PF00909 Pfam) ##################
AMT_FAA=04_GENE_IDENTITY/PF00909/PF00909-aa.fa
[ -s "$AMT_FAA" ] || ./02_gene_identity.sh PF00909 Pfam > /dev/null

# clade models ##############################################################
for clade in $(tail -n +2 amt_clades.tsv | cut -f2 | sort -u); do
    genomes=$(awk -F'\t' -v c="$clade" '$2 == c {print $1}' amt_clades.tsv)
    python - "$AMT_FAA" "$OUT/clades/${clade}.faa" $genomes <<'EOF'
import sys
from Bio import SeqIO
fasta, output, genomes = sys.argv[1], sys.argv[2], set(sys.argv[3:])
SeqIO.write([r for r in SeqIO.parse(fasta, 'fasta') if r.id.split('|')[0] in genomes], output, 'fasta')
EOF
    hmmalign --trim --outformat Stockholm "$OUT/models/PF00909.hmm" "$OUT/clades/${clade}.faa" > "$OUT/clades/${clade}.sto"
    hmmbuild --hand -n "$clade" "$OUT/models/${clade}.hmm" "$OUT/clades/${clade}.sto" > "$OUT/clades/${clade}-hmmbuild.log"
done

cat "$OUT/models/PF00909.hmm" "$OUT/models/"Amt_*.hmm > "$OUT/models/all.hmm"

# search all proteins of all genomes ########################################
: > "$OUT/search/all_proteins.faa"
tail -n +2 accessions.tsv | while IFS=$'\t' read -r name accession organism role; do
    sqlite3 -separator $'\t' "02_CONTIGS/${name}.db" "SELECT gene_callers_id, sequence FROM gene_amino_acid_sequences WHERE sequence != ''" |
        awk -F'\t' -v n="$name" '{print ">" n "|" $1 "\n" $2}' >> "$OUT/search/all_proteins.faa"
done

hmmsearch --cpu 4 -E 1e-5 --domtblout "$OUT/search/all_proteins.domtblout" \
          "$OUT/models/all.hmm" "$OUT/search/all_proteins.faa" > /dev/null
