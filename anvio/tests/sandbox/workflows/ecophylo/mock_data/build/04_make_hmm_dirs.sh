#!/bin/bash
# Turns the Amt models from 03_build_amt_hmms.sh into anvi'o external HMM directories
# (one gene per directory, as EcoPhylo requires):
#
#   Amt                  PF00909 with Pfam's gathering cutoff (--cut_ga)
#   Amt_<clade>_strict   clade model with a bitscore cutoff that keeps every gene in
#                        at most one clade model (see amt_clade_cutoffs.tsv)
#   Amt_<clade>_loose    clade model with a low bitscore cutoff (-T 40): nearly every
#                        Amt gene is hit by every clade model
#
# Bitscore cutoffs (-T) are used instead of E-values because E-values depend on how
# many proteins a contigs database has, which differs between the full source genomes
# and the small mock contigs databases.
#
# Then every directory is run with anvi-run-hmms on copies of the source contigs
# databases and the hits are written to 07_HMM_DIRS/validation/hits.tsv.

set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
cd "$HERE"

source "$(conda info --base)/etc/profile.d/conda.sh"
set +u; conda activate anvio-dev; set -u

MODELS=06_AMT_HMMS/models
OUT=07_HMM_DIRS
LOOSE_CUTOFF="-T 40"
THREADS=${THREADS:-4}

rm -rf "$OUT"
mkdir -p "$OUT/validation/contigs"

make_hmm_dir () {
    local source=$1 gene=$2 accession=$3 model=$4 cutoff=$5
    local dir="$OUT/$source"
    mkdir -p "$dir"
    # the model's NAME must be the gene name anvi'o and EcoPhylo use
    sed "s/^NAME  .*/NAME  ${gene}/" "$model" | gzip > "$dir/genes.hmm.gz"
    printf "gene\taccession\thmmsource\n%s\t%s\t%s\n" "$gene" "$accession" "$source" > "$dir/genes.txt"
    echo "$source" > "$dir/kind.txt"
    echo "$cutoff" > "$dir/noise_cutoff_terms.txt"
    echo "anvi'o EcoPhylo test data, http://localhost" > "$dir/reference.txt"
    echo "AA:GENE" > "$dir/target.txt"
}

make_hmm_dir Amt Amt PF00909.27 "$MODELS/PF00909.hmm" "--cut_ga"

tail -n +2 amt_clade_cutoffs.tsv | while IFS=$'\t' read -r clade strict_cutoff; do
    make_hmm_dir "${clade}_strict" "$clade" "-" "$MODELS/${clade}.hmm" "-T ${strict_cutoff}"
    make_hmm_dir "${clade}_loose"  "$clade" "-" "$MODELS/${clade}.hmm" "$LOOSE_CUTOFF"
done

# validation ################################################################
echo -e "genome\tsource\tgene_callers_id\tgene_name\te_value" > "$OUT/validation/hits.tsv"
tail -n +2 accessions.tsv | while IFS=$'\t' read -r name accession organism role; do
    db="$OUT/validation/contigs/${name}.db"
    cp "02_CONTIGS/${name}.db" "$db"
    for hmm_dir in $OUT/Amt*; do
        anvi-run-hmms -c "$db" -H "$hmm_dir" -T "$THREADS" --just-do-it >> "$OUT/validation/${name}-run_hmms.log" 2>&1
    done
    sqlite3 -separator $'\t' "$db" "SELECT source, gene_callers_id, gene_name, e_value FROM hmm_hits WHERE source LIKE 'Amt%'" |
        awk -v n="$name" '{print n "\t" $0}' >> "$OUT/validation/hits.tsv"
done
rm -rf "$OUT/validation/contigs"
