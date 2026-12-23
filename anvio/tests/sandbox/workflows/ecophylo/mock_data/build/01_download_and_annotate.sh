#!/bin/bash
# Downloads the source genomes listed in accessions.tsv from NCBI and annotates them
# with anvi'o (SCG HMMs, Pfam, SCG taxonomy). These genomes are the material the
# EcoPhylo mock genomes and mock metagenomes are extracted from.
#
# Requires two conda environments: 'datasets' (NCBI datasets CLI) and 'anvio-dev'.
# Every step skips work whose output already exists, so the script can be re-run.

set -euo pipefail

THREADS=${THREADS:-8}
HERE="$(cd "$(dirname "$0")" && pwd)"
cd "$HERE"

source "$(conda info --base)/etc/profile.d/conda.sh"

mkdir -p 00_NCBI 01_FASTA 02_CONTIGS 03_TAXONOMY 00_LOGS

# 1. download ###############################################################
set +u; conda activate datasets; set -u
datasets --version > 00_LOGS/datasets_version.txt

tail -n +2 accessions.tsv | while IFS=$'\t' read -r name accession organism role; do
    if [ -s "00_NCBI/${name}.fna" ]; then continue; fi
    echo ">>> downloading ${name} (${accession})"
    rm -rf "00_NCBI/${name}_tmp"
    datasets download genome accession "${accession}" --include genome \
        --filename "00_NCBI/${name}.zip" > "00_LOGS/${name}-download.log" 2>&1
    unzip -q -o "00_NCBI/${name}.zip" -d "00_NCBI/${name}_tmp"
    fna=$(ls 00_NCBI/${name}_tmp/ncbi_dataset/data/${accession}/*.fna)
    cp "$fna" "00_NCBI/${name}.fna"
    cp "00_NCBI/${name}_tmp/ncbi_dataset/data/assembly_data_report.jsonl" "00_NCBI/${name}-assembly_data_report.jsonl"
    rm -rf "00_NCBI/${name}_tmp" "00_NCBI/${name}.zip"
done
set +u; conda deactivate; set -u

# 2. anvi'o ##################################################################
set +u; conda activate anvio-dev; set -u
anvi-interactive --version > 00_LOGS/anvio_version.txt 2>&1 || true

tail -n +2 accessions.tsv | while IFS=$'\t' read -r name accession organism role; do
    if [ ! -s "01_FASTA/${name}.fa" ]; then
        anvi-script-reformat-fasta "00_NCBI/${name}.fna" \
                                   -o "01_FASTA/${name}.fa" \
                                   --simplify-names \
                                   --prefix "${name}" \
                                   --seq-type NT \
                                   --report-file "01_FASTA/${name}-name_conversions.txt" \
                                   > "00_LOGS/${name}-reformat.log" 2>&1
    fi

    db="02_CONTIGS/${name}.db"
    if [ ! -e "02_CONTIGS/${name}.done" ]; then
        echo ">>> annotating ${name}"
        rm -f "$db"
        anvi-gen-contigs-database -f "01_FASTA/${name}.fa" -o "$db" -n "${name}" -T "$THREADS" \
                                  > "00_LOGS/${name}-gen_contigs_db.log" 2>&1
        anvi-run-hmms -c "$db" -I Bacteria_71,Archaea_76 -T "$THREADS" \
                      > "00_LOGS/${name}-run_hmms.log" 2>&1
        anvi-run-pfams -c "$db" -T "$THREADS" \
                       > "00_LOGS/${name}-run_pfams.log" 2>&1
        anvi-run-scg-taxonomy -c "$db" -T "$THREADS" \
                              > "00_LOGS/${name}-run_scg_taxonomy.log" 2>&1
        touch "02_CONTIGS/${name}.done"
    fi
done

# 3. per-genome SCG taxonomy ###############################################
echo -e "name\tcontigs_db_path" > 03_TAXONOMY/external-genomes.txt
tail -n +2 accessions.tsv | while IFS=$'\t' read -r name accession organism role; do
    echo -e "${name}\t${HERE}/02_CONTIGS/${name}.db" >> 03_TAXONOMY/external-genomes.txt
done

anvi-estimate-scg-taxonomy -e 03_TAXONOMY/external-genomes.txt \
                           -o 03_TAXONOMY/scg_taxonomy.txt \
                           -T "$THREADS" \
                           > 00_LOGS/estimate_scg_taxonomy.log 2>&1

echo "done."
