#!/bin/bash
source 00.sh

# Setup #############################
SETUP_WITH_OUTPUT_DIR $1 $2 $3
#####################################

# The EcoPhylo test runs the workflow on mock genomes and mock metagenomes built from 13
# real pelagic genomes (see sandbox/workflows/ecophylo/mock_data/provenance.tsv and
# mock_data/build/). Their content is known: which genes the HMMs should find, which ones
# should cluster together, their taxonomy, and which samples cover them. After each run,
# check_ecophylo_results.py reports the results as tables keyed by gene identity and
# compares them to sandbox/workflows/ecophylo/expected/<scenario>/.

ecophylo_files=$(pwd)/$files/workflows/ecophylo
test_dir=$output_dir/workflow_test

# every EcoPhylo run uses at most this many cores: the value of `anvi-self-test --num-threads`
# when it is above 1, otherwise all CPUs (anvi-self-test does not pass a value of 1). The profile
# mode's own metagenomics workflow keeps its own number of cores.
max_threads=${3:-$(getconf _NPROCESSORS_ONLN)}
check="python $ecophylo_files/check_ecophylo_results.py"

INFO "Setting up the EcoPhylo test directory"
# reads are appended per sample below, so the test directory must start empty
rm -rf "${test_dir:?}"
mkdir -p $test_dir
cp -r $ecophylo_files/mock_data/* $test_dir/
cd $test_dir

INFO "Generating the mock contigs databases"
mkdir -p pristine_contigs
for fasta in fasta/*.fa
do
    mock=$(basename $fasta .fa)
    gene_calls=""
    if [ -s external_gene_calls/$mock.tsv ]
    then
        gene_calls="--external-gene-calls external_gene_calls/$mock.tsv"
    fi
    anvi-gen-contigs-database -f $fasta -o pristine_contigs/$mock.db -n $mock $gene_calls --quiet
done

INFO "Generating short reads for the samples (as described in reads.tsv)"
mkdir -p reads/samples
tail -n +2 reads.tsv | while IFS=$'\t' read -r sample fasta contig_prefix coverage seed
do
    source_fasta=fasta/$fasta
    [ -s $source_fasta ] || source_fasta=reads/$fasta
    # a contig prefix of '*' means every contig of the FASTA file
    awk -v p="$contig_prefix" '/^>/{keep = (p == "*" || substr($0, 2, length(p)) == p)} keep' $source_fasta > reads/source.fa
    anvi-script-gen-reads -f reads/source.fa \
                          -o reads/part \
                          --preset illumina-paired \
                          --coverage $coverage \
                          --seed $seed > /dev/null
    cat reads/part-R1.fastq >> reads/samples/$sample-R1.fastq
    cat reads/part-R2.fastq >> reads/samples/$sample-R2.fastq
done
rm -f reads/source.fa reads/part-R1.fastq reads/part-R2.fastq

INFO "Mapping one sample to each mock for cluster_rep_with_coverages"
mkdir -p bams
for mock_and_sample in G_DSS3:S04_isolates G_HTCC1062:S04_isolates G_MED4:S04_isolates G_SCM1:S04_isolates \
                       G_WH8102:S04_isolates MG_coastal:S01_coastal MG_open_ocean:S02_open_ocean \
                       MG_mesopelagic:S03_mesopelagic
do
    mock=${mock_and_sample%%:*}
    sample=${mock_and_sample##*:}
    bowtie2-build --quiet fasta/$mock.fa bams/$mock
    # pipefail, so that a bowtie2 failure fails the test (its errors are in bams/$mock.log)
    (set -o pipefail
     bowtie2 -x bams/$mock -1 reads/samples/$sample-R1.fastq -2 reads/samples/$sample-R2.fastq --no-unal 2> bams/$mock.log |
         samtools view -b -F 4 - > bams/$mock-RAW.bam)
    anvi-init-bam bams/$mock-RAW.bam -o bams/$mock.bam > /dev/null
done

INFO "Writing the input files"
mkdir -p inputs
printf "name\tcontigs_db_path\n" > inputs/external-genomes.txt
printf "name\tcontigs_db_path\tbam\n" > inputs/external-genomes-with-bams.txt
for mock in G_DSS3 G_HTCC1062 G_MED4 G_SCM1 G_WH8102
do
    printf "$mock\tcontigs/$mock.db\n" >> inputs/external-genomes.txt
    printf "$mock\tcontigs/$mock.db\tbams/$mock.bam\n" >> inputs/external-genomes-with-bams.txt
done

printf "name\tcontigs_db_path\n" > inputs/metagenomes.txt
printf "name\tcontigs_db_path\tbam\n" > inputs/metagenomes-with-bams.txt
for mock in MG_coastal MG_open_ocean MG_mesopelagic
do
    printf "$mock\tcontigs/$mock.db\n" >> inputs/metagenomes.txt
    printf "$mock\tcontigs/$mock.db\tbams/$mock.bam\n" >> inputs/metagenomes-with-bams.txt
done

printf "sample\tr1\tr2\n" > inputs/samples.txt
for sample in S01_coastal S02_open_ocean S03_mesopelagic S04_isolates S05_no_targets
do
    printf "$sample\treads/samples/$sample-R1.fastq\treads/samples/$sample-R2.fastq\n" >> inputs/samples.txt
done

printf "name\tsource\tpath\n" > inputs/hmm_list_L16.txt
printf "Ribosomal_L16\tBacteria_71\tINTERNAL\n" >> inputs/hmm_list_L16.txt

printf "name\tsource\tpath\n" > inputs/hmm_list_Amt.txt
printf "Amt\tAmt\thmms/Amt\n" >> inputs/hmm_list_Amt.txt

printf "name\tsource\tpath\n" > inputs/hmm_list_L16_Amt.txt
printf "Ribosomal_L16\tBacteria_71\tINTERNAL\n" >> inputs/hmm_list_L16_Amt.txt
printf "Amt\tAmt\thmms/Amt\n" >> inputs/hmm_list_L16_Amt.txt

printf "name\tsource\tpath\tgroup\n" > inputs/hmm_list_groups.txt
for cutoff in strict loose
do
    for clade in Alpha Cyano Archaea
    do
        printf "Amt_$clade\tAmt_${clade}_$cutoff\thmms/Amt_${clade}_$cutoff\tAmt_clades_$cutoff\n" >> inputs/hmm_list_groups.txt
    done
done

anvi-run-workflow -w ecophylo --get-default-config inputs/default-config.json

# A scenario runs in its own directory, with fresh copies of the contigs databases: EcoPhylo
# writes its HMM hits into the input contigs databases, so reusing them would leave every
# scenario after the first one with pre-annotated databases.
new_scenario () {
    mkdir -p $test_dir/$1/contigs
    cp pristine_contigs/*.db $test_dir/$1/contigs/
    cp inputs/* $test_dir/$1/
    ln -s $test_dir/hmms $test_dir/reads $test_dir/bams $test_dir/$1/
}

# make_config CONFIG KEY=JSON_VALUE ...: the default config with $max_threads and some values
# changed, where KEY is a path in the config such as 'iqtree.run'
make_config () {
    python - "$@" "max_threads=$max_threads" <<'EOF'
import sys
import json

output, *settings = sys.argv[1:]
config = json.load(open('default-config.json'))
for setting in settings:
    key, value = setting.split('=', 1)
    *parents, last = key.split('.')
    target = config
    for parent in parents:
        target = target[parent]
    target[last] = json.loads(value)
json.dump(config, open(output, 'w'), indent=4)
EOF
}

# run_scenario NAME KEY=JSON_VALUE ...: runs EcoPhylo in the directory of scenario NAME
run_scenario () {
    local name=$1
    shift
    cd $test_dir/$name
    make_config config.json "$@"
    anvi-run-workflow -w ecophylo -c config.json
    cd $test_dir
}

# check_scenario NAME [EXPECTED]: compares the results of scenario NAME to expected/EXPECTED,
# or to expected/NAME. With ECOPHYLO_RECORD_EXPECTED=1 in the environment, the results of a
# scenario with its own expected tables are written to expected/NAME instead: only do that once
# you checked they are right.
check_scenario () {
    $check report $test_dir/$1 $test_dir/$1/report
    if [ "$ECOPHYLO_RECORD_EXPECTED" == "1" ] && [ -z "$2" ]
    then
        rm -rf "${ecophylo_files:?}/expected/${2:-$1}"
        mkdir -p $ecophylo_files/expected
        cp -r $test_dir/$1/report $ecophylo_files/expected/${2:-$1}
        echo "recorded as expected: $ecophylo_files/expected/${2:-$1}"
    else
        $check compare $test_dir/$1/report $ecophylo_files/expected/${2:-$1}
    fi
}

# expect_config_error DESCRIPTION MESSAGE KEY=JSON_VALUE ...: EcoPhylo must refuse this config
# with an error that contains MESSAGE
expect_config_error () {
    local description=$1 message=$2
    shift 2
    cd $test_dir/errors
    make_config error-config.json "$@"
    if anvi-run-workflow -w ecophylo -c error-config.json --dry-run > error.log 2>&1
    then
        OUTPUT "EcoPhylo did not refuse this config: $description"
        exit 1
    fi
    if ! tr '\n' ' ' < error.log | tr -s ' ' | grep -q "$message"
    then
        OUTPUT "EcoPhylo refused this config for another reason than expected: $description"
        cat error.log
        exit 1
    fi
    echo "refused as expected: $description"
    cd $test_dir
}

TREE_MODE='samples_txt=""'
NO_SCG_TAXONOMY='anvi_run_scg_taxonomy.run=false'

INFO "Tree mode: Ribosomal_L16 (Bacteria_71) in genomes and metagenomes, SCG taxonomy, FastTree"
new_scenario tree_L16
cd tree_L16
make_config config.json $TREE_MODE 'hmm_list="hmm_list_L16.txt"'
anvi-run-workflow -w ecophylo -c config.json --list-dependencies
cd $test_dir
run_scenario tree_L16 $TREE_MODE 'hmm_list="hmm_list_L16.txt"'
check_scenario tree_L16

INFO "Tree mode: interactive display"
anvi-interactive -t tree_L16/ECOPHYLO_WORKFLOW/05_TREES/Bacteria_71_Ribosomal_L16/Bacteria_71_Ribosomal_L16_renamed.nwk \
                 -p tree_L16/ECOPHYLO_WORKFLOW/05_TREES/Bacteria_71_Ribosomal_L16/Bacteria_71_Ribosomal_L16-PROFILE.db \
                 $dry_run_controller

INFO "Tree mode: same as above, with contigs databases already annotated with Bacteria_71 and Amt"
new_scenario tree_L16_preannotated
for mock in G_HTCC1062 G_MED4 MG_coastal MG_mesopelagic
do
    anvi-run-hmms -c tree_L16_preannotated/contigs/$mock.db -I Bacteria_71 --quiet
    anvi-run-hmms -c tree_L16_preannotated/contigs/$mock.db -H hmms/Amt --quiet
done
run_scenario tree_L16_preannotated $TREE_MODE 'hmm_list="hmm_list_L16.txt"'
check_scenario tree_L16_preannotated tree_L16

INFO "Tree mode: Amt (external Pfam HMM), AA mode, IQ-TREE"
new_scenario tree_Amt_AA_iqtree
run_scenario tree_Amt_AA_iqtree $TREE_MODE $NO_SCG_TAXONOMY 'hmm_list="hmm_list_Amt.txt"' \
             'cluster_X_percent_sim_mmseqs.AA_mode=true' 'iqtree.run=true' 'fasttree.run=false'
check_scenario tree_Amt_AA_iqtree

INFO "Tree mode: two groups of clade-specific Amt HMMs, with strict cutoffs (each gene in at most one model of the group) and loose ones (most genes in every model of the group)"
new_scenario tree_groups
run_scenario tree_groups $TREE_MODE $NO_SCG_TAXONOMY 'hmm_list="hmm_list_groups.txt"'
check_scenario tree_groups

INFO "Profile mode: Ribosomal_L16 and Amt, five samples (one of them with no read on any target)"
new_scenario profile
run_scenario profile $NO_SCG_TAXONOMY 'hmm_list="hmm_list_L16_Amt.txt"'
check_scenario profile

INFO "Profile mode: interactive display"
anvi-interactive -c profile/ECOPHYLO_WORKFLOW/METAGENOMICS_WORKFLOW/03_CONTIGS/Amt_Amt.db \
                 -p profile/ECOPHYLO_WORKFLOW/METAGENOMICS_WORKFLOW/06_MERGED/Amt_Amt/PROFILE.db \
                 $dry_run_controller

INFO "Profile mode: cluster representatives picked by coverage (cluster_rep_with_coverages)"
new_scenario profile_coverage_reps
run_scenario profile_coverage_reps $NO_SCG_TAXONOMY 'hmm_list="hmm_list_L16_Amt.txt"' \
             'metagenomes="metagenomes-with-bams.txt"' 'external_genomes="external-genomes-with-bams.txt"' \
             'cluster_representative_method.method="cluster_rep_with_coverages"'
check_scenario profile_coverage_reps

INFO "An HMM without a single hit in any contigs database"
new_scenario no_hits
printf "name\tsource\tpath\nRibosomal_L35p\tBacteria_71\tINTERNAL\n" > no_hits/hmm_list_no_hits.txt
cd no_hits
make_config config.json $TREE_MODE $NO_SCG_TAXONOMY 'hmm_list="hmm_list_no_hits.txt"'
if anvi-run-workflow -w ecophylo -c config.json > no_hits.log 2>&1
then
    OUTPUT "EcoPhylo did not stop on an HMM without hits"
    exit 1
fi
if ! grep -q "was not found in any of your contigs_dbs" no_hits.log
then
    OUTPUT "EcoPhylo stopped for another reason than an HMM without hits"
    cat no_hits.log
    exit 1
fi
echo "stopped as expected: an HMM without hits"
cd $test_dir

INFO "Configurations EcoPhylo must refuse"
new_scenario errors

# an external HMM directory with two genes
mkdir -p errors/two_genes_hmm
zcat < hmms/Amt/genes.hmm.gz > errors/two_genes_hmm/genes.hmm
zcat < hmms/Amt_Alpha_strict/genes.hmm.gz >> errors/two_genes_hmm/genes.hmm
gzip errors/two_genes_hmm/genes.hmm
cp hmms/Amt/kind.txt hmms/Amt/noise_cutoff_terms.txt hmms/Amt/reference.txt hmms/Amt/target.txt errors/two_genes_hmm/
printf "gene\taccession\thmmsource\nAmt\tPF00909.27\ttwo_genes_hmm\nAmt_Alpha\t-\ttwo_genes_hmm\n" > errors/two_genes_hmm/genes.txt

printf "name\tsource\tpath\nRibosomal_L35p\tBacteria_71\tINTERNAL\n" > errors/hmm_list_not_scg.txt
printf "name\tsource\tpath\nAmt-1\tAmt\thmms/Amt\n" > errors/hmm_list_dash.txt
printf "name\tsource\tpath\nAmt\ttwo_genes_hmm\ttwo_genes_hmm\n" > errors/hmm_list_two_genes.txt
printf "name\tsource\tpath\nAmt\tPfam_Amt\thmms/Amt\n" > errors/hmm_list_wrong_source.txt
printf "name\tsource\tpath\nAmmonium_transp\tAmt\thmms/Amt\n" > errors/hmm_list_wrong_gene.txt
printf "name\tsource\tpath\nRibosomal_L16\tBacteria_99\tINTERNAL\n" > errors/hmm_list_unknown_source.txt
printf "name\tsource\tpath\nAmt\tAmt\thmms/does_not_exist\n" > errors/hmm_list_missing_path.txt
printf "name\tsource\nRibosomal_L16\tBacteria_71\n" > errors/hmm_list_missing_column.txt

expect_config_error "AA mode in profile mode" \
    "Please change AA_mode to false" \
    'hmm_list="hmm_list_L16.txt"' 'cluster_X_percent_sim_mmseqs.AA_mode=true'

expect_config_error "neither IQ-TREE nor FastTree" \
    "Please choose either iqtree or fasttree" \
    $TREE_MODE 'hmm_list="hmm_list_L16.txt"' 'fasttree.run=false' 'iqtree.run=false'

expect_config_error "no metagenomes.txt and no external-genomes.txt" \
    "Please provide at least a metagenomes.txt or external-genomes.txt" \
    $TREE_MODE 'hmm_list="hmm_list_L16.txt"' 'metagenomes=""' 'external_genomes=""'

expect_config_error "an unknown method to pick cluster representatives" \
    "has never heard of this method to pick a cluster representative" \
    $TREE_MODE 'hmm_list="hmm_list_L16.txt"' 'cluster_representative_method.method="longest"'

expect_config_error "cluster_rep_with_coverages without BAM files" \
    "without BAM files" \
    $TREE_MODE 'hmm_list="hmm_list_L16.txt"' 'cluster_representative_method.method="cluster_rep_with_coverages"'

expect_config_error "cluster_rep_with_coverages in AA mode" \
    "cluster_rep_with_coverages in AA_mode" \
    $TREE_MODE 'hmm_list="hmm_list_L16.txt"' 'cluster_representative_method.method="cluster_rep_with_coverages"' \
    'metagenomes="metagenomes-with-bams.txt"' 'external_genomes="external-genomes-with-bams.txt"' \
    'cluster_X_percent_sim_mmseqs.AA_mode=true'

expect_config_error "an OTU clustering threshold that is not a float" \
    "does not appear to be an float" \
    $TREE_MODE 'hmm_list="hmm_list_L16.txt"' 'cluster_X_percent_sim_mmseqs.clustering_threshold_for_OTUs=[1, 0.98]'

expect_config_error "an OTU clustering threshold above 1" \
    "is not less that one" \
    $TREE_MODE 'hmm_list="hmm_list_L16.txt"' 'cluster_X_percent_sim_mmseqs.clustering_threshold_for_OTUs=[2.5]'

expect_config_error "SCG taxonomy with an HMM that is not one of its SCGs" \
    "is not compatible" \
    $TREE_MODE 'hmm_list="hmm_list_not_scg.txt"'

expect_config_error "SCG taxonomy with a group of HMMs" \
    "it is not compatible with anvi-estimate-scg-taxonomy" \
    $TREE_MODE 'hmm_list="hmm_list_groups.txt"'

expect_config_error "a '-' in an HMM name" \
    "Please do not use '-'" \
    $TREE_MODE $NO_SCG_TAXONOMY 'hmm_list="hmm_list_dash.txt"'

expect_config_error "an external HMM directory with two genes" \
    "can only work with one gene at a time" \
    $TREE_MODE $NO_SCG_TAXONOMY 'hmm_list="hmm_list_two_genes.txt"'

expect_config_error "an external HMM with the wrong source name" \
    "please change the source for gene Amt" \
    $TREE_MODE $NO_SCG_TAXONOMY 'hmm_list="hmm_list_wrong_source.txt"'

expect_config_error "an external HMM with the wrong gene name" \
    "please change the gene name Ammonium_transp" \
    $TREE_MODE $NO_SCG_TAXONOMY 'hmm_list="hmm_list_wrong_gene.txt"'

expect_config_error "an internal HMM source that does not exist" \
    "is not an 'INTERNAL' hmm source" \
    $TREE_MODE 'hmm_list="hmm_list_unknown_source.txt"'

expect_config_error "an external HMM directory that does not exist" \
    "The path to your hmm Amt does not exist" \
    $TREE_MODE $NO_SCG_TAXONOMY 'hmm_list="hmm_list_missing_path.txt"'

expect_config_error "an hmm_list.txt without a path column" \
    "we can't find a column with title 'path'" \
    $TREE_MODE 'hmm_list="hmm_list_missing_column.txt"'
