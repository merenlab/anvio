#!/bin/bash
source 00.sh

# Setup #############################
SETUP_WITH_OUTPUT_DIR $1 $2 $3
#####################################

INFO "Initializing raw BAM files"
# init raw bam files.
for f in 01 02 03
do
    anvi-init-bam $files/SAMPLE-$f-RAW.bam --output-file $output_dir/SAMPLE-$f.bam
    echo
done

INFO "Generating an EMPTY contigs database"
anvi-gen-contigs-database -f $files/contigs.fa -o $output_dir/CONTIGS.db -L 1000 --project-name "Contigs DB for anvi'o mini self-test" $thread_controller

INFO "Preparing custom HMM and FASTA annotation sources"
mkdir -p "$output_dir/USER-ANNOTATION-TEST"
anvi-get-sequences-for-gene-calls -c "$output_dir/CONTIGS.db" \
                                --get-aa-sequences \
                                -o "$output_dir/USER-ANNOTATION-TEST/proteins.faa"
printf 'name\tpath\nMiniHMM\t%s\nMiniFASTA\t%s\n' \
       "$(pwd)/$files/example_HMM_file/PF01029.hmm" \
       "$output_dir/USER-ANNOTATION-TEST/proteins.faa" \
       > "$output_dir/USER-ANNOTATION-TEST/sources.tsv"
anvi-setup-user-annotation-db --input-tsv "$output_dir/USER-ANNOTATION-TEST/sources.tsv" \
                             --annotation-db-dir "$output_dir/USER-ANNOTATION-TEST/data" \
                             --fasta-program both --hmm-cutoff auto $thread_controller

INFO "Running custom HMM and FASTA annotations"
anvi-run-user-annotation -c "$output_dir/CONTIGS.db" \
                         --annotation-db-dir "$output_dir/USER-ANNOTATION-TEST/data" \
                         $thread_controller
INFO "Running the alternative BLASTP annotation engine"
anvi-run-user-annotation -c "$output_dir/CONTIGS.db" \
                         --annotation-db-dir "$output_dir/USER-ANNOTATION-TEST/data" \
                         --database MiniFASTA --fasta-program blastp \
                         $thread_controller
python - "$output_dir/CONTIGS.db" <<'PY'
import sys
from pathlib import Path

from anvio.dbops import ContigsDatabase
import anvio.tables as t
import anvio.utils as utils

database = ContigsDatabase(sys.argv[1])
try:
    assert {'MiniHMM_HMM', 'MiniFASTA_DIAMOND', 'MiniFASTA_BLASTP'} <= set(database.meta['gene_function_sources'])
    functions = database.db.get_table_as_dict(t.gene_function_calls_table_name)
    assert {'MiniHMM_HMM', 'MiniFASTA_DIAMOND', 'MiniFASTA_BLASTP'} <= {hit['source'] for hit in functions.values()}
    assert database.db.get_row_counts_from_table(t.hmm_hits_table_name) == 0
    reports = list(Path(f'{sys.argv[1]}.cutoffs').glob('run_*'))
    assert len(reports) == 2, reports
    for engine, source in (('hmm', 'MiniHMM_HMM'), ('diamond', 'MiniFASTA_DIAMOND'), ('blastp', 'MiniFASTA_BLASTP')):
        report = next(Path(f'{sys.argv[1]}.cutoffs').glob(f'run_*/{engine}-cutoffs.tsv'))
        rows = list(utils.get_TAB_delimited_file_as_dictionary(str(report), indexing_field=-1).values())
        assert rows and all(row['source'] == source and row['status'] == 'completed' for row in rows), rows
finally:
    database.disconnect()
PY

INFO "Populating search tables in the latest contigs database using default HMM profiles"
anvi-run-hmms -c $output_dir/CONTIGS.db $thread_controller

INFO "Importing gene function calls using 'interproscan' parser"
anvi-import-functions -c $output_dir/CONTIGS.db -i $files/example_interpro_output.tsv -p interproscan

INFO "Populating HMM hits tables in the latest contigs database using a mock HMM collection from an external directory"
anvi-run-hmms -c $output_dir/CONTIGS.db -H $files/external_hmm_profile $thread_controller

INFO "Contigs DB is ready; here are the tables in it:"
sqlite3 $output_dir/CONTIGS.db '.tables'

# for each sample, run the profiling using the same split size used for the contigs database.
# profiling generates individual directiorues uner $output_dir directory for each sample.
for f in 01 02 03
do
    INFO "Profiling sample SAMPLE-$f"
    anvi-profile -i $output_dir/SAMPLE-$f.bam \
                 -o $output_dir/SAMPLE-$f \
                 -c $output_dir/CONTIGS.db \
                 --cluster \
                 --profile-SCVs \
                 --display-db-calls \
                 $thread_controller

    INFO "Importing short-read-level taxonomy for SAMPLE-$f"
    anvi-import-taxonomy-for-layers -p $output_dir/SAMPLE-$f/PROFILE.db \
                                    -i $files/example_files_for_kraken_hll_taxonomy/SAMPLE-$f.mpa \
                                    --parser krakenuniq
    echo
done

INFO "Merging profiles"
# merge samples
anvi-merge $output_dir/SAMPLE-*/PROFILE.db -o $output_dir/SAMPLES-MERGED -c $output_dir/CONTIGS.db --description $files/example_description.md

INFO "Import layer additional data from file"
anvi-import-misc-data $files/samples-information.txt \
                      -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                      --target-data-table layers

INFO "Import layer orders from file"
anvi-import-misc-data $files/samples-order.txt \
                      -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                      --target-data-table layer_orders

INFO "Importing a state file into the merged profile"
anvi-import-state -p $output_dir/SAMPLES-MERGED/PROFILE.db --state $files/example_state.json --name default

INFO "Importing a collection file into the merged profile"
anvi-import-collection -c $output_dir/CONTIGS.db \
                       -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                       -C CONCOCT \
                       $files/concoct_mini_test.txt

INFO "Listing collections available"
anvi-show-collections-and-bins -p $output_dir/SAMPLES-MERGED/PROFILE.db

INFO "Firing up the interactive interface"
# fire up the browser to show how does the merged samples look like.
anvi-interactive -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                 -c $output_dir/CONTIGS.db \
                 $dry_run_controller

INFO "Summarizing CONCOCT results"
anvi-summarize -p $output_dir/SAMPLES-MERGED/PROFILE.db -c $output_dir/CONTIGS.db -o $output_dir/SAMPLES-MERGED-SUMMARY -C 'CONCOCT' --init-gene-coverages
