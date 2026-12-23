#!/bin/bash
# Component test for the PANGENOME input type of anvi-gen-structure-database and
# anvi-update-structure-database.
#
# A structure database built from a pangenome keys every protein on a surrogate integer `protein_id`.
# This is unlike the contigs-db input, where `protein_id == gene_callers_id` (identity), because a
# pangenome gene id is only unique WITHIN a genome. The source therefore mints fresh surrogate ids and
# records the real provenance -- genome_name, gene_callers_id, gene_cluster_id -- in the `proteins`
# table. The assertions below focus on that bookkeeping and, above all, on protein_id STABILITY across
# update/rerun, which is the one behavior where the pangenome path genuinely diverges from contigs-db.
#
# The default MODELLER engine is slow and may find no template for a given single-copy-core gene, so
# the `proteins` table (rows, surrogate ids, provenance, idempotency) is asserted STRICTLY while
# whether a structure was actually produced is treated softly.
#
# Run it with no arguments (output goes to a fresh sandbox/test-output), e.g.:
#     bash run_component_tests_for_structure_pangenome.sh
# Unlike the SCVs/SAAVs structure test, this one takes no 'new'/'make'/'display' mode argument; its
# single optional first argument is an output directory (see SETUP_WITH_OUTPUT_DIR in 00.sh). It runs
# the default MODELLER engine and needs internet, because MODELLER downloads the template structures it
# finds from the RCSB PDB (there is no local --pdb-db).

source 00.sh
set -e

# ---------------------------------------------------------------------------------------------------
# assertion helpers
# ---------------------------------------------------------------------------------------------------
assert_eq() {
    # assert_eq <actual> <expected> <message>
    if [ "$1" != "$2" ]; then
        echo ""
        echo "ASSERTION FAILED: $3"
        echo "  expected: '$2'"
        echo "  actual:   '$1'"
        exit 1
    fi
    echo "  OK: $3 (== '$2')"
}

# interrogate a structure db's proteins table / self table
proteins_count() { sqlite3 "$1" "SELECT COUNT(*) FROM proteins;"; }
input_type_of()  { sqlite3 "$1" "SELECT value FROM self WHERE key='input_type';"; }
structures_count() { sqlite3 "$1" "SELECT COUNT(*) FROM structures;"; }
# number of proteins rows whose provenance fields are fully populated (genome + gene call + cluster)
proteins_fully_provenanced() {
    sqlite3 "$1" "SELECT COUNT(*) FROM proteins \
                  WHERE genome_name IS NOT NULL \
                    AND gene_callers_id IS NOT NULL \
                    AND gene_cluster_id IS NOT NULL;"
}
# stable protein_id <-> natural-key mapping, sorted, for before/after diffs
proteins_map() {
    sqlite3 -separator $'\t' "$1" \
        "SELECT protein_id, genome_name, gene_callers_id, gene_cluster_id \
         FROM proteins ORDER BY protein_id;"
}

# ---------------------------------------------------------------------------------------------------
# setup: build a small pangenome (genomes storage + pan db WITH alignments) from the mock genomes
# ---------------------------------------------------------------------------------------------------
SETUP_WITH_OUTPUT_DIR $1 $2 $3

INFO "Setting up the pangenome for the structure test"
mkdir -p $output_dir/
cp $files/mock_data_for_pangenomics/*.db                 $output_dir/
cp $files/mock_data_for_pangenomics/external-genomes.txt $output_dir/
cd $output_dir/

INFO "Migrating the mock genome databases"
anvi-migrate *.db --migrate-quickly

INFO "Generating an anvi'o genomes storage"
anvi-gen-genomes-storage -e external-genomes.txt -o TEST-GENOMES.db --no-progress

# Alignments are ON (the default) because representative-picking relies on the aligned sequences.
INFO "Running the pangenome analysis (with gene-cluster alignments)"
anvi-pan-genome -g TEST-GENOMES.db -n TEST --use-ncbi-blast --no-progress $thread_controller

# Two deterministic single-copy-core gene clusters of this pangenome. Each occurs exactly once in all
# five genomes (so all-members mode yields five proteins per cluster and representative mode yields one),
# and both have a high-identity, high-coverage template in MODELLER's pdb_95 search database (~98-99%
# identity over ~99% of the gene), so MODELLER reliably models their structures and the create step is
# not left empty. The ids are stable for these mock genomes and the default clustering, exactly as the
# pangenomics component test relies on hard-coded gene cluster ids for the same data.
GC_A=GC_00000068
GC_B=GC_00000088
NUM_GENOMES=5

# common, engine-agnostic knobs -- keep MODELLER fast; ColabFold is a separate opt-in path elsewhere.
GEN_COMMON="--pan-db TEST-PAN.db -g TEST-GENOMES.db --very-fast --num-models 1 --num-threads 1 --debug"

# ===================================================================================================
# TEST 1 -- create, all-members mode: every gene of the selected cluster becomes a protein
# ===================================================================================================
INFO "anvi-gen-structure-database from a pangenome (all members of one gene cluster)"
anvi-gen-structure-database $GEN_COMMON \
                            --gene-cluster-ids $GC_A \
                            -o STRUCTURE_PAN_ALL.db

assert_eq "$(input_type_of STRUCTURE_PAN_ALL.db)" "pangenome" \
          "structure db records input_type=pangenome"
assert_eq "$(proteins_count STRUCTURE_PAN_ALL.db)" "$NUM_GENOMES" \
          "one protein per member gene of $GC_A"
assert_eq "$(proteins_fully_provenanced STRUCTURE_PAN_ALL.db)" "$NUM_GENOMES" \
          "every protein carries genome_name + gene_callers_id + gene_cluster_id"
assert_eq "$(sqlite3 STRUCTURE_PAN_ALL.db "SELECT COUNT(DISTINCT protein_id) FROM proteins;")" "$NUM_GENOMES" \
          "surrogate protein_ids are distinct"
assert_eq "$(sqlite3 STRUCTURE_PAN_ALL.db "SELECT COUNT(DISTINCT gene_cluster_id) FROM proteins;")" "1" \
          "all members trace back to the single selected gene cluster"
# soft: structures may be fewer than proteins if MODELLER found no template for some SCG
INFO "  (soft) structures produced for all-members db: $(structures_count STRUCTURE_PAN_ALL.db)/$NUM_GENOMES"

# ===================================================================================================
# TEST 2 -- create, representative mode: one picked protein per gene cluster
# ===================================================================================================
INFO "anvi-gen-structure-database from a pangenome (representative of two gene clusters)"
anvi-gen-structure-database $GEN_COMMON \
                            --gene-cluster-ids $GC_A,$GC_B \
                            --select-representative \
                            -o STRUCTURE_PAN_REP.db

assert_eq "$(proteins_count STRUCTURE_PAN_REP.db)" "2" \
          "exactly one representative protein per selected gene cluster"
assert_eq "$(proteins_fully_provenanced STRUCTURE_PAN_REP.db)" "2" \
          "each representative resolves to a real (genome, gene_callers_id) and its cluster"
assert_eq "$(sqlite3 STRUCTURE_PAN_REP.db "SELECT COUNT(DISTINCT gene_cluster_id) FROM proteins;")" "2" \
          "the two representatives come from the two distinct clusters"

# ===================================================================================================
# TEST 3 -- update idempotency: the crux. Surrogate ids must be STABLE across add and rerun.
# ===================================================================================================
INFO "Snapshotting the all-members proteins table before update"
proteins_map STRUCTURE_PAN_ALL.db > proteins_before_update.tsv
cat proteins_before_update.tsv

INFO "anvi-update-structure-database: ADD a second gene cluster to the pangenome structure db"
anvi-update-structure-database --pan-db TEST-PAN.db -g TEST-GENOMES.db \
                               -s STRUCTURE_PAN_ALL.db \
                               --gene-cluster-ids $GC_B \
                               --num-threads 1 --debug

# after adding GC_B we expect the original members PLUS the new cluster's members
assert_eq "$(proteins_count STRUCTURE_PAN_ALL.db)" "$((NUM_GENOMES * 2))" \
          "adding a second cluster appends its members"

INFO "Verifying the pre-existing protein_id <-> natural-key mapping was NOT disturbed"
proteins_map STRUCTURE_PAN_ALL.db | head -n $NUM_GENOMES > proteins_after_update_head.tsv
# the first NUM_GENOMES rows (lowest protein_ids) must be byte-identical to the pre-update snapshot
if ! diff -u proteins_before_update.tsv proteins_after_update_head.tsv; then
    echo ""
    echo "ASSERTION FAILED: update re-minted or reshuffled existing protein_ids"
    exit 1
fi
echo "  OK: existing protein_id <-> (genome, gene_callers_id, gene_cluster_id) mapping unchanged after add"

INFO "anvi-update-structure-database: RERUN the original cluster -- must NOT duplicate proteins"
proteins_map STRUCTURE_PAN_ALL.db > proteins_before_rerun.tsv
anvi-update-structure-database --pan-db TEST-PAN.db -g TEST-GENOMES.db \
                               -s STRUCTURE_PAN_ALL.db \
                               --gene-cluster-ids $GC_A \
                               --rerun \
                               --num-threads 1 --debug
proteins_map STRUCTURE_PAN_ALL.db > proteins_after_rerun.tsv

assert_eq "$(proteins_count STRUCTURE_PAN_ALL.db)" "$((NUM_GENOMES * 2))" \
          "rerun adds no new protein rows"
if ! diff -u proteins_before_rerun.tsv proteins_after_rerun.tsv; then
    echo ""
    echo "ASSERTION FAILED: rerun changed the proteins table"
    exit 1
fi
echo "  OK: rerun left the proteins table identical (idempotent)"

# ===================================================================================================
# TEST 4 -- external structures (by-gene) create: import pre-computed PDBs for a pangenome
# ===================================================================================================
# A round-trip: export the structures we just modelled, then re-import them as *external* structures via
# the new by-gene format (genome_name, gene_callers_id, path). Because these PDBs were modelled from the
# exact genomes-storage sequences, they pass anvi'o's PDB-vs-genomes-storage integrity check by
# construction. anvi'o must derive each gene's gene_cluster_id from the pangenome (not in the file).
INFO "Exporting the modelled structures so we can feed them back as external structures"
anvi-export-structures -s STRUCTURE_PAN_ALL.db -o EXPORTED_ALL

NUM_EXPORTED=$(sqlite3 STRUCTURE_PAN_ALL.db "SELECT COUNT(*) FROM proteins WHERE has_structure=1;")
INFO "  exported $NUM_EXPORTED structures"

# build a by-gene external-structures file pointing at the exported PDBs (gene_<protein_id>.pdb)
{ echo -e "genome_name\tgene_callers_id\tpath"
  sqlite3 -separator $'\t' STRUCTURE_PAN_ALL.db \
      "SELECT genome_name, gene_callers_id, protein_id FROM proteins WHERE has_structure=1 ORDER BY protein_id;" \
      | awk -F'\t' '{print $1"\t"$2"\tEXPORTED_ALL/gene_"$3".pdb"}'
} > ext_by_gene.txt
cat ext_by_gene.txt

INFO "anvi-gen-structure-database from a pangenome with EXTERNAL structures (by-gene format)"
anvi-gen-structure-database --pan-db TEST-PAN.db -g TEST-GENOMES.db \
                            --external-structures ext_by_gene.txt \
                            --debug \
                            -o STRUCTURE_EXT_GENE.db

assert_eq "$(input_type_of STRUCTURE_EXT_GENE.db)" "pangenome" \
          "external pangenome db records input_type=pangenome"
assert_eq "$(proteins_count STRUCTURE_EXT_GENE.db)" "$NUM_EXPORTED" \
          "one protein per external-structures row"
assert_eq "$(structures_count STRUCTURE_EXT_GENE.db)" "$NUM_EXPORTED" \
          "every imported external structure is stored"
assert_eq "$(proteins_fully_provenanced STRUCTURE_EXT_GENE.db)" "$NUM_EXPORTED" \
          "every imported protein carries full provenance (gene_cluster_id derived from the pan)"

# the provenance recorded on import (genome, gene_callers_id, and the DERIVED gene_cluster_id) must
# match the source db these PDBs came from
sqlite3 -separator $'\t' STRUCTURE_PAN_ALL.db \
    "SELECT genome_name, gene_callers_id, gene_cluster_id FROM proteins WHERE has_structure=1 ORDER BY genome_name, gene_callers_id;" > prov_source.tsv
sqlite3 -separator $'\t' STRUCTURE_EXT_GENE.db \
    "SELECT genome_name, gene_callers_id, gene_cluster_id FROM proteins ORDER BY genome_name, gene_callers_id;" > prov_external.tsv
if ! diff -u prov_source.tsv prov_external.tsv; then
    echo ""
    echo "ASSERTION FAILED: imported external provenance (incl. derived gene_cluster_id) does not match the source"
    exit 1
fi
echo "  OK: imported provenance (incl. auto-derived gene_cluster_id) matches the predicted db"

# ===================================================================================================
# TEST 5 -- external structures update: adding rows reconciles ids by natural key (idempotent)
# ===================================================================================================
# Create a db from only GC_A's external structures, then ADD GC_B's. The GC_A ids must not move -- the
# same natural-key reconciliation that governs the predict-update path must govern external-update too.
INFO "Building per-cluster external-structures files from the exported PDBs"
{ echo -e "genome_name\tgene_callers_id\tpath"
  sqlite3 -separator $'\t' STRUCTURE_PAN_ALL.db \
      "SELECT genome_name, gene_callers_id, protein_id FROM proteins WHERE has_structure=1 AND gene_cluster_id='$GC_A' ORDER BY protein_id;" \
      | awk -F'\t' '{print $1"\t"$2"\tEXPORTED_ALL/gene_"$3".pdb"}'
} > ext_gene_A.txt
{ echo -e "genome_name\tgene_callers_id\tpath"
  sqlite3 -separator $'\t' STRUCTURE_PAN_ALL.db \
      "SELECT genome_name, gene_callers_id, protein_id FROM proteins WHERE has_structure=1 AND gene_cluster_id='$GC_B' ORDER BY protein_id;" \
      | awk -F'\t' '{print $1"\t"$2"\tEXPORTED_ALL/gene_"$3".pdb"}'
} > ext_gene_B.txt

N_A=$(($(wc -l < ext_gene_A.txt) - 1))
N_B=$(($(wc -l < ext_gene_B.txt) - 1))

INFO "External create from GC_A structures only"
anvi-gen-structure-database --pan-db TEST-PAN.db -g TEST-GENOMES.db \
                            --external-structures ext_gene_A.txt --debug \
                            -o STRUCTURE_EXT_UPD.db
assert_eq "$(proteins_count STRUCTURE_EXT_UPD.db)" "$N_A" \
          "external create imports GC_A structures"

proteins_map STRUCTURE_EXT_UPD.db > ext_before_add.tsv

INFO "anvi-update-structure-database: ADD GC_B external structures"
anvi-update-structure-database --pan-db TEST-PAN.db -g TEST-GENOMES.db \
                               -s STRUCTURE_EXT_UPD.db \
                               --external-structures ext_gene_B.txt --debug
assert_eq "$(proteins_count STRUCTURE_EXT_UPD.db)" "$((N_A + N_B))" \
          "external update appends GC_B structures"

proteins_map STRUCTURE_EXT_UPD.db | head -n $N_A > ext_after_add_head.tsv
if ! diff -u ext_before_add.tsv ext_after_add_head.tsv; then
    echo ""
    echo "ASSERTION FAILED: external update re-minted or reshuffled existing protein_ids"
    exit 1
fi
echo "  OK: external update left the pre-existing protein_id mapping unchanged (idempotent)"

# ===================================================================================================
# TEST 6 -- representatives prefer clean genes: an unclean medoid falls back to the next best clean
#           gene; a gene cluster with no clean gene keeps its unclean representative, which is exported
#           as a sequence but skipped for structure prediction
# ===================================================================================================
# A copy of the genomes storage gets an ambiguous residue (X) at the second position of (1) every member
# of GC_A except one gene that is not its TEST 2 representative, and (2) every member of GC_B.
# Substituting a single residue keeps every sequence length, so the gene-cluster alignments stored in
# the pan db still apply. Because X matches X, the X-carrying genes stay as similar to one another as
# before and only the single clean gene moves away from them: GC_A's medoid remains the (now unclean)
# TEST 2 representative, so the only way to pick the clean gene is the clean-gene fallback.
INFO "Injecting an X into all but one member of GC_A, and into every member of GC_B"
REP_A_GENOME=$(sqlite3 STRUCTURE_PAN_REP.db "SELECT genome_name FROM proteins WHERE gene_cluster_id='$GC_A';")
REP_A_GENE=$(sqlite3 STRUCTURE_PAN_REP.db "SELECT gene_callers_id FROM proteins WHERE gene_cluster_id='$GC_A';")
if [ -z "$REP_A_GENOME" ] || [ -z "$REP_A_GENE" ]; then
    echo ""
    echo "ASSERTION FAILED: TEST 2 left no representative for $GC_A in STRUCTURE_PAN_REP.db"
    exit 1
fi
INFO "  original representative of $GC_A: $REP_A_GENOME / $REP_A_GENE"

# GC_A's members, in a fixed order; the first one that is not the TEST 2 representative stays clean
sqlite3 -separator ' ' STRUCTURE_PAN_ALL.db \
    "SELECT genome_name, gene_callers_id FROM proteins WHERE gene_cluster_id='$GC_A' \
     ORDER BY genome_name, gene_callers_id;" > gc_a_members.txt
assert_eq "$(wc -l < gc_a_members.txt | tr -d ' ')" "$NUM_GENOMES" \
          "found every member of $GC_A"
CLEAN_A_GENOME=$(grep -v "^$REP_A_GENOME $REP_A_GENE\$" gc_a_members.txt | head -n 1 | cut -d ' ' -f 1)
CLEAN_A_GENE=$(grep -v "^$REP_A_GENOME $REP_A_GENE\$" gc_a_members.txt | head -n 1 | cut -d ' ' -f 2)
INFO "  the only member of $GC_A left clean: $CLEAN_A_GENOME / $CLEAN_A_GENE"

sqlite3 -separator ' ' STRUCTURE_PAN_ALL.db \
    "SELECT genome_name, gene_callers_id FROM proteins WHERE gene_cluster_id='$GC_B';" > gc_b_members.txt
assert_eq "$(wc -l < gc_b_members.txt | tr -d ' ')" "$NUM_GENOMES" \
          "found every member of $GC_B"

cp TEST-GENOMES.db TEST-GENOMES-X.db
inject_x() {
    # inject_x <genome_name> <gene_callers_id>
    sqlite3 TEST-GENOMES-X.db "UPDATE gene_info SET aa_sequence = substr(aa_sequence, 1, 1) || 'X' || substr(aa_sequence, 3) \
                               WHERE genome_name='$1' AND gene_caller_id=$2;"
}
grep -v "^$CLEAN_A_GENOME $CLEAN_A_GENE\$" gc_a_members.txt > gc_a_members_to_make_unclean.txt
while read genome_name gene_callers_id; do
    inject_x "$genome_name" "$gene_callers_id"
done < gc_a_members_to_make_unclean.txt
while read genome_name gene_callers_id; do
    inject_x "$genome_name" "$gene_callers_id"
done < gc_b_members.txt

CLEAN_A_SEQUENCE=$(sqlite3 TEST-GENOMES-X.db "SELECT aa_sequence FROM gene_info \
                                              WHERE genome_name='$CLEAN_A_GENOME' AND gene_caller_id=$CLEAN_A_GENE;")

echo -e "$GC_A\n$GC_B" > gc_a_and_b.txt

INFO "anvi-get-sequences-for-gene-clusters --representative-sequences on the X-injected genomes storage"
anvi-get-sequences-for-gene-clusters -p TEST-PAN.db -g TEST-GENOMES-X.db \
                                     --gene-cluster-ids-file gc_a_and_b.txt \
                                     --representative-sequences \
                                     -o representatives_with_x.fa \
                                     --no-progress > representatives_with_x.log 2>&1
cat representatives_with_x.log
cat representatives_with_x.fa

assert_eq "$(grep -c '^>' representatives_with_x.fa)" "2" \
          "both gene clusters are reported, including the one without any clean gene"
assert_eq "$(grep -A1 "^>$GC_A\$" representatives_with_x.fa | tail -n 1)" "$CLEAN_A_SEQUENCE" \
          "$GC_A's representative is its only clean gene, not the unclean medoid"
assert_eq "$(grep -c 'REPRESENTATIVES WITH A CLEAN FALLBACK' representatives_with_x.log)" "1" \
          "anvi'o reports that a representative was replaced by a clean gene"
assert_eq "$(grep -A1 "^>$GC_B\$" representatives_with_x.fa | tail -n 1 | grep -c X)" "1" \
          "$GC_B has no clean gene, so its unclean representative is exported anyway"

INFO "anvi-gen-structure-database --select-representative on the X-injected genomes storage"
anvi-gen-structure-database --pan-db TEST-PAN.db -g TEST-GENOMES-X.db \
                            --very-fast --num-models 1 --num-threads 1 --debug \
                            --gene-cluster-ids $GC_A,$GC_B \
                            --select-representative \
                            -o STRUCTURE_PAN_REP_X.db

assert_eq "$(proteins_count STRUCTURE_PAN_REP_X.db)" "2" \
          "one representative protein per gene cluster, as in the clean case"
assert_eq "$(sqlite3 -separator ' ' STRUCTURE_PAN_REP_X.db "SELECT genome_name, gene_callers_id FROM proteins \
                                                           WHERE gene_cluster_id='$GC_A';")" "$CLEAN_A_GENOME $CLEAN_A_GENE" \
          "$GC_A is represented by its only clean gene"
assert_eq "$(sqlite3 STRUCTURE_PAN_REP_X.db "SELECT has_structure FROM proteins WHERE gene_cluster_id='$GC_B';")" "0" \
          "$GC_B's unclean representative is skipped for structure prediction"

INFO "All pangenome structure-database assertions passed."
