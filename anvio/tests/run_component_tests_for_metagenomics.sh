#!/bin/bash
source 00.sh

# Setup #############################
SETUP_WITH_OUTPUT_DIR $1 $2 $3
#####################################

# Custom annotation follows the same CLI-based component test layout as the rest of this suite.
# Keep a short, isolated TMPDIR for HMMER worker sockets on macOS and retained DIAMOND logs.
(
ua_dir="$(cd "$output_dir" && pwd)/USER-ANNOTATION-TEST"
mkdir -p "$ua_dir"
ua_tmp=$(mktemp -d /tmp/anvio-ua.XXXXXX)
trap 'rm -rf "$ua_tmp"' EXIT
export TMPDIR="$ua_tmp"
ua_real_diamond=$(command -v diamond)

# Compare both annotations and registered empty sources after rejected or failed operations.
ua_snapshot() {
    python - "$1" <<'UA_SNAPSHOT'
import json
import sys

import anvio.dbops as dbops
import anvio.tables as t
import anvio.terminal as terminal

database = dbops.ContigsDatabase(sys.argv[1], run=terminal.Run(verbose=False))
try:
    rows = database.db.get_table_as_dict(t.gene_function_calls_table_name)
    print(json.dumps({'hits': rows, 'sources': sorted(database.meta['gene_function_sources'] or [])}, sort_keys=True))
finally:
    database.disconnect()
UA_SNAPSHOT
}

INFO "Preparing custom annotation test inputs"
python - "$ua_dir" <<'UA_INPUTS'
import gzip
import random
import sys
from pathlib import Path

root = Path(sys.argv[1])
sequence = 'MKTLLLTLVVVTIVCLDLGAVGNGLCYPEHFAFLLPDPQKMADKGEENRMDSSPPAEEES'
(root / 'identifiers.tsv').write_text('name\tidentifier\taccession\n')
codons = dict(zip('ACDEFGHIKLMNPQRSTVWY',
                  'GCT TGT GAT GAA TTT GGT CAT ATT AAA CTG ATG AAT CCT CAA CGT TCT ACT GTT TGG TAT'.split()))
for name, identifier, accession in (
        ('SwissProt', 'sp|P12345|RECA_ECOLI', 'P12345'),
        ('TrEMBL', 'tr|A0A000|ATPA_OTHER', 'A0A000'),
        ('RefSeq', 'ref|NP_123456.1|', 'NP_123456.1'),
        ('WP', 'WP_012345678.1', 'WP_012345678.1'),
        ('Pfam', 'PF00001.23', 'PF00001.23'),
        ('TIGR', 'TIGR00001.1', 'TIGR00001.1'),
        ('Isoform', 'sp|P12345-2|OTHER_SPECIES', 'P12345-2'),
        ('PDB', 'pdb|4HHB|A', '4HHB_A'),
        ('Local', 'lcl|reference.1', 'reference.1')):
    (root / f'{name}.faa').write_text(f'>{identifier} Description of {name}\n{sequence}\n')
    with open(root / 'identifiers.tsv', 'a') as f:
        f.write(f'{name}\t{identifier}\t{accession}\n')
(root / 'multi.faa').write_text(''.join(f'>sp|P{i:05}|REF_{i} Reference {i}\n{sequence}\n' for i in range(1, 8)))
# Two domains in reversed order yield two distinct, real HSPs rather than a single alignment.
rng = random.Random(1)
second = ''.join(rng.choices('ACDEFGHIKLMNPQRSTVWY', k=100))
(root / 'domains.faa').write_text(f'>domains Domain rearrangement\n{second}{"G" * 80}{sequence}\n')
for name, protein in (('base', sequence), ('domains', sequence + second)):
    dna = ''.join(codons[aa] for aa in protein)
    (root / f'{name}-contigs.fa').write_text(f'>contig\n{dna}\n')
    (root / f'{name}-genes.tsv').write_text(
        'gene_callers_id\tcontig\tstart\tstop\tdirection\tpartial\tcall_type\tsource\tversion\taa_sequence\n'
        f'1\tcontig\t0\t{len(dna)}\tf\t0\t1\texternal\t1\t{protein}\n')
(root / 'nucleotide.faa').write_text('>nucleotide\nACGTACGTNNACGT\n')
(root / 'nucleotide.fna').write_text(f'>protein\n{sequence}\n')
with gzip.open(root / 'nucleotide.faa.gz', 'wt') as f:
    f.write('>nucleotide\nACGTACGTNNACGT\n')
(root / 'invalid.faa').write_text('>protein\nMKT12LL\n')
(root / 'invalid.fa').write_text('not a FASTA\n')
(root / 'duplicate.faa').write_text(f'>reference\n{sequence}\n>reference\n{sequence}\n')
(root / 'fasta.hmm').write_text(f'>protein\n{sequence}\n')
(root / 'empty.hmm').touch()
fields = ['1', 'sp|P12345|RECA_ECOLI', '95', '40', '0', '0', '1', '40', '1', '40', '1e-20', '100', str(len(sequence))]
(root / 'bad-output-0.tsv').write_text('malformed DIAMOND row\n')
for i, (index, value) in enumerate(((0, 'not-an-id'), (2, 'nan'), (2, '101'), (3, '0'), (10, '-1'), (11, 'inf'), (12, '0')), 1):
    row = list(fields)
    row[index] = value
    (root / f'bad-output-{i}.tsv').write_text('\t'.join(row) + '\n')
UA_INPUTS

anvi-gen-contigs-database -f "$ua_dir/base-contigs.fa" \
                         --external-gene-calls "$ua_dir/base-genes.tsv" \
                         --skip-predict-frame -o "$ua_dir/BASE.db" $thread_controller
anvi-gen-contigs-database -f "$ua_dir/domains-contigs.fa" \
                         --external-gene-calls "$ua_dir/domains-genes.tsv" \
                         --skip-predict-frame -o "$ua_dir/DOMAINS.db" $thread_controller
for model in TC GA NC Fallback; do
    hmmbuild --amino -n "Model${model}.hmm" "$ua_dir/Model${model}.profile" "$ua_dir/SwissProt.faa" \
             > "$ua_dir/hmmbuild-${model}.log" 2>&1
done
python - "$ua_dir" <<'UA_MODELS'
import gzip
import sys
from pathlib import Path

import anvio.utils as utils

root = Path(sys.argv[1])
models = []
for kind, accession in (('TC', 'PF99999.23.hmm.gz'), ('GA', None), ('NC', 'NC00001.1'), ('Fallback', 'TF00001.2')):
    lines = (root / f'Model{kind}.profile').read_text().splitlines(keepends=True)
    if accession:
        index = next(i for i, line in enumerate(lines) if line.startswith('NAME'))
        lines.insert(index + 1, f'ACC   {accession}\n')
    index = next(i for i, line in enumerate(lines) if line.startswith('HMM '))
    if kind != 'Fallback':
        lines.insert(index, f'{kind}    1.0  1.0;\n')
    if kind == 'TC':
        lines.insert(index, 'GA    1.0  1.0;\nNC    1.0  1.0;\n')
    models.append(''.join(lines))
with gzip.open(root / 'models.hmm.gz', 'wt') as f:
    f.write(''.join(models))
(root / 'plain_profiles').write_text(''.join(models))
# Common lower-priority cutoffs must not override a model's TC or GA threshold.
(root / 'common-ga.hmm').write_text(models[0].replace('TC    1.0  1.0;', 'TC    100000.0  100000.0;') + models[1])
(root / 'common-nc.hmm').write_text(models[1].replace('GA    1.0  1.0;', 'GA    100000.0  100000.0;\nNC    1.0  1.0;') + models[2])
precedence_sources = [f'CommonGA\t{root / "common-ga.hmm"}\n', f'CommonNC\t{root / "common-nc.hmm"}\n']
for kind, model in zip(('TC', 'GA', 'NC', 'Fallback'), models):
    profile = root / f'uniform-{kind}.hmm'
    profile.write_text(model)
    precedence_sources.append(f'Uniform{kind}\t{profile}\n')
(root / 'tc-only.hmm').write_text(''.join(line for line in models[0].splitlines(keepends=True) if not line.startswith(('GA ', 'NC '))))
(root / 'precedence.tsv').write_text(''.join(precedence_sources))
(root / 'precedence-policy.tsv').write_text('database\tmodel\tcutoff\nCommonGA\tModelTC.hmm\ttc\nUniformTC\tModelTC.hmm\ttc\n')
(root / 'models-policy.tsv').write_text('database\tmodel\tcutoff\nModels\tModelTC.hmm\ttc\n')
(root / 'duplicate.hmm').write_text(models[0] * 2)
(root / 'no-name.hmm').write_text(''.join(line for line in models[0].splitlines(keepends=True) if not line.startswith('NAME')))
(root / 'truncated.hmm').write_text(''.join(models) + 'HMMER3/f\nNAME Unfinished\n')
(root / 'hmm.faa').write_text(models[0])
rows = [f'Models\t{root / "models.hmm.gz"}\t{root / "SwissProt.faa"}\n']
for name in utils.get_TAB_delimited_file_as_dictionary(str(root / 'identifiers.tsv')):
    rows.append(f'{name}\t{root / (name + ".faa")}\n')
(root / 'sources.tsv').write_text(''.join(rows))
(root / 'cli-sources.tsv').write_text('# sources\nname\tpath\tcompanion_fasta\n' + rows[0] + f'Multi\t{root / "multi.faa"}\n')
(root / 'cutoffs.tsv').write_text('database\tmodel\tseq_tc\tdom_tc\nModels\tModelTC.hmm\t0.004\t15.9123456789\n')
UA_MODELS

INFO "Testing GA by default, explicit cutoff policies, auto and priority model overrides"
printf 'GADefault\t%s/common-ga.hmm\n' "$ua_dir" > "$ua_dir/ga-default.tsv"
printf 'Models\t%s/models.hmm.gz\n' "$ua_dir" > "$ua_dir/policy-input.tsv"
cp "$ua_dir/policy-input.tsv" "$ua_dir/auto-input.tsv"
printf 'OnlyTC\t%s/tc-only.hmm\n' "$ua_dir" >> "$ua_dir/auto-input.tsv"
printf 'Single\t%s/uniform-TC.hmm\n' "$ua_dir" > "$ua_dir/single-policy.tsv"
printf 'database\tmodel\tcutoff\nModels\tModelTC.hmm\ttc\nModels\tModelNC.hmm\tnc\nModels\tModelFallback.hmm\tevalue\n' > "$ua_dir/mixed-policy.tsv"
anvi-setup-user-annotation-db --input-tsv "$ua_dir/ga-default.tsv" --annotation-db-dir "$ua_dir/ga-default-data" $thread_controller
anvi-setup-user-annotation-db --input-tsv "$ua_dir/policy-input.tsv" --annotation-db-dir "$ua_dir/ga-missing-data" $thread_controller > "$ua_dir/ga-missing.log" 2>&1
ASSERT_FILE_CONTAINS "$ua_dir/ga-missing.log" 'lacks the requested GA cutoff'
[ ! -d "$ua_dir/ga-missing-data/hmm/Models" ]
anvi-setup-user-annotation-db --input-tsv "$ua_dir/auto-input.tsv" --annotation-db-dir "$ua_dir/auto-policy-data" --hmm-cutoff auto $thread_controller
anvi-setup-user-annotation-db --input-tsv "$ua_dir/policy-input.tsv" --annotation-db-dir "$ua_dir/mixed-policy-data" \
                             --hmm-cutoff-overrides "$ua_dir/mixed-policy.tsv" $thread_controller
for policy in ga tc nc evalue; do
    anvi-setup-user-annotation-db --input-tsv "$ua_dir/single-policy.tsv" --annotation-db-dir "$ua_dir/single-${policy}-data" \
                                 --hmm-cutoff "$policy" $thread_controller
done
python - "$ua_dir" <<'UA_POLICIES'
import json
import sys
from pathlib import Path

import anvio

root = Path(sys.argv[1])
fallback = f"-E {anvio.K('min-e-value')['default']}"
default = json.loads((root / 'ga-default-data/manifest.json').read_text())['GADefault']
assert default['cutoff_policy'] == 'ga' and default['model_cutoff_overrides'] == {}
assert default['cutoff_groups'] == {'--cut_ga': ['ModelTC.hmm', 'ModelGA.hmm']}, default
assert (root / 'ga-default-data' / default['hmm_dir'] / 'noise_cutoff_terms.txt').read_text() == '--cut_ga'
auto = json.loads((root / 'auto-policy-data/manifest.json').read_text())['Models']
assert auto['cutoff_policy'] == 'auto'
assert auto['cutoff_groups'] == {'--cut_ga': ['ModelTC.hmm', 'ModelGA.hmm'], '--cut_nc': ['ModelNC.hmm'], fallback: ['ModelFallback.hmm']}, auto
mixed = json.loads((root / 'mixed-policy-data/manifest.json').read_text())['Models']
assert mixed['cutoff_policy'] == 'ga'
assert mixed['model_cutoff_overrides'] == {'ModelTC.hmm': 'tc', 'ModelNC.hmm': 'nc', 'ModelFallback.hmm': 'evalue'}, mixed
assert mixed['cutoff_groups'] == {'--cut_tc': ['ModelTC.hmm'], '--cut_ga': ['ModelGA.hmm'], '--cut_nc': ['ModelNC.hmm'], fallback: ['ModelFallback.hmm']}, mixed
only_tc = json.loads((root / 'auto-policy-data/manifest.json').read_text())['OnlyTC']
assert only_tc['cutoff_groups'] == {'--cut_tc': ['ModelTC.hmm']}, only_tc
for policy in ('ga', 'tc', 'nc', 'evalue'):
    entry = json.loads((root / f'single-{policy}-data/manifest.json').read_text())['Single']
    flag = fallback if policy == 'evalue' else f'--cut_{policy}'
    assert entry['cutoff_groups'] == {flag: ['ModelTC.hmm']}, entry
    assert (root / f'single-{policy}-data' / entry['hmm_dir'] / 'noise_cutoff_terms.txt').read_text() == flag
UA_POLICIES
for program in hmmscan hmmsearch; do
    cp "$ua_dir/BASE.db" "$ua_dir/GA-${program}.db"
    anvi-run-user-annotation -c "$ua_dir/GA-${program}.db" --annotation-db-dir "$ua_dir/ga-default-data" --hmmer-program "$program" $thread_controller
    anvi-export-functions -c "$ua_dir/GA-${program}.db" -o "$ua_dir/GA-${program}.tsv"
    [ "$(grep -c GADefault_HMM "$ua_dir/GA-${program}.tsv")" -eq 2 ]
    cp "$ua_dir/BASE.db" "$ua_dir/POLICY-${program}.db"
    anvi-run-user-annotation -c "$ua_dir/POLICY-${program}.db" --annotation-db-dir "$ua_dir/mixed-policy-data" --hmmer-program "$program" $thread_controller
    anvi-export-functions -c "$ua_dir/POLICY-${program}.db" -o "$ua_dir/POLICY-${program}.tsv"
    [ "$(grep -c Models_HMM "$ua_dir/POLICY-${program}.tsv")" -eq 4 ]
done
INFO "Rejecting invalid or inapplicable HMM policy choices"
for row in 'Missing\tModelTC.hmm\tga' 'Models\tModelTC.hmm\tinvalid' 'Models\tModelTC.hmm'; do
    printf '%b\n' "$row" > "$ua_dir/bad-policy.tsv"
    EXPECT_FAIL "an unknown database or invalid policy row" anvi-setup-user-annotation-db --input-tsv "$ua_dir/policy-input.tsv" \
        --annotation-db-dir "$ua_dir/invalid-policy-data" --hmm-cutoff-overrides "$ua_dir/bad-policy.tsv"
done
printf 'Models\tModelTC.hmm\tga\nModels\tModelTC.hmm\ttc\n' > "$ua_dir/bad-policy.tsv"
EXPECT_FAIL "duplicate model policies" anvi-setup-user-annotation-db --input-tsv "$ua_dir/policy-input.tsv" \
    --annotation-db-dir "$ua_dir/invalid-policy-data" --hmm-cutoff-overrides "$ua_dir/bad-policy.tsv"
printf 'Models\tUnknownModel\tga\n' > "$ua_dir/bad-policy.tsv"
anvi-setup-user-annotation-db --input-tsv "$ua_dir/policy-input.tsv" --annotation-db-dir "$ua_dir/unknown-policy-model" \
    --hmm-cutoff-overrides "$ua_dir/bad-policy.tsv" > "$ua_dir/unknown-policy-model.log" 2>&1
ASSERT_FILE_CONTAINS "$ua_dir/unknown-policy-model.log" 'Unknown models in HMM cutoff overrides'
[ ! -d "$ua_dir/unknown-policy-model/hmm/Models" ]
printf 'Protein\t%s/SwissProt.faa\n' "$ua_dir" > "$ua_dir/fasta-policy.tsv"
EXPECT_FAIL "HMM options for FASTA-only setup" anvi-setup-user-annotation-db --input-tsv "$ua_dir/fasta-policy.tsv" --hmm-cutoff ga --annotation-db-dir "$ua_dir/inapplicable-policy"
EXPECT_FAIL "HMM options during listing" anvi-setup-user-annotation-db --list --hmm-cutoff auto --annotation-db-dir "$ua_dir/ga-default-data"
mkdir -p "$ua_dir/policy-reset"
cp "$ua_dir/mixed-policy.tsv" "$ua_dir/policy-reset/overrides.tsv"
EXPECT_FAIL "reset deleting its policy TSV" anvi-setup-user-annotation-db --input-tsv "$ua_dir/policy-input.tsv" --reset \
    --annotation-db-dir "$ua_dir/policy-reset" --hmm-cutoff-overrides "$ua_dir/policy-reset/overrides.tsv"
cmp "$ua_dir/mixed-policy.tsv" "$ua_dir/policy-reset/overrides.tsv"

INFO "Testing explicit model overrides and uniform cutoff sources"
anvi-setup-user-annotation-db --input-tsv "$ua_dir/precedence.tsv" --hmm-cutoff auto --hmm-cutoff-overrides "$ua_dir/precedence-policy.tsv" --annotation-db-dir "$ua_dir/precedence-data" $thread_controller
python - "$ua_dir" <<'UA_CUTOFF_GROUPS'
import json
import sys
from pathlib import Path

import anvio

root = Path(sys.argv[1])
manifest = json.loads((root / 'precedence-data/manifest.json').read_text())
expected = {
    'CommonGA': {'--cut_tc': ['ModelTC.hmm'], '--cut_ga': ['ModelGA.hmm']},
    'CommonNC': {'--cut_ga': ['ModelGA.hmm'], '--cut_nc': ['ModelNC.hmm']},
    'UniformTC': {'--cut_tc': ['ModelTC.hmm']},
    'UniformGA': {'--cut_ga': ['ModelGA.hmm']},
    'UniformNC': {'--cut_nc': ['ModelNC.hmm']},
    'UniformFallback': {f"-E {anvio.K('min-e-value')['default']}": ['ModelFallback.hmm']},
}
for name, groups in expected.items():
    assert manifest[name]['cutoff_groups'] == groups, (name, manifest[name]['cutoff_groups'])
UA_CUTOFF_GROUPS
for program in hmmscan hmmsearch; do
    cp "$ua_dir/BASE.db" "$ua_dir/precedence-${program}.db"
    anvi-run-user-annotation -c "$ua_dir/precedence-${program}.db" --annotation-db-dir "$ua_dir/precedence-data" \
                             --hmmer-program "$program" $thread_controller
    python - "$ua_dir/precedence-${program}.db" <<'UA_CUTOFF_HITS'
import sys

import anvio.dbops as dbops
import anvio.tables as t
import anvio.terminal as terminal

database = dbops.ContigsDatabase(sys.argv[1], run=terminal.Run(verbose=False))
try:
    hits = list(database.db.get_table_as_dict(t.gene_function_calls_table_name).values())
    # The high TC/GA scores exclude these models despite permissive GA/NC in the same profiles.
    expected = {
        ('CommonGA_HMM', 'ModelGA.hmm'),
        ('CommonNC_HMM', 'ModelNC.hmm'),
        ('UniformTC_HMM', 'ModelTC.hmm'),
        ('UniformGA_HMM', 'ModelGA.hmm'),
        ('UniformNC_HMM', 'ModelNC.hmm'),
        ('UniformFallback_HMM', 'ModelFallback.hmm'),
    }
    assert len(hits) == len(expected), hits
    assert {(hit['source'], hit['function']) for hit in hits} == expected, hits
    assert set(database.meta['gene_function_sources']) == {source for source, model in expected}
    from pathlib import Path
    import anvio.utils as utils

    program = Path(sys.argv[1]).stem.removeprefix('precedence-')
    report = utils.get_TAB_delimited_file_as_dictionary(str(next((Path(sys.argv[1]).parent / f'precedence-{program}.db.cutoffs').glob('run_*/hmm-cutoffs.tsv'))), indexing_field=-1)
    rows = list(report.values())
    assert len(rows) == 8 and all(row['status'] == 'completed' for row in rows), rows
    for source, model, flag in (('CommonGA_HMM', 'ModelTC.hmm', '--cut_tc'), ('CommonNC_HMM', 'ModelGA.hmm', '--cut_ga')):
        row = next(row for row in rows if row['source'] == source and row['model'] == model)
        assert row['cutoff'] == flag and float(row['sequence_bitscore']) == 100000, row
        assert row['origin'] == 'embedded' and not row['e_value'], row
    assert database.db.get_row_counts_from_table(t.hmm_hits_table_name) == 0
finally:
    database.disconnect()
UA_CUTOFF_HITS
done
# End cutoff precedence regression checks.

INFO "Setting up custom annotations with relative paths and moving the prepared directory"
(
    cd "$ua_dir"
    anvi-setup-user-annotation-db --input-tsv sources.tsv --hmm-cutoff auto --hmm-cutoff-overrides models-policy.tsv --annotation-db-dir prepared $thread_controller
)
mv "$ua_dir/prepared" "$ua_dir/moved"
for program in hmmscan hmmsearch; do
    INFO "Testing custom annotation accessions, descriptions and mixed cutoffs with $program"
    cp "$ua_dir/BASE.db" "$ua_dir/${program}.db"
    anvi-run-user-annotation -c "$ua_dir/${program}.db" --annotation-db-dir "$ua_dir/moved" \
                             --hmmer-program "$program" --cut-tc "$ua_dir/cutoffs.tsv" $thread_controller
    python - "$ua_dir" "$program" <<'UA_IDENTIFIERS'
import sys
from pathlib import Path

import anvio.utils as utils
import anvio.dbops as dbops
import anvio.tables as t
import anvio.terminal as terminal

root, program = Path(sys.argv[1]), sys.argv[2]
database = dbops.ContigsDatabase(str(root / f'{program}.db'), run=terminal.Run(verbose=False))
try:
    hits = list(database.db.get_table_as_dict(t.gene_function_calls_table_name).values())
    identifiers = utils.get_TAB_delimited_file_as_dictionary(str(root / 'identifiers.tsv'))
    for name, metadata in identifiers.items():
        accession = metadata['accession']
        rows = [hit for hit in hits if hit['source'] == f'{name}_DIAMOND']
        assert len(rows) == 1 and rows[0]['accession'] == accession, rows
        assert rows[0]['function'] == f'Description of {name}', rows
    rows = [hit for hit in hits if hit['source'] == 'Models_HMM']
    assert {hit['accession'] for hit in rows} == {'PF99999.23', 'ModelGA', 'NC00001.1', 'TF00001.2'}, rows
    assert {hit['function'] for hit in rows} == {'ModelTC.hmm', 'ModelGA.hmm', 'ModelNC.hmm', 'ModelFallback.hmm'}, rows
    assert 'Models_DIAMOND' in database.meta['gene_function_sources']
    assert database.db.get_row_counts_from_table(t.hmm_hits_table_name) == 0
    assert database.db.get_row_counts_from_table(t.hmm_hits_info_table_name) == 0
    report = utils.get_TAB_delimited_file_as_dictionary(str(next((root / f'{program}.db.cutoffs').glob('run_*/hmm-cutoffs.tsv'))), indexing_field=-1)
    rows = {row['model']: row for row in report.values()}
    assert set(rows) == {'ModelTC.hmm', 'ModelGA.hmm', 'ModelNC.hmm', 'ModelFallback.hmm'}, rows
    assert rows['ModelTC.hmm']['origin'] == 'custom'
    assert float(rows['ModelTC.hmm']['sequence_bitscore']) == 0.004
    assert float(rows['ModelTC.hmm']['domain_bitscore']) == 15.9123456789
    assert rows['ModelFallback.hmm']['origin'] == 'setup_fallback'
finally:
    database.disconnect()
UA_IDENTIFIERS
done

INFO "Testing old ID mappings without losing stable accessions or versions"
python - "$ua_dir" <<'UA_OLD_IDS'
import json
import sys
from pathlib import Path

import anvio.utils as utils

root = Path(sys.argv[1])
identifiers = utils.get_TAB_delimited_file_as_dictionary(str(root / 'identifiers.tsv'))
for name, metadata in identifiers.items():
    identifier = metadata['identifier']
    if name in ('PDB', 'Local'):
        continue
    path = root / 'moved/diamond' / f'{name}_id_mapping.json'
    mapping = json.loads(path.read_text())
    mapping[identifier]['clean_id'] = 'obsolete_id'
    path.write_text(json.dumps(mapping))
UA_OLD_IDS
anvi-run-user-annotation -c "$ua_dir/hmmsearch.db" --annotation-db-dir "$ua_dir/moved" \
                         --database SwissProt,TrEMBL,RefSeq,WP,Pfam,TIGR,Isoform --force-overwrite $thread_controller
anvi-export-functions -c "$ua_dir/hmmsearch.db" -o "$ua_dir/legacy-functions.tsv"
python - "$ua_dir" <<'UA_LEGACY_IDS'
import sys
from pathlib import Path

import anvio.utils as utils

root = Path(sys.argv[1])
identifiers = utils.get_TAB_delimited_file_as_dictionary(str(root / 'identifiers.tsv'))
functions = utils.get_TAB_delimited_file_as_dictionary(str(root / 'legacy-functions.tsv'), indexing_field=-1)
for name, metadata in identifiers.items():
    rows = [hit for hit in functions.values() if hit['source'] == f'{name}_DIAMOND']
    assert len(rows) == 1 and rows[0]['accession'] == metadata['accession'], (name, rows)
    assert rows[0]['function'] == f'Description of {name}', (name, rows)
UA_LEGACY_IDS

INFO "Skipping a missing companion while still searching standalone protein databases"
cp "$ua_dir/BASE.db" "$ua_dir/SKIP.db"
mv "$ua_dir/moved/diamond/Models.dmnd" "$ua_dir/moved/diamond/Models.hidden"
anvi-run-user-annotation -c "$ua_dir/SKIP.db" --annotation-db-dir "$ua_dir/moved" \
                         --database Models,SwissProt --skip-companion $thread_controller
anvi-export-functions -c "$ua_dir/SKIP.db" -o "$ua_dir/skip-functions.tsv"
ASSERT_FILE_CONTAINS "$ua_dir/skip-functions.tsv" Models_HMM
ASSERT_FILE_CONTAINS "$ua_dir/skip-functions.tsv" SwissProt_DIAMOND
if grep -q Models_DIAMOND "$ua_dir/skip-functions.tsv"; then exit 1; fi
mv "$ua_dir/moved/diamond/Models.hidden" "$ua_dir/moved/diamond/Models.dmnd"
anvi-run-user-annotation -c "$ua_dir/SKIP.db" --annotation-db-dir "$ua_dir/moved" --database Models $thread_controller
anvi-export-functions -c "$ua_dir/SKIP.db" -o "$ua_dir/resumed-functions.tsv"
ASSERT_FILE_CONTAINS "$ua_dir/resumed-functions.tsv" Models_DIAMOND

INFO "Testing the shared directory flag, standard E-value, FASTA types and prepared HMM metadata"
anvi-setup-user-annotation-db --input-tsv "$ua_dir/cli-sources.tsv" --hmm-cutoff auto --hmm-cutoff-overrides "$ua_dir/models-policy.tsv" --annotation-db-dir "$ua_dir/data" \
                             --min-e-value 1e-8 $thread_controller
printf 'Plain\t%s\n' "$ua_dir/plain_profiles" > "$ua_dir/plain.tsv"
anvi-setup-user-annotation-db --input-tsv "$ua_dir/plain.tsv" --hmm-cutoff auto --annotation-db-dir "$ua_dir/plain-data" $thread_controller
python - "$ua_dir" <<'UA_METADATA'
import gzip
import json
import sys
from pathlib import Path

import anvio
import anvio.utils as utils

root = Path(sys.argv[1])
manifest = json.loads((root / 'data/manifest.json').read_text())
assert manifest['Multi']['type'] == manifest['Models']['companion_fasta']['type'] == 'fasta'
assert manifest['Models']['cutoff_groups'] == {'--cut_tc': ['ModelTC.hmm'], '--cut_ga': ['ModelGA.hmm'], '--cut_nc': ['ModelNC.hmm'], '-E 1e-08': ['ModelFallback.hmm']}
hmm = root / 'data' / manifest['Models']['hmm_dir']
metadata = utils.get_TAB_delimited_file_as_dictionary(str(hmm / 'genes.txt'))
assert metadata['ModelTC.hmm']['accession'] == 'PF99999.23'
assert metadata['ModelGA.hmm']['accession'] == 'ModelGA'
for filename, value in (('kind.txt', 'user_annotation'), ('target.txt', 'AA:GENE')):
    assert (hmm / filename).read_text().strip() == value
assert (hmm / 'reference.txt').is_file()
with gzip.open(hmm / 'genes.hmm.gz', 'rt') as f:
    content = f.read()
assert 'PF99999.23.hmm' not in content and 'ModelTC.hmm' in content
plain = json.loads((root / 'plain-data/manifest.json').read_text())
assert f"-E {anvio.K('min-e-value')['default']}" in plain['Plain']['cutoff_groups']
assert not list((root / 'data').rglob('*.log'))
UA_METADATA

INFO "Testing best-hit import with multiple search candidates, citations and log cleanup"
cp "$ua_dir/BASE.db" "$ua_dir/CLI.db"
anvi-run-user-annotation --report-path "$ua_dir/cli-reports" -c "$ua_dir/CLI.db" --annotation-db-dir "$ua_dir/data" \
                         --min-e-value 1e-12 --max-target-seqs 2 --cut-tc "$ua_dir/cutoffs.tsv" \
                         --hmmer-program hmmsearch $thread_controller > "$ua_dir/annotation.log" 2>&1
[ "$(grep -c Eddy "$ua_dir/annotation.log")" -eq 1 ]
[ "$(grep -c Buchfink "$ua_dir/annotation.log")" -eq 1 ]
[ -z "$(find "$ua_tmp" -name '*diamond_blastp.log' -print)" ]
[ ! -d "$ua_dir/data/logs" ]
anvi-export-functions -c "$ua_dir/CLI.db" -o "$ua_dir/functions.tsv"
[ "$(grep -c Multi_DIAMOND "$ua_dir/functions.tsv")" -eq 1 ]
ASSERT_FILE_CONTAINS "$ua_dir/functions.tsv" TF00001.2
cp "$ua_dir/BASE.db" "$ua_dir/SINGLE.db"
anvi-run-user-annotation -c "$ua_dir/SINGLE.db" --annotation-db-dir "$ua_dir/data" --database Multi $thread_controller
anvi-export-functions -c "$ua_dir/SINGLE.db" -o "$ua_dir/single.tsv"
[ "$(grep -c Multi_DIAMOND "$ua_dir/single.tsv")" -eq 1 ]
for targets in 8 0; do
    anvi-run-user-annotation -c "$ua_dir/SINGLE.db" --annotation-db-dir "$ua_dir/data" --database Multi \
                             --force-overwrite --max-target-seqs "$targets" --max-hsps 0 $thread_controller
    anvi-export-functions -c "$ua_dir/SINGLE.db" -o "$ua_dir/targets-${targets}.tsv"
    [ "$(grep -c Multi_DIAMOND "$ua_dir/targets-${targets}.tsv")" -eq 1 ]
done
anvi-run-user-annotation -c "$ua_dir/SINGLE.db" --annotation-db-dir "$ua_dir/data" --database Multi \
                         --force-overwrite --debug $thread_controller > "$ua_dir/debug.log" 2>&1
[ -n "$(find "$ua_tmp" -name '*diamond_blastp.log' -print)" ]

INFO "Testing best-hit selection from multiple real DIAMOND HSPs"
printf 'Domains\t%s\n' "$ua_dir/domains.faa" > "$ua_dir/domains.tsv"
anvi-setup-user-annotation-db --input-tsv "$ua_dir/domains.tsv" --annotation-db-dir "$ua_dir/domains-data" $thread_controller
anvi-run-user-annotation -c "$ua_dir/DOMAINS.db" --annotation-db-dir "$ua_dir/domains-data" $thread_controller
anvi-export-functions -c "$ua_dir/DOMAINS.db" -o "$ua_dir/one-hsp.tsv"
[ "$(grep -c Domains_DIAMOND "$ua_dir/one-hsp.tsv")" -eq 1 ]
anvi-run-user-annotation -c "$ua_dir/DOMAINS.db" --annotation-db-dir "$ua_dir/domains-data" \
                         --force-overwrite --max-hsps 0 $thread_controller
anvi-export-functions -c "$ua_dir/DOMAINS.db" -o "$ua_dir/all-hsps.tsv"
[ "$(grep -c Domains_DIAMOND "$ua_dir/all-hsps.tsv")" -eq 1 ]

INFO "Rejecting malformed source TSVs and database names"
printf '# no sources\n' > "$ua_dir/bad-sources.tsv"
EXPECT_FAIL "a source TSV with no entries" anvi-setup-user-annotation-db --input-tsv "$ua_dir/bad-sources.tsv" --annotation-db-dir "$ua_dir/invalid-data"
for name in 'Bad,Name' 'Bad Name' 'Bad/Name' 9Name Bad.Name Bad-Name; do
    printf '%s\t%s\n' "$name" "$ua_dir/SwissProt.faa" > "$ua_dir/bad-sources.tsv"
    EXPECT_FAIL "an invalid database name" anvi-setup-user-annotation-db --input-tsv "$ua_dir/bad-sources.tsv" --annotation-db-dir "$ua_dir/invalid-data"
done
for content in OnlyName "Missing	/this/input/does/not/exist" \
               "Duplicate	$ua_dir/SwissProt.faa\nDuplicate	$ua_dir/SwissProt.faa" \
               "Models	$ua_dir/models.hmm.gz		extra"; do
    printf '%b\n' "$content" > "$ua_dir/bad-sources.tsv"
    EXPECT_FAIL "an invalid TSV row or repeated database" anvi-setup-user-annotation-db --input-tsv "$ua_dir/bad-sources.tsv" --annotation-db-dir "$ua_dir/invalid-data"
done
python - "$ua_dir" <<'UA_BAD_SOURCES'
import sys
from pathlib import Path

root = Path(sys.argv[1])
files = ['nucleotide.faa', 'nucleotide.fna', 'nucleotide.faa.gz', 'invalid.faa', 'invalid.fa', 'duplicate.faa',
         'fasta.hmm', 'empty.hmm', 'duplicate.hmm', 'no-name.hmm', 'truncated.hmm', 'hmm.faa']
rows = [f'Bad{i}\t{root / filename}\n' for i, filename in enumerate(files)]
rows += [f'BadCompanion\t{root / "models.hmm.gz"}\t{root / "nucleotide.faa"}\n',
         f'UnexpectedCompanion\t{root / "SwissProt.faa"}\t{root / "SwissProt.faa"}\n',
         f'Valid\t{root / "SwissProt.faa"}\n']
(root / 'bad-sources.tsv').write_text(''.join(rows))
(root / 'header-names.tsv').write_bytes((f'# comments\r\nname\t{root / "SwissProt.faa"}\r\ndb_name\t{root / "SwissProt.faa"}\r\ndatabase\t{root / "SwissProt.faa"}\r\n').encode())
UA_BAD_SOURCES
anvi-setup-user-annotation-db --input-tsv "$ua_dir/bad-sources.tsv" --hmm-cutoff auto --annotation-db-dir "$ua_dir/invalid-data" \
                             $thread_controller > "$ua_dir/partial-setup.log" 2>&1
ASSERT_FILE_CONTAINS "$ua_dir/partial-setup.log" '14 database(s) failed'
anvi-setup-user-annotation-db --input-tsv "$ua_dir/header-names.tsv" --annotation-db-dir "$ua_dir/invalid-data" $thread_controller
python - "$ua_dir/invalid-data/manifest.json" <<'UA_PARTIAL'
import json
import sys

with open(sys.argv[1]) as f:
    assert set(json.load(f)) == {'Valid', 'name', 'db_name', 'database'}
UA_PARTIAL

INFO "Rejecting invalid run options before modifying stored annotations"
ua_snapshot "$ua_dir/CLI.db" > "$ua_dir/before.json"
for value in 0 -1 nan inf; do
    EXPECT_FAIL "an invalid E-value" anvi-run-user-annotation -c "$ua_dir/CLI.db" --annotation-db-dir "$ua_dir/data" --min-e-value "$value"
done
for flag in --num-threads --max-target-seqs --max-hsps --qcov; do
    EXPECT_FAIL "an invalid numeric option" anvi-run-user-annotation -c "$ua_dir/CLI.db" --annotation-db-dir "$ua_dir/data" "$flag" -1
done
EXPECT_FAIL "a zero thread count" anvi-setup-user-annotation-db --input-tsv "$ua_dir/cli-sources.tsv" --hmm-cutoff auto --hmm-cutoff-overrides "$ua_dir/models-policy.tsv" --annotation-db-dir "$ua_dir/data" --num-threads 0
EXPECT_FAIL "a nonfinite setup threshold" anvi-setup-user-annotation-db --input-tsv "$ua_dir/cli-sources.tsv" --hmm-cutoff auto --hmm-cutoff-overrides "$ua_dir/models-policy.tsv" --annotation-db-dir "$ua_dir/data" --min-e-value nan
EXPECT_FAIL "identity above 100 percent" anvi-run-user-annotation -c "$ua_dir/CLI.db" --annotation-db-dir "$ua_dir/data" --min-pident 101
for selection in Missing ' , '; do
    EXPECT_FAIL "an invalid database selection" anvi-run-user-annotation -c "$ua_dir/CLI.db" --annotation-db-dir "$ua_dir/data" --database "$selection"
done
EXPECT_FAIL "a companion flag without companions" anvi-run-user-annotation -c "$ua_dir/CLI.db" --annotation-db-dir "$ua_dir/data" --database Multi --skip-companion
EXPECT_FAIL "HMMER options for a protein database" anvi-run-user-annotation -c "$ua_dir/CLI.db" --annotation-db-dir "$ua_dir/data" --database Multi --hmmer-program hmmsearch
EXPECT_FAIL "DIAMOND options with HMM-only selection" anvi-run-user-annotation -c "$ua_dir/CLI.db" --annotation-db-dir "$ua_dir/data" --database Models --skip-companion --max-target-seqs 2
EXPECT_FAIL "an unsupported HMMER program" anvi-run-user-annotation -c "$ua_dir/CLI.db" --annotation-db-dir "$ua_dir/data" --hmmer-program invalid
EXPECT_FAIL "obsolete output directory syntax" anvi-setup-user-annotation-db --input-tsv "$ua_dir/cli-sources.tsv" --hmm-cutoff auto --hmm-cutoff-overrides "$ua_dir/models-policy.tsv" --output-dir "$ua_dir/obsolete"
EXPECT_FAIL "obsolete E-value syntax" anvi-run-user-annotation -c "$ua_dir/CLI.db" --annotation-db-dir "$ua_dir/data" --evalue 1e-10
EXPECT_FAIL "a missing contigs database" anvi-run-user-annotation -c "$ua_dir/missing.db" --annotation-db-dir "$ua_dir/data"
EXPECT_FAIL "a missing annotation directory" anvi-run-user-annotation -c "$ua_dir/CLI.db" --annotation-db-dir "$ua_dir/missing"

INFO "Rejecting malformed trusted cutoffs and reporting the original row numbers"
for content in '' 'Model\t25' 'Models\tModelTC.hmm: 25' 'Models\tModelTC.hmm\tnan' \
               'Models\tModelTC.hmm\tinf' 'Models\tModelTC.hmm\tbad' \
               'Models\tModelTC.hmm\t1\nModels\tModelTC.hmm\t2'; do
    printf '%b\n' "$content" > "$ua_dir/bad-cutoffs.tsv"
    EXPECT_FAIL "malformed or duplicate trusted cutoffs" anvi-run-user-annotation -c "$ua_dir/CLI.db" --annotation-db-dir "$ua_dir/data" --cut-tc "$ua_dir/bad-cutoffs.tsv"
done
printf '# comment\nModels\tModelTC.hmm\t25\nbad row\n' > "$ua_dir/bad-cutoffs.tsv"
EXPECT_FAIL "a malformed cutoff at row 3" anvi-run-user-annotation -c "$ua_dir/CLI.db" --annotation-db-dir "$ua_dir/data" --cut-tc "$ua_dir/bad-cutoffs.tsv" > "$ua_dir/bad-cutoffs.log" 2>&1
ASSERT_FILE_CONTAINS "$ua_dir/bad-cutoffs.log" 'row 3'
cp "$ua_dir/data/manifest.json" "$ua_dir/manifest.json"
for content in '{' '[]' '{"Models": null}' '{"Models": {"type": "hmm"}}'; do
    printf '%s\n' "$content" > "$ua_dir/data/manifest.json"
    EXPECT_FAIL "a malformed manifest" anvi-run-user-annotation -c "$ua_dir/CLI.db" --annotation-db-dir "$ua_dir/data"
done
mv "$ua_dir/data/manifest.json" "$ua_dir/bad-manifest.json"
EXPECT_FAIL "a missing manifest" anvi-run-user-annotation -c "$ua_dir/CLI.db" --annotation-db-dir "$ua_dir/data"
cp "$ua_dir/manifest.json" "$ua_dir/data/manifest.json"
ua_snapshot "$ua_dir/CLI.db" > "$ua_dir/after.json"
cmp "$ua_dir/before.json" "$ua_dir/after.json"

INFO "Preserving existing annotations after missing files or corrupt DIAMOND databases and mappings"
mv "$ua_dir/data/diamond/Multi.dmnd" "$ua_dir/Multi.dmnd"
EXPECT_FAIL "a missing DIAMOND database during overwrite" anvi-run-user-annotation -c "$ua_dir/CLI.db" --annotation-db-dir "$ua_dir/data" --database Multi --force-overwrite
ua_snapshot "$ua_dir/CLI.db" > "$ua_dir/after.json"
cmp "$ua_dir/before.json" "$ua_dir/after.json"
printf 'invalid DIAMOND database\n' > "$ua_dir/data/diamond/Multi.dmnd"
EXPECT_FAIL "a failing DIAMOND search" anvi-run-user-annotation --report-path "$ua_dir/failed-diamond-reports" -c "$ua_dir/CLI.db" --annotation-db-dir "$ua_dir/data" --database Multi --force-overwrite > "$ua_dir/failed-diamond.log" 2>&1
ASSERT_FILE_CONTAINS "$ua_dir/failed-diamond.log" 'Annotation work directory retained'
ua_snapshot "$ua_dir/CLI.db" > "$ua_dir/after.json"
cmp "$ua_dir/before.json" "$ua_dir/after.json"
mv "$ua_dir/Multi.dmnd" "$ua_dir/data/diamond/Multi.dmnd"
cp "$ua_dir/data/diamond/Multi_id_mapping.json" "$ua_dir/mapping.json"
for content in '{' '[]'; do
    printf '%s\n' "$content" > "$ua_dir/data/diamond/Multi_id_mapping.json"
    EXPECT_FAIL "an invalid ID mapping" anvi-run-user-annotation -c "$ua_dir/CLI.db" --annotation-db-dir "$ua_dir/data" --database Multi --force-overwrite
    ua_snapshot "$ua_dir/CLI.db" > "$ua_dir/after.json"
    cmp "$ua_dir/before.json" "$ua_dir/after.json"
done
cp "$ua_dir/mapping.json" "$ua_dir/data/diamond/Multi_id_mapping.json"

# This temporary executable is an input fixture for a misbehaving external tool, not a test runner.
INFO "Rejecting malformed external output without losing previous annotations"
mkdir -p "$ua_dir/diamond-fixture"
cat > "$ua_dir/diamond-fixture/diamond" <<'UA_DIAMOND_FIXTURE'
#!/bin/bash
if [ "$1" != blastp ]; then exec "$UA_REAL_DIAMOND" "$@"; fi
while [ "$#" -gt 0 ]; do
    if [ "$1" = -o ]; then cp "$UA_REPORTED_OUTPUT" "$2"; exit 0; fi
    shift
done
exit 1
UA_DIAMOND_FIXTURE
chmod +x "$ua_dir/diamond-fixture/diamond"
ua_snapshot "$ua_dir/hmmsearch.db" > "$ua_dir/ids-before.json"
for reported in "$ua_dir"/bad-output-*.tsv; do
    EXPECT_FAIL "malformed DIAMOND output" env PATH="$ua_dir/diamond-fixture:$PATH" \
        UA_REAL_DIAMOND="$ua_real_diamond" UA_REPORTED_OUTPUT="$reported" \
        anvi-run-user-annotation -c "$ua_dir/hmmsearch.db" --annotation-db-dir "$ua_dir/moved" --database SwissProt --force-overwrite
    ua_snapshot "$ua_dir/hmmsearch.db" > "$ua_dir/ids-after.json"
    cmp "$ua_dir/ids-before.json" "$ua_dir/ids-after.json"
done

INFO "Preserving annotations when a later HMM cutoff group fails"
cp -R "$ua_dir/data" "$ua_dir/interrupted-data"
python - "$ua_dir/interrupted-data/hmm/Models/genes.hmm.gz" <<'UA_INTERRUPT'
import gzip
import sys

with gzip.open(sys.argv[1], 'rt') as f:
    content = f.read()
models = content.split('//\n')
for i, model in enumerate(models):
    if 'ModelGA.hmm' in model:
        models[i] = '\n'.join('LENG  0' if line.startswith('LENG') else line for line in model.split('\n'))
with gzip.open(sys.argv[1], 'wt') as f:
    f.write('//\n'.join(models))
UA_INTERRUPT
EXPECT_FAIL "a failed second HMM cutoff group" anvi-run-user-annotation --report-path "$ua_dir/interrupted-reports" -c "$ua_dir/CLI.db" --annotation-db-dir "$ua_dir/interrupted-data" \
    --database Models --skip-companion --force-overwrite > "$ua_dir/interrupted.log" 2>&1
ASSERT_FILE_CONTAINS "$ua_dir/interrupted.log" "Running cutoff group '--cut_tc'"
ASSERT_FILE_CONTAINS "$ua_dir/interrupted.log" "Running cutoff group '--cut_ga'"
ua_snapshot "$ua_dir/CLI.db" > "$ua_dir/after.json"
cmp "$ua_dir/before.json" "$ua_dir/after.json"
ASSERT_FILE_CONTAINS "$ua_dir/interrupted.log" 'Annotation work directory retained'

INFO "Applying runtime thresholds only to HMM fallback models"
anvi-run-user-annotation --report-path "$ua_dir/strict-reports" -c "$ua_dir/CLI.db" --annotation-db-dir "$ua_dir/data" --database Models \
                         --skip-companion --force-overwrite --min-e-value 1e-300 $thread_controller
anvi-export-functions -c "$ua_dir/CLI.db" -o "$ua_dir/strict.tsv"
for model in ModelTC.hmm ModelGA.hmm ModelNC.hmm; do ASSERT_FILE_CONTAINS "$ua_dir/strict.tsv" "$model"; done
if grep -q ModelFallback.hmm "$ua_dir/strict.tsv"; then exit 1; fi
cmp "$ua_dir/manifest.json" "$ua_dir/data/manifest.json"

INFO "Registering empty sources after successful searches with no hits"
python - "$ua_dir/no-hits.tsv" <<'UA_NO_HITS'
import sys
from pathlib import Path

Path(sys.argv[1]).write_text(''.join(f'Models\tModel{kind}.hmm\t1000000\n' for kind in ('TC', 'GA', 'NC', 'Fallback')))
UA_NO_HITS
anvi-run-user-annotation --report-path "$ua_dir/no-hits-reports" -c "$ua_dir/CLI.db" --annotation-db-dir "$ua_dir/data" --database Models \
                         --skip-companion --force-overwrite --cut-tc "$ua_dir/no-hits.tsv" $thread_controller
anvi-run-user-annotation --report-path "$ua_dir/no-hits-diamond-reports" -c "$ua_dir/CLI.db" --annotation-db-dir "$ua_dir/data" --database Multi \
                         --force-overwrite --min-e-value 1e-300 $thread_controller
python - "$ua_dir/CLI.db" <<'UA_EMPTY'
import sys

import anvio.dbops as dbops
import anvio.tables as t
import anvio.terminal as terminal

database = dbops.ContigsDatabase(sys.argv[1], run=terminal.Run(verbose=False))
try:
    hits = database.db.get_table_as_dict(t.gene_function_calls_table_name)
    assert {'Models_HMM', 'Models_DIAMOND', 'Multi_DIAMOND'} <= set(database.meta['gene_function_sources'])
    assert {hit['source'] for hit in hits.values()} == {'Models_DIAMOND'}
    assert not any(source.startswith('uatmp') for source in database.meta['gene_function_sources'])
finally:
    database.disconnect()
UA_EMPTY

INFO "Testing database-scoped trusted-cutoff warnings and optional domain cutoffs"
python - "$ua_dir/data/manifest.json" "$ua_dir/warning-cutoffs.tsv" <<'UA_WARNINGS'
import json
import sys
from pathlib import Path

path = Path(sys.argv[1])
manifest = json.loads(path.read_text())
manifest['Unselected'] = manifest['Models']
path.write_text(json.dumps(manifest))
Path(sys.argv[2]).write_text('database\tmodel\tseq_tc\tdom_tc\nModels\tModelTC.hmm\t0.004\t0.003\nModels\tModelGA.hmm\t2\nModels\tMisspelledModel\t1\nMissingA\tUnknownA\t1\nMissingB\tUnknownB\t1\nUnselected\tUnselectedModel\t1\n')
UA_WARNINGS
anvi-run-user-annotation --report-path "$ua_dir/warning-reports" -c "$ua_dir/CLI.db" --annotation-db-dir "$ua_dir/data" --database Models --skip-companion \
                         --force-overwrite --cut-tc "$ua_dir/warning-cutoffs.tsv" $thread_controller > "$ua_dir/warnings.log" 2>&1
[ "$(grep -c 'Unknown database names in --cut-tc:' "$ua_dir/warnings.log")" -eq 1 ]
[ "$(grep -c 'were not found among the models' "$ua_dir/warnings.log")" -eq 1 ]
ASSERT_FILE_CONTAINS "$ua_dir/warnings.log" 'MissingA, MissingB'
ASSERT_FILE_CONTAINS "$ua_dir/warnings.log" MisspelledModel
if grep -q UnselectedModel "$ua_dir/warnings.log"; then exit 1; fi
cp "$ua_dir/manifest.json" "$ua_dir/data/manifest.json"

INFO "Reading legacy database types and paths after moving annotation directories"
for prefix in old-output /old/location; do
    python - "$ua_dir/manifest.json" "$ua_dir/data/manifest.json" "$prefix" <<'UA_LEGACY'
import json
import sys
from pathlib import Path

manifest = json.loads(Path(sys.argv[1]).read_text())
manifest['Multi']['type'] = 'diamond'
for entry in list(manifest.values()) + [manifest['Models']['companion_fasta']]:
    entry.pop('path_format', None)
    for key in ('hmm_dir', 'dmnd_path', 'dmnd_base', 'id_mapping_path'):
        if key in entry:
            entry[key] = str(Path(sys.argv[3]) / entry[key])
manifest['Models']['companion_diamond'] = manifest['Models'].pop('companion_fasta')
Path(sys.argv[2]).write_text(json.dumps(manifest))
UA_LEGACY
    anvi-run-user-annotation -c "$ua_dir/CLI.db" --annotation-db-dir "$ua_dir/data" --force-overwrite $thread_controller
    anvi-export-functions -c "$ua_dir/CLI.db" -o "$ua_dir/legacy-paths.tsv"
    for source in Models_HMM Models_DIAMOND Multi_DIAMOND; do ASSERT_FILE_CONTAINS "$ua_dir/legacy-paths.tsv" "$source"; done
done
cp "$ua_dir/manifest.json" "$ua_dir/data/manifest.json"

INFO "Listing databases, skipping registered entries and rejecting conflicting management flags"
anvi-setup-user-annotation-db --annotation-db-dir "$ua_dir/data" --list > "$ua_dir/list.log" 2>&1
for name in Models Multi; do ASSERT_FILE_CONTAINS "$ua_dir/list.log" "$name"; done
anvi-setup-user-annotation-db --annotation-db-dir "$ua_dir/data" --input-tsv "$ua_dir/cli-sources.tsv" --hmm-cutoff auto --hmm-cutoff-overrides "$ua_dir/models-policy.tsv" $thread_controller
cmp "$ua_dir/manifest.json" "$ua_dir/data/manifest.json"
ua_snapshot "$ua_dir/CLI.db" > "$ua_dir/before.json"
anvi-run-user-annotation --report-path "$ua_dir/skipped-reports" -c "$ua_dir/CLI.db" --annotation-db-dir "$ua_dir/data" $thread_controller
ua_snapshot "$ua_dir/CLI.db" > "$ua_dir/after.json"
cmp "$ua_dir/before.json" "$ua_dir/after.json"
EXPECT_FAIL "list combined with remove" anvi-setup-user-annotation-db --annotation-db-dir "$ua_dir/data" --list --remove Models
EXPECT_FAIL "an empty removal name" anvi-setup-user-annotation-db --annotation-db-dir "$ua_dir/data" --remove ''
EXPECT_FAIL "an unknown removal name" anvi-setup-user-annotation-db --annotation-db-dir "$ua_dir/data" --remove Missing
EXPECT_FAIL "list combined with setup" anvi-setup-user-annotation-db --annotation-db-dir "$ua_dir/data" --list --input-tsv "$ua_dir/cli-sources.tsv" --hmm-cutoff auto --hmm-cutoff-overrides "$ua_dir/models-policy.tsv"
EXPECT_FAIL "remove combined with reset" anvi-setup-user-annotation-db --annotation-db-dir "$ua_dir/data" --remove Models --reset
cmp "$ua_dir/manifest.json" "$ua_dir/data/manifest.json"

INFO "Removing companion databases and mappings without changing other entries"
cp -R "$ua_dir/data" "$ua_dir/removable"
anvi-setup-user-annotation-db --annotation-db-dir "$ua_dir/removable" --remove Models
[ ! -d "$ua_dir/removable/hmm/Models" ]
[ ! -f "$ua_dir/removable/diamond/Models.dmnd" ]
[ ! -f "$ua_dir/removable/diamond/Models_id_mapping.json" ]
[ -f "$ua_dir/removable/diamond/Multi.dmnd" ]
anvi-setup-user-annotation-db --annotation-db-dir "$ua_dir/removable" --remove Multi
[ -z "$(find "$ua_dir/removable/diamond" -type f -print)" ]
python - "$ua_dir/removable/manifest.json" <<'UA_REMOVED'
import json
import sys

with open(sys.argv[1]) as f:
    assert json.load(f) == {}
UA_REMOVED
anvi-setup-user-annotation-db --annotation-db-dir "$ua_dir/removable" --list

INFO "Protecting input files from reset and external paths from removal"
cp -R "$ua_dir/data" "$ua_dir/guarded"
cp "$ua_dir/models.hmm.gz" "$ua_dir/guarded/input.hmm.gz"
cp "$ua_dir/SwissProt.faa" "$ua_dir/guarded/input.faa"
cp "$ua_dir/cli-sources.tsv" "$ua_dir/guarded/sources.tsv"
printf 'Nested\t%s\n' "$ua_dir/guarded/input.hmm.gz" > "$ua_dir/nested-model.tsv"
printf 'Nested\t%s\t%s\n' "$ua_dir/models.hmm.gz" "$ua_dir/guarded/input.faa" > "$ua_dir/nested-companion.tsv"
for source in "$ua_dir/guarded/sources.tsv" "$ua_dir/nested-model.tsv" "$ua_dir/nested-companion.tsv"; do
    EXPECT_FAIL "reset would delete an input" anvi-setup-user-annotation-db --annotation-db-dir "$ua_dir/guarded" --input-tsv "$source" --reset
    cmp "$ua_dir/manifest.json" "$ua_dir/guarded/manifest.json"
    [ -f "$ua_dir/guarded/input.hmm.gz" ]
    [ -f "$ua_dir/guarded/input.faa" ]
    [ -f "$ua_dir/guarded/sources.tsv" ]
done
printf 'preserve this file\n' > "$ua_dir/outside.dmnd"
ln -s "$ua_dir/outside.dmnd" "$ua_dir/guarded/outside.dmnd"
for external in "$ua_dir/outside.dmnd" "$ua_dir/guarded/outside.dmnd"; do
    python - "$ua_dir/manifest.json" "$ua_dir/guarded/manifest.json" "$external" <<'UA_EXTERNAL'
import json
import sys
from pathlib import Path

manifest = json.loads(Path(sys.argv[1]).read_text())
manifest['External'] = {'type': 'fasta', 'path_format': 'absolute', 'dmnd_path': sys.argv[3]}
Path(sys.argv[2]).write_text(json.dumps(manifest))
UA_EXTERNAL
    cp "$ua_dir/guarded/manifest.json" "$ua_dir/unsafe-manifest.json"
    EXPECT_FAIL "a manifest path outside the annotation directory" anvi-setup-user-annotation-db --annotation-db-dir "$ua_dir/guarded" --remove External
    cmp "$ua_dir/unsafe-manifest.json" "$ua_dir/guarded/manifest.json"
    ASSERT_FILE_CONTAINS "$ua_dir/outside.dmnd" 'preserve this file'
done
anvi-setup-user-annotation-db --annotation-db-dir "$ua_dir/guarded" --input-tsv "$ua_dir/cli-sources.tsv" --hmm-cutoff auto --hmm-cutoff-overrides "$ua_dir/models-policy.tsv" --reset $thread_controller
[ ! -f "$ua_dir/guarded/input.hmm.gz" ]
[ ! -f "$ua_dir/guarded/input.faa" ]
[ ! -f "$ua_dir/guarded/sources.tsv" ]
[ ! -L "$ua_dir/guarded/outside.dmnd" ]
[ -f "$ua_dir/outside.dmnd" ]
python - "$ua_dir/guarded/manifest.json" <<'UA_RESET'
import json
import sys

with open(sys.argv[1]) as f:
    assert set(json.load(f)) == {'Models', 'Multi'}
UA_RESET

INFO "Ensuring setup programming errors propagate and restore the caller's logger"
python - "$ua_dir" <<'UA_PROGRAMMING_ERROR'
import argparse
import sys
from pathlib import Path
from unittest import mock

import anvio.terminal as terminal
from anvio.user_annotation import UserAnnotationDBSetup

root = Path(sys.argv[1])
(root / 'broken-setup.tsv').write_text(f'Broken\t{root / "SwissProt.faa"}\n')
run, progress = terminal.Run(verbose=False), terminal.Progress(verbose=False)
original_log = str(root / 'caller.log')
run.log_file_path = original_log
setup = UserAnnotationDBSetup(argparse.Namespace(input_tsv=str(root / 'broken-setup.tsv'),
                                                 annotation_db_dir=str(root / 'broken-setup'), num_threads=1),
                             run=run, progress=progress)
with mock.patch('anvio.user_annotation.Diamond.makedb', side_effect=KeyError('Simulated programming error')):
    try:
        setup.process()
    except KeyError:
        pass
    else:
        raise AssertionError('Setup hid a programming error')
assert run.log_file_path == original_log and progress.pid is None
UA_PROGRAMMING_ERROR

INFO "Validating automatic cutoff folders without changing annotations or existing files"
ua_snapshot "$ua_dir/CLI.db" > "$ua_dir/before-report.json"
EXPECT_FAIL "an empty report path" anvi-run-user-annotation -c "$ua_dir/CLI.db" --annotation-db-dir "$ua_dir/data" --report-path ''
for report in "$ua_dir/CLI.db" "$ua_dir/data/manifest.json" "$ua_dir/cutoffs.tsv"; do
    cp "$report" "$ua_dir/protected-report-input"
    EXPECT_FAIL "an existing file as a cutoff folder" anvi-run-user-annotation -c "$ua_dir/CLI.db" --annotation-db-dir "$ua_dir/data" --database Models --skip-companion --force-overwrite --report-path "$report"
    cmp "$report" "$ua_dir/protected-report-input"
done
EXPECT_FAIL "a cutoff folder under a regular file" anvi-run-user-annotation -c "$ua_dir/CLI.db" --annotation-db-dir "$ua_dir/data" --database Models --report-path "$ua_dir/CLI.db/child"
python - "$ua_dir/manifest.json" "$ua_dir/data/manifest.json" <<'UA_BAD_GROUP'
import json
import sys
from pathlib import Path

manifest = json.loads(Path(sys.argv[1]).read_text())
manifest['Models']['cutoff_groups']['--cut_ga'] = []
Path(sys.argv[2]).write_text(json.dumps(manifest))
UA_BAD_GROUP
EXPECT_FAIL "an empty mixed cutoff group" anvi-run-user-annotation -c "$ua_dir/CLI.db" --annotation-db-dir "$ua_dir/data" --database Models --skip-companion --force-overwrite --report-path "$ua_dir/invalid-group-reports" > "$ua_dir/invalid-group.log" 2>&1
ASSERT_FILE_CONTAINS "$ua_dir/invalid-group.log" 'Invalid or empty cutoff group'
cp "$ua_dir/manifest.json" "$ua_dir/data/manifest.json"
ua_snapshot "$ua_dir/CLI.db" > "$ua_dir/after-report.json"
cmp "$ua_dir/before-report.json" "$ua_dir/after-report.json"
python - "$ua_dir" <<'UA_REPORTS'
import re
import sys
from pathlib import Path

import anvio
import anvio.utils as utils

root = Path(sys.argv[1])
for folder in ('strict-reports', 'no-hits-reports', 'interrupted-reports', 'warning-reports', 'skipped-reports', 'cli-reports'):
    files = list((root / folder).glob('run_*/hmm-cutoffs.tsv'))
    assert len(files) == 1, (folder, files)
    rows = list(utils.get_TAB_delimited_file_as_dictionary(str(files[0]), indexing_field=-1).values())
    assert rows, folder
    if folder == 'strict-reports':
        fallback = next(row for row in rows if row['model'] == 'ModelFallback.hmm')
        assert fallback['origin'] == 'runtime_fallback' and float(fallback['e_value']) == 1e-300, fallback
        assert all(row['origin'] == 'embedded' for row in rows if row['model'] != 'ModelFallback.hmm'), rows
    elif folder == 'no-hits-reports':
        assert len(rows) == 4 and all(row['status'] == 'completed' and row['origin'] == 'custom' and float(row['sequence_bitscore']) == 1000000 for row in rows), rows
    elif folder == 'interrupted-reports':
        assert len(rows) == 4 and all(row['status'] == 'failed' for row in rows), rows
        log = (root / 'interrupted.log').read_text()
        retained = Path(re.search(r'Annotation work directory retained[^\n]*:\s*(\S+)', log)[1])
        assert (retained / 'Models_HMM/group_0_cut_tc/genes.hmm.gz').is_file(), retained
        assert (retained / 'Models_HMM/group_1_cut_ga/genes.hmm.gz').is_file(), retained
    elif folder == 'warning-reports':
        inherited = next(row for row in rows if row['model'] == 'ModelGA.hmm')
        assert inherited['origin'] == 'custom' and float(inherited['sequence_bitscore']) == float(inherited['domain_bitscore']) == 2, inherited
    elif folder == 'skipped-reports':
        assert len(rows) == 1 and rows[0]['status'] == 'skipped_existing', rows
        assert all(not rows[0][column] for column in ('model', 'accession', 'program', 'cutoff', 'sequence_bitscore', 'domain_bitscore', 'e_value', 'origin')), rows
    else:
        fallback = next(row for row in rows if row['model'] == 'ModelFallback.hmm')
        assert fallback['origin'] == 'runtime_fallback' and float(fallback['e_value']) == 1e-12, fallback

for folder, expected_status, e_value in (('cli-reports', 'completed', 1e-12),
                                          ('no-hits-diamond-reports', 'completed', 1e-300),
                                          ('failed-diamond-reports', 'failed', anvio.K('min-e-value')['default']),
                                          ('skipped-reports', 'skipped_existing', None)):
    files = list((root / folder).glob('run_*/diamond-cutoffs.tsv'))
    assert len(files) == 1, (folder, files)
    rows = list(utils.get_TAB_delimited_file_as_dictionary(str(files[0]), indexing_field=-1).values())
    assert rows and all(row['status'] == expected_status for row in rows), rows
    if expected_status == 'skipped_existing':
        assert all(not row['e_value'] and not row['program'] for row in rows), rows
    else:
        assert all(float(row['e_value']) == e_value and row['program'] == 'diamond blastp' for row in rows), rows
        if folder == 'cli-reports':
            assert all(row['e_value_origin'] == 'runtime' and int(row['max_target_seqs']) == 2 for row in rows), rows
UA_REPORTS

INFO "Preserving reports across repeated FASTA-only runs in a custom folder"
cp "$ua_dir/BASE.db" "$ua_dir/REPORT-FASTA.db"
mkdir -p "$ua_dir/custom cutoff folder"
printf 'keep this file\n' > "$ua_dir/custom cutoff folder/existing.txt"
anvi-run-user-annotation -c "$ua_dir/REPORT-FASTA.db" --annotation-db-dir "$ua_dir/data" --database Multi \
                         --report-path "$ua_dir/custom cutoff folder" --min-e-value 1e-12 --min-pident 90 --qcov 60 \
                         --max-target-seqs 2 --max-hsps 0 --diamond-sensitivity sensitive $thread_controller
anvi-run-user-annotation -c "$ua_dir/REPORT-FASTA.db" --annotation-db-dir "$ua_dir/data" --database Multi \
                         --report-path "$ua_dir/custom cutoff folder" $thread_controller
python - "$ua_dir/custom cutoff folder" <<'UA_DIAMOND_REPORT'
import sys
from pathlib import Path

import anvio.utils as utils

folder = Path(sys.argv[1])
assert (folder / 'existing.txt').read_text() == 'keep this file\n'
reports = list(folder.glob('run_*/diamond-cutoffs.tsv'))
assert len(reports) == 2 and not list(folder.glob('run_*/hmm-cutoffs.tsv')), reports
rows = [next(iter(utils.get_TAB_delimited_file_as_dictionary(str(path), indexing_field=-1).values())) for path in reports]
completed = next(row for row in rows if row['status'] == 'completed')
assert completed['source'] == 'Multi_DIAMOND' and float(completed['e_value']) == 1e-12, completed
assert completed['e_value_origin'] == 'runtime' and float(completed['min_pident']) == 90 and float(completed['qcov']) == 60, completed
assert int(completed['max_target_seqs']) == 2 and int(completed['max_hsps']) == 0 and completed['sensitivity'] == 'sensitive', completed
skipped = next(row for row in rows if row['status'] == 'skipped_existing')
assert all(not skipped[column] for column in ('program', 'e_value', 'e_value_origin', 'min_pident', 'qcov', 'max_target_seqs', 'max_hsps', 'sensitivity')), skipped
UA_DIAMOND_REPORT

INFO "Checking a single shared export and workspace with real HMMER/DIAMOND searches"
for mode in normal debug; do
    ua_debug_flag=""
    if [ "$mode" == debug ]; then ua_debug_flag="--debug"; fi
    python - "$ua_dir" "$mode" $ua_debug_flag <<'UA_WORKSPACE'
import shutil
import sys
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

import anvio
import anvio.dbops as dbops
import anvio.filesnpaths as filesnpaths
import anvio.terminal as terminal
from anvio.user_annotation import UserAnnotationRunner

root, mode = Path(sys.argv[1]), sys.argv[2]
contigs_db = root / f'WORKSPACE-{mode}.db'
shutil.copyfile(root / 'BASE.db', contigs_db)
args = SimpleNamespace(contigs_db=str(contigs_db), annotation_db_dir=str(root / 'data'),
                       report_path=str(root / f'workspace-{mode}-reports'), cut_tc=str(root / 'cutoffs.tsv'),
                       num_threads=1 if anvio.DEBUG else 2, hmmer_program='hmmscan' if anvio.DEBUG else 'hmmsearch')
runner = UserAnnotationRunner(args, run=terminal.Run(verbose=False), progress=terminal.Progress(verbose=False))
exports = []
original_export = dbops.ContigsSuperclass.get_sequences_for_gene_callers_ids


def export_sequences(instance, *args, **kwargs):
    exports.append(kwargs['output_file_path'])
    return original_export(instance, *args, **kwargs)


with mock.patch.object(dbops.ContigsSuperclass, 'get_sequences_for_gene_callers_ids', new=export_sequences), \
     mock.patch.object(filesnpaths, 'get_temp_directory_path', wraps=filesnpaths.get_temp_directory_path) as directories, \
     mock.patch('anvio.user_annotation.shutil.rmtree', wraps=shutil.rmtree) as cleanup:
    runner.process()
assert len(exports) == 1 and directories.call_count == 1, (exports, directories.call_count)
assert cleanup.call_count == (0 if anvio.DEBUG else 1), cleanup.call_args_list
workspace = Path(runner.work_dir)
assert Path(exports[0]) == workspace / 'query/proteins.faa'
assert {path.name for path in Path(runner.cutoff_run_dir).iterdir()} == {'hmm-cutoffs.tsv', 'diamond-cutoffs.tsv'}
if anvio.DEBUG:
    assert {path.name for path in workspace.iterdir()} == {'query', 'Models_HMM', 'Models_DIAMOND', 'Multi_DIAMOND'}
    assert {path.name for path in (workspace / 'query').iterdir()} == {'proteins.faa'}
    groups = list((workspace / 'Models_HMM').glob('group_*'))
    assert len(groups) == 4, groups
    for group in groups:
        assert (group / 'genes.hmm.gz').is_file() and list(group.rglob('*_log')), group
        assert (group / 'search/target_0/hmm.table').is_file(), group
    for name in ('Models', 'Multi'):
        assert (workspace / f'{name}_DIAMOND/{name}_diamond_blastp.log').is_file(), name
else:
    assert not workspace.exists(), workspace
previous_reports = {path.name: path.read_bytes() for path in Path(runner.cutoff_run_dir).iterdir()}
previous_run_dir = Path(runner.cutoff_run_dir)
runner.process()
assert Path(runner.cutoff_run_dir) != previous_run_dir
assert runner.aa_sequences_path is None
assert {path.name: path.read_bytes() for path in previous_run_dir.iterdir()} == previous_reports
assert all(row['status'] == 'skipped_existing' for rows in runner.cutoff_report_rows.values() for row in rows.values())
UA_WORKSPACE
done

INFO "Preparing both FASTA engines and testing portable BLASTP databases"
cat "$ua_dir/sources.tsv" > "$ua_dir/blast-sources.tsv"
printf 'Multi\t%s/multi.faa\nDomains\t%s/domains.faa\n' "$ua_dir" "$ua_dir" >> "$ua_dir/blast-sources.tsv"
anvi-setup-user-annotation-db --input-tsv "$ua_dir/blast-sources.tsv" --hmm-cutoff auto --hmm-cutoff-overrides "$ua_dir/models-policy.tsv" --annotation-db-dir "$ua_dir/both-prepared" --fasta-program both $thread_controller
mv "$ua_dir/both-prepared" "$ua_dir/both-moved"
cp "$ua_dir/BASE.db" "$ua_dir/BLAST.db"
anvi-run-user-annotation -c "$ua_dir/BLAST.db" --annotation-db-dir "$ua_dir/both-moved" --fasta-program blastp \
                         --max-target-seqs 0 --min-pident 99 --qcov 90 --max-hsps 0 $thread_controller
# Default DIAMOND annotations coexist with BLASTP annotations under a separate source name.
anvi-run-user-annotation -c "$ua_dir/BLAST.db" --annotation-db-dir "$ua_dir/both-moved" --database Multi $thread_controller
python - "$ua_dir" <<'UA_BLAST_IDENTIFIERS'
import json
import sys
from pathlib import Path

import anvio.dbops as dbops
import anvio.tables as t
import anvio.terminal as terminal
import anvio.utils as utils

root = Path(sys.argv[1])
manifest = json.loads((root / 'both-moved/manifest.json').read_text())
assert manifest['Models']['companion_fasta']['blast_db_files']
for entry in list(manifest.values()) + [manifest['Models']['companion_fasta']]:
    if entry['type'] == 'fasta':
        assert entry['dmnd_path'] and entry['blast_db_prefix'], entry
        assert all(not Path(path).is_absolute() for path in entry['blast_db_files']), entry
        assert all((root / 'both-moved' / path).is_file() for path in entry['blast_db_files']), entry
database = dbops.ContigsDatabase(str(root / 'BLAST.db'), run=terminal.Run(verbose=False))
try:
    hits = list(database.db.get_table_as_dict(t.gene_function_calls_table_name).values())
    for name, metadata in utils.get_TAB_delimited_file_as_dictionary(str(root / 'identifiers.tsv')).items():
        rows = [row for row in hits if row['source'] == f'{name}_BLASTP']
        assert len(rows) == 1 and rows[0]['accession'] == metadata['accession'], rows
        assert rows[0]['function'] == f'Description of {name}', rows
    assert len([row for row in hits if row['source'] == 'Multi_BLASTP']) == 1, hits
    assert len([row for row in hits if row['source'] == 'Multi_DIAMOND']) == 1, hits
    assert {'Models_HMM', 'Models_BLASTP'} <= set(database.meta['gene_function_sources'])
    assert database.db.get_row_counts_from_table(t.hmm_hits_table_name) == 0
finally:
    database.disconnect()
reports = list((root / 'BLAST.db.cutoffs').glob('run_*/blastp-cutoffs.tsv'))
assert len(reports) == 1, reports
rows = list(utils.get_TAB_delimited_file_as_dictionary(str(reports[0]), indexing_field=-1).values())
assert len(rows) == 12 and all(row['status'] == 'completed' and row['program'] == 'blastp' for row in rows), rows
assert all(row['max_target_seqs'] == row['max_hsps'] == '0' and float(row['min_pident']) == 99 and float(row['qcov']) == 90 for row in rows)
assert not (reports[0].parent / 'diamond-cutoffs.tsv').exists()
assert (reports[0].parent / 'hmm-cutoffs.tsv').is_file()
UA_BLAST_IDENTIFIERS

INFO "Checking BLASTP target and HSP limits, identity and query coverage"
for targets in 1 6 0; do
    anvi-run-user-annotation -c "$ua_dir/BLAST.db" --annotation-db-dir "$ua_dir/both-moved" --database Multi --fasta-program blastp \
                             --max-target-seqs "$targets" --force-overwrite $thread_controller
    anvi-export-functions -c "$ua_dir/BLAST.db" -o "$ua_dir/blast-targets-${targets}.tsv"
    expected=1
    [ "$(grep -c Multi_BLASTP "$ua_dir/blast-targets-${targets}.tsv")" -eq "$expected" ]
done
cp "$ua_dir/DOMAINS.db" "$ua_dir/BLAST-DOMAINS.db"
for hsps in 1 0; do
    anvi-run-user-annotation -c "$ua_dir/BLAST-DOMAINS.db" --annotation-db-dir "$ua_dir/both-moved" --database Domains \
                             --fasta-program blastp --max-hsps "$hsps" --force-overwrite $thread_controller
    anvi-export-functions -c "$ua_dir/BLAST-DOMAINS.db" -o "$ua_dir/blast-hsps-${hsps}.tsv"
done
[ "$(grep -c Domains_BLASTP "$ua_dir/blast-hsps-1.tsv")" -eq 1 ]
[ "$(grep -c Domains_BLASTP "$ua_dir/blast-hsps-0.tsv")" -eq 1 ]
anvi-run-user-annotation -c "$ua_dir/BLAST-DOMAINS.db" --annotation-db-dir "$ua_dir/both-moved" --database Domains \
                         --fasta-program blastp --qcov 90 --force-overwrite $thread_controller
python - "$ua_dir/BLAST-DOMAINS.db" <<'UA_BLAST_NO_HITS'
import sys

import anvio.dbops as dbops
import anvio.tables as t

database = dbops.ContigsDatabase(sys.argv[1])
try:
    assert 'Domains_BLASTP' in database.meta['gene_function_sources']
    hits = database.db.get_table_as_dict(t.gene_function_calls_table_name)
    assert not any(hit['source'] == 'Domains_BLASTP' for hit in hits.values()), hits
finally:
    database.disconnect()
UA_BLAST_NO_HITS

INFO "Rejecting unavailable FASTA engines and meaningless flags before annotation"
ua_before=$(ua_snapshot "$ua_dir/BLAST.db")
EXPECT_FAIL "BLASTP with a DIAMOND-only index" anvi-run-user-annotation -c "$ua_dir/BLAST.db" --annotation-db-dir "$ua_dir/moved" --database SwissProt --fasta-program blastp --force-overwrite
EXPECT_FAIL "DIAMOND sensitivity with BLASTP" anvi-run-user-annotation -c "$ua_dir/BLAST.db" --annotation-db-dir "$ua_dir/both-moved" --fasta-program blastp --diamond-sensitivity sensitive
EXPECT_FAIL "FASTA engine with an HMM-only selection" anvi-run-user-annotation -c "$ua_dir/BLAST.db" --annotation-db-dir "$ua_dir/both-moved" --database Models --skip-companion --fasta-program blastp
EXPECT_FAIL "both engines at annotation time" anvi-run-user-annotation -c "$ua_dir/BLAST.db" --annotation-db-dir "$ua_dir/both-moved" --fasta-program both
EXPECT_FAIL "FASTA setup option during listing" anvi-setup-user-annotation-db --annotation-db-dir "$ua_dir/both-moved" --list --fasta-program both
EXPECT_FAIL "FASTA engine for HMM-only setup" anvi-setup-user-annotation-db --input-tsv "$ua_dir/precedence.tsv" --annotation-db-dir "$ua_dir/unneeded-blast" --fasta-program blastp
[ ! -e "$ua_dir/unneeded-blast" ]
[ "$ua_before" = "$(ua_snapshot "$ua_dir/BLAST.db")" ]

INFO "Preserving BLASTP annotations after index, mapping, search and output failures"
mv "$ua_dir/both-moved/blast/Multi/database.pin" "$ua_dir/Multi.pin"
EXPECT_FAIL "a missing BLAST index during overwrite" anvi-run-user-annotation -c "$ua_dir/BLAST.db" --annotation-db-dir "$ua_dir/both-moved" --database Multi --fasta-program blastp --force-overwrite
mv "$ua_dir/Multi.pin" "$ua_dir/both-moved/blast/Multi/database.pin"
cp "$ua_dir/both-moved/blast/Multi/id_mapping.json" "$ua_dir/blast-mapping.json"
for mapping in missing corrupt empty; do
    case "$mapping" in
        missing) rm "$ua_dir/both-moved/blast/Multi/id_mapping.json" ;;
        corrupt) printf 'not JSON\n' > "$ua_dir/both-moved/blast/Multi/id_mapping.json" ;;
        empty) printf '{}\n' > "$ua_dir/both-moved/blast/Multi/id_mapping.json" ;;
    esac
    EXPECT_FAIL "invalid BLASTP ID mapping" anvi-run-user-annotation -c "$ua_dir/BLAST.db" --annotation-db-dir "$ua_dir/both-moved" --database Multi --fasta-program blastp --force-overwrite
    cp "$ua_dir/blast-mapping.json" "$ua_dir/both-moved/blast/Multi/id_mapping.json"
done
mkdir -p "$ua_dir/blast-fixture"
cat > "$ua_dir/blast-fixture/blastp" <<'UA_BLAST_FIXTURE'
#!/bin/bash
if [ "$UA_BLAST_FAILURE" = yes ]; then echo "Intentional BLASTP failure" >&2; exit 9; fi
while [ "$#" -gt 0 ]; do
    if [ "$1" = -out ]; then output="$2"; shift; fi
    shift
done
cp "$UA_BLAST_OUTPUT" "$output"
UA_BLAST_FIXTURE
chmod +x "$ua_dir/blast-fixture/blastp"
EXPECT_FAIL "a failed BLASTP search" env PATH="$ua_dir/blast-fixture:$PATH" UA_BLAST_FAILURE=yes \
    anvi-run-user-annotation -c "$ua_dir/BLAST.db" --annotation-db-dir "$ua_dir/both-moved" --database Multi --fasta-program blastp --force-overwrite \
    --report-path "$ua_dir/blast-failure-reports" > "$ua_dir/blast-failure.log" 2>&1
for row in malformed unknown invalid; do
    case "$row" in
        malformed) printf 'invalid output\n' > "$ua_dir/blast-output.tsv" ;;
        unknown) printf '1\tunknown\t100\t60\t0\t0\t1\t60\t1\t60\t1e-20\t100\t60\t60\n' > "$ua_dir/blast-output.tsv" ;;
        invalid) printf '1\tanvioua_00000000\t100\t60\t0\t0\t1\t60\t1\t60\t1e-20\t100\t60\t61\n' > "$ua_dir/blast-output.tsv" ;;
    esac
    EXPECT_FAIL "malformed or unmapped BLASTP output" env PATH="$ua_dir/blast-fixture:$PATH" UA_BLAST_OUTPUT="$ua_dir/blast-output.tsv" \
        anvi-run-user-annotation -c "$ua_dir/BLAST.db" --annotation-db-dir "$ua_dir/both-moved" --database Multi --fasta-program blastp --force-overwrite
done
[ "$ua_before" = "$(ua_snapshot "$ua_dir/BLAST.db")" ]
# Identity is tested using exact counts rather than rounded percent-identity output.
printf '1\tanvioua_00000000\t98.333\t60\t1\t0\t1\t60\t1\t60\t1e-20\t100\t60\t59\n' > "$ua_dir/blast-output.tsv"
cp "$ua_dir/BASE.db" "$ua_dir/BLAST-IDENTITY.db"
for identity in 98 99; do
    env PATH="$ua_dir/blast-fixture:$PATH" UA_BLAST_OUTPUT="$ua_dir/blast-output.tsv" \
        anvi-run-user-annotation -c "$ua_dir/BLAST-IDENTITY.db" --annotation-db-dir "$ua_dir/both-moved" --database Multi \
        --fasta-program blastp --min-pident "$identity" --force-overwrite $thread_controller
    anvi-export-functions -c "$ua_dir/BLAST-IDENTITY.db" -o "$ua_dir/blast-identity-${identity}.tsv"
done
[ "$(grep -c Multi_BLASTP "$ua_dir/blast-identity-98.tsv")" -eq 1 ]
[ "$(grep -c Multi_BLASTP "$ua_dir/blast-identity-99.tsv")" -eq 0 ]

INFO "Checking BLASTP-only setup and annotation without calling DIAMOND"
cat > "$ua_dir/blast-fixture/diamond" <<'UA_NO_DIAMOND'
#!/bin/bash
echo 'DIAMOND must not be called for BLASTP-only work' >&2
exit 99
UA_NO_DIAMOND
chmod +x "$ua_dir/blast-fixture/diamond"
env PATH="$ua_dir/blast-fixture:$PATH" anvi-setup-user-annotation-db --input-tsv "$ua_dir/cli-sources.tsv" --hmm-cutoff auto --hmm-cutoff-overrides "$ua_dir/models-policy.tsv" \
    --annotation-db-dir "$ua_dir/blast-only" --fasta-program blastp $thread_controller
# Use the real BLASTP binary; leave only the failing DIAMOND fixture on PATH.
mv "$ua_dir/blast-fixture/blastp" "$ua_dir/blast-fixture/blastp.saved"
cp "$ua_dir/BASE.db" "$ua_dir/BLAST-ONLY.db"
env PATH="$ua_dir/blast-fixture:$PATH" anvi-run-user-annotation -c "$ua_dir/BLAST-ONLY.db" --annotation-db-dir "$ua_dir/blast-only" \
    --fasta-program blastp $thread_controller
[ ! -d "$ua_dir/blast-only/diamond" ]
EXPECT_FAIL "DIAMOND with BLASTP-only data" anvi-run-user-annotation -c "$ua_dir/BLAST-ONLY.db" --annotation-db-dir "$ua_dir/blast-only" --database Multi
python - "$ua_dir" <<'UA_BLAST_FAILURE_REPORT'
import re
import sys
from pathlib import Path

import anvio.utils as utils

root = Path(sys.argv[1])
report = next((root / 'blast-failure-reports').glob('run_*/blastp-cutoffs.tsv'))
rows = list(utils.get_TAB_delimited_file_as_dictionary(str(report), indexing_field=-1).values())
assert len(rows) == 1 and rows[0]['status'] == 'failed', rows
log = (root / 'blast-failure.log').read_text()
match = re.search(r'Annotation work directory retained[^:]*: ([^\r\n]+)', log)
assert match, log
workspace = Path(match.group(1).strip())
assert (workspace / 'query/proteins.faa').is_file()
assert 'Intentional BLASTP failure' in (workspace / 'Multi_BLASTP/Multi_blastp_blastp.log').read_text()
UA_BLAST_FAILURE_REPORT

INFO "Checking one shared query export and cleanup for HMMER/BLASTP"
for mode in normal debug; do
    ua_debug_flag=""
    if [ "$mode" = debug ]; then ua_debug_flag="--debug"; fi
    python - "$ua_dir" "$mode" $ua_debug_flag <<'UA_BLAST_WORKSPACE'
import shutil
import sys
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

import anvio
import anvio.dbops as dbops
import anvio.filesnpaths as filesnpaths
import anvio.terminal as terminal
import anvio.utils as utils
from anvio.user_annotation import UserAnnotationRunner

root, mode = Path(sys.argv[1]), sys.argv[2]
path = root / f'BLAST-WORKSPACE-{mode}.db'
shutil.copyfile(root / 'BASE.db', path)
runner = UserAnnotationRunner(SimpleNamespace(contigs_db=str(path), annotation_db_dir=str(root / 'blast-only'),
                                             fasta_program='blastp', num_threads=1 if anvio.DEBUG else 2),
                              run=terminal.Run(verbose=False), progress=terminal.Progress(verbose=False))
original = dbops.ContigsSuperclass.get_sequences_for_gene_callers_ids
exports = []


def export_sequences(instance, *args, **kwargs):
    exports.append(kwargs['output_file_path'])
    return original(instance, *args, **kwargs)


with mock.patch.object(dbops.ContigsSuperclass, 'get_sequences_for_gene_callers_ids', new=export_sequences), \
     mock.patch.object(filesnpaths, 'get_temp_directory_path', wraps=filesnpaths.get_temp_directory_path) as directories, \
     mock.patch('anvio.user_annotation.shutil.rmtree', wraps=shutil.rmtree) as cleanup:
    runner.process()
assert len(exports) == directories.call_count == 1
assert cleanup.call_count == (0 if anvio.DEBUG else 1)
workspace = Path(runner.work_dir)
if anvio.DEBUG:
    assert {p.name for p in workspace.iterdir()} == {'query', 'Models_HMM', 'Models_BLASTP', 'Multi_BLASTP'}
    assert (workspace / 'Models_BLASTP/Models_blastp_blastp.log').is_file()
else:
    assert not workspace.exists()
previous_reports = {p.name: p.read_bytes() for p in Path(runner.cutoff_run_dir).iterdir()}
previous_dir = Path(runner.cutoff_run_dir)
runner.process()
assert runner.aa_sequences_path is None
assert {p.name: p.read_bytes() for p in previous_dir.iterdir()} == previous_reports
report = next(Path(runner.cutoff_run_dir).glob('blastp-cutoffs.tsv'))
rows = utils.get_TAB_delimited_file_as_dictionary(str(report), indexing_field=-1).values()
assert all(row['status'] == 'skipped_existing' and not row['program'] and not row['e_value'] for row in rows)
UA_BLAST_WORKSPACE
done

INFO "Removing all BLAST indices and mappings, including HMM companions"
anvi-setup-user-annotation-db --annotation-db-dir "$ua_dir/both-moved" --remove Models
[ ! -e "$ua_dir/both-moved/hmm/Models" ]
[ ! -e "$ua_dir/both-moved/blast/Models" ]
[ ! -e "$ua_dir/both-moved/diamond/Models.dmnd" ]
anvi-setup-user-annotation-db --annotation-db-dir "$ua_dir/both-moved" --remove Multi
[ ! -e "$ua_dir/both-moved/blast/Multi" ]
[ ! -e "$ua_dir/both-moved/diamond/Multi_id_mapping.json" ]
[ -e "$ua_dir/both-moved/blast/SwissProt/database.pin" ]

INFO "Checking native best-hit helper compatibility, optional fields and filters"
python - "$ua_dir" <<'UA_NATIVE_HELPER'
import sys
from pathlib import Path

import anvio.utils as utils

root = Path(sys.argv[1])
path = root / 'helper.tsv'
# The last equal-E-value row wins, preserving the existing helper's tie behaviour.
rows = [('1', 'sp|FIRST.1|REF', '100', '1e-10'), ('1', 'sp|BEST.2|REF', '100', '1e-30'),
        ('1', 'sp|LAST.3|REF', '80', '1e-30'), ('2', 'sp|SECOND.1|REF', '100', '1e-20')]
path.write_text(''.join(f'{query}\t{target}\t{identity}\t60\t0\t0\t1\t60\t1\t60\t{evalue}\t100\n' for query, target, identity, evalue in rows))
assert utils.get_BLAST_tabular_output_as_dict(str(path)) == {'1': {'hit': 'sp|LAST.3|REF', 'evalue': 1e-30}, '2': {'hit': 'sp|SECOND.1|REF', 'evalue': 1e-20}}
assert utils.get_BLAST_tabular_output_as_dict(str(path), target_id_parser_func=lambda identifier: identifier.split('|')[1], query_id_parser_func=int) == {1: {'hit': 'LAST.3', 'evalue': 1e-30}, 2: {'hit': 'SECOND.1', 'evalue': 1e-20}}
hits = utils.get_BLAST_tabular_output_as_dict(str(path), additional_fields={'pident': (2, float)}, hit_filter_func=lambda query, hit: hit['pident'] >= 90)
assert hits['1'] == {'hit': 'sp|BEST.2|REF', 'evalue': 1e-30, 'pident': 100}, hits
# Selecting more search candidates still produces at most one annotation per gene/source.
assert len(hits) == 2
UA_NATIVE_HELPER

INFO "Preserving saved legacy HMM groups when new setups default to GA"
cp -R "$ua_dir/data" "$ua_dir/legacy-policy-data"
python - "$ua_dir/legacy-policy-data/manifest.json" <<'UA_LEGACY_POLICY'
import json
import sys
from pathlib import Path

path = Path(sys.argv[1])
manifest = json.loads(path.read_text())
manifest['Models'].pop('cutoff_policy')
manifest['Models'].pop('model_cutoff_overrides')
path.write_text(json.dumps(manifest))
UA_LEGACY_POLICY
cp "$ua_dir/legacy-policy-data/manifest.json" "$ua_dir/legacy-policy-manifest.json"
cp "$ua_dir/BASE.db" "$ua_dir/LEGACY-POLICY.db"
anvi-run-user-annotation -c "$ua_dir/LEGACY-POLICY.db" --annotation-db-dir "$ua_dir/legacy-policy-data" --database Models --skip-companion $thread_controller
cmp "$ua_dir/legacy-policy-data/manifest.json" "$ua_dir/legacy-policy-manifest.json"
python - "$ua_dir/LEGACY-POLICY.db.cutoffs" <<'UA_LEGACY_REPORT'
import sys
from pathlib import Path

import anvio.utils as utils

rows = utils.get_TAB_delimited_file_as_dictionary(str(next(Path(sys.argv[1]).glob('run_*/hmm-cutoffs.tsv'))), indexing_field=-1).values()
assert next(row for row in rows if row['model'] == 'ModelTC.hmm')['cutoff'] == '--cut_tc'
UA_LEGACY_REPORT

INFO "Filtering BLASTP candidates before the native helper selects the best hit"
mv "$ua_dir/blast-fixture/blastp.saved" "$ua_dir/blast-fixture/blastp"
# The strongest alignment fails identity; the next eligible alignment must be retained.
printf '1\tanvioua_00000000\t80\t60\t12\t0\t1\t60\t1\t60\t1e-40\t200\t60\t48\n1\tanvioua_00000001\t100\t60\t0\t0\t1\t60\t1\t60\t1e-20\t100\t60\t60\n' > "$ua_dir/blast-output.tsv"
cp "$ua_dir/BASE.db" "$ua_dir/ELIGIBLE.db"
env PATH="$ua_dir/blast-fixture:$PATH" UA_BLAST_OUTPUT="$ua_dir/blast-output.tsv" anvi-run-user-annotation \
    -c "$ua_dir/ELIGIBLE.db" --annotation-db-dir "$ua_dir/blast-only" --database Multi --fasta-program blastp \
    --max-target-seqs 2 --min-pident 90 $thread_controller
anvi-export-functions -c "$ua_dir/ELIGIBLE.db" -o "$ua_dir/eligible.tsv"
[ "$(grep -c Multi_BLASTP "$ua_dir/eligible.tsv")" -eq 1 ]
ASSERT_FILE_CONTAINS "$ua_dir/eligible.tsv" P00002
mv "$ua_dir/blast-fixture/blastp" "$ua_dir/blast-fixture/blastp.saved"

INFO "Custom annotation component tests passed"
)
# End custom annotation component tests.

INFO "Reformat the contigs FASTA"
anvi-script-reformat-fasta $files/contigs.fa -o $output_dir/contigs.fa \
                                             -l 0 \
                                             --simplify-names \
                                             --prefix test_prefix \
                                             --report $output_dir/contigs-reformat-report.txt \
                                             --no-progress
SHOW_FILE $output_dir/contigs-reformat-report.txt

# we first generate an empty contigs database using contigs.fa (keep in mind that 'contigs.fa'
# is the original file all samples were mapped to). here we use split size of 1000 (the default split
# size is much better for most projects. the small split size used here is simply for testing purposes)
INFO "Generating a new contigs database with external gene calls"
anvi-gen-contigs-database -f $files/contigs.fa \
                          -o $output_dir/CONTIGS.db \
                          -L 1000 \
                          --external-gene-calls $files/example_external_gene_calls.txt \
                          --project-name 'Contigs DB with external gene calls' \
                          --no-progress \
                          $thread_controller
rm -rf $output_dir/CONTIGS.db

INFO "Generating a new contigs database with the default gene caller"
anvi-gen-contigs-database -f $files/contigs.fa \
                          -o $output_dir/CONTIGS.db \
                          -L 1000 \
                          --project-name "Contigs DB for anvi'o self-tests" \
                          --no-progress \
                          $thread_controller

INFO "Displaying the info for the contigs databse"
anvi-db-info $output_dir/CONTIGS.db

INFO "Searching for palindromes in a DNA sequence"
anvi-search-palindromes --dna-sequence TGTGAGTAGCTGCGGCGTCCGCGACCGGCGGGCGGCATGCATTGACGACACGCTCCGGGCCGCTCAGGCCAAGTCTTTACGGTCTTACAACGCATGCCGCCCACCGGTCGCTCGTAGGTGCGGAAAAGTTATTTGAGATAA \
                        --min-distance 0 \
                        --max-num-mismatches 2 \
                        --no-progress \
                        $thread_controller

INFO "Searching for palindromes in a FASTA file"
anvi-search-palindromes -f $output_dir/contigs.fa \
                        --max-num-mismatches 2 \
                        --min-palindrome-length 20 \
                        --blast-word-size 10 \
                        --output-file $output_dir/PALINDROMES-IN-FASTA.txt \
                        --no-progress \
                        $thread_controller
SHOW_FILE $output_dir/PALINDROMES-IN-FASTA.txt

INFO "Searching for palindromes in a contigs database"
anvi-search-palindromes -c $output_dir/CONTIGS.db \
                        --max-num-mismatches 2 \
                        --min-palindrome-length 20 \
                        --blast-word-size 10 \
                        --output-file $output_dir/PALINDROMES-IN-CONTIGS-DB.txt \
                        --no-progress \
                        $thread_controller
SHOW_FILE $output_dir/PALINDROMES-IN-CONTIGS-DB.txt


INFO "Initializing raw BAM files"
# init raw bam files.
for f in 01 02 03
do
    anvi-init-bam $files/SAMPLE-$f-RAW.bam \
                  --output-file $output_dir/SAMPLE-$f.bam \
                  --no-progress
    echo
done

# the raw BAM files lack MD and NM tags, which anvi'o needs to determine the percent identity of reads
# (for read identity histograms and `--min-percent-identity`), so we add them here. an untagged copy of
# SAMPLE-01 is kept aside to test profiling without them. the reference is copied, since samtools calmd
# writes an index file next to it
INFO "Adding MD and NM tags to the BAM files"
IDENTITY_DIR=$output_dir/READ-IDENTITY-TESTS
mkdir -p $IDENTITY_DIR
cp $files/contigs.fa $IDENTITY_DIR/reference.fa
cp $output_dir/SAMPLE-01.bam $IDENTITY_DIR/SAMPLE-01-NO-TAGS.bam
cp $output_dir/SAMPLE-01.bam.bai $IDENTITY_DIR/SAMPLE-01-NO-TAGS.bam.bai
python - "$output_dir" "$IDENTITY_DIR/reference.fa" << 'ADD_MD_TAGS'
import os, sys, pysam

output_dir, reference_path = sys.argv[1], sys.argv[2]

for sample in ["SAMPLE-01", "SAMPLE-02", "SAMPLE-03"]:
    bam_path = os.path.join(output_dir, sample + ".bam")
    tagged_bam_path = bam_path + ".tagged"
    pysam.calmd("-b", bam_path, reference_path, save_stdout=tagged_bam_path)
    os.replace(tagged_bam_path, bam_path)
    pysam.index(bam_path)
ADD_MD_TAGS


INFO "Rapid profiling of BAM files with anvi-profile blitz in gene mode"
anvi-profile-blitz $output_dir/*bam \
                   -c $output_dir/CONTIGS.db \
                   --gene-mode \
                   -o $output_dir/PROFILE-BLITZ-GENES.txt \
                   --no-progress

INFO "Rapid profiling of BAM files with anvi-profile blitz in contig mode"
anvi-profile-blitz $output_dir/*bam \
                   -c $output_dir/CONTIGS.db \
                   --gene-mode \
                   -o $output_dir/PROFILE-BLITZ-CONTIGS.txt \
                   --no-progress
SHOW_FILE $output_dir/PROFILE-BLITZ-CONTIGS.txt

INFO "Setting a new self value in the self table of the contigs databse"
anvi-db-info $output_dir/CONTIGS.db \
             --self-key 'a_new_test_key' \
             --self-value "a new test value" \
             --just-do-it \
             --no-progress

INFO "Exporting gene calls from the contigs database"
anvi-export-gene-calls -c $output_dir/CONTIGS.db \
                       --gene-caller pyrodigal-gv \
                       -o $output_dir/exported_gene_calls.txt \
                       --no-progress

INFO "Exporting contig sequences from the contigs database"
anvi-export-contigs -c $output_dir/CONTIGS.db \
                    -o $output_dir/exported_contig_sequences.fa \
                    --no-progress

INFO "Exporting contig sequences from the contigs database in 'splits mode'"
anvi-export-contigs -c $output_dir/CONTIGS.db \
                    -o $output_dir/exported_split_sequences.fa \
                    --splits-mode \
                    --no-progress

INFO "Searching for sequence motifs in the contigs database"
anvi-search-sequence-motifs -c $output_dir/CONTIGS.db \
                            --motifs ATCG,TAAAT \
                            --output-file $output_dir/sequence-motifs-in-contigs.txt \
                            --no-progress
SHOW_FILE $output_dir/sequence-motifs-in-contigs.txt

INFO "Populating taxonomy for splits table in the database using 'centrifuge' parser"
anvi-import-taxonomy-for-genes -c $output_dir/CONTIGS.db \
                               -p centrifuge \
                               -i $files/example_files_for_centrifuge_taxonomy/centrifuge_report.tsv $files/example_files_for_centrifuge_taxonomy/centrifuge_hits.tsv \
                               --no-progress

INFO "Trying to remove HMM sources from the contigs database (when there are none in it)"
anvi-delete-hmms -c $output_dir/CONTIGS.db \
                 --just-do-it \
                 --no-progress

INFO "Populating HMM hits tables in the latest contigs database using default HMM profiles"
anvi-run-hmms -c $output_dir/CONTIGS.db \
              $thread_controller \
              --no-progress

INFO "Populating HMM hits tables in the latest contigs database using a mock HMM collection from an external directory"
anvi-run-hmms -c $output_dir/CONTIGS.db \
              -H $files/external_hmm_profile \
              --no-progress \
              $thread_controller

INFO "Generating an ad hoc HMM source from two PFAM accessions (A STEP THAT REQUIRES INTERNET CONNECTION AND RESPONSE FROM XFAM.ORG)"
anvi-script-pfam-accessions-to-hmms-directory --pfam-accessions-list PF00705 PF00706 \
                                              -o $output_dir/ADHOC_HMMs \
                                              --no-progress

INFO "Running the HMMs in the ad hoc user directory"
anvi-run-hmms -c $output_dir/CONTIGS.db \
              -H $output_dir/ADHOC_HMMs \
              --no-progress \
              $thread_controller

INFO "Generating an HMM source from a user HMM file"
cp $files/example_HMM_file/PF01029.hmm $output_dir/
anvi-script-hmm-to-hmm-directory --hmm-list $output_dir/PF01029.hmm \
                                 --hmm-source "Pfam" \
                                 -o $output_dir/PF01029

INFO "Running an HMM source generated from a user HMM file"
anvi-run-hmms -c $output_dir/CONTIGS.db \
              -H $output_dir/PF01029

INFO "Rerunning HMMs for a specific installed profile"
anvi-run-hmms -c $output_dir/CONTIGS.db \
              -I Ribosomal_RNA_16S \
              --just-do-it \
              --no-progress \
              $thread_controller

INFO "Rerunning HMMs with hmmsearch"
anvi-run-hmms -c $output_dir/CONTIGS.db \
              -I Bacteria_71 \
              --hmmer-program hmmsearch \
              --hmmer-output-dir $output_dir \
              --domain-hits-table \
              --just-do-it \
              --no-progress \
              $thread_controller

INFO "Filtering hmm_hits using query coverage"
anvi-script-filter-hmm-hits-table -c $output_dir/CONTIGS.db \
                                  --domain-hits-table $output_dir/hmm.domtable \
                                  --hmm-source Bacteria_71 \
                                  --min-model-coverage 0.9 \
                                  --no-progress \
                                  --filter-out-partial-gene-calls

INFO "Filtering hmm_hits using target coverage"
anvi-script-filter-hmm-hits-table -c $output_dir/CONTIGS.db \
                                  --domain-hits-table $output_dir/hmm.domtable \
                                  --hmm-source Bacteria_71 \
                                  --min-gene-coverage 0.5 \
                                  --no-progress \
                                  --filter-out-partial-gene-calls

INFO "Listing all available HMM sources in the contigs database"
anvi-delete-hmms -c $output_dir/CONTIGS.db \
                 --list \
                 --no-progress

INFO "Removing HMM hits for Rinke_et_al from the contigs database"
anvi-delete-hmms -c $output_dir/CONTIGS.db \
                 --hmm-source Rinke_et_al \
                 --no-progress

INFO "Export genomic locus using HMM - anchor"
anvi-export-locus -c $output_dir/CONTIGS.db \
                  -o $output_dir \
                  -O exported_locus_from_hmm_anchor \
                  -n 22,22 \
                  -s RNA_pol_Rpb6 \
                  --use-hmm \
                  --hmm-sources Bacteria_71 \
                  --no-progress

INFO "Export genomic locus using HMM - flank (multiple, only 1 expected hit)"
anvi-export-locus -c $output_dir/CONTIGS.db \
                  -o $output_dir \
                  -O exported_locus_from_hmm_flank \
                  -n 22,22 \
                  -s RNA_pol_Rpb6,fake_gene \
                  --use-hmm \
                  --hmm-sources Bacteria_71 \
                  --no-progress

INFO "Recovering completeness esimates for the contigs db"
anvi-compute-completeness -c $output_dir/CONTIGS.db

INFO "Importing gene function calls using 'interproscan' parser"
anvi-import-functions -c $output_dir/CONTIGS.db \
                      -i $files/example_interpro_output.tsv \
                      -p interproscan \
                      --no-progress

INFO "Listing all available function call sources in the contigs database"
anvi-export-functions -c $output_dir/CONTIGS.db \
                      --list-annotation-sources \
                      --no-progress

INFO "Deleting gene functions that do not exist along with those that do"
anvi-delete-functions -c $output_dir/CONTIGS.db \
                      --annotation-sources PRINTS,XXX,PIRSF,YYY \
                      --no-progress

INFO "Importing gene function calls INCREMENTALLY using a TAB-delimited default input matrix"
anvi-import-functions -c $output_dir/CONTIGS.db \
                      -i $files/example_gene_functions_input_matrix.txt \
                      --no-progress

INFO "REPLACING gene function calls using a TAB-delimited default input matrix"
anvi-import-functions -c $output_dir/CONTIGS.db \
                      -i $files/example_gene_functions_input_matrix.txt \
                      --drop-previous-annotations \
                      --no-progress

INFO "Export all functional annotations"
anvi-export-functions -c $output_dir/CONTIGS.db \
                      -o $output_dir/exported_functions_from_all_sources.txt \
                      --no-progress
SHOW_FILE $output_dir/exported_functions_from_all_sources.txt

INFO "Export genomic locus using functional annotation search"
anvi-export-locus -c $output_dir/CONTIGS.db \
                  -O exported_locus_from_functions \
                  -o $output_dir \
                  -n 22,22 \
                  -s NusB \
                  --force-overwrite \
                  --no-progress

INFO "Export genomic locus using functional annotation search (multiple; 2 expected)"
anvi-export-locus -c $output_dir/CONTIGS.db \
                  -O exported_locus_from_functions \
                  -o $output_dir \
                  -n 22,22 \
                  -s NusB,'Glutamine amidotransferase class-I' \
                  --force-overwrite \
                  --no-progress

INFO "Export genomic locus using functional annotation search in flank-mode"
anvi-export-locus -c $output_dir/CONTIGS.db \
                  -O exported_locus_from_functions \
                  -o $output_dir \
                  --flank-mode  \
                  -s NusB,rpoz \
                  --force-overwrite \
                  --no-progress

INFO "Export only Pfam annotations"
anvi-export-functions -c $output_dir/CONTIGS.db \
                      -o $output_dir/exported_functions_from_source_Pfam.txt \
                      --annotation-sources Pfam \
                      --no-progress

INFO "Export all functional annotations in matrix format"
anvi-export-functions -c $output_dir/CONTIGS.db \
                      -o $output_dir/exported_functions_matrix_format.txt \
                      --matrix-format \
                      --no-progress
SHOW_FILE $output_dir/exported_functions_matrix_format.txt

INFO "Contigs DB is ready; here are the tables in it:"
sqlite3 $output_dir/CONTIGS.db '.tables'

INFO "Generating a 'blank profile' with the newly generated contigs database"
anvi-profile -c $output_dir/CONTIGS.db \
             -o $output_dir/BLANK-PROFILE \
             -S BLANK \
             --blank-profile \
             --no-progress \
             $thread_controller

INFO "Adding a default collection to the blank profile"
anvi-script-add-default-collection -c $output_dir/CONTIGS.db \
                                   -p $output_dir/BLANK-PROFILE/PROFILE.db \
                                   --no-progress

INFO "Importing a collection into the blank profile"
anvi-import-collection -c $output_dir/CONTIGS.db \
                       -p $output_dir/BLANK-PROFILE/PROFILE.db \
                       -C collection_blank $files/collection_for_blank_profile.txt \
                       --no-progress

INFO "Summarizing the collection stored in the blank profile"
anvi-summarize -c $output_dir/CONTIGS.db \
               -p $output_dir/BLANK-PROFILE/PROFILE.db \
               -C collection_blank \
               -o $output_dir/BLANK-SUMMARY \
               --no-progress

# for each sample, run the profiling using the same split size used for the contigs database.
# profiling generates individual directiorues uner $output_dir directory for each sample.
for f in 01 02 03
do
    INFO "Profiling sample SAMPLE-$f"
    anvi-profile -i $output_dir/SAMPLE-$f.bam \
                 -o $output_dir/SAMPLE-$f \
                 -c $output_dir/CONTIGS.db \
                 --profile-SCVs \
                 --no-progress \
                 $thread_controller

    INFO "Importing short-read-level taxonomy for SAMPLE-$f"
    anvi-import-taxonomy-for-layers -p $output_dir/SAMPLE-$f/PROFILE.db \
                                    -i $files/example_files_for_kraken_hll_taxonomy/SAMPLE-$f.mpa \
                                    --parser krakenuniq \
                                    --no-progress

    INFO "Importing a collection"
    anvi-import-collection -c $output_dir/CONTIGS.db \
                           -p $output_dir/SAMPLE-$f/PROFILE.db \
                           -C CONCOCT \
                           $files/concoct_mini_test.txt \
                           --no-progress
done

INFO "Checking read identity histograms of the single profiles"
for f in 01 02 03
do
    anvi-db-info $output_dir/SAMPLE-$f/AUXILIARY-DATA.db > $output_dir/SAMPLE-$f/AUXILIARY-DATA-INFO.txt 2>&1
    cat $output_dir/SAMPLE-$f/AUXILIARY-DATA-INFO.txt
    ASSERT_FILE_CONTAINS $output_dir/SAMPLE-$f/AUXILIARY-DATA-INFO.txt "identity_histograms_stored .*: 1"
done

# the extra profiles below are stored in $IDENTITY_DIR, so they are not included in the merging steps
# that use all profiles in $output_dir
INFO "Profiling SAMPLE-01 with --min-percent-identity (which requires MD or NM tags)"
anvi-profile -i $output_dir/SAMPLE-01.bam \
             -o $IDENTITY_DIR/SAMPLE-01-MIN-PCT-ID \
             -c $output_dir/CONTIGS.db \
             --min-percent-identity 99 \
             --no-progress \
             $thread_controller
anvi-db-info $IDENTITY_DIR/SAMPLE-01-MIN-PCT-ID/AUXILIARY-DATA.db > $IDENTITY_DIR/SAMPLE-01-MIN-PCT-ID/AUXILIARY-DATA-INFO.txt 2>&1
cat $IDENTITY_DIR/SAMPLE-01-MIN-PCT-ID/AUXILIARY-DATA-INFO.txt
ASSERT_FILE_CONTAINS $IDENTITY_DIR/SAMPLE-01-MIN-PCT-ID/AUXILIARY-DATA-INFO.txt "identity_histograms_stored .*: 1"

INFO "Profiling a BAM file without MD and NM tags (no read identity histograms)"
anvi-profile -i $IDENTITY_DIR/SAMPLE-01-NO-TAGS.bam \
             -o $IDENTITY_DIR/SAMPLE-01-NO-TAGS \
             -S SAMPLE_01_NO_TAGS \
             -c $output_dir/CONTIGS.db \
             --profile-SCVs \
             --no-progress \
             $thread_controller
anvi-db-info $IDENTITY_DIR/SAMPLE-01-NO-TAGS/AUXILIARY-DATA.db > $IDENTITY_DIR/SAMPLE-01-NO-TAGS/AUXILIARY-DATA-INFO.txt 2>&1
cat $IDENTITY_DIR/SAMPLE-01-NO-TAGS/AUXILIARY-DATA-INFO.txt
ASSERT_FILE_CONTAINS $IDENTITY_DIR/SAMPLE-01-NO-TAGS/AUXILIARY-DATA-INFO.txt "identity_histograms_stored .*: 0"

INFO "Merging profiles with and without read identity histograms (the merged profile has none)"
anvi-merge $IDENTITY_DIR/SAMPLE-01-NO-TAGS/PROFILE.db $output_dir/SAMPLE-02/PROFILE.db \
           -o $IDENTITY_DIR/MIXED-MERGED \
           -c $output_dir/CONTIGS.db \
           --skip-hierarchical-clustering \
           --no-progress
anvi-db-info $IDENTITY_DIR/MIXED-MERGED/AUXILIARY-DATA.db > $IDENTITY_DIR/MIXED-MERGED/AUXILIARY-DATA-INFO.txt 2>&1
cat $IDENTITY_DIR/MIXED-MERGED/AUXILIARY-DATA-INFO.txt
ASSERT_FILE_CONTAINS $IDENTITY_DIR/MIXED-MERGED/AUXILIARY-DATA-INFO.txt "identity_histograms_stored .*: 0"

INFO "Fast summary of the single profile databases"
anvi-summarize-blitz $output_dir/SAMPLE-0*/PROFILE.db \
                     -c $output_dir/CONTIGS.db \
                     -C CONCOCT \
                     -o $output_dir/SUMMARY-BLITZ.txt \
                     --no-progress
SHOW_FILE $output_dir/SUMMARY-BLITZ.txt

# Run anvi-profile on one of the samples using the multi-process routine, just to make sure it does
# not crash. FIXME Ideally, this step would compare the identicalness of
# MULTI-THREAD-SAMPLE-01/PROFILE.db and SAMPLE-01/PROFILE.db
INFO "Profiling sample SAMPLE-01 with --force-multi"
anvi-profile -i $output_dir/SAMPLE-01.bam \
             -o $output_dir/MULTI-THREAD-SAMPLE-01 \
             -c $output_dir/CONTIGS.db \
             --cluster \
             --profile-SCVs \
             --force-multi \
             --no-progress \
             $thread_controller
anvi-db-info $output_dir/MULTI-THREAD-SAMPLE-01/AUXILIARY-DATA.db > $output_dir/MULTI-THREAD-SAMPLE-01/AUXILIARY-DATA-INFO.txt 2>&1
cat $output_dir/MULTI-THREAD-SAMPLE-01/AUXILIARY-DATA-INFO.txt
ASSERT_FILE_CONTAINS $output_dir/MULTI-THREAD-SAMPLE-01/AUXILIARY-DATA-INFO.txt "identity_histograms_stored .*: 1"
rm -rf $output_dir/MULTI-THREAD-SAMPLE-01

# Test the profiler's handling of contigs that have zero coverage in the BAM file.
# The pre-filtering step identifies such contigs via the BAM index and skips them
# during profiling, but stores zero-coverage records so that anvi-merge succeeds
# (since it requires identical split counts across profiles). This test creates
# BAMs with an extra contig in the header that has no mapped reads, profiles them,
# and verifies the merge works.
INFO "Testing zero-coverage contig handling in profiler pre-filtering"
PREFILTER_DIR=$output_dir/PREFILTER-TEST
mkdir -p $PREFILTER_DIR
python - "$PREFILTER_DIR" "$output_dir" << 'PREFILTER_SETUP'
import pysam, os, sys

test_dir = sys.argv[1]
src_dir = sys.argv[2]
phantom_name = "phantom_contig_no_coverage"
phantom_seq = "ATCGATCGATCG" * 134

with open(os.path.join(test_dir, "contigs.fa"), "w") as out:
    with open("sandbox/contigs.fa") as src:
        out.write(src.read())
    out.write(">" + phantom_name + "\n" + phantom_seq + "\n")

for sample in ["SAMPLE-01", "SAMPLE-02"]:
    src_path = os.path.join(src_dir, sample + ".bam")
    dst_path = os.path.join(test_dir, sample + ".bam")
    with pysam.AlignmentFile(src_path, "rb") as src_bam:
        header_dict = src_bam.header.to_dict()
        header_dict["SQ"].append({"SN": phantom_name, "LN": len(phantom_seq)})
        with pysam.AlignmentFile(dst_path, "wb", header=header_dict) as dst_bam:
            for read in src_bam:
                dst_bam.write(read)
    pysam.index(dst_path)
PREFILTER_SETUP
anvi-gen-contigs-database -f $PREFILTER_DIR/contigs.fa \
                          -o $PREFILTER_DIR/CONTIGS.db \
                          -L 1000 \
                          --project-name "Pre-filter test" \
                          --no-progress \
                          $thread_controller
for sample in SAMPLE-01 SAMPLE-02
do
    anvi-profile -i $PREFILTER_DIR/$sample.bam \
                 -o $PREFILTER_DIR/$sample \
                 -c $PREFILTER_DIR/CONTIGS.db \
                 --no-progress \
                 $thread_controller
done
anvi-merge $PREFILTER_DIR/SAMPLE-*/PROFILE.db \
           -o $PREFILTER_DIR/MERGED \
           -c $PREFILTER_DIR/CONTIGS.db \
           --no-progress
anvi-db-info $PREFILTER_DIR/MERGED/AUXILIARY-DATA.db > $PREFILTER_DIR/MERGED/AUXILIARY-DATA-INFO.txt 2>&1
cat $PREFILTER_DIR/MERGED/AUXILIARY-DATA-INFO.txt
ASSERT_FILE_CONTAINS $PREFILTER_DIR/MERGED/AUXILIARY-DATA-INFO.txt "identity_histograms_stored .*: 1"

# Repeat with multi-threading to exercise the shared memory + WorkerContext path
INFO "Testing zero-coverage contig handling with multi-threading"
for sample in SAMPLE-01 SAMPLE-02
do
    anvi-profile -i $PREFILTER_DIR/$sample.bam \
                 -o $PREFILTER_DIR/${sample}-MT \
                 -c $PREFILTER_DIR/CONTIGS.db \
                 --no-progress \
                 --num-threads 2
done
anvi-merge $PREFILTER_DIR/SAMPLE-*-MT/PROFILE.db \
           -o $PREFILTER_DIR/MERGED-MT \
           -c $PREFILTER_DIR/CONTIGS.db \
           --no-progress
anvi-db-info $PREFILTER_DIR/MERGED-MT/AUXILIARY-DATA.db > $PREFILTER_DIR/MERGED-MT/AUXILIARY-DATA-INFO.txt 2>&1
cat $PREFILTER_DIR/MERGED-MT/AUXILIARY-DATA-INFO.txt
ASSERT_FILE_CONTAINS $PREFILTER_DIR/MERGED-MT/AUXILIARY-DATA-INFO.txt "identity_histograms_stored .*: 1"

INFO "Merging profiles"
anvi-merge $output_dir/*/PROFILE.db -o $output_dir/SAMPLES-MERGED \
                                    -c $output_dir/CONTIGS.db \
                                    --description $files/example_description.md \
                                    --no-progress
anvi-db-info $output_dir/SAMPLES-MERGED/AUXILIARY-DATA.db > $output_dir/SAMPLES-MERGED/AUXILIARY-DATA-INFO.txt 2>&1
cat $output_dir/SAMPLES-MERGED/AUXILIARY-DATA-INFO.txt
ASSERT_FILE_CONTAINS $output_dir/SAMPLES-MERGED/AUXILIARY-DATA-INFO.txt "identity_histograms_stored .*: 1"

INFO "Merging profiles without any clustering"
anvi-merge $output_dir/*/PROFILE.db -o $output_dir/SAMPLES-MERGED-WO-CLUSTERING \
                              -c $output_dir/CONTIGS.db \
                              --skip-hierarchical-clustering \
                              --no-progress

INFO "Importing a collection file into the merged profile"
anvi-import-collection -c $output_dir/CONTIGS.db \
                       -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                       -C CONCOCT \
                       $files/concoct_mini_test.txt \
                       --no-progress

INFO "Update the description in the merged profile"
anvi-update-db-description $output_dir/SAMPLES-MERGED/PROFILE.db \
                           --description $files/example_description.md \
                           --no-progress

INFO "Generating coverages and sequences files for splits (for external binning)"
anvi-export-splits-and-coverages -c $output_dir/CONTIGS.db \
                                 -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                                 --no-progress

INFO "Generating per-nt position coverage values for a single split across samples"
anvi-get-split-coverages -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                         -o $output_dir/contig_1720_split_00001_coverages.txt \
                         --split-name 204_10M_MERGED.PERFECT.gz.keep_contig_1720_split_00001 \
                         --no-progress

INFO "Generating per-nt position coverage values for splits in a bin across samples"
anvi-get-split-coverages -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                         -c $output_dir/CONTIGS.db \
                         -o $output_dir/split_coverages_in_Bin_1.txt \
                         -C CONCOCT \
                         -b Bin_1 \
                         --no-progress
SHOW_FILE $output_dir/split_coverages_in_Bin_1.txt

INFO "Generating per-nt position coverage values for a single gene with its 20nt flanks across samples"
anvi-get-split-coverages -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                         -c $output_dir/CONTIGS.db \
                         -o $output_dir/gene_caller_id_5_coverages.txt \
                         --gene-caller-id 5 \
                         --flank-length 20 \
                         --no-progress
SHOW_FILE $output_dir/gene_caller_id_5_coverages.txt

INFO "Cluster matrix with missing data"
anvi-matrix-to-newick $files/example_matrix_with_missing_data.txt \
                      -o $output_dir/newick_tree_for_matrix_with_missing_data.txt \
                      --no-progress

INFO "Cluster contigs in the newly generated coverages file"
anvi-matrix-to-newick $output_dir/SAMPLES-MERGED/SAMPLES_MERGED-COVs.txt

INFO "Cluster contigs in the newly generated coverages file using 'canberra' distance, and 'complete' linkage, and report and additional items order file"
anvi-matrix-to-newick $output_dir/SAMPLES-MERGED/SAMPLES_MERGED-COVs.txt \
                      --distance canberra \
                      --linkage complete \
                      -o $output_dir/SAMPLES-MERGED/SAMPLES_MERGED-COVs_CANB_COMP.newick \
                      --items-order-file $output_dir/SAMPLES-MERGED/SAMPLES_MERGED-COVs_CANB_COMP-ITEMS-ORDER.txt \
                      --no-progress

INFO "Generating network descriptions for samples based on gene functions"
anvi-gen-network -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                 -c $output_dir/CONTIGS.db \
                 --annotation-source Pfam \
                 --no-progress

INFO "Use anvi-experimental-organization to generate a tree from a new configuration to store it in a file (not in the database)"
anvi-experimental-organization $files/example_clustering_configuration.ini \
                               -i $output_dir/SAMPLES-MERGED \
                               -c $output_dir/CONTIGS.db \
                               -o $output_dir/SAMPLES-MERGED/EXP-ORG-FILE.txt \
                               --skip-store-in-db \
                               --no-progress

INFO "Use anvi-experimental-organization to generate a tree from a non-default configuration, and add the resulting tree into the database as 'experimental'"
anvi-experimental-organization $files/example_clustering_configuration.ini \
                               -i $output_dir/SAMPLES-MERGED \
                               -c $output_dir/CONTIGS.db \
                               -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                               --name experimental \
                               --no-progress

INFO "Use anvi-experimental-organization to generate a tree from a non-default configuration, but overwrite linkage method and distance metric"
anvi-experimental-organization $files/example_clustering_configuration.ini \
                               -i $output_dir/SAMPLES-MERGED \
                               -c $output_dir/CONTIGS.db \
                               -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                               --name experimental \
                               --distance canberra \
                               --linkage complete \
                               --no-progress

INFO "Use anvi-experimental-organization to report a merged and scaled data matrix from a non-default configuration"
anvi-experimental-organization $files/example_clustering_configuration.ini \
                               -i $output_dir/SAMPLES-MERGED \
                               -c $output_dir/CONTIGS.db \
                               -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                               --dry-run \
                               --export-merged-matrix $output_dir/experimental_clustering_data_matrix_output.txt \
                               --no-progress
SHOW_FILE $output_dir/experimental_clustering_data_matrix_output.txt

INFO "Adding a 'DEFAULT' collection that describes all splits in an 'EVERYTHING' bin to the merged profile"
anvi-script-add-default-collection -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                                   --no-progress

INFO "Importing external binning results for splits into the profile database as 'SPLITS_IMPORTED'"
anvi-import-collection $files/example_files_for_external_binning_results/external_binning_of_splits.txt \
                       -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                       -c $output_dir/CONTIGS.db \
                       --collection-name 'SPLITS_IMPORTED' \
                       --bins-info $files/example_files_for_external_binning_results/example_bins_info_file.txt \
                       --no-progress

INFO "Importing external binning results for splits into the profile database as 'CONTIGS_IMPORTED'"
anvi-import-collection $files/example_files_for_external_binning_results/external_binning_of_contigs.txt \
                       -c $output_dir/CONTIGS.db \
                       -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                       --collection-name 'CONTIGS_IMPORTED' \
                       --bins-info $files/example_files_for_external_binning_results/example_bins_info_file.txt \
                       --contigs-mode \
                       --no-progress

INFO "Merging Bin_2 and Bin_3 into a new bin in the collection 'CONTIGS_IMPORTED'"
anvi-merge-bins -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                --collection-name 'CONTIGS_IMPORTED' \
                --bin-names-list Bin_2,Bin_3 \
                --new-bin-name merged_bins \
                --no-progress

INFO "Exporting the 'CONTIGS_IMPORTED' collection that was just imported"
anvi-export-collection -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                       -C CONTIGS_IMPORTED \
                       --output-file-prefix $output_dir/exported-collection \
                       --no-progress

INFO "Exporting the 'CONTIGS_IMPORTED' collection that was just imported *with* unbinned items"
anvi-export-collection -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                       -C CONTIGS_IMPORTED \
                       --output-file-prefix $output_dir/exported-collection \
                       --include-unbinned \
                       --no-progress

INFO "Re-importing a collection from files just exported for CONTIGS_IMPORTED collection (just to confuse you, and to see if we can import stuff we export)"
anvi-import-collection $output_dir/exported-collection.txt \
                       -c $output_dir/CONTIGS.db \
                       -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                       --collection-name 'CONTIGS_RE_IMPORTED' \
                       --bins-info $output_dir/exported-collection-info.txt \
                       --no-progress

INFO "Deleting the collection 'CONTIGS_RE_IMPORTED'"
anvi-delete-collection -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                       -C CONTIGS_RE_IMPORTED \
                       --no-progress


INFO "Importing 'cmdline_concoct' collection file into the merged profile"
anvi-import-collection -c $output_dir/CONTIGS.db \
                       -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                       -C cmdline_concoct \
                       $files/concoct_mini_test.txt \
                       --no-progress

INFO "Rename bins in collection 'cmdline_concoct' using SCG averages"
anvi-rename-bins -c $output_dir/CONTIGS.db \
                 -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                 --prefix 'PSAMPLES' \
                 --collection-to-read "cmdline_concoct" \
                 --collection-to-write "cmdline_concoct_RENAMED" \
                 --report-file $output_dir/renaming-report.txt \
                 --no-progress
SHOW_FILE $output_dir/renaming-report.txt

INFO "Requesting collection info"
anvi-estimate-genome-completeness -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                                  -c $output_dir/CONTIGS.db \
                                  -C "cmdline_concoct_RENAMED" \
                                  --no-progress

INFO "Summarizing CONCOCT results"
anvi-summarize -p $output_dir/SAMPLES-MERGED/PROFILE.db \
               -c $output_dir/CONTIGS.db \
               -o $output_dir/SAMPLES-MERGED-SUMMARY \
               -C 'cmdline_concoct_RENAMED' \
               --init-gene-coverages \
               --reformat-contig-names \
               --no-progress

INFO "Run quick summary of CONCOCT results"
anvi-summarize -p $output_dir/SAMPLES-MERGED/PROFILE.db \
               -c $output_dir/CONTIGS.db \
               -o $output_dir/SAMPLES-MERGED-SUMMARY-QUICK \
               -C 'cmdline_concoct_RENAMED' \
               --reformat-contig-names \
               --quick-summary \
               --no-progress

INFO "Run light summary of CONCOCT results"
anvi-summarize -p $output_dir/SAMPLES-MERGED/PROFILE.db \
               -c $output_dir/CONTIGS.db \
               -o $output_dir/SAMPLES-MERGED-SUMMARY-LIGHT \
               -C 'cmdline_concoct_RENAMED' \
               --light-summary \
               --no-progress

INFO "Generate a SNV variabilty profile for PSAMPLES_Bin_00001 using a collection id"
anvi-gen-variability-profile -c $output_dir/CONTIGS.db \
                             -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                             -C cmdline_concoct_RENAMED \
                             -b PSAMPLES_Bin_00001 \
                             -o $output_dir/variability_PSAMPLES_Bin_00001.txt \
                             --quince-mode \
                             --no-progress
SHOW_FILE $output_dir/variability_PSAMPLES_Bin_00001.txt

INFO "Generate a SNV profile for PSAMPLES_Bin_00001 using genes of interest (after summary)"
anvi-gen-variability-profile -c $output_dir/CONTIGS.db \
                             -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                             --genes-of-interest $files/example_genes_of_interest.txt \
                             -o $output_dir/variability_PSAMPLES_Bin_00001_ALT_GENES_of_INTEREST.txt \
                             --engine NT \
                             --no-progress
SHOW_FILE $output_dir/variability_PSAMPLES_Bin_00001_ALT_GENES_of_INTEREST.txt

INFO "Generate a SNV profile for PSAMPLES_Bin_00001 using split names of interest (after summary)"
anvi-gen-variability-profile -c $output_dir/CONTIGS.db \
                             -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                             --splits-of-interest $output_dir/SAMPLES-MERGED-SUMMARY/bin_by_bin/PSAMPLES_Bin_00001/PSAMPLES_Bin_00001-original_split_names.txt \
                             -o $output_dir/variability_PSAMPLES_Bin_00001_ALT_SPLITS_of_INTEREST.txt \
                             --engine NT \
                             --no-progress
SHOW_FILE $output_dir/variability_PSAMPLES_Bin_00001_ALT_SPLITS_of_INTEREST.txt

INFO "Generate a SCV profile for PSAMPLES_Bin_00001 using a collection id"
anvi-gen-variability-profile -c $output_dir/CONTIGS.db \
                             -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                             -C cmdline_concoct_RENAMED \
                             -b PSAMPLES_Bin_00001 \
                             -o $output_dir/variability_CDN_PSAMPLES_Bin_00001.txt \
                             --quince-mode \
                             --engine CDN \
                             --no-progress
SHOW_FILE $output_dir/variability_CDN_PSAMPLES_Bin_00001.txt

INFO "Generate a SAAV profile for PSAMPLES_Bin_00001 using a collection id"
anvi-gen-variability-profile -c $output_dir/CONTIGS.db \
                             -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                             -C cmdline_concoct_RENAMED \
                             -b PSAMPLES_Bin_00001 \
                             -o $output_dir/variability_AA_PSAMPLES_Bin_00001.txt \
                             --quince-mode \
                             --engine AA \
                             --no-progress

INFO "Computing gene level stats database"
anvi-gen-gene-level-stats-databases -c $output_dir/CONTIGS.db \
                                    -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                                    -C DEFAULT \
                                    -b EVERYTHING \
                                    --no-progress

INFO "Searching for sequence motifs in the profile database"
anvi-search-sequence-motifs -c $output_dir/CONTIGS.db \
                            -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                            --motifs ATCG,TAAAT \
                            --output-file $output_dir/sequence-motifs-in-profile.txt \
                            --no-progress
SHOW_FILE $output_dir/sequence-motifs-in-profile.txt

INFO "Generating normalized codon frequencies for all genes in the contigs database"
anvi-get-codon-frequencies -c $output_dir/CONTIGS.db \
                           -o $output_dir/CODON_frequencies_for_the_contigs_db.txt \
                           --no-progress
SHOW_FILE $output_dir/CODON_frequencies_for_the_contigs_db.txt

INFO "Learning about the available defline variables"
anvi-get-sequences-for-gene-calls -c $output_dir/CONTIGS.db \
                                  --gene-caller-ids 3 \
                                  -o $output_dir/Sequence_for_gene_caller_id_3.fa \
                                  --list-defline-variables \
                                  --no-progress

INFO "Getting back the sequence for gene call 3 with a specific defline template"
anvi-get-sequences-for-gene-calls -c $output_dir/CONTIGS.db \
                                  --gene-caller-ids 3 \
                                  -o $output_dir/Sequence_for_gene_caller_id_3.fa \
                                  --defline-format "{contigs_db_project_name}_{contig_name}_{gene_caller_id}" \
                                  --no-progress

INFO "Getting back the AA sequence for gene call 3"
anvi-get-sequences-for-gene-calls -c $output_dir/CONTIGS.db \
                                  --gene-caller-ids 3 \
                                  --get-aa-sequences \
                                  -o $output_dir/AA_sequence_for_gene_caller_id_3.fa \
                                  --no-progress

INFO "Getting back the sequence for gene call 3 (export as GFF3)"
anvi-get-sequences-for-gene-calls -c $output_dir/CONTIGS.db \
                                  --gene-caller-ids 3 \
                                  --export-gff3 \
                                  -o $output_dir/Sequence_for_gene_caller_id_3.gff \
                                  --no-progress

INFO "Getting back the sequence for gene call 3 with flank-length of 50 nucleotides"
anvi-get-sequences-for-gene-calls -c $output_dir/CONTIGS.db \
                                  --gene-caller-ids 3 \
                                  --flank-length 50 \
                                  -o $output_dir/Sequence_for_gene_caller_id_3_50nt.fa \
                                  --no-progress

INFO "Export gene coverage and detection data"
anvi-export-gene-coverage-and-detection -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                                        -c $output_dir/CONTIGS.db \
                                        -O $output_dir/MERGED \
                                        --no-progress

INFO "Export gene coverage and detection data for a single gene"
anvi-export-gene-coverage-and-detection -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                                        -c $output_dir/CONTIGS.db \
                                        --gene-caller-id 1 \
                                        -O $output_dir/MERGED-GENE-01 \
                                        --no-progress
SHOW_FILE $output_dir/MERGED-GENE-01-GENE-COVERAGES.txt
SHOW_FILE $output_dir/MERGED-GENE-01-GENE-DETECTION.txt

INFO "Show all available HMM sources"
anvi-get-sequences-for-hmm-hits -c $output_dir/CONTIGS.db \
                                -o /dev/null \
                                -l \
                                --no-progress

INFO "Show available gene names in HMM sources"
anvi-get-sequences-for-hmm-hits -c $output_dir/CONTIGS.db \
                                -o /dev/null \
                                -L \
                                --no-progress

INFO "Get DNA sequences for HMM hits for a bin in a collection with a defline format"
anvi-get-sequences-for-hmm-hits -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                                -c $output_dir/CONTIGS.db \
                                -C CONCOCT \
                                -b Bin_1 \
                                -o $output_dir/hmm_hits_sequences_in_Bin_1.txt \
                                --defline-format "{contig_name}_{gene_callers_id}" \
                                --no-progress

INFO "Get DNA sequences for all ABC transporter hits defined in an HMM source"
anvi-get-sequences-for-hmm-hits -c $output_dir/CONTIGS.db \
                                -o $output_dir/ABC_transporter_hits_in_external_hmm_profile.txt \
                                --gene-names ABC_tran \
                                --hmm-source external_hmm_profile \
                                --no-progress

INFO "Get AA sequences for HMM hits for a bin in a collection"
anvi-get-sequences-for-hmm-hits -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                                -c $output_dir/CONTIGS.db \
                                -C CONCOCT \
                                -b Bin_1 \
                                -o $output_dir/hmm_hits_sequences_in_Bin_1.txt \
                                --get-aa-sequences \
                                --no-progress

INFO "Show available annotation sources for function hits"
anvi-get-sequences-for-function-hits -c $output_dir/CONTIGS.db \
                                     --list-annotation-sources \
                                     --no-progress

INFO "Get DNA sequences for all genes with hits in a functional annotation source"
anvi-get-sequences-for-function-hits -c $output_dir/CONTIGS.db \
                                     --annotation-source Pfam \
                                     -o $output_dir/Pfam_hits_sequences.fa \
                                     --no-progress
SHOW_FILE $output_dir/Pfam_hits_sequences.fa

INFO "Get AA sequences for genes with hits to specific accession ids in a functional annotation source"
anvi-get-sequences-for-function-hits -c $output_dir/CONTIGS.db \
                                     --annotation-source Pfam \
                                     --accession-ids PF00117,PF02786 \
                                     --get-aa-sequences \
                                     -o $output_dir/Pfam_hits_for_accessions_AA_sequences.fa \
                                     --no-progress
SHOW_FILE $output_dir/Pfam_hits_for_accessions_AA_sequences.fa

INFO "Get sequences for function hits in all bins of a collection with a defline format"
anvi-get-sequences-for-function-hits -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                                     -c $output_dir/CONTIGS.db \
                                     -C CONCOCT \
                                     --annotation-source TIGRFAM \
                                     --defline-format "{genome_name}_{gene_callers_id}_{accession}" \
                                     -o $output_dir/TIGRFAM_hits_sequences_in_CONCOCT_bins.fa \
                                     --no-progress

INFO "Import layer additional data from file"
anvi-import-misc-data $files/samples-information.txt \
                      -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                      --target-data-table layers \
                      --no-progress

INFO "Import layer orders from file"
anvi-import-misc-data $files/samples-order.txt \
                      -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                      --target-data-table layer_orders \
                      --no-progress

INFO "Import items additional data from file"
anvi-import-misc-data $files/items_additional_data.txt \
                      -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                      --target-data-table items \
                      --no-progress

INFO "Show available misc data keys"
anvi-show-misc-data -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                    --no-progress

INFO "Export items additional data"
anvi-export-misc-data -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                      --target-data-table items \
                      -o $output_dir/exported_items_additional_data.txt \
                      --no-progress

INFO "Remove a single data key from items additional data"
anvi-delete-misc-data -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                      --target-data-table items \
                      --keys "test_column" \
                      --no-progress

INFO "Remove all data in items additional data"
anvi-delete-misc-data -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                      --target-data-table items \
                      --just-do-it \
                      --no-progress

INFO "Getting all short reads from BAM files for all samples"
anvi-get-short-reads-from-bam $output_dir/SAMPLE-01.bam $output_dir/SAMPLE-02.bam $output_dir/SAMPLE-03.bam \
                              -o $output_dir/all_short_reads_from_SAMPLE_bam_files.fa \
                              --no-progress

INFO "Getting all short reads from BAM files for split and gzipped"
anvi-get-short-reads-from-bam $output_dir/SAMPLE-01.bam $output_dir/SAMPLE-02.bam $output_dir/SAMPLE-03.bam \
                              -O $output_dir/all_short_reads_split \
                              --split-R1-and-R2 \
                              --gzip-output \
                              --no-progress

INFO "Getting short reads from BAM files that match to a specific region in a specific contig"
anvi-get-short-reads-from-bam $output_dir/SAMPLE-01.bam $output_dir/SAMPLE-02.bam $output_dir/SAMPLE-03.bam \
                              --target-contig 204_10M_MERGED.PERFECT.gz.keep_contig_878 \
                              --target-region-start 100 \
                              --target-region-end 101 \
                              -o $output_dir/all_short_reads_matching_to_contig.fa \
                              --no-progress

INFO "Getting short reads from BAM files matching to contigs in a specific bin"
anvi-get-short-reads-from-bam $output_dir/SAMPLE-01.bam $output_dir/SAMPLE-02.bam $output_dir/SAMPLE-03.bam \
                              -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                              -c $output_dir/CONTIGS.db \
                              -C CONCOCT \
                              -b Bin_1 \
                              -o $output_dir/all_short_reads_matching_to_CONCOCT_Bin_1_contigs.fa \
                              --no-progress

INFO "Get linkmers from all BAM files for some distant positions"
anvi-report-linkmers --contigs-and-positions $files/distant_positions_for_linkmers.txt \
                     -i $output_dir/*.bam \
                     -o $output_dir/distant_linkmers.txt \
                     --no-progress

INFO "Get linkmers from all BAM files for some adjacent positions connected with --only-complete-links"
anvi-report-linkmers --contigs-and-positions $files/adjacent_positions_for_linkmers.txt \
                     -i $output_dir/*.bam \
                     -o $output_dir/adjacent_linkmers.txt \
                     --only-complete-links \
                     --no-progress

INFO "Oligotype linkmers report generated for adjacent nucleotide positions"
anvi-oligotype-linkmers -i $output_dir/adjacent_linkmers.txt \
                        -o $output_dir/ \
                        --no-progress

INFO "Running anvi'o script to correct homopolymer INDELs in --test-run mode"
anvi-script-fix-homopolymer-indels --test-run \
                                   --no-progress \
                                   $thread_controller

INFO "Running anvi'o script to correct homopolymer INDELs with real files"
cp $files/single_contig_with_INDEL_errors.fa $output_dir/
cp $files/single_contig.fa $output_dir/
anvi-script-fix-homopolymer-indels --input $output_dir/single_contig_with_INDEL_errors.fa \
                                   --reference $output_dir/single_contig.fa \
                                   --output $output_dir/single_contig_INDEL_errors_FIXED.fa \
                                   --verbose \
                                   --no-progress \
                                   $thread_controller

INFO "Search for functions to get split names with matching genes"
anvi-search-functions -c $output_dir/CONTIGS.db \
                      --search transporter,kinase \
                      -o $output_dir/transporter-hits.txt \
                      --verbose \
                      --no-progress

INFO "Get all short reads that map to the gene ID 37 (which is a random gene in the contigs-db)"
anvi-get-short-reads-mapping-to-a-gene -c $output_dir/CONTIGS.db \
                                       --gene-caller-id 37 \
                                       --leeway 100 \
                                       -i $output_dir/*bam \
                                       -O $output_dir/reads-mapping-to \
                                       --no-progress

INFO "Get AA counts for the entire contigs database"
anvi-get-aa-counts -c $output_dir/CONTIGS.db \
                   -o $output_dir/aa_counts_for_contigs_db.txt \
                   --no-progress
SHOW_FILE $output_dir/aa_counts_for_contigs_db.txt

INFO "Get AA counts for bins in collection CONCOCT stored in the merged profile"
anvi-get-aa-counts -c $output_dir/CONTIGS.db \
                   -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                   -C CONCOCT \
                   -o $output_dir/aa_counts_for_bins_in_collection_CONCOCT.txt \
                   --no-progress
SHOW_FILE $output_dir/aa_counts_for_bins_in_collection_CONCOCT.txt

INFO "Get AA counts for bin 'bin_3' in collection CONCOCT stored in the merged profile"
anvi-get-aa-counts -c $output_dir/CONTIGS.db \
                   -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                   -C CONCOCT \
                   -o $output_dir/aa_counts_for_bin_3_in_collection_CONCOCT.txt \
                   -B $files/sample_CONCOCT_bin_id.txt \
                   --no-progress
SHOW_FILE $output_dir/aa_counts_for_bin_3_in_collection_CONCOCT.txt

INFO "Get AA counts for bin 'bin_3' in collection CONCOCT stored in the merged profile"
anvi-get-aa-counts -c $output_dir/CONTIGS.db \
                   --contigs-of-interest $files/sample_contig_ids.txt \
                   -o $output_dir/aa_counts_for_two_contigs.txt \
                   --no-progress
SHOW_FILE $output_dir/aa_counts_for_two_contigs.txt

INFO "Get AA counts for five genes"
anvi-get-aa-counts -c $output_dir/CONTIGS.db \
                   --gene-caller-ids $files/sample_gene_call_ids.txt \
                   -o $output_dir/aa_counts_for_five_genes.txt \
                   --no-progress
SHOW_FILE $output_dir/aa_counts_for_five_genes.txt

INFO "Importing a state file into the merged profile"
anvi-import-state -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                  --state $files/example_state.json \
                  --name default \
                  --no-progress
anvi-import-state -p $output_dir/SAMPLES-MERGED-WO-CLUSTERING/PROFILE.db \
                  --state $files/example_state.json \
                  --name default \
                  --no-progress

INFO "Exporting the state named 'default' from the merged profile"
anvi-export-state -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                  --state default \
                  -o $output_dir/SAMPLES-MERGED/default_state.json \
                  --no-progress

INFO "Splitting all bins in the CONCOCT collection stored in the merged profile"
anvi-split -p $output_dir/SAMPLES-MERGED/PROFILE.db \
           -c $output_dir/CONTIGS.db \
           -C CONCOCT \
           -o $output_dir/CONCOCT_BINS_SPLIT \
           --no-progress
for bin_dir in $output_dir/CONCOCT_BINS_SPLIT/*/
do
    anvi-db-info $bin_dir/AUXILIARY-DATA.db > $bin_dir/AUXILIARY-DATA-INFO.txt 2>&1
    cat $bin_dir/AUXILIARY-DATA-INFO.txt
    ASSERT_FILE_CONTAINS $bin_dir/AUXILIARY-DATA-INFO.txt "identity_histograms_stored .*: 1"
done

INFO "Splitting only Bin_1 from the merged profile"
anvi-split -p $output_dir/SAMPLES-MERGED/PROFILE.db \
           -c $output_dir/CONTIGS.db \
           -C CONCOCT \
           -o $output_dir/CONCOCT_BINS_SPLIT_ONLY_BIN_1 \
           --bin-id Bin_1 \
           --no-progress

INFO "Listing all collections and bins available in the merged profile"
anvi-show-collections-and-bins -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                               --no-progress

mkdir $output_dir/MCG_CLASSIFIER_OUTPUTS
INFO "Running anvi-mcg-classifier on a single bin in a collection"
anvi-mcg-classifier -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                    -c $output_dir/CONTIGS.db \
                    -O $output_dir/MCG_CLASSIFIER_OUTPUTS/MCG_Bin_1 \
                    -C CONCOCT \
                    -b Bin_1 \
                    --no-progress

INFO "Running anvi-mcg-classifier including only SAMPLE-01 and SAMPLE-02"
anvi-mcg-classifier -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                    -c $output_dir/CONTIGS.db \
                    -O $output_dir/MCG_CLASSIFIER_OUTPUTS/MCG_INCLUDE \
                    -C CONCOCT \
                    -b Bin_1 \
                    --include-samples $files/samples_to_include_for_mcg.txt \
                    --no-progress

INFO "Running anvi-mcg-classifier excluding SAMPLE-01"
anvi-mcg-classifier -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                    -c $output_dir/CONTIGS.db \
                    -O $output_dir/MCG_CLASSIFIER_OUTPUTS/MCG_EXCLUDE \
                    -C CONCOCT \
                    -b Bin_1 \
                    --exclude-samples $files/samples_to_exclude_for_mcg.txt \
                    --no-progress

INFO "Acquiring mock external genome data"
cp $files/mock_data_for_pangenomics/E_faecalis*.db $output_dir/
cp $files/mock_data_for_pangenomics/external-genomes.txt $output_dir/
cp $files/example_description.md $output_dir/

INFO "Migrating mock external genome data"
anvi-migrate --migrate-safely $output_dir/*.db

INFO "Dereplicating genomes using pyANI"
anvi-dereplicate-genomes -o $output_dir/DEREPLICATION_FROM_SCRATCH \
                         -e $output_dir/external-genomes.txt \
                         --similarity 0.99 \
                         --program pyANI \
                         --no-progress \
                         $thread_controller
SHOW_FILE $output_dir/DEREPLICATION_FROM_SCRATCH/CLUSTER_REPORT.txt

INFO "Computing genome similarity"
anvi-compute-genome-similarity -e $output_dir/external-genomes.txt \
                               -o $output_dir/GENOME_SIMILARITY_OUTPUT \
                               --fragment-length 250 \
                               --min-num-fragments 1 \
                               --program pyANI \
                               --no-progress \
                               $thread_controller
SHOW_FILE $output_dir/GENOME_SIMILARITY_OUTPUT/ANIb_percentage_identity.txt

INFO "Dereplicating genomes using an existing genome similarity analysis directory"
anvi-dereplicate-genomes --ani-dir $output_dir/GENOME_SIMILARITY_OUTPUT \
                         -o $output_dir/DEREPLICATION_FROM_PREVIOUS_RESULTS \
                         --similarity 0.99 \
                         --program pyANI \
                         --no-progress \
                         $thread_controller
SHOW_FILE $output_dir/DEREPLICATION_FROM_PREVIOUS_RESULTS/CLUSTER_REPORT.txt

INFO "Generating an anvi'o genomes storage"
anvi-gen-genomes-storage -e $output_dir/external-genomes.txt -o $output_dir/TEST-GENOMES.db

INFO "Running the pangenome analysis with default parameters"
anvi-pan-genome -g $output_dir/TEST-GENOMES.db \
                -n TEST \
                --use-ncbi-blast \
                --description $output_dir/example_description.md \
                --no-progress \
                $thread_controller

INFO "Generating hmm-hits matrix"
anvi-gen-hmm-hits-matrix -o $output_dir/TEST-GENOME_MATRIX.txt \
                         -e $output_dir/external-genomes.txt \
                         --hmm-source Bacteria_71

INFO "Get sequences for function hits across external genomes"
anvi-get-sequences-for-function-hits -e $output_dir/external-genomes.txt \
                                     --annotation-source COG20_FUNCTION \
                                     -o $output_dir/COG20_FUNCTION_hits_in_external_genomes.fa \
                                     --no-progress

INFO "Testing anvi-analyze-synteny with default parameters using a pangenome for annotations"
anvi-analyze-synteny -g $output_dir/TEST-GENOMES.db \
                     -p $output_dir/TEST-PAN.db \
                     --ngram-window-range 2:3 \
                     -o $output_dir/synteny_output_no_unknowns.tsv \
                     --no-progress

INFO "Testing anvi-analyze-synteny now including unannotated genes"
anvi-analyze-synteny -g $output_dir/TEST-GENOMES.db \
                     -p $output_dir/TEST-PAN.db \
                     --ngram-window-range 2:3 \
                     -o $output_dir/synteny_output_with_unknowns.tsv \
                     --analyze-unknown-functions \
                     --no-progress

INFO "Testing anvi-analyze-synteny now including unannotated genes"
anvi-analyze-synteny -g $output_dir/TEST-GENOMES.db \
                     --annotation-source COG20_FUNCTION \
                     --ngram-window-range 2:3 \
                     -o $output_dir/synteny_output_with_COGs.tsv \
                     --analyze-unknown-functions \
                     --no-progress

INFO 'A dry run with an items order file for the merged profile without any clustering'
anvi-interactive -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                 -c $output_dir/CONTIGS.db \
                 --items-order $files/example_items_order_file.txt \
                 --dry-run \
                 --no-progress

INFO "A dry run in 'gene-mode' to store gene-level coverage stats in a new genes database"
rm -rf $output_dir/SAMPLES-MERGED/GENES/*
anvi-interactive -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                 -c $output_dir/CONTIGS.db \
                 -C CONCOCT \
                 -b Bin_1 \
                 --gene-mode \
                 --dry-run \
                 --no-progress

INFO "A dry run to fill in anvi'o dbs"
curdir=$(pwd)
cd $output_dir
anvi-display-pan --dry-run --no-progress
cd $curdir

INFO "Firing up the interactive interface to display the contigs db stats"
anvi-display-contigs-stats $output_dir/CONTIGS.db \
                           $dry_run_controller \
                           --no-progress

INFO "Firing up the interactive interface for merged samples"
anvi-interactive -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                 -c $output_dir/CONTIGS.db \
                 -A $files/additional_view_data.txt \
                 -t $output_dir/SAMPLES-MERGED/EXP-ORG-FILE.txt \
                 -V $files/additional_view.txt \
                 --split-hmm-layers \
                 --no-progress \
                 $dry_run_controller


INFO "Firing up the interface to display the split bin, Bin_1"
anvi-interactive -c $output_dir/CONCOCT_BINS_SPLIT/Bin_1/CONTIGS.db \
                 -p $output_dir/CONCOCT_BINS_SPLIT/Bin_1/PROFILE.db \
                 --title "Split bin, Bin_1" \
                 --no-progress \
                 $dry_run_controller


INFO "Firing up the interactive interface with the blank profile"
anvi-interactive -c $output_dir/CONTIGS.db \
                 -p $output_dir/BLANK-PROFILE/PROFILE.db \
                 --no-progress \
                 $dry_run_controller


INFO "Firing up the interactive interface in 'COLLECTION' mode"
anvi-interactive -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                 -c $output_dir/CONTIGS.db \
                 -C CONCOCT \
                 --no-progress \
                 $dry_run_controller

INFO "Firing up the interactive interface to refine a bin"
anvi-refine -p $output_dir/SAMPLES-MERGED/PROFILE.db \
            -c $output_dir/CONTIGS.db \
            -C CONCOCT \
            -b Bin_1 \
            --no-progress \
            $dry_run_controller


INFO "Importing items and layers additional data into the genes database for CONCOCT::Bin_1"
anvi-import-misc-data -p $output_dir/SAMPLES-MERGED/GENES/CONCOCT-Bin_1.db \
                     $files/items_addtl_data_gene_mode.txt \
                     -t items \
                     --no-progress
anvi-import-misc-data -p $output_dir/SAMPLES-MERGED/GENES/CONCOCT-Bin_1.db \
                     $files/layers_addtl_data_gene_mode.txt \
                     -t layers \
                     --no-progress

INFO "Firing up the interactive interface in 'gene' mode"
anvi-interactive -p $output_dir/SAMPLES-MERGED/PROFILE.db \
                 -c $output_dir/CONTIGS.db \
                 -C CONCOCT \
                 -b Bin_1 \
                 --gene-mode \
                 --no-progress \
                 $dry_run_controller
