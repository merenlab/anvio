"""Run custom annotation integration checks with DIAMOND and HMMER in temporary databases.

Called by the metagenomics-full self-test. Run with Python 3.10 from an anvi'o development environment containing diamond,
hmmbuild, hmmpress, hmmscan, and hmmsearch. No user databases are modified.
"""

import argparse
import contextlib
import gzip
import io
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import anvio
import anvio.dbops as dbops
import anvio.tables as t
import anvio.terminal as terminal
import anvio.utils as utils
from anvio.user_annotation import UserAnnotationDBSetup, UserAnnotationRunner
from anvio.errors import ConfigError
from anvio.tables.genefunctions import TableForGeneFunctions


def quiet_run():
    return terminal.Run(verbose=False)


def quiet_progress():
    return terminal.Progress(verbose=False)


def snapshot(path):
    database = dbops.ContigsDatabase(str(path), run=quiet_run(), progress=quiet_progress())
    try:
        return database.db.get_table_as_dict(t.gene_function_calls_table_name), set(database.meta['gene_function_sources'] or [])
    finally:
        database.disconnect()


def check_inputs(cli, root, profiles, protein, sequence):
    """Reject invalid inputs through the actual setup program, including partial failures."""
    source = root / 'invalid-sources.tsv'
    data = root / 'invalid-data'
    for content in ('', '# no sources\n', 'OnlyName\n',
                    f'Duplicate\t{protein}\nDuplicate\t{protein}\n',
                    f'Models\t{profiles}\t\textra\n',
                    'Missing\t/this/input/does/not/exist\n'):
        source.write_text(content)
        cli('setup_user_annotation_db', '--input-tsv', source, '--annotation-db-dir', data, fail=True)
    for name in ('Bad,Name', 'Bad Name', 'Bad/Name', '9Name', 'Bad.Name', 'Bad-Name'):
        source.write_text(f'{name}\t{protein}\n')
        cli('setup_user_annotation_db', '--input-tsv', source, '--annotation-db-dir', data, fail=True)

    with gzip.open(profiles, 'rt') as f:
        models = f.read()
    first = models[:models.index('//') + 3]
    bad_files = {
        'Nucleotide': ('nucleotide.faa', '>nucleotide\nACGTACGTNNACGT\n'),
        'NucleotideExtension': ('nucleotide.fna', f'>protein\n{sequence}\n'),
        'InvalidAlphabet': ('invalid.faa', '>protein\nMKT12LL\n'),
        'InvalidFasta': ('invalid.fa', 'not a FASTA\n'),
        'DuplicateIDs': ('duplicate.faa', f'>reference\n{sequence}\n>reference\n{sequence}\n'),
        'FastaAsHMM': ('fasta.hmm', f'>protein\n{sequence}\n'),
        'HMMAsFasta': ('hmm.faa', first),
        'EmptyHMM': ('empty.hmm', ''),
        'DuplicateModels': ('duplicate.hmm', first + first),
        'MissingName': ('no-name.hmm', ''.join(line for line in first.splitlines(keepends=True) if not line.startswith('NAME'))),
        'TruncatedHMM': ('truncated.hmm', models + 'HMMER3/f\nNAME Unfinished\n'),
    }
    rows = []
    for name, (filename, content) in bad_files.items():
        path = root / filename
        path.write_text(content)
        rows.append(f'{name}\t{path}\n')
    nucleotide_gz = root / 'nucleotide.faa.gz'
    with gzip.open(nucleotide_gz, 'wt') as f:
        f.write('>nucleotide\nACGTNNACGTACGT\n')
    rows.append(f'CompressedNucleotide\t{nucleotide_gz}\n')
    rows.append(f'BadCompanion\t{profiles}\t{root / "nucleotide.faa"}\n')
    rows.append(f'UnexpectedCompanion\t{protein}\t{protein}\n')
    # A valid final entry proves setup continues after expected errors.
    rows.append(f'Valid\t{protein}\n')
    source.write_text(''.join(rows))
    output = cli('setup_user_annotation_db', '--input-tsv', source, '--annotation-db-dir', data)
    assert set(json.loads((data / 'manifest.json').read_text())) == {'Valid'}, output
    assert '14 database(s) failed' in output, output

    # Header-like database names are legal; comments, CRLF and optional columns coexist.
    source.write_bytes((f'# comments\r\nname\t{protein}\r\ndb_name\t{protein}\r\n'
                        f'database\t{protein}\r\n').encode())
    cli('setup_user_annotation_db', '--input-tsv', source, '--annotation-db-dir', data)
    assert set(json.loads((data / 'manifest.json').read_text())) == {'Valid', 'name', 'db_name', 'database'}
    print('PASS: setup rejects malformed TSV, invalid names, nucleotide/invalid FASTA and malformed HMM; valid entries survive partial failures', flush=True)


def check_management(cli, root, data, sources):
    """Check list, skip, remove and reset against prepared databases and real files."""
    manifest_path = data / 'manifest.json'
    original = manifest_path.read_bytes()
    output = cli('setup_user_annotation_db', '--annotation-db-dir', data, '--list')
    assert 'Models' in output and 'Multi' in output, output
    cli('setup_user_annotation_db', '--annotation-db-dir', data, '--input-tsv', sources)
    assert manifest_path.read_bytes() == original

    for args in (('--list', '--remove', 'Models'), ('--remove', ''), ('--remove', 'Missing'),
                 ('--list', '--input-tsv', sources), ('--remove', 'Models', '--reset')):
        cli('setup_user_annotation_db', '--annotation-db-dir', data, *args, fail=True)
        assert manifest_path.read_bytes() == original

    guarded = root / 'guarded'
    shutil.copytree(data, guarded)
    manifest = json.loads(original)
    source_inside = guarded / 'sources.tsv'
    source_inside.write_bytes(sources.read_bytes())
    model_inside = guarded / 'input.hmm.gz'
    shutil.copy2(manifest['Models']['source_path'], model_inside)
    companion_inside = guarded / 'input.faa'
    shutil.copy2(manifest['Models']['companion_diamond']['source_path'], companion_inside)
    reset_sources = root / 'reset-sources.tsv'
    for source, content in ((source_inside, None),
                            (reset_sources, f'Nested\t{model_inside}\n'),
                            (reset_sources, f'Nested\t{manifest["Models"]["source_path"]}\t{companion_inside}\n')):
        if content is not None:
            source.write_text(content)
        output = cli('setup_user_annotation_db', '--annotation-db-dir', guarded,
                     '--input-tsv', source, '--reset', fail=True)
        assert 'would delete input' in output, output
        assert (guarded / 'manifest.json').read_bytes() == original
        assert source_inside.exists() and model_inside.exists() and companion_inside.exists()

    # Removal must reject direct paths and symlinks leading outside the annotation directory.
    outside = root / 'outside.dmnd'
    outside.write_bytes(b'preserve this file')
    link = guarded / 'outside.dmnd'
    link.symlink_to(outside)
    for external in (outside, link):
        unsafe = dict(manifest, External={'type': 'fasta', 'path_format': 'absolute', 'dmnd_path': str(external)})
        (guarded / 'manifest.json').write_text(json.dumps(unsafe))
        before = (guarded / 'manifest.json').read_bytes()
        output = cli('setup_user_annotation_db', '--annotation-db-dir', guarded, '--remove', 'External', fail=True)
        assert 'not inside' in output and outside.read_bytes() == b'preserve this file', output
        assert (guarded / 'manifest.json').read_bytes() == before

    removable = root / 'removable'
    shutil.copytree(data, removable)
    cli('setup_user_annotation_db', '--annotation-db-dir', removable, '--remove', 'Models')
    assert set(json.loads((removable / 'manifest.json').read_text())) == {'Multi'}
    assert not (removable / 'hmm' / 'Models').exists()
    assert not list((removable / 'diamond').glob('Models*'))
    assert (removable / 'diamond' / 'Multi.dmnd').exists()
    cli('setup_user_annotation_db', '--annotation-db-dir', removable, '--remove', 'Multi')
    assert json.loads((removable / 'manifest.json').read_text()) == {}
    assert not list((removable / 'diamond').iterdir())
    cli('setup_user_annotation_db', '--annotation-db-dir', removable, '--list')

    # A permitted reset discards obsolete entries and prepares exactly the requested sources.
    cli('setup_user_annotation_db', '--annotation-db-dir', guarded, '--input-tsv', sources, '--reset')
    assert set(json.loads((guarded / 'manifest.json').read_text())) == {'Models', 'Multi'}
    assert not source_inside.exists() and not link.exists() and outside.exists()
    print('PASS: list/skip/remove/reset, companion mapping cleanup and protection of inputs and external paths', flush=True)


def check_rejections(cli, root, data, database):
    """Invalid run options and registries must fail before changing stored annotations."""
    before = snapshot(database)
    cases = [('--min-e-value', value) for value in ('0', '-1', 'nan', 'inf')]
    cases += [('--num-threads', '0'), ('--min-pident', '101'), ('--qcov', '-1'),
              ('--max-target-seqs', '-1'), ('--max-hsps', '-1'),
              ('--hmmer-program', 'invalid'), ('--database', 'Missing'), ('--database', ' , '),
              ('--database', 'Multi', '--skip-companion'),
              ('--database', 'Multi', '--hmmer-program', 'hmmsearch'),
              ('--database', 'Models', '--skip-companion', '--max-target-seqs', '2'),
              ('--database', 'Models', '--skip-companion', '--qcov', '50')]
    for args in cases:
        cli('run_user_annotation', '-c', database, '--annotation-db-dir', data, *args, fail=True)
        assert snapshot(database) == before
    for args in (('--num-threads', '0'), ('--min-e-value', 'nan')):
        cli('setup_user_annotation_db', '--input-tsv', root / 'cli-sources.tsv',
            '--annotation-db-dir', data, *args, fail=True)

    cutoffs = root / 'invalid-cutoffs.tsv'
    for content in ('', 'Model\t25\n', 'Models\tModelTC.hmm: 25\n',
                    'Models\tModelTC.hmm\tnan\n', 'Models\tModelTC.hmm\tinf\n',
                    'Models\tModelTC.hmm\tbad\n',
                    'Models\tModelTC.hmm\t1\nModels\tModelTC.hmm\t2\n'):
        cutoffs.write_text(content)
        cli('run_user_annotation', '-c', database, '--annotation-db-dir', data, '--cut-tc', cutoffs, fail=True)
        assert snapshot(database) == before
    cutoffs.write_text('# comment\nModels\tModelTC.hmm\t25\nbad row\n')
    output = cli('run_user_annotation', '-c', database, '--annotation-db-dir', data, '--cut-tc', cutoffs, fail=True)
    assert 'row 3' in output, output

    manifest_path = data / 'manifest.json'
    original = manifest_path.read_bytes()
    try:
        for content in ('{', '[]', '{"Models": null}', '{"Models": {"type": "hmm"}}'):
            manifest_path.write_text(content)
            output = cli('run_user_annotation', '-c', database, '--annotation-db-dir', data, fail=True)
            assert 'Config Error' in output and 'Traceback' not in output, output
            assert snapshot(database) == before
        manifest_path.unlink()
        cli('run_user_annotation', '-c', database, '--annotation-db-dir', data, fail=True)
    finally:
        manifest_path.write_bytes(original)
    cli('run_user_annotation', '-c', root / 'missing.db', '--annotation-db-dir', data, fail=True)
    cli('run_user_annotation', '-c', database, '--annotation-db-dir', root / 'missing', fail=True)
    print('PASS: invalid parameters, selections, trusted cutoffs and manifests are rejected without changing annotations', flush=True)


def check_storage(cli, root, data, database, cli_tmp):
    """Check overwrite, no-hit sources, failed searches and legacy movable manifests."""
    manifest = json.loads((data / 'manifest.json').read_text())
    before = snapshot(database)
    cli('run_user_annotation', '-c', database, '--annotation-db-dir', data)
    assert snapshot(database) == before

    # A runtime override affects only fallback models, leaving embedded TC/GA/NC intact.
    cli('run_user_annotation', '-c', database, '--annotation-db-dir', data, '--database', 'Models',
        '--skip-companion', '--force-overwrite', '--min-e-value', '1e-300')
    hits, _ = snapshot(database)
    assert {hit['function'] for hit in hits.values() if hit['source'] == 'Models_HMM'} == {'ModelTC.hmm', 'ModelGA.hmm', 'ModelNC.hmm'}
    assert json.loads((data / 'manifest.json').read_text()) == manifest
    cli('run_user_annotation', '-c', database, '--annotation-db-dir', data, '--database', 'Models',
        '--skip-companion', '--force-overwrite')
    before = snapshot(database)

    # Losing a prepared file or receiving an unreadable mapping must preserve previous hits.
    dmnd = data / manifest['Multi']['dmnd_path']
    hidden = dmnd.with_suffix('.hidden')
    dmnd.rename(hidden)
    try:
        cli('run_user_annotation', '-c', database, '--annotation-db-dir', data,
            '--database', 'Multi', '--force-overwrite', fail=True)
        assert snapshot(database) == before
    finally:
        hidden.rename(dmnd)
    mapping = data / manifest['Multi']['id_mapping_path']
    original = mapping.read_bytes()
    try:
        for content in ('{', '[]'):
            mapping.write_text(content)
            cli('run_user_annotation', '-c', database, '--annotation-db-dir', data,
                '--database', 'Multi', '--force-overwrite', fail=True)
            assert snapshot(database) == before
    finally:
        mapping.write_bytes(original)

    # An actual failing DIAMOND invocation preserves old hits and retains its diagnostic log.
    original_dmnd = dmnd.read_bytes()
    logs = set(cli_tmp.rglob('*diamond_blastp.log'))
    try:
        dmnd.write_bytes(b'invalid DIAMOND database')
        cli('run_user_annotation', '-c', database, '--annotation-db-dir', data,
            '--database', 'Multi', '--force-overwrite', fail=True)
        assert snapshot(database) == before
        assert set(cli_tmp.rglob('*diamond_blastp.log')) - logs
    finally:
        dmnd.write_bytes(original_dmnd)

    cli('run_user_annotation', '-c', database, '--annotation-db-dir', data, '--database', 'Multi',
        '--force-overwrite', '--min-e-value', '1e-300')
    hits, sources = snapshot(database)
    assert 'Multi_DIAMOND' in sources and not any(hit['source'] == 'Multi_DIAMOND' for hit in hits.values())
    assert [hit for hit in before[0].values() if hit['source'] != 'Multi_DIAMOND'] == list(hits.values())
    cutoffs = root / 'no-hits.tsv'
    cutoffs.write_text(''.join(f'Models\t{name}\t1000000\n' for names in manifest['Models']['cutoff_groups'].values() for name in names))
    cli('run_user_annotation', '-c', database, '--annotation-db-dir', data, '--database', 'Models',
        '--skip-companion', '--force-overwrite', '--cut-tc', cutoffs)
    hits, sources = snapshot(database)
    assert 'Models_HMM' in sources and not any(hit['source'] == 'Models_HMM' for hit in hits.values())
    assert 'Models_DIAMOND' in sources and not any(source.startswith('uatmp') for source in sources)

    # Old manifests stored either relative or absolute paths including the old directory.
    for prefix in ('old-output', '/old/location'):
        legacy = json.loads(json.dumps(manifest))
        for entry in list(legacy.values()) + [legacy['Models']['companion_diamond']]:
            entry.pop('path_format', None)
            for key in ('hmm_dir', 'dmnd_path', 'dmnd_base', 'id_mapping_path'):
                if key in entry:
                    entry[key] = str(Path(prefix) / entry[key])
        (data / 'manifest.json').write_text(json.dumps(legacy))
        cli('run_user_annotation', '-c', database, '--annotation-db-dir', data, '--force-overwrite')
        hits, sources = snapshot(database)
        assert {'Models_HMM', 'Models_DIAMOND', 'Multi_DIAMOND'} <= sources
        assert any(hit['source'] == 'Models_HMM' for hit in hits.values())
        assert any(hit['source'] == 'Multi_DIAMOND' for hit in hits.values())
    (data / 'manifest.json').write_text(json.dumps(manifest))
    print('PASS: overwrite/no-hit registration, missing/corrupt database and mapping safeguards, failed logs and portable legacy paths', flush=True)


def check_cutoff_warnings(cli, root, data, database):
    """Unknown database/model diagnostics must stay scoped to the named sources."""
    manifest_path = data / 'manifest.json'
    original = manifest_path.read_bytes()
    manifest = json.loads(original)
    manifest['Unselected'] = manifest['Models']
    manifest_path.write_text(json.dumps(manifest))
    cutoffs = root / 'warning-cutoffs.tsv'
    cutoffs.write_text('database\tmodel\tseq_tc\tdom_tc\n'
                        'Models\tModelTC.hmm\t0.004\t0.003\n'
                        'Models\tModelGA.hmm\t2\n'
                        'Models\tMisspelledModel\t1\n'
                        'MissingA\tUnknownA\t1\n'
                        'MissingB\tUnknownB\t1\n'
                        'Unselected\tUnselectedModel\t1\n')
    try:
        output = cli('run_user_annotation', '-c', database, '--annotation-db-dir', data,
                     '--database', 'Models', '--skip-companion', '--force-overwrite', '--cut-tc', cutoffs)
        assert output.count('Unknown database names in --cut-tc:') == 1, output
        assert 'MissingA, MissingB' in output, output
        assert output.count('were not found among the models') == 1 and 'MisspelledModel' in output, output
        assert 'UnselectedModel' not in output, output
    finally:
        manifest_path.write_bytes(original)
    print('PASS: repeated database rows and optional domain cutoffs; unknown database/model warnings appear once in their intended scope', flush=True)


def main():
    # Short temporary paths also accommodate macOS multiprocess AF_UNIX sockets.
    with contextlib.ExitStack() as stack:
        temp = stack.enter_context(tempfile.TemporaryDirectory(prefix='anvio_ua_', dir='/tmp'))
        root = Path(temp)
        search_tmp = root / 'tmp'
        search_tmp.mkdir()
        # Retained debug/failure artifacts belong to this test, so remove them on exit too.
        stack.enter_context(mock.patch.object(tempfile, 'tempdir', str(search_tmp)))
        sequence = 'MKTLLLTLVVVTIVCLDLGAVGNGLCYPEHFAFLLPDPQKMADKGEENRMDSSPPAEEES'
        codons = dict(zip('ACDEFGHIKLMNPQRSTVWY',
                          'GCT TGT GAT GAA TTT GGT CAT ATT AAA CTG ATG AAT CCT CAA CGT TCT ACT GTT TGG TAT'.split()))
        dna = ''.join(codons[aa] for aa in sequence)
        fasta = root / 'contigs.fa'
        fasta.write_text(f'>contig\n{dna}\n')
        genes = root / 'genes.tsv'
        genes.write_text('gene_callers_id\tcontig\tstart\tstop\tdirection\tpartial\tcall_type\tsource\tversion\taa_sequence\n'
                         f'1\tcontig\t0\t{len(dna)}\tf\t0\t1\texternal\t1\t{sequence}\n')
        base = root / 'BASE.db'
        dbops.ContigsDatabase(str(base), run=quiet_run(), progress=quiet_progress()).create(
            argparse.Namespace(contigs_fasta=str(fasta), external_gene_calls=str(genes),
                               project_name='design_regressions', skip_predict_frame=True, num_threads=1))

        identifiers = {
            'SwissProt': ('sp|P12345|RECA_ECOLI', 'P12345'),
            'TrEMBL': ('tr|A0A000|ATPA_OTHER', 'A0A000'),
            'RefSeq': ('ref|NP_123456.1|', 'NP_123456.1'),
            'WP': ('WP_012345678.1', 'WP_012345678.1'),
            'Pfam': ('PF00001.23', 'PF00001.23'),
            'TIGR': ('TIGR00001.1', 'TIGR00001.1'),
            'Isoform': ('sp|P12345-2|OTHER_SPECIES', 'P12345-2'),
            'PDB': ('pdb|4HHB|A', '4HHB_A'),
            'Local': ('lcl|reference.1', 'reference.1'),
        }
        proteins = {}
        for name, (identifier, accession) in identifiers.items():
            path = root / f'{name}.faa'
            path.write_text(f'>{identifier} Description of {name}\n{sequence}\n')
            proteins[name] = path

        models = []
        for model_name, cutoff, accession in [('ModelTC.hmm', 'TC', 'PF99999.23.hmm.gz'),
                                              ('ModelGA.hmm', 'GA', None),
                                              ('ModelNC.hmm', 'NC', 'NC00001.1'),
                                              ('ModelFallback.hmm', None, 'TF00001.2')]:
            path = root / f'{model_name}.profile'
            subprocess.run(['hmmbuild', '--amino', '-n', model_name, str(path), str(proteins['SwissProt'])], check=True, capture_output=True)
            lines = path.read_text().splitlines(keepends=True)
            if accession:
                name_line = next(i for i, line in enumerate(lines) if line.startswith('NAME'))
                lines.insert(name_line + 1, f'ACC   {accession}\n')
            hmm_line = next(i for i, line in enumerate(lines) if line.startswith('HMM '))
            if cutoff:
                lines.insert(hmm_line, f'{cutoff}    1.0  1.0;\n')
            if cutoff == 'TC':
                lines.insert(hmm_line, 'GA    1.0  1.0;\nNC    1.0  1.0;\n')
            models.append(''.join(lines))
        profiles = root / 'models.hmm.gz'
        with gzip.open(profiles, 'wt') as f:
            f.write(''.join(models))

        tsv = root / 'sources.tsv'
        tsv.write_text(f'Models\t{profiles}\t{proteins["SwissProt"]}\n'
                       + ''.join(f'{name}\t{path}\n' for name, path in proteins.items()))
        prepared = root / 'prepared'
        setup = UserAnnotationDBSetup(argparse.Namespace(input_tsv=str(tsv), annotation_db_dir=str(prepared), num_threads=1),
                                       run=quiet_run(), progress=quiet_progress())
        setup.process()
        moved = root / 'moved'
        shutil.move(prepared, moved)
        os.chdir(root)

        def make_runner(path, program='hmmscan', skip=False, database=None):
            return UserAnnotationRunner(argparse.Namespace(contigs_db=str(path), annotation_db_dir=str(moved),
                                                           force_overwrite=True, num_threads=1, hmmer_program=program,
                                                           skip_companion=skip, database=database),
                                        run=setup.run, progress=quiet_progress())

        def run_quietly(runner):
            with contextlib.redirect_stderr(io.StringIO()), contextlib.redirect_stdout(io.StringIO()):
                runner.process()

        def verify_ids(path, companion=True):
            hits, sources = snapshot(path)
            for name, (identifier, accession) in identifiers.items():
                source_hits = [hit for hit in hits.values() if hit['source'] == f'{name}_DIAMOND']
                assert len(source_hits) == 1, (name, source_hits)
                assert source_hits[0]['accession'] == accession, (name, source_hits)
                assert source_hits[0]['function'] == f'Description of {name}', (name, source_hits)
            hmm_hits = [hit for hit in hits.values() if hit['source'] == 'Models_HMM']
            assert {hit['accession'] for hit in hmm_hits} == {'PF99999.23', 'ModelGA', 'NC00001.1', 'TF00001.2'}, hmm_hits
            assert {hit['function'] for hit in hmm_hits} == {'ModelTC.hmm', 'ModelGA.hmm', 'ModelNC.hmm', 'ModelFallback.hmm'}, hmm_hits
            assert ('Models_DIAMOND' in sources) == companion, sources

        for program in ('hmmscan', 'hmmsearch'):
            path = root / f'{program}.db'
            shutil.copy2(base, path)
            runner = make_runner(path, program)
            precise_cutoffs = (0.004, 15.9123456789)
            runner.custom_tc_map = {'Models': {'ModelTC.hmm': precise_cutoffs}}
            original_search = runner._run_hmm_annotation_single_cutoff
            observed_cutoffs = []

            def record_cutoffs(source, directory):
                with gzip.open(Path(directory) / 'genes.hmm.gz', 'rt') as f:
                    content = f.read()
                if 'ModelTC.hmm' in content:
                    observed_cutoffs.extend(tuple(float(value.rstrip(';')) for value in line.split()[1:])
                                            for line in content.splitlines() if line.startswith('TC'))
                return original_search(source, directory)

            with mock.patch.object(runner, '_run_hmm_annotation_single_cutoff', side_effect=record_cutoffs):
                run_quietly(runner)
            assert observed_cutoffs == [precise_cutoffs], observed_cutoffs
            verify_ids(path)
            print(f'PASS: {program}, versioned HMM accessions, unchanged NAME/custom cutoffs, all DIAMOND formats and descriptions', flush=True)

        # Older prepared mappings must not reintroduce lossy identifiers.
        for name, (identifier, accession) in identifiers.items():
            if name in ('PDB', 'Local'):
                continue
            mapping_path = moved / 'diamond' / f'{name}_id_mapping.json'
            mapping = json.loads(mapping_path.read_text())
            mapping[identifier]['clean_id'] = 'obsolete_id'
            mapping_path.write_text(json.dumps(mapping))
        run_quietly(runner)
        verify_ids(path)
        print('PASS: legacy mapping files cannot strip versions or replace UniProt accessions', flush=True)

        skipped_path = root / 'skip.db'
        shutil.copy2(base, skipped_path)
        companion = moved / 'diamond' / 'Models.dmnd'
        companion.rename(companion.with_suffix('.hidden'))
        run_quietly(make_runner(skipped_path, skip=True, database='Models,' + ','.join(identifiers)))
        verify_ids(skipped_path, companion=False)
        print('PASS: --skip-companion succeeds with a missing companion and still searches standalone DIAMOND databases', flush=True)

        companion.with_suffix('.hidden').rename(companion)
        database = dbops.ContigsDatabase(str(path), run=quiet_run(), progress=quiet_progress())
        TableForGeneFunctions(str(path), run=quiet_run(), progress=quiet_progress()).drop_functions(
            database.db, sources_to_drop=['Models_DIAMOND'])
        database.disconnect()
        before_hmm = [hit for hit in snapshot(path)[0].values() if hit['source'] == 'Models_HMM']
        resumed = make_runner(path, program='hmmsearch', database='Models')
        resumed.force_overwrite = False
        run_quietly(resumed)
        assert 'Models_DIAMOND' in snapshot(path)[1]
        assert before_hmm == [hit for hit in snapshot(path)[0].values() if hit['source'] == 'Models_HMM']
        assert setup.run.log_file_path is None
        print('PASS: an existing HMM annotation still permits a missing companion to run; shared logger remains unchanged', flush=True)

        before = snapshot(path)
        resumed.force_overwrite = True

        fields = ['1', identifiers['SwissProt'][0], '95', '40', '0', '0', '1', '40', '1', '40', '1e-20', '100', str(len(sequence))]
        invalid_outputs = ['malformed DIAMOND row\n']
        for index, value in ((0, 'not-an-id'), (2, 'nan'), (2, '101'), (3, '0'), (10, '-1'), (11, 'inf'), (12, '0')):
            invalid = list(fields)
            invalid[index] = value
            invalid_outputs.append('\t'.join(invalid) + '\n')
        for output in invalid_outputs:
            def reported_output(diamond):
                Path(diamond.tabular_output_path).write_text(output)

            with mock.patch('anvio.user_annotation.Diamond.blastp', reported_output):
                try:
                    resumed.run_diamond_annotation('SwissProt', resumed.load_manifest()['SwissProt'])
                except ConfigError:
                    pass
                else:
                    raise AssertionError(f'Malformed output was accepted: {output}')
            assert snapshot(path) == before
            assert setup.run.log_file_path is None and resumed.progress.pid is None

        # Two reported HSPs for the same query/target must both reach the real functions table.
        second = list(fields)
        second[3:10] = ['15', '0', '0', '41', '55', '41', '55']
        second[10:12] = ['1e-10', '60']
        output = '\t'.join(fields) + '\n' + '\t'.join(second) + '\n'
        with mock.patch('anvio.user_annotation.Diamond.blastp', reported_output):
            resumed.run_diamond_annotation('SwissProt', resumed.load_manifest()['SwissProt'])
        hsps = [hit for hit in snapshot(path)[0].values() if hit['source'] == 'SwissProt_DIAMOND']
        assert [hit['e_value'] for hit in hsps] == [1e-20, 1e-10], hsps
        assert {hit['accession'] for hit in hsps} == {'P12345'}, hsps
        print('PASS: malformed/non-finite DIAMOND output preserves stored annotations; every reported HSP is imported', flush=True)

        # Fail after one real HMMER cutoff group has completed: no partial source may leak.
        interrupted = make_runner(path, database='Models')
        original_search = interrupted._run_hmm_annotation_single_cutoff
        group_dirs = []

        def fail_second_group(source, directory):
            group_dirs.append(Path(directory).parent)
            if len(group_dirs) == 2:
                raise ConfigError('Simulated interruption in the second cutoff group')
            return original_search(source, directory)

        before = snapshot(path)
        with mock.patch.object(interrupted, '_run_hmm_annotation_single_cutoff', side_effect=fail_second_group):
            try:
                run_quietly(interrupted)
            except ConfigError:
                pass
            else:
                raise AssertionError('The simulated search interruption did not propagate')
        assert len(group_dirs) == 2 and all(not directory.exists() for directory in group_dirs)
        assert snapshot(path) == before
        print('PASS: interrupted mixed-cutoff searches preserve existing annotations and remove temporary groups', flush=True)

        # Exercise the actual programs so metagenomics-full covers argument parsing too.
        cli_tmp = root / 'cli-tmp'
        cli_tmp.mkdir()
        env = os.environ.copy()
        env['PYTHONPATH'] = str(Path(__file__).resolve().parents[2]) + os.pathsep + env.get('PYTHONPATH', '')
        env['TMPDIR'] = str(cli_tmp)
        env['PYTHONDONTWRITEBYTECODE'] = '1'

        def cli(module, *args, fail=False):
            result = subprocess.run([sys.executable, '-m', 'anvio.cli.' + module, *map(str, args)],
                                    capture_output=True, text=True, env=env)
            if fail:
                assert result.returncode != 0, (module, args, result.stdout, result.stderr)
            else:
                assert result.returncode == 0, f"{module} {args}\n{result.stdout}\n{result.stderr}"
            return result.stdout + result.stderr

        multi = root / 'multi.faa'
        multi.write_text(''.join(f'>sp|P{i:05}|REF_{i} Reference {i}\n{sequence}\n' for i in range(1, 8)))
        cli_sources = root / 'cli-sources.tsv'
        cli_sources.write_text(f'# CLI sources\nname\tpath\tcompanion_fasta\n'
                                f'Models\t{profiles}\t{proteins["SwissProt"]}\n'
                                f'Multi\t{multi}\n')
        cli_data = root / 'cli-data'
        cli('setup_user_annotation_db', '--input-tsv', cli_sources, '--annotation-db-dir', cli_data,
            '--min-e-value', '1e-8')
        manifest = json.loads((cli_data / 'manifest.json').read_text())
        assert manifest['Multi']['type'] == 'fasta'
        assert manifest['Models']['companion_diamond']['type'] == 'fasta'
        assert '-E 1e-08' in manifest['Models']['cutoff_groups']
        assert manifest['Models']['cutoff_groups']['--cut_tc'] == ['ModelTC.hmm']
        assert manifest['Models']['cutoff_groups']['--cut_ga'] == ['ModelGA.hmm']
        assert manifest['Models']['cutoff_groups']['--cut_nc'] == ['ModelNC.hmm']
        hmm_dir = cli_data / manifest['Models']['hmm_dir']
        metadata = utils.get_TAB_delimited_file_as_dictionary(str(hmm_dir / 'genes.txt'))
        assert metadata['ModelTC.hmm']['accession'] == 'PF99999.23'
        for filename, value in (('kind.txt', 'user_annotation'), ('target.txt', 'AA:GENE')):
            assert (hmm_dir / filename).read_text().strip() == value
        assert (hmm_dir / 'reference.txt').is_file()
        with gzip.open(hmm_dir / 'genes.hmm.gz', 'rt') as f:
            prepared_models = f.read()
        assert 'PF99999.23.hmm' not in prepared_models and 'ModelTC.hmm' in prepared_models
        # Also validate the plain HMM input path; source detection does not require an extension.
        plain = root / 'plain_profiles'
        plain.write_text(''.join(models))
        plain_sources = root / 'plain.tsv'
        plain_sources.write_text(f'Plain\t{plain}\n')
        cli('setup_user_annotation_db', '--input-tsv', plain_sources, '--annotation-db-dir', root / 'plain-data')
        plain_manifest = json.loads((root / 'plain-data' / 'manifest.json').read_text())
        assert f"-E {anvio.K('min-e-value')['default']}" in plain_manifest['Plain']['cutoff_groups']

        # A programming error during setup must propagate, and the caller's logger is restored.
        broken_sources = root / 'broken-setup.tsv'
        broken_sources.write_text(f'Broken\t{proteins["SwissProt"]}\n')
        original_log = str(root / 'caller.log')
        caller_run = quiet_run()
        caller_run.log_file_path = original_log
        broken_setup = UserAnnotationDBSetup(argparse.Namespace(input_tsv=str(broken_sources),
                                                                 annotation_db_dir=str(root / 'broken-setup'), num_threads=1),
                                             run=caller_run, progress=quiet_progress())
        with mock.patch('anvio.user_annotation.Diamond.makedb', side_effect=KeyError('Simulated programming error')):
            try:
                broken_setup.process()
            except KeyError:
                pass
            else:
                raise AssertionError('Setup hid a programming error')
        assert caller_run.log_file_path == original_log and broken_setup.progress.pid is None
        assert not list(cli_data.rglob('*.log'))
        print('PASS: setup CLI uses --annotation-db-dir, native TSV parsing, FASTA types and a configurable HMM fallback', flush=True)

        cli_db = root / 'CLI.db'
        shutil.copy2(base, cli_db)
        cutoffs = root / 'cutoffs.tsv'
        cutoffs.write_text('database\tmodel\tseq_tc\tdom_tc\nModels\tModelTC.hmm\t0.004\t0.003\n')
        terminal_output = cli('run_user_annotation', '-c', cli_db, '--annotation-db-dir', cli_data,
                              '--min-e-value', '1e-12', '--max-target-seqs', '2', '--cut-tc', cutoffs,
                              '--hmmer-program', 'hmmsearch')
        hits, sources = snapshot(cli_db)
        assert {'Models_HMM', 'Models_DIAMOND', 'Multi_DIAMOND'} <= sources
        assert len([hit for hit in hits.values() if hit['source'] == 'Multi_DIAMOND']) == 2
        assert 'TF00001.2' in {hit['accession'] for hit in hits.values() if hit['source'] == 'Models_HMM'}
        assert terminal_output.count('Eddy') == 1, terminal_output
        assert terminal_output.count('Buchfink') == 1, terminal_output
        assert not list(cli_tmp.rglob('*diamond_blastp.log'))
        assert not (cli_data / 'logs').exists()
        database = dbops.ContigsDatabase(str(cli_db), run=quiet_run(), progress=quiet_progress())
        try:
            assert database.db.get_row_counts_from_table(t.hmm_hits_table_name) == 0
            assert database.db.get_row_counts_from_table(t.hmm_hits_info_table_name) == 0
        finally:
            database.disconnect()
        print('PASS: annotation CLI retains multiple targets, applies HMM fallback overrides, cites each engine once and removes successful logs', flush=True)

        single_db = root / 'SINGLE.db'
        shutil.copy2(base, single_db)
        cli('run_user_annotation', '-c', single_db, '--annotation-db-dir', cli_data, '--database', 'Multi')
        assert len([hit for hit in snapshot(single_db)[0].values() if hit['source'] == 'Multi_DIAMOND']) == 1
        cli('run_user_annotation', '-c', single_db, '--annotation-db-dir', cli_data, '--database', 'Multi',
            '--force-overwrite', '--max-target-seqs', '8')
        assert len(snapshot(single_db)[0]) == 7
        cli('run_user_annotation', '-c', single_db, '--annotation-db-dir', cli_data, '--database', 'Multi',
            '--force-overwrite', '--max-target-seqs', '0', '--max-hsps', '0')
        assert {f'P{i:05}' for i in range(1, 8)} == {hit['accession'] for hit in snapshot(single_db)[0].values()}
        cli('run_user_annotation', '-c', single_db, '--annotation-db-dir', cli_data, '--database', 'Multi',
            '--force-overwrite', '--debug')
        assert list(cli_tmp.rglob('*diamond_blastp.log'))
        print('PASS: default target count remains one; --debug retains logs in temporary storage', flush=True)

        cutoffs.write_text('Models\tModelTC.hmm: 1.0\n')
        cli('run_user_annotation', '-c', single_db, '--annotation-db-dir', cli_data, '--cut-tc', cutoffs, fail=True)
        cli('setup_user_annotation_db', '--input-tsv', cli_sources, '--output-dir', root / 'obsolete', fail=True)
        manifest['Multi']['type'] = 'diamond'
        (cli_data / 'manifest.json').write_text(json.dumps(manifest))
        cli('run_user_annotation', '-c', single_db, '--annotation-db-dir', cli_data, '--database', 'Multi',
            '--force-overwrite')
        assert 'Multi_DIAMOND' in snapshot(single_db)[1]
        print('PASS: obsolete colon and output-dir syntax is rejected; legacy DIAMOND manifests remain readable', flush=True)

        check_inputs(cli, root, profiles, proteins['SwissProt'], sequence)
        check_management(cli, root, cli_data, cli_sources)
        check_rejections(cli, root, cli_data, cli_db)
        check_cutoff_warnings(cli, root, cli_data, cli_db)
        check_storage(cli, root, cli_data, cli_db, cli_tmp)


if __name__ == '__main__':
    main()
