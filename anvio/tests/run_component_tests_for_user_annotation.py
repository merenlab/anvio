"""Run custom annotation integration checks with DIAMOND and HMMER in temporary databases.

Run with Python 3.10 from an anvi'o development environment containing diamond,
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

import anvio.dbops as dbops
import anvio.tables as t
import anvio.terminal as terminal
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


def main():
    # Short temporary paths also accommodate macOS multiprocess AF_UNIX sockets.
    with tempfile.TemporaryDirectory(prefix='anvio_ua_', dir='/tmp') as temp:
        root = Path(temp)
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
        }
        proteins = {}
        for name, (identifier, accession) in identifiers.items():
            path = root / f'{name}.faa'
            path.write_text(f'>{identifier} Description of {name}\n{sequence}\n')
            proteins[name] = path

        models = []
        for model_name, cutoff, accession in [('ModelTC.hmm', 'TC', 'PF99999.23.hmm.gz'),
                                              ('ModelGA.hmm', 'GA', None),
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
            assert {hit['accession'] for hit in hmm_hits} == {'PF99999.23', 'ModelGA', 'TF00001.2'}, hmm_hits
            assert {hit['function'] for hit in hmm_hits} == {'ModelTC.hmm', 'ModelGA.hmm', 'ModelFallback.hmm'}, hmm_hits
            assert ('Models_DIAMOND' in sources) == companion, sources

        for program in ('hmmscan', 'hmmsearch'):
            path = root / f'{program}.db'
            shutil.copy2(base, path)
            runner = make_runner(path, program)
            runner.custom_tc_map = {'Models': {'ModelTC.hmm': (2.0, 2.0)}}
            run_quietly(runner)
            verify_ids(path)
            print(f'PASS: {program}, versioned HMM accessions, unchanged NAME/custom cutoffs, all DIAMOND formats and descriptions', flush=True)

        # Older prepared mappings must not reintroduce lossy identifiers.
        for name, (identifier, accession) in identifiers.items():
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

        def malformed_search(diamond):
            Path(diamond.tabular_output_path).write_text('malformed DIAMOND row\n')

        with mock.patch('anvio.user_annotation.Diamond.blastp', malformed_search):
            try:
                resumed.run_diamond_annotation('SwissProt', resumed.load_manifest()['SwissProt'])
            except ConfigError:
                pass
            else:
                raise AssertionError('Malformed output was accepted')
        assert snapshot(path) == before
        assert setup.run.log_file_path is None
        print('PASS: malformed DIAMOND output cannot erase previously stored annotations', flush=True)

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
        multi.write_text(f'>sp|P00001|REF_ONE First reference\n{sequence}\n'
                          f'>sp|P00002|REF_TWO Second reference\n{sequence}\n')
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
        print('PASS: annotation CLI retains multiple targets, applies HMM fallback overrides, cites each engine once and removes successful logs', flush=True)

        single_db = root / 'SINGLE.db'
        shutil.copy2(base, single_db)
        cli('run_user_annotation', '-c', single_db, '--annotation-db-dir', cli_data, '--database', 'Multi')
        assert len([hit for hit in snapshot(single_db)[0].values() if hit['source'] == 'Multi_DIAMOND']) == 1
        cli('run_user_annotation', '-c', single_db, '--annotation-db-dir', cli_data, '--database', 'Multi',
            '--force-overwrite', '--max-target-seqs', '0', '--max-hsps', '0')
        assert {'P00001', 'P00002'} <= {hit['accession'] for hit in snapshot(single_db)[0].values()}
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


if __name__ == '__main__':
    main()
