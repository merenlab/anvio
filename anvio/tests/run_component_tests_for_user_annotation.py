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
    with tempfile.TemporaryDirectory(prefix='anvio_annotation_design_') as temp:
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
                                              ('ModelGA.hmm', 'GA', None)]:
            path = root / f'{model_name}.profile'
            subprocess.run(['hmmbuild', '--amino', '-n', model_name, str(path), str(proteins['SwissProt'])], check=True, capture_output=True)
            lines = path.read_text().splitlines(keepends=True)
            if accession:
                name_line = next(i for i, line in enumerate(lines) if line.startswith('NAME'))
                lines.insert(name_line + 1, f'ACC   {accession}\n')
            hmm_line = next(i for i, line in enumerate(lines) if line.startswith('HMM '))
            lines.insert(hmm_line, f'{cutoff}    1.0  1.0;\n')
            models.append(''.join(lines))
        profiles = root / 'models.hmm.gz'
        with gzip.open(profiles, 'wt') as f:
            f.write(''.join(models))

        tsv = root / 'sources.tsv'
        tsv.write_text(f'Models\t{profiles}\t{proteins["SwissProt"]}\n'
                       + ''.join(f'{name}\t{path}\n' for name, path in proteins.items()))
        prepared = root / 'prepared'
        setup = UserAnnotationDBSetup(argparse.Namespace(input_tsv=str(tsv), output_dir=str(prepared), num_threads=1),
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
            assert {hit['accession'] for hit in hmm_hits} == {'PF99999.23', 'ModelGA'}, hmm_hits
            assert {hit['function'] for hit in hmm_hits} == {'ModelTC.hmm', 'ModelGA.hmm'}, hmm_hits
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


if __name__ == '__main__':
    main()
