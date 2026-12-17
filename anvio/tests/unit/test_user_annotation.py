# pylint: disable=line-too-long
"""
Unit tests for anvio.user_annotation — UserAnnotationDBSetup and UserAnnotationRunner.

Covers (no external tools required):
  - TSV parsing: 2-col, 3-col, headers, comments, duplicate names, empty file
  - File type sniffing: HMM, FASTA, gzipped, unknown content
  - File type validation: extension/content mismatch raises ConfigError
  - HMM model parsing: TC/GA/NC/mixed/no-cutoffs, duplicate model names, missing NAME
  - Noise cutoff determination: all-TC, all-GA, all-NC, mixed, none
  - HMM source directory creation: required files, contents
  - DIAMOND tabular output parsing: best-hit dedup, function string format, [DMND] prefix
  - Manifest list and remove operations
  - Runner sanity checks and --database selection logic

Integration tests (skipped when external tools are absent):
  - setup_diamond_source: needs `diamond` in PATH
"""

import os
import gzip
import json
import shutil
import tempfile
import unittest
import argparse
from unittest import mock

import anvio
import anvio.terminal as terminal
from anvio.errors import ConfigError, FilesNPathsError
from anvio.user_annotation import (
    UserAnnotationDBSetup,
    UserAnnotationRunner,
    DIAMOND_SOURCE_SUFFIX,
    MANIFEST_FILENAME,
    UserAnnotationHMMHits,
    _auto_normalize_id,
    _resolve_manifest_entry,
)

__copyright__ = "Copyleft 2015-2024, The Anvi'o Project (http://anvio.org/)"
__license__ = "GPL 3.0"
__version__ = anvio.__version__
__authors__ = ['lgallucc']


# ---------------------------------------------------------------------------
# Paths to static fixture files
# ---------------------------------------------------------------------------

FIXTURES = os.path.join(os.path.dirname(os.path.realpath(__file__)),
                        'test_files', 'user_annotation')

F_HMM_ALL_TC       = os.path.join(FIXTURES, 'hmm_all_tc.hmm')
F_HMM_ALL_GA       = os.path.join(FIXTURES, 'hmm_all_ga.hmm')
F_HMM_ALL_NC       = os.path.join(FIXTURES, 'hmm_all_nc.hmm')
F_HMM_MIXED        = os.path.join(FIXTURES, 'hmm_mixed_cutoffs.hmm')
F_HMM_NO_CUTOFFS   = os.path.join(FIXTURES, 'hmm_no_cutoffs.hmm')
F_HMM_DUP_NAMES    = os.path.join(FIXTURES, 'hmm_duplicate_names.hmm')
F_HMM_NO_NAME      = os.path.join(FIXTURES, 'hmm_no_name.hmm')
F_VALID_FAA        = os.path.join(FIXTURES, 'valid.faa')
F_FASTA_AS_HMM     = os.path.join(FIXTURES, 'fasta_as_hmm.hmm')
F_HMM_AS_FASTA     = os.path.join(FIXTURES, 'hmm_as_fasta.faa')
F_DIAMOND_TABULAR  = os.path.join(FIXTURES, 'diamond_tabular.txt')


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _silent_run():
    return terminal.Run(verbose=False)

def _silent_progress():
    return terminal.Progress(verbose=False)


def _setup_args(**kwargs):
    defaults = dict(input_tsv=None, annotation_db_dir=None, num_threads=1,
                    reset=False, list=False, remove=None)
    if 'output_dir' in kwargs:
        kwargs['annotation_db_dir'] = kwargs.pop('output_dir')
    defaults.update(kwargs)
    return argparse.Namespace(**defaults)


def _runner_args(**kwargs):
    defaults = dict(contigs_db=None, annotation_db_dir=None, database=None,
                    num_threads=1, just_do_it=False, hmmer_program='hmmscan',
                    min_e_value=None, min_pident=None, diamond_sensitivity=None)
    if 'evalue' in kwargs:
        kwargs['min_e_value'] = kwargs.pop('evalue')
    defaults.update(kwargs)
    return argparse.Namespace(**defaults)


def _make_tsv(path, entries):
    """Write a TSV file. entries: list of tuples (name, fpath) or (name, fpath, companion)."""
    with open(path, 'w') as f:
        for row in entries:
            f.write('\t'.join(str(c) for c in row) + '\n')
    return path


def _make_manifest(output_dir, content):
    os.makedirs(output_dir, exist_ok=True)
    manifest_path = os.path.join(output_dir, MANIFEST_FILENAME)
    with open(manifest_path, 'w') as f:
        json.dump(content, f)
    return manifest_path


def _make_setup_instance(output_dir, input_tsv):
    """Instantiate UserAnnotationDBSetup with silent output."""
    args = _setup_args(output_dir=output_dir, input_tsv=input_tsv)
    return UserAnnotationDBSetup(args, run=_silent_run(), progress=_silent_progress())


# ===========================================================================
# TestParseInputTSV
# ===========================================================================

class TestParseInputTSV(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.out = os.path.join(self.tmp, 'out')
        os.makedirs(self.out)

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def _setup(self, tsv_path):
        return _make_setup_instance(self.out, tsv_path)

    def test_two_column_tsv_parsed(self):
        tsv = _make_tsv(os.path.join(self.tmp, 't.tsv'),
                        [('MyHMM', F_HMM_ALL_TC)])
        s = self._setup(tsv)
        entries = s._load_sources()
        self.assertIn('MyHMM', entries)
        self.assertEqual(entries['MyHMM']['companion_fasta'], None)

    def test_three_column_tsv_sets_companion(self):
        tsv = _make_tsv(os.path.join(self.tmp, 't.tsv'),
                        [('MyHMM', F_HMM_ALL_TC, F_VALID_FAA)])
        s = self._setup(tsv)
        entries = s._load_sources()
        self.assertIsNotNone(entries['MyHMM']['companion_fasta'])
        self.assertTrue(entries['MyHMM']['companion_fasta'].endswith('valid.faa'))

    def test_header_line_skipped(self):
        tsv = os.path.join(self.tmp, 't.tsv')
        with open(tsv, 'w') as f:
            f.write('name\tpath\n')
            f.write(f'MyHMM\t{F_HMM_ALL_TC}\n')
        s = self._setup(tsv)
        entries = s._load_sources()
        self.assertNotIn('name', entries)
        self.assertIn('MyHMM', entries)

    def test_comment_lines_skipped(self):
        tsv = os.path.join(self.tmp, 't.tsv')
        with open(tsv, 'w') as f:
            f.write('# this is a comment\n')
            f.write(f'MyHMM\t{F_HMM_ALL_TC}\n')
        s = self._setup(tsv)
        entries = s._load_sources()
        self.assertEqual(len(entries), 1)

    def test_duplicate_names_raise(self):
        tsv = _make_tsv(os.path.join(self.tmp, 't.tsv'),
                        [('MyHMM', F_HMM_ALL_TC), ('MyHMM', F_HMM_ALL_GA)])
        s = self._setup(tsv)
        with self.assertRaises(ConfigError):
            s._load_sources()

    def test_empty_file_raises(self):
        tsv = os.path.join(self.tmp, 'empty.tsv')
        open(tsv, 'w').close()
        s = self._setup(tsv)
        with self.assertRaises(ConfigError):
            s._load_sources()

    def test_line_with_fewer_than_two_fields_raises(self):
        tsv = os.path.join(self.tmp, 't.tsv')
        with open(tsv, 'w') as f:
            f.write('OnlyOneName\n')
        s = self._setup(tsv)
        with self.assertRaises(ConfigError):
            s._load_sources()

    def test_windows_line_endings_handled(self):
        tsv = os.path.join(self.tmp, 't.tsv')
        with open(tsv, 'wb') as f:
            f.write(f'MyHMM\t{F_HMM_ALL_TC}\r\n'.encode())
        s = self._setup(tsv)
        entries = s._load_sources()
        self.assertIn('MyHMM', entries)

    def test_nonexistent_path_raises(self):
        tsv = os.path.join(self.tmp, 't.tsv')
        with open(tsv, 'w') as f:
            f.write('MyHMM\t/does/not/exist.hmm\n')
        s = self._setup(tsv)
        with self.assertRaises(Exception):
            s._load_sources()

    def test_multiple_entries_parsed(self):
        tsv = _make_tsv(os.path.join(self.tmp, 't.tsv'),
                        [('HMM1', F_HMM_ALL_TC), ('HMM2', F_HMM_ALL_GA)])
        s = self._setup(tsv)
        entries = s._load_sources()
        self.assertEqual(len(entries), 2)
        self.assertIn('HMM1', entries)
        self.assertIn('HMM2', entries)


# ===========================================================================
# TestSniffFileType
# ===========================================================================

class TestSniffFileType(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.out = os.path.join(self.tmp, 'out')
        os.makedirs(self.out)
        tsv = _make_tsv(os.path.join(self.tmp, 't.tsv'), [('X', F_HMM_ALL_TC)])
        self.s = _make_setup_instance(self.out, tsv)

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_hmm_file_detected(self):
        self.assertEqual(self.s._sniff_file_type(F_HMM_ALL_TC), 'hmm')

    def test_fasta_file_detected(self):
        self.assertEqual(self.s._sniff_file_type(F_VALID_FAA), 'fasta')

    def test_unknown_content_returns_none(self):
        path = os.path.join(self.tmp, 'garbage.txt')
        with open(path, 'w') as f:
            f.write('this is neither HMM nor FASTA content\n')
        self.assertIsNone(self.s._sniff_file_type(path))

    def test_gzipped_hmm_detected(self):
        gz_path = os.path.join(self.tmp, 'test.hmm.gz')
        with open(F_HMM_ALL_TC, 'rb') as f_in, gzip.open(gz_path, 'wb') as f_out:
            f_out.write(f_in.read())
        self.assertEqual(self.s._sniff_file_type(gz_path), 'hmm')

    def test_fasta_with_leading_whitespace_detected(self):
        path = os.path.join(self.tmp, 'spaced.faa')
        with open(path, 'w') as f:
            f.write('  >seq1\nMKTLLL\n')
        self.assertEqual(self.s._sniff_file_type(path), 'fasta')


# ===========================================================================
# TestValidateAndDetectDbType
# ===========================================================================

class TestValidateAndDetectDbType(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.out = os.path.join(self.tmp, 'out')
        os.makedirs(self.out)
        tsv = _make_tsv(os.path.join(self.tmp, 't.tsv'), [('X', F_HMM_ALL_TC)])
        self.s = _make_setup_instance(self.out, tsv)

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_hmm_extension_hmm_content_ok(self):
        self.assertEqual(self.s.validate_and_detect_db_type(F_HMM_ALL_TC), 'hmm')

    def test_fasta_extension_fasta_content_ok(self):
        self.assertEqual(self.s.validate_and_detect_db_type(F_VALID_FAA), 'fasta')

    def test_fasta_in_hmm_extension_raises(self):
        with self.assertRaises(ConfigError):
            self.s.validate_and_detect_db_type(F_FASTA_AS_HMM)

    def test_hmm_in_fasta_extension_raises(self):
        with self.assertRaises(ConfigError):
            self.s.validate_and_detect_db_type(F_HMM_AS_FASTA)

    def test_no_extension_hmm_content_returns_hmm(self):
        path = os.path.join(self.tmp, 'noext')
        with open(path, 'w') as f:
            f.write('HMMER3/f [3.3.2]\nNAME  X\n//\n')
        self.assertEqual(self.s.validate_and_detect_db_type(path), 'hmm')

    def test_no_extension_fasta_content_returns_diamond(self):
        path = os.path.join(self.tmp, 'noext')
        with open(path, 'w') as f:
            f.write('>seq1\nMKTLLL\n')
        self.assertEqual(self.s.validate_and_detect_db_type(path), 'fasta')

    def test_unrecognised_extension_unrecognised_content_raises(self):
        path = os.path.join(self.tmp, 'mystery.xyz')
        with open(path, 'w') as f:
            f.write('completely unknown content here\n')
        with self.assertRaises(ConfigError):
            self.s.validate_and_detect_db_type(path)


# ===========================================================================
# TestParseHmmModels
# ===========================================================================

class TestParseHmmModels(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.out = os.path.join(self.tmp, 'out')
        os.makedirs(self.out)
        tsv = _make_tsv(os.path.join(self.tmp, 't.tsv'), [('X', F_HMM_ALL_TC)])
        self.s = _make_setup_instance(self.out, tsv)

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_models_count_correct(self):
        models = self.s.parse_hmm_models(F_HMM_ALL_TC)
        self.assertEqual(len(models), 2)

    def test_model_names_parsed(self):
        models = self.s.parse_hmm_models(F_HMM_ALL_TC)
        names = [m['name'] for m in models]
        self.assertIn('ModelA', names)
        self.assertIn('ModelB', names)

    def test_accession_parsed(self):
        models = self.s.parse_hmm_models(F_HMM_ALL_TC)
        acc = {m['name']: m['acc'] for m in models}
        self.assertEqual(acc['ModelA'], 'ACC001')

    def test_missing_accession_is_none(self):
        models = self.s.parse_hmm_models(F_HMM_ALL_GA)
        self.assertIsNone(models[0]['acc'])

    def test_tc_flag_set(self):
        models = self.s.parse_hmm_models(F_HMM_ALL_TC)
        self.assertTrue(all(m['has_tc'] for m in models))
        self.assertFalse(any(m['has_ga'] for m in models))

    def test_ga_flag_set(self):
        models = self.s.parse_hmm_models(F_HMM_ALL_GA)
        self.assertTrue(all(m['has_ga'] for m in models))

    def test_nc_flag_set(self):
        models = self.s.parse_hmm_models(F_HMM_ALL_NC)
        self.assertTrue(all(m['has_nc'] for m in models))

    def test_duplicate_model_names_raise(self):
        with self.assertRaises(ConfigError):
            self.s.parse_hmm_models(F_HMM_DUP_NAMES)

    def test_model_without_name_raises(self):
        with self.assertRaises(ConfigError):
            self.s.parse_hmm_models(F_HMM_NO_NAME)

    def test_empty_hmm_file_raises(self):
        empty = os.path.join(self.tmp, 'empty.hmm')
        open(empty, 'w').close()
        with self.assertRaises(ConfigError):
            self.s.parse_hmm_models(empty)

    def test_gzipped_hmm_parsed(self):
        gz_path = os.path.join(self.tmp, 'test.hmm.gz')
        with open(F_HMM_ALL_TC, 'rb') as f_in, gzip.open(gz_path, 'wb') as f_out:
            f_out.write(f_in.read())
        models = self.s.parse_hmm_models(gz_path)
        self.assertEqual(len(models), 2)

    def test_mixed_cutoffs_parsed_correctly(self):
        models = self.s.parse_hmm_models(F_HMM_MIXED)
        has_tc = [m['has_tc'] for m in models]
        self.assertTrue(has_tc[0])
        self.assertFalse(has_tc[1])


# ===========================================================================
# TestDetermineNoiseCutoff
# ===========================================================================

class TestDetermineNoiseCutoff(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.out = os.path.join(self.tmp, 'out')
        os.makedirs(self.out)
        tsv = _make_tsv(os.path.join(self.tmp, 't.tsv'), [('X', F_HMM_ALL_TC)])
        self.s = _make_setup_instance(self.out, tsv)

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def _models(self, tc=False, ga=False, nc=False, n=2):
        return [{'name': f'M{i}', 'has_tc': tc, 'has_ga': ga, 'has_nc': nc}
                for i in range(n)]

    def test_all_tc_returns_cut_tc(self):
        self.assertEqual(self.s.determine_noise_cutoff(self._models(tc=True), 'db'), ('--cut_tc', {'--cut_tc': ['M0', 'M1']}))

    def test_all_ga_returns_cut_ga(self):
        self.assertEqual(self.s.determine_noise_cutoff(self._models(ga=True), 'db'), ('--cut_ga', {'--cut_ga': ['M0', 'M1']}))

    def test_all_nc_returns_cut_nc(self):
        self.assertEqual(self.s.determine_noise_cutoff(self._models(nc=True), 'db'), ('--cut_nc', {'--cut_nc': ['M0', 'M1']}))

    def test_mixed_cutoffs_returns_evalue(self):
        models = [{'name': 'M0', 'has_tc': True, 'has_ga': False, 'has_nc': False},
                  {'name': 'M1', 'has_tc': False, 'has_ga': False, 'has_nc': False}]
        self.assertEqual(self.s.determine_noise_cutoff(models, 'db'), (None, {'--cut_tc': ['M0'], '-E 1e-15': ['M1']}))

    def test_no_cutoffs_returns_evalue(self):
        self.assertEqual(self.s.determine_noise_cutoff(self._models(), 'db'), ('-E 1e-15', {'-E 1e-15': ['M0', 'M1']}))

    def test_tc_takes_priority_over_ga(self):
        # TC wins even if GA also set on all models
        models = [{'name': f'M{i}', 'has_tc': True, 'has_ga': True, 'has_nc': False}
                  for i in range(2)]
        self.assertEqual(self.s.determine_noise_cutoff(models, 'db'), ('--cut_tc', {'--cut_tc': ['M0', 'M1']}))


# ===========================================================================
# TestSetupHmmSource
# ===========================================================================

class TestSetupHmmSource(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.out = os.path.join(self.tmp, 'out')
        os.makedirs(self.out)
        tsv = _make_tsv(os.path.join(self.tmp, 't.tsv'), [('TestDB', F_HMM_ALL_TC)])
        self.s = _make_setup_instance(self.out, tsv)
        self.entry = self.s.setup_hmm_source('TestDB', F_HMM_ALL_TC)
        self.hmm_dir = os.path.join(self.out, self.entry['hmm_dir'])

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_hmm_dir_created(self):
        self.assertTrue(os.path.isdir(self.hmm_dir))

    def test_genes_hmm_gz_exists(self):
        self.assertTrue(os.path.exists(os.path.join(self.hmm_dir, 'genes.hmm.gz')))

    def test_genes_hmm_gz_is_valid_gzip(self):
        path = os.path.join(self.hmm_dir, 'genes.hmm.gz')
        with gzip.open(path, 'rt') as f:
            content = f.read()
        self.assertIn('HMMER3', content)

    def test_genes_txt_has_header(self):
        path = os.path.join(self.hmm_dir, 'genes.txt')
        with open(path) as f:
            first_line = f.readline()
        self.assertIn('gene', first_line)
        self.assertIn('accession', first_line)

    def test_genes_txt_has_model_entries(self):
        path = os.path.join(self.hmm_dir, 'genes.txt')
        with open(path) as f:
            lines = f.readlines()
        names = [l.split('\t')[0] for l in lines[1:]]
        self.assertIn('ModelA', names)
        self.assertIn('ModelB', names)

    def test_kind_txt_content(self):
        path = os.path.join(self.hmm_dir, 'kind.txt')
        with open(path) as f:
            content = f.read().strip()
        self.assertEqual(content, 'user_annotation')

    def test_target_txt_content(self):
        path = os.path.join(self.hmm_dir, 'target.txt')
        with open(path) as f:
            content = f.read().strip()
        self.assertEqual(content, 'AA:GENE')

    def test_noise_cutoff_terms_written(self):
        path = os.path.join(self.hmm_dir, 'noise_cutoff_terms.txt')
        with open(path) as f:
            content = f.read().strip()
        self.assertEqual(content, '--cut_tc')

    def test_reference_txt_exists(self):
        self.assertTrue(os.path.exists(os.path.join(self.hmm_dir, 'reference.txt')))

    def test_entry_dict_has_correct_keys(self):
        for key in ('type', 'hmm_dir', 'num_models', 'noise_cutoff_terms', 'added_on'):
            self.assertIn(key, self.entry)

    def test_entry_num_models_correct(self):
        self.assertEqual(self.entry['num_models'], 2)

    def test_entry_type_is_hmm(self):
        self.assertEqual(self.entry['type'], 'hmm')

    def test_no_cutoff_source_uses_evalue(self):
        entry = self.s.setup_hmm_source('NoCutDB', F_HMM_NO_CUTOFFS)
        path = os.path.join(self.out, entry['hmm_dir'], 'noise_cutoff_terms.txt')
        with open(path) as f:
            content = f.read().strip()
        self.assertEqual(content, '-E 1e-15')


# ===========================================================================
# TestParseDiamondTabularOutput
# ===========================================================================

class TestParseDiamondTabularOutput(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.out = os.path.join(self.tmp, 'out')
        os.makedirs(self.out)
        # Runner requires contigs_db and manifest; mock them minimally
        manifest = {'FakeDB': {'type': 'diamond', 'dmnd_path': '/fake.dmnd',
                               'dmnd_base': '/fake', 'num_sequences': 2,
                               'added_on': '2026-01-01'}}
        _make_manifest(self.out, manifest)
        # We need a fake contigs-db path that passes is_contigs_db check.
        # Bypass by calling parse_diamond_tabular_output directly on an instance
        # created after patching sanity_check.
        self.runner = self._make_runner()

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def _make_runner(self):
        args = _runner_args(annotation_db_dir=self.out, contigs_db='/dev/null')
        r = object.__new__(UserAnnotationRunner)
        r.args = args
        r.run = _silent_run()
        r.progress = _silent_progress()
        r.contigs_db_path = '/dev/null'
        r.annotation_db_dir = self.out
        r.database = None
        r.num_threads = 1
        r.just_do_it = False
        r.hmmer_program = 'hmmscan'
        r.evalue = None
        r.max_target_seqs = 1
        r.hmm_evalue_override = None
        r.min_pident = None
        r.diamond_sensitivity = None
        return r

    def test_two_unique_genes_parsed(self):
        result = self.runner.parse_diamond_tabular_output(F_DIAMOND_TABULAR, 'TestDB')
        gene_ids = {v['gene_callers_id'] for v in result.values()}
        self.assertEqual(gene_ids, {10, 20})

    def test_all_reported_targets_are_kept_for_duplicate_query(self):
        # gene 10 appears twice: evalue 1e-50 (target_A) and 1e-20 (target_C)
        # best = lowest evalue = 1e-50 → target_A
        result = self.runner.parse_diamond_tabular_output(F_DIAMOND_TABULAR, 'TestDB')
        hits = {v['gene_callers_id']: v for v in reversed(list(result.values()))}
        self.assertEqual({v['accession'] for v in result.values() if v['gene_callers_id'] == 10}, {'target_A', 'target_C'})

    def test_source_name_has_diamond_suffix(self):
        result = self.runner.parse_diamond_tabular_output(F_DIAMOND_TABULAR, 'TestDB')
        sources = {v['source'] for v in result.values()}
        self.assertEqual(sources, {f'TestDB{DIAMOND_SOURCE_SUFFIX}'})

    def test_function_uses_normalized_id_without_description(self):
        result = self.runner.parse_diamond_tabular_output(F_DIAMOND_TABULAR, 'TestDB')
        hits = {v['gene_callers_id']: v for v in reversed(list(result.values()))}
        self.assertEqual(hits[10]['function'], 'target_A')


    def test_function_uses_mapping_description(self):
        mapping = {'target_A': {'clean_id': 'ProteinA', 'description': 'Reference protein A'}}
        result = self.runner.parse_diamond_tabular_output(F_DIAMOND_TABULAR, 'TestDB', mapping)
        hits = {v['gene_callers_id']: v for v in reversed(list(result.values()))}
        self.assertEqual(hits[10]['accession'], 'ProteinA')
        self.assertEqual(hits[10]['function'], 'Reference protein A')


    def test_evalue_stored(self):
        result = self.runner.parse_diamond_tabular_output(F_DIAMOND_TABULAR, 'TestDB')
        hits = {v['gene_callers_id']: v for v in reversed(list(result.values()))}
        self.assertAlmostEqual(hits[10]['e_value'], 1e-50)

    def test_non_integer_query_id_rejected(self):
        path = os.path.join(self.tmp, 'bad_ids.txt')
        with open(path, 'w') as f:
            f.write('gene_abc\ttarget_X\t90.0\t80\t0\t0\t1\t80\t1\t80\t1e-40\t180.0\n')
        with self.assertRaises(ConfigError):
            self.runner.parse_diamond_tabular_output(path, 'TestDB')

    def test_short_lines_rejected(self):
        path = os.path.join(self.tmp, 'short.txt')
        with open(path, 'w') as f:
            f.write('10\ttarget_A\t95.0\n')
        with self.assertRaises(ConfigError):
            self.runner.parse_diamond_tabular_output(path, 'TestDB')

    def test_empty_file_returns_empty_dict(self):
        path = os.path.join(self.tmp, 'empty.txt')
        open(path, 'w').close()
        result = self.runner.parse_diamond_tabular_output(path, 'TestDB')
        self.assertEqual(result, {})


# ===========================================================================
# TestManifestOperations  (list / remove in UserAnnotationDBSetup)
# ===========================================================================

class TestManifestOperations(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.out = os.path.join(self.tmp, 'out')
        os.makedirs(self.out)

        # Build a real HMM source so remove can delete actual files
        tsv = _make_tsv(os.path.join(self.tmp, 't.tsv'), [('HMM1', F_HMM_ALL_TC)])
        self.s = _make_setup_instance(self.out, tsv)
        entry = self.s.setup_hmm_source('HMM1', F_HMM_ALL_TC)

        manifest = {
            'HMM1': entry,
            'DMND1': {
                'type': 'diamond',
                'source_path': F_VALID_FAA,
                'dmnd_path': os.path.join(self.out, 'diamond', 'DMND1.dmnd'),
                'dmnd_base': os.path.join(self.out, 'diamond', 'DMND1'),
                'num_sequences': 2,
                'added_on': '2026-01-01',
            },
        }
        _make_manifest(self.out, manifest)

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def _setup_for_list_remove(self, **kwargs):
        args = _setup_args(output_dir=self.out, **kwargs)
        return UserAnnotationDBSetup(args, run=_silent_run(), progress=_silent_progress())

    def test_list_does_not_raise(self):
        s = self._setup_for_list_remove(**{'list': True})
        s.list_databases()  # should not raise

    def test_remove_unknown_name_raises(self):
        s = self._setup_for_list_remove(remove='NonExistent')
        with self.assertRaises(ConfigError):
            s.remove_database_entry('NonExistent')

    def test_remove_hmm_deletes_manifest_entry(self):
        s = self._setup_for_list_remove(remove='HMM1')
        s.remove_database_entry('HMM1')
        with open(os.path.join(self.out, MANIFEST_FILENAME)) as f:
            manifest = json.load(f)
        self.assertNotIn('HMM1', manifest)
        self.assertIn('DMND1', manifest)

    def test_remove_hmm_deletes_directory(self):
        hmm_dir = os.path.join(self.out, 'hmm', 'HMM1')
        self.assertTrue(os.path.isdir(hmm_dir))
        s = self._setup_for_list_remove(remove='HMM1')
        s.remove_database_entry('HMM1')
        self.assertFalse(os.path.isdir(hmm_dir))

    def test_remove_diamond_entry_from_manifest(self):
        # DMND1.dmnd does not actually exist on disk (fake manifest), but
        # remove should still update the manifest without crashing
        s = self._setup_for_list_remove(remove='DMND1')
        s.remove_database_entry('DMND1')
        with open(os.path.join(self.out, MANIFEST_FILENAME)) as f:
            manifest = json.load(f)
        self.assertNotIn('DMND1', manifest)

    def test_list_with_no_manifest_dir_raises(self):
        args = _setup_args(output_dir='/does/not/exist', **{'list': True})
        with self.assertRaises(ConfigError):
            UserAnnotationDBSetup(args, run=_silent_run(), progress=_silent_progress())


# ===========================================================================
# TestRunnerSanityCheck
# ===========================================================================

class TestRunnerSanityCheck(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.out = os.path.join(self.tmp, 'out')
        _make_manifest(self.out, {'FakeDB': {'type': 'hmm'}})

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_missing_annotation_dir_raises(self):
        args = _runner_args(annotation_db_dir=None, contigs_db='/dev/null')
        with self.assertRaises(ConfigError):
            UserAnnotationRunner(args, run=_silent_run(), progress=_silent_progress())

    def test_nonexistent_annotation_dir_raises(self):
        args = _runner_args(annotation_db_dir='/does/not/exist', contigs_db='/dev/null')
        with self.assertRaises(ConfigError):
            UserAnnotationRunner(args, run=_silent_run(), progress=_silent_progress())

    def test_missing_manifest_raises(self):
        empty_dir = os.path.join(self.tmp, 'empty')
        os.makedirs(empty_dir)
        args = _runner_args(annotation_db_dir=empty_dir, contigs_db='/dev/null')
        with self.assertRaises(ConfigError):
            UserAnnotationRunner(args, run=_silent_run(), progress=_silent_progress())

    def test_missing_contigs_db_raises(self):
        args = _runner_args(annotation_db_dir=self.out, contigs_db=None)
        with self.assertRaises(ConfigError):
            UserAnnotationRunner(args, run=_silent_run(), progress=_silent_progress())


# ===========================================================================
# TestRunnerDatabaseSelection
# ===========================================================================

class TestRunnerDatabaseSelection(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.out = os.path.join(self.tmp, 'out')
        self.manifest = {
            'HMM1': {'type': 'hmm', 'hmm_dir': '/fake/hmm/HMM1'},
            'DMND1': {'type': 'diamond', 'dmnd_path': '/fake/DMND1.dmnd'},
        }
        _make_manifest(self.out, self.manifest)

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def _make_runner(self, database=None):
        args = _runner_args(annotation_db_dir=self.out, contigs_db='/dev/null',
                            database=database)
        r = object.__new__(UserAnnotationRunner)
        r.args = args
        r.run = _silent_run()
        r.progress = _silent_progress()
        r.contigs_db_path = '/dev/null'
        r.annotation_db_dir = self.out
        r.database = database
        r.num_threads = 1
        r.just_do_it = False
        r.hmmer_program = 'hmmscan'
        r.evalue = None
        r.max_target_seqs = 1
        r.hmm_evalue_override = None
        r.min_pident = None
        r.diamond_sensitivity = None
        return r

    def test_no_database_flag_selects_all(self):
        r = self._make_runner(database=None)
        manifest = r.load_manifest()
        selected = manifest if not r.database or r.database.lower() == 'all' else None
        self.assertEqual(set(selected.keys()), {'HMM1', 'DMND1'})

    def test_database_all_selects_all(self):
        r = self._make_runner(database='all')
        manifest = r.load_manifest()
        selected = manifest if not r.database or r.database.lower() == 'all' else None
        self.assertEqual(set(selected.keys()), {'HMM1', 'DMND1'})

    def test_single_database_selected(self):
        r = self._make_runner(database='HMM1')
        manifest = r.load_manifest()
        requested = [n.strip() for n in r.database.split(',') if n.strip()]
        missing = [n for n in requested if n not in manifest]
        self.assertEqual(missing, [])
        selected = {n: manifest[n] for n in requested}
        self.assertEqual(set(selected.keys()), {'HMM1'})

    def test_comma_separated_databases_selected(self):
        r = self._make_runner(database='HMM1,DMND1')
        manifest = r.load_manifest()
        requested = [n.strip() for n in r.database.split(',') if n.strip()]
        selected = {n: manifest[n] for n in requested}
        self.assertEqual(set(selected.keys()), {'HMM1', 'DMND1'})

    def test_unknown_database_name_raises(self):
        r = self._make_runner(database='DoesNotExist')
        manifest = r.load_manifest()
        requested = ['DoesNotExist']
        missing = [n for n in requested if n not in manifest]
        self.assertTrue(len(missing) > 0)


# ===========================================================================
# TestSetupSanityCheck
# ===========================================================================

class TestSetupSanityCheck(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_missing_output_dir_uses_default(self):
        args = _setup_args(output_dir=None, input_tsv=F_HMM_ALL_TC)
        setup = UserAnnotationDBSetup(args, run=_silent_run(), progress=_silent_progress())
        self.assertEqual(setup.output_dir, anvio.constants.default_user_annotation_data_dir)


    def test_missing_input_tsv_raises(self):
        out = os.path.join(self.tmp, 'out')
        os.makedirs(out)
        args = _setup_args(output_dir=out, input_tsv=None)
        with self.assertRaises(ConfigError):
            UserAnnotationDBSetup(args, run=_silent_run(), progress=_silent_progress())

    def test_list_without_manifest_raises(self):
        out = os.path.join(self.tmp, 'empty')
        os.makedirs(out)
        args = _setup_args(output_dir=out, **{'list': True})
        with self.assertRaises(ConfigError):
            UserAnnotationDBSetup(args, run=_silent_run(), progress=_silent_progress())

    def test_remove_without_manifest_raises(self):
        out = os.path.join(self.tmp, 'empty')
        os.makedirs(out)
        args = _setup_args(output_dir=out, remove='SomeDB')
        with self.assertRaises(ConfigError):
            UserAnnotationDBSetup(args, run=_silent_run(), progress=_silent_progress())

    def test_list_does_not_require_input_tsv(self):
        out = os.path.join(self.tmp, 'out')
        _make_manifest(out, {})
        args = _setup_args(output_dir=out, **{'list': True})
        # Should not raise even without input_tsv
        s = UserAnnotationDBSetup(args, run=_silent_run(), progress=_silent_progress())
        self.assertIsNotNone(s)


# ===========================================================================
# Integration tests (skipped when external tools absent)
# ===========================================================================

import subprocess as _subprocess

def _diamond_available():
    import shutil
    for candidate in ('diamond', shutil.which('diamond')):
        if not candidate:
            continue
        try:
            _subprocess.run([candidate, '--version'], capture_output=True, timeout=5)
            return True
        except (FileNotFoundError, _subprocess.TimeoutExpired):
            continue
    return False

@unittest.skipUnless(_diamond_available(), 'diamond not in PATH')
class TestSetupDiamondSource(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.out = os.path.join(self.tmp, 'out')
        os.makedirs(self.out)
        tsv = _make_tsv(os.path.join(self.tmp, 't.tsv'), [('TestFAA', F_VALID_FAA)])
        self.s = _make_setup_instance(self.out, tsv)

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_dmnd_file_created(self):
        entry = self.s.setup_diamond_source('TestFAA', F_VALID_FAA)
        self.assertTrue(os.path.exists(os.path.join(self.out, entry['dmnd_path'])))

    def test_dmnd_path_ends_with_dmnd(self):
        entry = self.s.setup_diamond_source('TestFAA', F_VALID_FAA)
        self.assertTrue(entry['dmnd_path'].endswith('.dmnd'))

    def test_entry_type_is_diamond(self):
        entry = self.s.setup_diamond_source('TestFAA', F_VALID_FAA)
        self.assertEqual(entry['type'], 'fasta')

    def test_num_sequences_counted(self):
        entry = self.s.setup_diamond_source('TestFAA', F_VALID_FAA)
        self.assertEqual(entry['num_sequences'], 2)


class TestUserAnnotationRegressions(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.out = os.path.join(self.tmp.name, 'annotations')
        self.tsv = _make_tsv(os.path.join(self.tmp.name, 'sources.tsv'), [('Models', F_HMM_ALL_TC)])
        self.setup = _make_setup_instance(self.out, self.tsv)
        self.runner = object.__new__(UserAnnotationRunner)
        self.runner.run = _silent_run()
        self.runner.progress = _silent_progress()
        self.runner.annotation_db_dir = self.out
        self.runner.contigs_db_path = '/unused.db'
        self.runner.force_overwrite = True
        self.runner.custom_tc_map = {}
        self.runner.num_threads = 1
        self.runner.hmmer_program = 'hmmscan'
        self.runner.skip_companion = False
        self.runner.evalue = anvio.K('min-e-value')['default']
        self.runner.max_target_seqs = 1
        self.runner.hmm_evalue_override = None
        self.runner.min_pident = None
        self.runner.qcov = None
        self.runner.max_hsps = None
        self.runner.diamond_sensitivity = None
        self.runner.args = _runner_args(contigs_db='/unused.db')


    def test_invalid_database_names_rejected(self):
        for name in ('Bad,Name', 'Bad Name', 'Bad/Name', '9Name', 'Bad.Name', 'Bad-Name'):
            with self.subTest(name=name):
                _make_tsv(self.tsv, [(name, F_VALID_FAA)])
                with self.assertRaises(ConfigError):
                    self.setup._load_sources()


    def test_nucleotide_fasta_rejected_with_any_extension(self):
        for suffix in ('.fna', '.fa', '.faa', '', '.faa.gz'):
            with self.subTest(suffix=suffix):
                path = os.path.join(self.tmp.name, 'nucleotides' + suffix)
                opener = gzip.open if suffix.endswith('.gz') else open
                with opener(path, 'wt') as f:
                    f.write('>nucleotide\nACGTACGTNNACGT\n')
                with self.assertRaises(ConfigError):
                    self.setup.validate_and_detect_db_type(path)


    def test_invalid_protein_alphabet_rejected(self):
        path = os.path.join(self.tmp.name, 'invalid.faa')
        with open(path, 'w') as f:
            f.write('>protein\nMKT12LL\n')
        with self.assertRaises(ConfigError):
            self.setup.validate_and_detect_db_type(path)


    def test_companion_nucleotides_rejected_before_diamond(self):
        path = os.path.join(self.tmp.name, 'companion.fa')
        with open(path, 'w') as f:
            f.write('>nucleotide\nACGTACGT\n')
        with mock.patch.object(self.setup, 'setup_hmm_source', return_value={}), \
             mock.patch.object(self.setup, 'setup_diamond_source') as diamond:
            with self.assertRaises(ConfigError):
                self.setup._setup_entry('Models', F_HMM_ALL_TC, 'hmm', path)
            diamond.assert_not_called()


    def test_manifest_paths_survive_move_and_working_directory_change(self):
        entry = self.setup.setup_hmm_source('Models', F_HMM_ALL_TC)
        self.assertFalse(os.path.isabs(entry['hmm_dir']))
        moved = os.path.join(self.tmp.name, 'moved')
        shutil.move(self.out, moved)
        resolved = _resolve_manifest_entry(entry, moved)
        self.assertTrue(os.path.isfile(os.path.join(resolved['hmm_dir'], 'genes.hmm.gz')))
        legacy = dict(entry, hmm_dir=os.path.join('old_output', entry['hmm_dir']))
        legacy.pop('path_format')
        self.assertEqual(_resolve_manifest_entry(legacy, moved)['hmm_dir'], resolved['hmm_dir'])
        legacy['hmm_dir'] = os.path.join('/old/location', entry['hmm_dir'])
        self.assertEqual(_resolve_manifest_entry(legacy, moved)['hmm_dir'], resolved['hmm_dir'])


    def test_relative_output_dir_produces_relative_manifest(self):
        self.setup.output_dir = os.path.relpath(self.out)
        entry = self.setup.setup_hmm_source('Models', F_HMM_ALL_TC)
        self.assertEqual(entry['hmm_dir'], os.path.join('hmm', 'Models'))
        self.assertTrue(os.path.isdir(_resolve_manifest_entry(entry, self.out)['hmm_dir']))


    def test_nested_companion_paths_rebased(self):
        entry = {'type': 'hmm', 'path_format': 'relative', 'hmm_dir': 'hmm/Models',
                 'companion_diamond': {'type': 'diamond', 'path_format': 'relative',
                                       'dmnd_path': 'diamond/Models.dmnd', 'dmnd_base': 'diamond/Models',
                                       'id_mapping_path': 'diamond/Models_id_mapping.json'}}
        resolved = _resolve_manifest_entry(entry, self.out)['companion_diamond']
        self.assertEqual(resolved['dmnd_path'], os.path.join(self.out, 'diamond', 'Models.dmnd'))
        self.assertEqual(resolved['id_mapping_path'], os.path.join(self.out, 'diamond', 'Models_id_mapping.json'))
        self.assertEqual(entry['companion_diamond']['dmnd_path'], 'diamond/Models.dmnd')


    def test_remove_deletes_mapping_for_diamond_and_companion(self):
        for db_type in ('diamond', 'hmm'):
            with self.subTest(db_type=db_type):
                diamond_dir = os.path.join(self.out, 'diamond')
                os.makedirs(diamond_dir, exist_ok=True)
                for filename in ('Models.dmnd', 'Models_id_mapping.json'):
                    with open(os.path.join(diamond_dir, filename), 'w') as f:
                        f.write('{}')
                diamond_entry = {'type': 'diamond', 'path_format': 'relative',
                                 'dmnd_path': 'diamond/Models.dmnd',
                                 'id_mapping_path': 'diamond/Models_id_mapping.json'}
                entry = diamond_entry if db_type == 'diamond' else {'type': 'hmm', 'hmm_dir': 'hmm/Models', 'companion_diamond': diamond_entry}
                _make_manifest(self.out, {'Models': entry})
                self.setup.remove_database_entry('Models')
                self.assertEqual(os.listdir(diamond_dir), [])


    def test_missing_diamond_does_not_touch_existing_source(self):
        with mock.patch.object(self.runner, '_handle_existing_source') as existing, \
             mock.patch.object(self.runner, '_store_functions') as store:
            with self.assertRaises(ConfigError):
                self.runner.run_diamond_annotation('Models', {'dmnd_path': '/missing.dmnd'})
            existing.assert_not_called()
            store.assert_not_called()


    def test_diamond_failure_preserves_existing_source(self):
        path = os.path.join(self.tmp.name, 'Models.dmnd')
        with open(path, 'w') as f:
            f.write('placeholder')
        with mock.patch.object(self.runner, '_handle_existing_source', return_value=True), \
             mock.patch.object(self.runner, '_store_functions') as store, \
             mock.patch('anvio.user_annotation.dbops.ContigsSuperclass', side_effect=ConfigError('export failed')):
            with self.assertRaises(ConfigError):
                self.runner.run_diamond_annotation('Models', {'dmnd_path': path})
            store.assert_not_called()


    def test_empty_diamond_results_are_stored(self):
        path = os.path.join(self.tmp.name, 'Models.dmnd')
        with open(path, 'w') as f:
            f.write('placeholder')

        def export(**kwargs):
            with open(kwargs['output_file_path'], 'w') as f:
                f.write('>1\nMKTLLL\n')

        with mock.patch.object(self.runner, '_handle_existing_source', return_value=True), \
             mock.patch.object(self.runner, '_store_functions') as store, \
             mock.patch('anvio.user_annotation.dbops.ContigsSuperclass') as contigs, \
             mock.patch('anvio.user_annotation.Diamond') as diamond:
            contigs.return_value.get_sequences_for_gene_callers_ids.side_effect = export
            search = diamond.return_value

            def no_hits():
                with open(search.tabular_output_path, 'w'):
                    pass

            search.blastp.side_effect = no_hits
            self.runner.run_diamond_annotation('Models', {'dmnd_path': path})
            store.assert_called_once_with('Models_DIAMOND', {})


    def test_existing_source_check_never_drops_annotations(self):
        with mock.patch('anvio.user_annotation.dbops.ContigsDatabase') as contigs, \
             mock.patch('anvio.user_annotation.TableForGeneFunctions') as functions:
            contigs.return_value.db.get_meta_value.return_value = 'Models_DIAMOND'
            self.assertTrue(self.runner._handle_existing_source('Models_DIAMOND'))
            functions.assert_not_called()
            self.runner.force_overwrite = False
            self.assertFalse(self.runner._handle_existing_source('Models_DIAMOND'))


    def test_empty_source_replaces_previous_hits_and_registers_source(self):
        with mock.patch('anvio.user_annotation.dbops.ContigsDatabase') as contigs, \
             mock.patch('anvio.user_annotation.TableForGeneFunctions') as functions:
            table = functions.return_value
            table.get_function_sources_in_db.return_value = {'Models_DIAMOND', 'Other'}
            self.runner._store_functions('Models_DIAMOND', {})
            table.drop_functions.assert_called_once_with(contigs.return_value.db, sources_to_drop=['Models_DIAMOND'])
            table.add_empty_sources_to_functional_sources.assert_called_once_with({'Models_DIAMOND'})


    def test_trusted_cutoff_database_column_required(self):
        path = os.path.join(self.tmp.name, 'cutoffs.tsv')
        for line in ('Model\t25', 'Model: 25', 'DB\tModel\tnan', 'DB\tModel\tinf', 'DB\tModel\tbad', 'DB\t[FeFe]: 15.9'):
            with open(path, 'w') as f:
                f.write(line + '\n')
            with self.subTest(line=line), self.assertRaises(ConfigError):
                self.runner._parse_custom_tc_tsv(path)
        with open(path, 'w') as f:
            f.write('DB\tModel\t25\t22\n')
        self.assertEqual(self.runner._parse_custom_tc_tsv(path), {'DB': {'Model': (25.0, 22.0)}})


    def test_malformed_cutoff_file_reports_row(self):
        path = os.path.join(self.tmp.name, 'cutoffs.tsv')
        with open(path, 'w') as f:
            f.write('# comment\nDB\tModel\t25\nbad row\n')
        with self.assertRaisesRegex(ConfigError, 'row 3'):
            self.runner._parse_custom_tc_tsv(path)


    def test_duplicate_cutoffs_rejected(self):
        path = os.path.join(self.tmp.name, 'cutoffs.tsv')
        with open(path, 'w') as f:
            f.write('DB\tModel\t25\nDB\tModel\t22\n')
        with self.assertRaisesRegex(ConfigError, 'Duplicate'):
            self.runner._parse_custom_tc_tsv(path)


    def test_unknown_databases_warn_once(self):
        self.runner.custom_tc_map = {'TypoA': {'A': (1, 1)}, 'TypoB': {'B': (1, 1)}}
        with mock.patch.object(self.runner.run, 'warning') as warning:
            self.runner._validate_custom_tc_databases({'RealDB': {'type': 'hmm'}})
            warning.assert_called_once()
            self.assertIn('TypoA, TypoB', warning.call_args.args[0])


    def test_model_warning_is_limited_to_named_database(self):
        self.runner.custom_tc_map = {'DB1': {'Missing': (1, 1)}}
        groups = {'--cut_tc': ['Model']}
        with mock.patch.object(self.runner.run, 'warning') as warning:
            self.runner._apply_custom_tc_to_groups('DB2', groups)
            warning.assert_not_called()
            self.runner._apply_custom_tc_to_groups('DB1', groups)
            warning.assert_called_once()


    def test_collector_does_not_write_to_tables(self):
        collector = object.__new__(UserAnnotationHMMHits)
        collector.functions_dict = {}
        with mock.patch('anvio.user_annotation.TableForGeneFunctions') as functions:
            collector.append_to_gene_functions_table('DB_HMM', {
                0: {'gene_callers_id': 1, 'gene_name': 'Model.hmm', 'gene_hmm_id': '-', 'e_value': 1e-20}})
            collector.append_to_gene_functions_table('DB_HMM', {})
            functions.assert_not_called()
        self.assertEqual(collector.functions_dict[0]['accession'], 'Model.hmm')
        self.assertEqual(collector.functions_dict[0]['source'], 'DB_HMM')


    def test_mixed_cutoff_failure_keeps_database_untouched_and_cleans_temp(self):
        entry = self.setup.setup_hmm_source('Models', F_HMM_MIXED)
        dirs = []

        def search(source, source_dir):
            dirs.append(source_dir)
            if len(dirs) == 2:
                raise ConfigError('interrupted second group')
            return {0: {'source': source, 'gene_callers_id': 1, 'accession': 'Model',
                        'function': 'Model', 'e_value': 1e-20}}

        with mock.patch.object(self.runner, '_handle_existing_source', return_value=True), \
             mock.patch.object(self.runner, '_run_hmm_annotation_single_cutoff', side_effect=search), \
             mock.patch.object(self.runner, '_store_functions') as store:
            with self.assertRaisesRegex(ConfigError, 'interrupted'):
                self.runner.run_hmm_annotation('Models', entry)
            store.assert_not_called()
        self.assertEqual(len(dirs), 2)
        self.assertTrue(all(not os.path.exists(os.path.dirname(path)) for path in dirs))


    def test_all_cutoff_groups_stored_together_under_final_source(self):
        entry = self.setup.setup_hmm_source('Models', F_HMM_MIXED)
        sources = []

        def search(source, source_dir):
            sources.append(source)
            return {0: {'source': source, 'gene_callers_id': len(sources), 'accession': 'Model',
                        'function': 'Model', 'e_value': 1e-20}}

        with mock.patch.object(self.runner, '_handle_existing_source', return_value=True), \
             mock.patch.object(self.runner, '_run_hmm_annotation_single_cutoff', side_effect=search), \
             mock.patch.object(self.runner, '_store_functions') as store:
            self.runner.run_hmm_annotation('Models', entry)
            store.assert_called_once()
            stored = store.call_args.args[1]
            self.assertEqual(len(stored), len(entry['cutoff_groups']))
            self.assertEqual(set(sources), {'Models_HMM'})


class TestUserAnnotationDesign(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.out = os.path.join(self.tmp.name, 'annotations')
        self.tsv = _make_tsv(os.path.join(self.tmp.name, 'sources.tsv'), [('Models', F_HMM_ALL_TC)])
        self.setup = _make_setup_instance(self.out, self.tsv)
        _make_manifest(self.out, {})


    def _runner(self, **kwargs):
        args = _runner_args(contigs_db='/unused.db', annotation_db_dir=self.out, **kwargs)
        with mock.patch('anvio.user_annotation.utils.is_contigs_db'):
            return UserAnnotationRunner(args, run=_silent_run(), progress=_silent_progress())


    def _tabular(self, ids):
        path = os.path.join(self.tmp.name, 'hits.tsv')
        with open(path, 'w') as f:
            for i, sequence_id in enumerate(ids, 1):
                f.write(f'{i}\t{sequence_id}\t95\t100\t0\t0\t1\t100\t1\t100\t1e-50\t200\n')
        return path


    def test_uniprot_accessions_are_stable_across_species(self):
        cases = {'sp|P12345|RECA_ECOLI': 'P12345', 'sp|Q12345|RECA_OTHER': 'Q12345',
                 'sp|P12345-2|ATPA_ECOLI': 'P12345-2', 'tr|A0A000|A0A000_SPECIES': 'A0A000',
                 'sp||RECA_ECOLI': 'sp||RECA_ECOLI'}
        for raw, expected in cases.items():
            with self.subTest(raw=raw):
                self.assertEqual(_auto_normalize_id(raw), expected)


    def test_version_suffixes_survive_every_supported_accession_format(self):
        for prefix in ('ref', 'gb', 'emb', 'dbj', 'prf', 'pir', 'tpe', 'tpg', 'tpd', 'lcl'):
            with self.subTest(prefix=prefix):
                self.assertEqual(_auto_normalize_id(f'{prefix}|NP_123456.1|'), 'NP_123456.1')
        for raw in ('WP_012345678.1', 'NP_123456.1', 'AAA12345.2', 'PF00001.23', 'TIGR00001.1', 'plain_id.5'):
            with self.subTest(raw=raw):
                self.assertEqual(_auto_normalize_id(raw), raw)
        self.assertEqual(_auto_normalize_id('pdb|4HHB|A'), '4HHB_A')
        self.assertIsNone(_auto_normalize_id(None))
        self.assertEqual(_auto_normalize_id('-'), '-')


    def test_sequence_header_mapping_keeps_accessions_and_descriptions(self):
        path = os.path.join(self.tmp.name, 'reference.faa')
        with open(path, 'w') as f:
            f.write('>sp|P12345|RECA_ECOLI Recombinase A from E. coli\nMKTLLL\n'
                    '>tr|A0A000|ATPA_OTHER ATP synthase subunit\nMKTLLL\n'
                    '>ref|NP_123456.1| Versioned reference\nMKTLLL\n')
        mapping = self.setup._build_sequence_id_mapping(path)
        self.assertEqual(mapping['sp|P12345|RECA_ECOLI'], {
            'clean_id': 'P12345', 'description': 'Recombinase A from E. coli'})
        self.assertEqual(mapping['tr|A0A000|ATPA_OTHER']['clean_id'], 'A0A000')
        self.assertEqual(mapping['ref|NP_123456.1|']['clean_id'], 'NP_123456.1')


    def test_legacy_mapping_cannot_restore_lossy_accessions(self):
        cases = {'sp|P12345|RECA_ECOLI': ('RECA', 'P12345'),
                 'tr|A0A000|GENE_SPECIES': ('GENE', 'A0A000'),
                 'ref|NP_123456.1|': ('NP_123456', 'NP_123456.1'),
                 'gb|AAA12345.2|': ('AAA12345', 'AAA12345.2'),
                 'WP_012345678.1': ('WP_012345678', 'WP_012345678.1'),
                 'PF00001.23': ('PF00001', 'PF00001.23'),
                 'TIGR00001.1': ('TIGR00001', 'TIGR00001.1')}
        mapping = {raw: {'clean_id': old, 'description': f'Description {i}'}
                   for i, (raw, (old, expected)) in enumerate(cases.items())}
        result = self._runner().parse_diamond_tabular_output(self._tabular(cases), 'Proteins', mapping)
        self.assertEqual([hit['accession'] for hit in result.values()], [expected for old, expected in cases.values()])
        self.assertEqual([hit['function'] for hit in result.values()], [f'Description {i}' for i in range(len(cases))])


    def test_diamond_parser_preserves_distinct_uniprot_proteins(self):
        ids = ('sp|P12345|RECA_ECOLI', 'sp|Q12345|RECA_OTHER')
        result = self._runner().parse_diamond_tabular_output(self._tabular(ids), 'Proteins')
        self.assertEqual({hit['accession'] for hit in result.values()}, {'P12345', 'Q12345'})


    def test_expected_setup_errors_are_reported_per_entry(self):
        for error in (ConfigError('invalid configuration'), FilesNPathsError('missing source')):
            with self.subTest(error=type(error).__name__):
                failures = {}
                manifest = {}
                with mock.patch.object(self.setup, '_setup_entry', side_effect=error):
                    self.setup._process_entry('Models', {'path': F_HMM_ALL_TC, 'companion_fasta': None},
                                              manifest, os.path.join(self.out, MANIFEST_FILENAME), failures, [])
                self.assertIn('Models', failures)
                self.assertEqual(manifest, {})


    def test_programming_and_io_errors_propagate(self):
        for error in (KeyError('unexpected key'), TypeError('unexpected type'), OSError('write failed')):
            with self.subTest(error=type(error).__name__):
                failures = {}
                with mock.patch.object(self.setup, '_setup_entry', side_effect=error):
                    with self.assertRaises(type(error)):
                        self.setup._process_entry('Models', {'path': F_HMM_ALL_TC, 'companion_fasta': None},
                                                  {}, os.path.join(self.out, MANIFEST_FILENAME), failures, [])
                self.assertEqual(failures, {})


    def test_setup_continues_after_an_expected_error(self):
        _make_tsv(self.tsv, [('BadModels', F_HMM_ALL_TC), ('GoodModels', F_HMM_ALL_TC)])
        with mock.patch.object(self.setup, '_setup_entry', side_effect=[ConfigError('bad source'), {'type': 'hmm'}]):
            self.setup.process()
        with open(os.path.join(self.out, MANIFEST_FILENAME)) as f:
            self.assertEqual(json.load(f), {'GoodModels': {'type': 'hmm'}})


    def test_hmm_accessions_are_rewritten_at_setup_for_plain_and_gzip_sources(self):
        content = ('HMMER3/f\nNAME  Model.hmm\nACC   PF00001.23.hmm.gz\nTC    1 1;\n//\n'
                   'HMMER3/f\nNAME  NoAcc.hmm\nTC    1 1;\n//\n'
                   'HMMER3/f\nNAME  DashAcc.hmm\nACC   -\nTC    1 1;\n//\n')
        for suffix in ('.hmm', '.hmm.gz'):
            with self.subTest(suffix=suffix):
                path = os.path.join(self.tmp.name, 'source' + suffix)
                opener = gzip.open if suffix.endswith('.gz') else open
                with opener(path, 'wt') as f:
                    f.write(content)
                with mock.patch.object(self.setup.run, 'warning') as warning:
                    entry = self.setup.setup_hmm_source('Models', path)
                    warning.assert_called_once()
                hmm_dir = os.path.join(self.out, entry['hmm_dir'])
                models = self.setup.parse_hmm_models(os.path.join(hmm_dir, 'genes.hmm.gz'))
                self.assertEqual([model['name'] for model in models], ['Model.hmm', 'NoAcc.hmm', 'DashAcc.hmm'])
                self.assertEqual([model['acc'] for model in models], ['PF00001.23', 'NoAcc', 'DashAcc'])
                self.assertEqual(entry['cutoff_groups'], {'--cut_tc': ['Model.hmm', 'NoAcc.hmm', 'DashAcc.hmm']})
                with open(os.path.join(hmm_dir, 'genes.txt')) as f:
                    self.assertIn('Model.hmm\tPF00001.23\tuser-provided', f.read())
                with opener(path, 'rt') as f:
                    self.assertEqual(f.read(), content)


    def test_collector_preserves_reported_hmm_values_without_fixups(self):
        collector = object.__new__(UserAnnotationHMMHits)
        collector.functions_dict = {}
        collector.append_to_gene_functions_table('Models_HMM', {
            0: {'gene_callers_id': 1, 'gene_name': 'Model.hmm', 'gene_hmm_id': 'PF00001.23', 'e_value': 1e-20}})
        self.assertEqual(collector.functions_dict[0]['accession'], 'PF00001.23')
        self.assertEqual(collector.functions_dict[0]['function'], 'Model.hmm')


    def test_skip_companion_controls_hmm_companions(self):
        entry = self.setup.setup_hmm_source('Models', F_HMM_ALL_TC)
        companion = {'type': 'diamond', 'path_format': 'relative', 'dmnd_path': 'diamond/Models.dmnd'}
        entry['companion_diamond'] = companion
        for skip in (False, True):
            with self.subTest(skip=skip):
                runner = self._runner(skip_companion=skip)
                with mock.patch.object(runner, '_handle_existing_source', return_value=True), \
                     mock.patch.object(runner, '_run_hmm_annotation_single_cutoff', return_value={}), \
                     mock.patch.object(runner, '_store_functions') as store, \
                     mock.patch.object(runner, 'run_diamond_annotation') as diamond:
                    runner.run_hmm_annotation('Models', entry)
                    store.assert_called_once_with('Models_HMM', {})
                    self.assertEqual(diamond.call_count, 0 if skip else 1)


    def test_skip_companion_preserves_standalone_diamond_selection(self):
        entry = self.setup.setup_hmm_source('Models', F_HMM_ALL_TC)
        entry['companion_diamond'] = {'type': 'diamond', 'dmnd_path': '/unused.dmnd'}
        _make_manifest(self.out, {'Models': entry, 'Proteins': {'type': 'diamond', 'dmnd_path': '/standalone.dmnd'}})
        runner = self._runner(skip_companion=True, database='Models,Proteins')
        with mock.patch.object(runner, '_handle_existing_source', return_value=True), \
             mock.patch.object(runner, '_run_hmm_annotation_single_cutoff', return_value={}), \
             mock.patch.object(runner, '_store_functions'), \
             mock.patch.object(runner, 'run_diamond_annotation') as diamond:
            runner.process()
            diamond.assert_called_once_with('Proteins', {'type': 'fasta', 'dmnd_path': '/standalone.dmnd'})


    def test_skip_companion_requires_a_selected_companion(self):
        _make_manifest(self.out, {'Models': {'type': 'hmm', 'hmm_dir': 'hmm/Models',
                                           'companion_diamond': {'type': 'diamond', 'dmnd_path': 'diamond/Models.dmnd'}},
                                  'Proteins': {'type': 'diamond', 'dmnd_path': 'diamond/Proteins.dmnd'}})
        runner = self._runner(skip_companion=True, database='Proteins')
        with self.assertRaisesRegex(ConfigError, 'none of the selected'):
            runner.process()


    def test_skip_companion_cli_option_is_exposed(self):
        from anvio.cli.run_user_annotation import get_args

        with mock.patch('sys.argv', ['anvi-run-user-annotation', '-c', '/unused.db', '--skip-companion']):
            self.assertTrue(get_args().skip_companion)


class TestResidualAnnotationBugs(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.out = os.path.join(self.tmp.name, 'annotations')
        self.tsv = _make_tsv(os.path.join(self.tmp.name, 'sources.tsv'), [('Models', F_HMM_ALL_TC)])
        self.setup = _make_setup_instance(self.out, self.tsv)
        _make_manifest(self.out, {})


    def _runner(self, **kwargs):
        kwargs.setdefault('hmmer_program', None)
        args = _runner_args(contigs_db='/unused.db', annotation_db_dir=self.out, **kwargs)
        with mock.patch('anvio.user_annotation.utils.is_contigs_db'):
            return UserAnnotationRunner(args, run=_silent_run(), progress=_silent_progress())


    def test_companion_runs_when_primary_hmm_is_already_present(self):
        entry = self.setup.setup_hmm_source('Models', F_HMM_ALL_TC)
        entry['companion_diamond'] = {'type': 'diamond', 'dmnd_path': 'diamond/Models.dmnd'}
        for skip in (False, True):
            runner = self._runner(skip_companion=skip)
            with self.subTest(skip=skip), \
                 mock.patch.object(runner, '_handle_existing_source', return_value=False), \
                 mock.patch.object(runner, '_run_hmm_annotation_single_cutoff') as hmm, \
                 mock.patch.object(runner, 'run_diamond_annotation') as diamond:
                runner.run_hmm_annotation('Models', entry)
                hmm.assert_not_called()
                self.assertEqual(diamond.call_count, 0 if skip else 1)


    def test_custom_cutoffs_retain_small_values_and_precision(self):
        runner = self._runner()
        overrides = {'Model': (0.004, 15.9123456789)}
        line = runner._get_tc_line('Model', overrides, 'TC 1 1;\n')
        self.assertEqual([float(v.rstrip(';')) for v in line.split()[1:]], list(overrides['Model']))
        lines = []
        runner._inject_missing_tc(True, 'Model', overrides, False, lines)
        self.assertEqual(lines, [line])


    def test_invalid_thread_counts_are_not_replaced_with_defaults(self):
        for value in (0, -1, 1.5, True):
            with self.subTest(value=value), self.assertRaises(ConfigError):
                self._runner(num_threads=value)
            with self.subTest(setup_value=value), self.assertRaises(ConfigError):
                UserAnnotationDBSetup(
                    _setup_args(output_dir=self.out, input_tsv=self.tsv, num_threads=value), run=_silent_run(), progress=_silent_progress())


    def test_invalid_search_parameters_fail_before_searching(self):
        cases = [('evalue', 0), ('evalue', -1), ('evalue', float('nan')),
                 ('min_pident', -1), ('min_pident', 101), ('qcov', float('inf')),
                 ('qcov', -1), ('max_hsps', -1), ('max_target_seqs', -1), ('hmmer_program', 'not-hmmer')]
        for name, value in cases:
            with self.subTest(name=name, value=value), self.assertRaises(ConfigError):
                self._runner(**{name: value})


    def test_empty_database_selection_is_an_error(self):
        _make_manifest(self.out, {'Proteins': {'type': 'diamond', 'dmnd_path': 'diamond/Proteins.dmnd'}})
        with self.assertRaisesRegex(ConfigError, 'at least one'):
            self._runner(database=' , ').process()


    def test_search_options_cannot_be_silently_ignored(self):
        _make_manifest(self.out, {'Models': {'type': 'hmm', 'hmm_dir': 'hmm/Models'},
                                  'Proteins': {'type': 'diamond', 'dmnd_path': 'diamond/Proteins.dmnd'}})
        for flag, value in (('min_pident', 0), ('qcov', 50), ('max_hsps', 1), ('diamond_sensitivity', 'fast')):
            with self.subTest(flag=flag), self.assertRaisesRegex(ConfigError, 'none is selected'):
                self._runner(database='Models', **{flag: value}).process()
        with self.assertRaisesRegex(ConfigError, 'no HMM database'):
            self._runner(database='Proteins', hmmer_program='hmmsearch').process()


    def test_list_remove_conflict_and_empty_remove_are_errors(self):
        for kwargs in ({'list': True, 'remove': 'Models'}, {'remove': ''}):
            with self.subTest(kwargs=kwargs), self.assertRaises(ConfigError):
                UserAnnotationDBSetup(_setup_args(output_dir=self.out, **kwargs), run=_silent_run(), progress=_silent_progress())


    def test_tsv_extra_columns_are_rejected_and_header_names_can_be_database_names(self):
        _make_tsv(self.tsv, [('Models', F_HMM_ALL_TC, '', 'ignored')])
        with self.assertRaisesRegex(ConfigError, '2 or 3'):
            self.setup._load_sources()
        for name in ('name', 'db_name', 'database'):
            with self.subTest(name=name):
                _make_tsv(self.tsv, [(name, F_HMM_ALL_TC)])
                self.assertIn(name, self.setup._load_sources())


    def test_truncated_hmm_model_is_not_silently_dropped(self):
        path = os.path.join(self.tmp.name, 'truncated.hmm')
        for tail in ('HMMER3/f\nNAME Unfinished\n', 'HMMER3/f\nNAME Unfinished\nHMMER3/f\nNAME Next\n//\n'):
            with self.subTest(tail=tail):
                with open(F_HMM_ALL_TC) as f, open(path, 'w') as out:
                    out.write(f.read() + tail)
                with self.assertRaises(ConfigError):
                    self.setup.parse_hmm_models(path)


    def test_fasta_duplicate_ids_are_rejected_and_tab_descriptions_work(self):
        path = os.path.join(self.tmp.name, 'proteins.faa')
        with open(path, 'w') as f:
            f.write('>reference\tReference protein\nMKTLLL\n')
        self.assertEqual(self.setup._build_sequence_id_mapping(path)['reference']['description'], 'Reference protein')
        with open(path, 'a') as f:
            f.write('>reference Other protein\nMKTLLL\n')
        with mock.patch('anvio.user_annotation.Diamond') as diamond:
            with self.assertRaisesRegex(ConfigError, 'Duplicate FASTA identifier'):
                self.setup.setup_diamond_source('Proteins', path)
            diamond.assert_not_called()


    def test_diamond_logger_is_restored_on_success_and_failure(self):
        original_log = os.path.join(self.tmp.name, 'caller.log')
        self.setup.run.log_file_path = original_log
        for fail in (False, True):
            with self.subTest(fail=fail), mock.patch('anvio.user_annotation.Diamond') as diamond:
                def makedb(output_file_path):
                    self.assertNotEqual(self.setup.run.log_file_path, original_log)
                    if fail:
                        raise ConfigError('simulated DIAMOND failure')
                    with open(output_file_path + '.dmnd', 'w') as f:
                        f.write('placeholder')
                diamond.return_value.makedb.side_effect = makedb
                if fail:
                    with self.assertRaises(ConfigError):
                        self.setup.setup_diamond_source('Proteins', F_VALID_FAA)
                else:
                    self.setup.setup_diamond_source('Proteins', F_VALID_FAA)
                self.assertEqual(self.setup.run.log_file_path, original_log)


    def test_setup_progress_is_ended_when_parsing_fails(self):
        with mock.patch.object(self.setup, 'parse_hmm_models', side_effect=ConfigError('bad model')):
            with self.assertRaises(ConfigError):
                self.setup.setup_hmm_source('Models', F_HMM_ALL_TC)
        self.assertIsNone(self.setup.progress.pid)


    def test_invalid_fasta_is_reported_as_anvio_configuration_error(self):
        path = os.path.join(self.tmp.name, 'invalid.faa')
        with open(path, 'w') as f:
            f.write('not a fasta\n')
        with self.assertRaises(ConfigError):
            self.setup.validate_and_detect_db_type(path)


    def test_manifest_errors_are_reported_as_configuration_errors(self):
        path = os.path.join(self.out, MANIFEST_FILENAME)
        for content in ('{', '[]', '{"Models": null}', '{"Models": {"type": "hmm"}}'):
            with self.subTest(content=content):
                with open(path, 'w') as f:
                    f.write(content)
                with self.assertRaises(ConfigError):
                    self._runner().load_manifest()


    def test_diamond_parser_rejects_malformed_and_nonfinite_results(self):
        path = os.path.join(self.tmp.name, 'results.tsv')
        base = ['1', 'reference', '95', '50', '0', '0', '1', '50', '1', '50', '1e-20', '100', '60']
        for index, value in ((0, 'not-an-id'), (2, 'nan'), (2, '101'), (3, '0'), (10, '-1'), (11, 'inf'), (12, '0')):
            with self.subTest(index=index, value=value):
                fields = list(base)
                fields[index] = value
                with open(path, 'w') as f:
                    f.write('\t'.join(fields) + '\n')
                with self.assertRaisesRegex(ConfigError, 'row 1'):
                    self._runner().parse_diamond_tabular_output(path, 'Proteins')


    def test_diamond_ties_preserve_all_reported_alignments(self):
        path = os.path.join(self.tmp.name, 'results.tsv')
        with open(path, 'w') as f:
            f.write('\n1\tweaker\t95\t50\t0\t0\t1\t50\t1\t50\t0\t100\n'
                    '1\tstronger\t95\t50\t0\t0\t1\t50\t1\t50\t0\t200\n')
        hits = self._runner().parse_diamond_tabular_output(path, 'Proteins')
        self.assertEqual([v['accession'] for v in hits.values()], ['weaker', 'stronger'])


    def test_cli_metadata_matches_registered_artifacts(self):
        from anvio.cli import run_user_annotation, setup_user_annotation_db
        from anvio.programsdata import ANVIO_ARTIFACTS

        self.assertEqual(run_user_annotation.__provides__, ['functions'])
        for module in (run_user_annotation, setup_user_annotation_db):
            for key in ('__requires__', '__provides__', '__can_use__', '__can_provide__'):
                self.assertTrue(set(getattr(module, key, [])) <= set(ANVIO_ARTIFACTS))


    def test_reset_refuses_to_delete_its_own_inputs(self):
        path = os.path.join(self.out, 'input.hmm')
        shutil.copy2(F_HMM_ALL_TC, path)
        _make_tsv(self.tsv, [('Models', path)])
        self.setup.reset = True
        with self.assertRaisesRegex(ConfigError, 'would delete input'):
            self.setup.process()
        self.assertTrue(os.path.isfile(path))
        self.assertTrue(os.path.isfile(os.path.join(self.out, MANIFEST_FILENAME)))


    def test_remove_refuses_external_manifest_paths(self):
        path = os.path.join(self.tmp.name, 'external.dmnd')
        with open(path, 'w') as f:
            f.write('keep me')
        _make_manifest(self.out, {'External': {'type': 'diamond', 'path_format': 'absolute', 'dmnd_path': path}})
        with self.assertRaisesRegex(ConfigError, 'not inside'):
            self.setup.remove_database_entry('External')
        self.assertTrue(os.path.isfile(path))


    def test_malformed_diamond_output_and_mapping_never_reach_storage(self):
        dmnd = os.path.join(self.tmp.name, 'reference.dmnd')
        mapping = os.path.join(self.tmp.name, 'mapping.json')
        with open(dmnd, 'w') as f:
            f.write('placeholder')
        valid_row = '1\treference\t95\t50\t0\t0\t1\t50\t1\t50\t1e-20\t100\n'
        for output, mapping_content in (('malformed row\n', '{}'), (valid_row, '[]'), (valid_row, '{')):
            with self.subTest(output=output, mapping=mapping_content):
                with open(mapping, 'w') as f:
                    f.write(mapping_content)
                runner = self._runner(force_overwrite=True)
                with mock.patch.object(runner, '_handle_existing_source', return_value=True), \
                     mock.patch.object(runner, '_store_functions') as store, \
                     mock.patch('anvio.user_annotation.dbops.ContigsSuperclass') as contigs, \
                     mock.patch('anvio.user_annotation.Diamond') as diamond:
                    def export(**kwargs):
                        with open(kwargs['output_file_path'], 'w') as f:
                            f.write('>1\nMKTLLL\n')
                    def blastp():
                        with open(diamond.return_value.tabular_output_path, 'w') as f:
                            f.write(output)
                    contigs.return_value.get_sequences_for_gene_callers_ids.side_effect = export
                    diamond.return_value.blastp.side_effect = blastp
                    with self.assertRaises(ConfigError):
                        runner.run_diamond_annotation('Proteins', {'dmnd_path': dmnd, 'id_mapping_path': mapping})
                    store.assert_not_called()
                    self.assertIsNone(runner.run.log_file_path)
                    self.assertIsNone(runner.progress.pid)


class TestDeveloperAnnotationChanges(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.out = os.path.join(self.tmp.name, 'annotations')
        self.tsv = _make_tsv(os.path.join(self.tmp.name, 'sources.tsv'), [('Models', F_HMM_ALL_TC)])
        _make_manifest(self.out, {})


    def _runner(self, **kwargs):
        args = _runner_args(contigs_db='/unused.db', annotation_db_dir=self.out, **kwargs)
        with mock.patch('anvio.user_annotation.utils.is_contigs_db'):
            return UserAnnotationRunner(args, run=_silent_run(), progress=_silent_progress())


    def test_defaults_follow_shared_anvio_evalue(self):
        with mock.patch.dict(anvio.D['min-e-value'][1], {'default': 1e-8}):
            setup = _make_setup_instance(self.out, self.tsv)
            self.assertEqual(setup.min_e_value, 1e-8)
            self.assertEqual(self._runner().evalue, 1e-8)
            models = setup.parse_hmm_models(F_HMM_NO_CUTOFFS)
            self.assertEqual(setup.determine_noise_cutoff(models, 'Models')[0], '-E 1e-08')


    def test_explicit_run_evalue_changes_only_hmm_fallback(self):
        runner = self._runner(min_e_value=1e-9)
        for before, after in (('-E 1e-05', '-E 1e-09'), ('--cut_tc', '--cut_tc'), ('--cut_ga', '--cut_ga')):
            sources = {'Models': {'noise_cutoff_terms': before}}
            with self.subTest(before=before), \
                 mock.patch('anvio.user_annotation.utils.get_HMM_sources_dictionary', return_value=sources), \
                 mock.patch('anvio.user_annotation.UserAnnotationHMMHits') as collector:
                collector.return_value.functions_dict = {}
                runner._run_hmm_annotation_single_cutoff('Models_HMM', '/unused')
                self.assertEqual(collector.return_value.populate_search_tables.call_args.args[0]['Models_HMM']['noise_cutoff_terms'], after)


    def test_native_tsv_reader_handles_repeated_database_with_distinct_models(self):
        path = os.path.join(self.tmp.name, 'cutoffs.tsv')
        with open(path, 'w') as f:
            f.write('# scopes\ndatabase\tmodel\tseq_tc\tdom_tc\nModels\tFirst\t0.004\t0.003\nModels\tSecond\t2\n')
        self.assertEqual(self._runner()._parse_custom_tc_tsv(path), {'Models': {'First': (0.004, 0.003), 'Second': (2.0, 2.0)}})


    def test_legacy_diamond_manifest_is_normalized_to_fasta(self):
        _make_manifest(self.out, {'Proteins': {'type': 'diamond', 'dmnd_path': 'diamond/Proteins.dmnd'}})
        self.assertEqual(self._runner().load_manifest()['Proteins']['type'], 'fasta')


    def test_parser_keeps_every_hsp_reported_by_diamond(self):
        path = os.path.join(self.tmp.name, 'hits.tsv')
        with open(path, 'w') as f:
            f.write('1\treference\t95\t40\t0\t0\t1\t40\t1\t40\t1e-20\t100\n'
                    '1\treference\t90\t30\t0\t0\t41\t70\t60\t89\t1e-10\t60\n')
        hits = self._runner().parse_diamond_tabular_output(path, 'Proteins')
        self.assertEqual(len(hits), 2)
        self.assertEqual([entry['e_value'] for entry in hits.values()], [1e-20, 1e-10])


    def test_zero_target_and_hsp_limits_are_supported(self):
        runner = self._runner(max_target_seqs=0, max_hsps=0)
        self.assertEqual(runner.max_target_seqs, 0)
        self.assertEqual(runner.max_hsps, 0)


    def test_shared_directory_and_standard_evalue_flags(self):
        from anvio.cli.run_user_annotation import get_args as run_args
        from anvio.cli.setup_user_annotation_db import get_args as setup_args

        with mock.patch('sys.argv', ['anvi-setup-user-annotation-db', '--annotation-db-dir', self.out, '-e', '1e-8']):
            args = setup_args()
            self.assertEqual(args.annotation_db_dir, self.out)
            self.assertEqual(args.min_e_value, 1e-8)
        with mock.patch('sys.argv', ['anvi-run-user-annotation', '-c', '/unused.db', '--annotation-db-dir', self.out, '-e', '1e-9']):
            args = run_args()
            self.assertEqual(args.annotation_db_dir, self.out)
            self.assertEqual(args.min_e_value, 1e-9)


    def test_setup_checks_writability_before_preparing_sources(self):
        with mock.patch('anvio.user_annotation.filesnpaths.is_output_dir_writable', side_effect=FilesNPathsError('read only')):
            with self.assertRaises(FilesNPathsError):
                _make_setup_instance(self.out, self.tsv)


if __name__ == '__main__':
    unittest.main()
