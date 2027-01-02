# pylint: disable=line-too-long
"""
Tests for the use of the reads assigned to tRNA-seq seeds in `anvio.genomictrnaseq`.

`Integrator` uses them to choose between seeds that match a tRNA gene equally well. `Affinitizer`
uses them to compare the tRNA isoacceptors of samples, and uses own reads, which are not divided
among seeds, for the uncertainty of the comparison.

Each test writes a small tRNA-seq contigs database and a table of seeds. `__init__` is bypassed, so
that no genomic databases are needed.
"""

import os
import tempfile
import unittest

import numpy as np
import pandas as pd

from unittest import mock
from types import SimpleNamespace

import anvio
import anvio.tables as tables

from anvio.db import DB
from anvio.errors import ConfigError
from anvio.genomictrnaseq import (
    Affinitizer, Integrator, check_header_rows, check_linked_seeds, check_seed_read_counts)


__copyright__ = "Copyleft 2015-2026, The Anvi'o Project (http://anvio.org/)"
__credits__ = []
__license__ = "GPL 3.0"
__version__ = anvio.__version__
__maintainer__ = "Samuel Miller"
__email__ = "samuelmiller10@gmail.com"


# Reads assigned to all of the seeds in each sample, including seeds that the tests do not list
SAMPLE_READ_COUNT_DICT = {'s1': 1000, 's2': 2000, 's3': 1000}

# Variance of log2(count), multiplied by the count, for Poisson noise
K2 = (1 / np.log(2)) ** 2


def get_trna_sequence(anticodon):
    """Get a tRNA sequence with the anticodon at positions 34-36, between the strands of a stem"""
    return f'GCGGGTGTAGCTCAGTTGGTAGAGCGCGACCTT{anticodon}AAGGTCGTGGTTGCGGGTTCGAGTCCCGTCACCCGCA'


class SeedReadCountsTestCase(unittest.TestCase):
    """Writes the input files that the tests have in common."""

    def setUp(self):
        temp_dir = tempfile.TemporaryDirectory()
        self.addCleanup(temp_dir.cleanup)
        self.trnaseq_contigs_db_path = os.path.join(temp_dir.name, 'CONTIGS.db')
        self.seeds_specific_txt_path = os.path.join(temp_dir.name, 'SEEDS_SPECIFIC.txt')
        self.trnaseq_contigs_db_info = SimpleNamespace(
            path=self.trnaseq_contigs_db_path,
            variant='trnaseq',
            load_db=lambda: DB(self.trnaseq_contigs_db_path, None, ignore_version=True))


    def write_seeds(self, seed_sequence_dict, read_counts_dict):
        """
        Write the seeds to a tRNA-seq contigs database and a table like those of
        `anvi-merge-trnaseq` and `anvi-tabulate-trnaseq`.

        Parameters
        ==========
        seed_sequence_dict : dict
            Sequence of each seed.

        read_counts_dict : dict
            For each seed, a dictionary of its numbers of assigned and own reads in each sample.
        """
        self.seed_sequence_dict = seed_sequence_dict
        self.seed_id_dict = {seed_name: i for i, seed_name in enumerate(seed_sequence_dict)}
        trnaseq_contigs_db = DB(self.trnaseq_contigs_db_path, '1', new_database=True)
        trnaseq_contigs_db.create_table(
            tables.contig_sequences_table_name,
            tables.contig_sequences_table_structure,
            tables.contig_sequences_table_types)
        trnaseq_contigs_db.insert_many(
            tables.contig_sequences_table_name, list(seed_sequence_dict.items()))
        trnaseq_contigs_db.create_table(
            tables.genes_in_contigs_table_name, ['gene_callers_id', 'contig'], ['numeric', 'text'])
        trnaseq_contigs_db.insert_many(
            tables.genes_in_contigs_table_name,
            [(seed_id, seed_name) for seed_name, seed_id in self.seed_id_dict.items()])
        trnaseq_contigs_db.disconnect()

        rows = []
        for seed_name, sample_read_counts_dict in read_counts_dict.items():
            for sample_name, read_counts in sample_read_counts_dict.items():
                assigned_read_count, own_read_count = read_counts
                rows.append({
                    'gene_callers_id': self.seed_id_dict[seed_name],
                    'contig_name': seed_name,
                    'sample_name': sample_name,
                    'assigned_read_count': assigned_read_count,
                    'relative_assigned_read_count':
                        assigned_read_count / SAMPLE_READ_COUNT_DICT[sample_name],
                    'own_read_count': own_read_count})
        self.write_table(pd.DataFrame(rows))


    def write_table(self, seeds_df):
        """Write the table of seeds, in which two more lines of headers follow the first"""
        with open(self.seeds_specific_txt_path, 'w') as seeds_file:
            seeds_file.write('\t'.join(seeds_df.columns) + '\n')
            seeds_file.write('\t' * (len(seeds_df.columns) - 1) + '\n')
            seeds_file.write('\t' * (len(seeds_df.columns) - 1) + '\n')
            seeds_df.to_csv(seeds_file, sep='\t', header=False, index=False)


class TestSeedTable(SeedReadCountsTestCase):
    """
    Tables without all header rows, without the numbers of reads, or from another merge are refused.
    """

    def setUp(self):
        super().setUp()
        self.write_seeds(
            {seed_name: get_trna_sequence('GTC') for seed_name in 'xyz'},
            {seed_name: {'s1': (100, 90), 's2': (50.5, 0)} for seed_name in 'xyz'})
        self.seeds_df = pd.read_csv(
            self.seeds_specific_txt_path, sep='\t', header=0, skiprows=[1, 2])


    def test_complete_table_is_accepted(self):
        check_seed_read_counts(self.seeds_specific_txt_path)


    @mock.patch('anvio.utils.get_required_version_for_db', return_value='1')
    def check_refusal_by_both_programs(self, message, _):
        """Check that both programs stop with an error message that includes the given text"""
        program = mock.MagicMock(
            trnaseq_contigs_db_info=mock.MagicMock(variant='trnaseq', version='1'),
            seeds_specific_txt_path=self.seeds_specific_txt_path,
            modifications_txt_path=self.seeds_specific_txt_path)
        for program_class in (Integrator, Affinitizer):
            with self.assertRaises(ConfigError) as context:
                program_class.sanity_check(program)
            self.assertIn(message, context.exception.e)


    def test_missing_column_is_refused(self):
        self.write_table(self.seeds_df.drop('own_read_count', axis=1))
        self.check_refusal_by_both_programs('own_read_count')


    def test_lost_header_rows_are_refused(self):
        with open(self.seeds_specific_txt_path) as seeds_file:
            first_row, second_row, _, *seed_rows = seeds_file.readlines()
        for rows in (
            seed_rows,
            [first_row, second_row] + seed_rows,
            [first_row, seed_rows[0], second_row] + seed_rows[1:]):
            with open(self.seeds_specific_txt_path, 'w') as seeds_file:
                seeds_file.writelines(rows)
            self.check_refusal_by_both_programs('three header rows')

        # The last table has row names in a column without a header, as R writes them by default.
        one_seed_df = self.seeds_df.assign(contig_name='x', sample_name=list('abcdef'))
        for seeds_df, options in (
            (self.seeds_df, {'index': False}),
            (one_seed_df, {'index': False}),
            (self.seeds_df, {'index_label': False})):
            seeds_df.to_csv(self.seeds_specific_txt_path, sep='\t', **options)
            self.check_refusal_by_both_programs('three header rows')


    def test_other_text_in_skipped_rows_is_accepted(self):
        with open(self.seeds_specific_txt_path) as seeds_file:
            first_row, _, _, *seed_rows = seeds_file.readlines()
        # Rows of positions are longer than the first one if columns were removed from all rows but
        # these. `pandas` fills blank cells with such labels if it loads all three rows as the
        # header.
        position_row = '\t' * len(self.seeds_df.columns) + '\t'.join('123456789') + '\n'
        label_row = '\t'.join(f'Unnamed: {i}_level_1' for i in range(6)) + '\n'
        for skipped_row in ('\n', position_row, label_row):
            with open(self.seeds_specific_txt_path, 'w') as seeds_file:
                seeds_file.writelines([first_row, skipped_row, skipped_row] + seed_rows)
            check_header_rows(self.seeds_specific_txt_path)


    def test_empty_cells_are_refused(self):
        self.seeds_df['assigned_read_count'] = None
        self.write_table(self.seeds_df)
        with self.assertRaises(ConfigError):
            check_seed_read_counts(self.seeds_specific_txt_path)


    def test_table_of_another_merge_is_refused(self):
        with self.trnaseq_contigs_db_info.load_db() as trnaseq_contigs_db:
            trnaseq_contigs_db.create_table(
                tables.trna_gene_hits_table_name,
                ['seed_gene_callers_id', 'seed_contig_name'],
                ['numeric', 'text'])
            # Seed 'x' is linked to two genes, and 'z' to none.
            trnaseq_contigs_db.insert_many(
                tables.trna_gene_hits_table_name, [(0, 'x'), (0, 'x'), (1, 'y')])
        # Only linked seeds have to match.
        for seeds_df in (self.seeds_df, self.seeds_df.replace({'contig_name': {'z': 'new'}})):
            self.write_table(seeds_df)
            check_linked_seeds(self.trnaseq_contigs_db_info, self.seeds_specific_txt_path)

        program = mock.MagicMock(
            trnaseq_contigs_db_info=self.trnaseq_contigs_db_info,
            seeds_specific_txt_path=self.seeds_specific_txt_path)
        # The ID of 'x' belongs to a new seed or to 'z', while 'y' has the same ID by chance. In the
        # other tables, 'x' is missing, or the rows of two merges are in the same table.
        other_merge_df = self.seeds_df.assign(contig_name=['new', 'new', 'y', 'y', 'z', 'z'])
        for seeds_df in (
            other_merge_df,
            self.seeds_df.assign(gene_callers_id=[2, 2, 1, 1, 0, 0]),
            self.seeds_df[self.seeds_df['contig_name'] != 'x'],
            pd.concat([self.seeds_df, other_merge_df]),
            pd.concat([other_merge_df, self.seeds_df])):
            self.write_table(seeds_df)
            with self.assertRaises(ConfigError) as context:
                Affinitizer.sanity_check(program)
            self.assertRegex(context.exception.e, "1 of the 2 seeds .* 'x' with the ID 0")


class TestSeedChoice(SeedReadCountsTestCase):
    """A gene gets the seed with the fewest mismatches, and then the highest relative abundance."""

    def get_chosen_seed(self, anticodon, mismatch_dict, permutation_dict={}):
        """
        Get the seed that is chosen for a gene, given the mismatches of the seeds to the gene and
        the substitutions in permuted seeds.
        """
        integrator = Integrator.__new__(Integrator)
        integrator.trnaseq_contigs_db_info = self.trnaseq_contigs_db_info
        integrator.seeds_specific_txt_path = self.seeds_specific_txt_path
        integrator.unambiguous_genome_assignment = False

        gene_sequence = get_trna_sequence(anticodon)
        rows = []
        for seed_name, mismatch in mismatch_dict.items():
            seed_length = len(self.seed_sequence_dict[seed_name])
            # Columns that do not matter here are left empty.
            row = dict.fromkeys(tables.trna_gene_hits_table_structure, '')
            row.update({
                'seed_contig_name': seed_name,
                'seed_permutation': permutation_dict.get(seed_name, ''),
                'contigs_db_project_name': 'genome',
                'contigs_db_hash': 'genome_hash',
                'gene_callers_id': 0,
                'anticodon': anticodon,
                'gene_sequence': gene_sequence,
                'mismatch': mismatch,
                'seed_alignment_start': 0,
                'gene_alignment_start': len(gene_sequence) - seed_length,
                'gene_alignment_stop': len(gene_sequence)})
            rows.append(row)
        hits_df = pd.DataFrame(rows).drop(['seed_gene_callers_id', 'gene_gene_callers_id'], axis=1)
        chosen_hits_df = integrator.filter_hits(hits_df)
        self.assertEqual(len(chosen_hits_df), 1)
        return chosen_hits_df['seed_contig_name'].iloc[0]


    def test_seed_with_highest_relative_abundance_is_chosen(self):
        sequence = get_trna_sequence('GTC')
        # The fragment has more reads, but a lower relative abundance on average.
        self.write_seeds(
            {'fragment': sequence[20:], 'whole': sequence},
            {'fragment': {'s1': (0, 0), 's2': (125, 125)}, 'whole': {'s1': (60, 5), 's2': (10, 0)}})
        self.assertEqual(self.get_chosen_seed('GTC', {'fragment': 0, 'whole': 0}), 'whole')
        self.assertEqual(self.get_chosen_seed('GTC', {'fragment': 0, 'whole': 1}), 'fragment')


    def test_inosine_is_not_a_mismatch(self):
        # Inosine is read as G.
        self.write_seeds(
            {'a34': get_trna_sequence('ACG'), 'g34': get_trna_sequence('GCG')},
            {'a34': {'s1': (100, 100)}, 'g34': {'s1': (10, 10)}})
        self.assertEqual(self.get_chosen_seed('ACG', {'a34': 1, 'g34': 1}), 'g34')
        # If the seed is permuted to A34, the mismatch is already gone.
        self.assertEqual(
            self.get_chosen_seed('ACG', {'a34': 0, 'g34': 0}, {'g34': '33A'}), 'a34')


    def test_seed_with_inosine_is_chosen_if_ten_times_more_abundant(self):
        # The seed with G34 also has a mismatch at position 37.
        a34_sequence = get_trna_sequence('ACG')
        g34_sequence = a34_sequence[:33] + 'GCGT' + a34_sequence[37:]
        # It still counts as a seed with G34 if it is permuted to A34.
        for a34_read_count, g34_read_count, mismatch, permutation, chosen_seed_name in (
            (10, 110, 2, '', 'g34'), (10, 110, 1, '33A', 'g34'), (10, 90, 2, '', 'a34'),
            (0, 0, 2, '', 'a34')):
            self.write_seeds(
                {'a34': a34_sequence, 'g34': g34_sequence},
                {'a34': {'s1': (a34_read_count, 0), 's2': (2 * a34_read_count, 0)},
                 'g34': {'s1': (g34_read_count, 0), 's2': (2 * g34_read_count, 0)}})
            self.assertEqual(
                self.get_chosen_seed('ACG', {'a34': 0, 'g34': mismatch}, {'g34': permutation}),
                chosen_seed_name)


    def test_fragment_after_anticodon_is_only_replaced_by_seed_that_contains_it(self):
        # Both seeds with G34 also have a mismatch at position 1. One comes from another tRNA, which
        # differs from the fragment.
        gene_sequence = get_trna_sequence('ACG')
        g34_sequence = 'A' + get_trna_sequence('GCG')[1:]
        other_sequence = g34_sequence[:60] + 'A' + g34_sequence[61:]
        for sequence, mismatch, chosen_seed_name in (
            (g34_sequence, 2, 'g34'), (other_sequence, 3, 'fragment')):
            self.write_seeds(
                {'fragment': gene_sequence[36:], 'g34': sequence},
                {'fragment': {'s1': (10, 10)}, 'g34': {'s1': (110, 110)}})
            self.assertEqual(
                self.get_chosen_seed('ACG', {'fragment': 0, 'g34': mismatch}), chosen_seed_name)


class TestIsoacceptors(SeedReadCountsTestCase):
    """Isoacceptors are compared between samples by the reads assigned to their seeds."""

    def get_isoacceptors(
        self, seed_genes_dict, read_counts_dict, fragment_genes_dict={}, seed_anticodon_dict={},
        **parameters):
        """
        Get the isoacceptors of genomes in samples relative to the reference.

        Parameters
        ==========
        seed_genes_dict : dict
            For each seed, the anticodon and the names of the genomes that have its gene.

        read_counts_dict : dict
            See `write_seeds`.

        fragment_genes_dict : dict
            For each seed that starts after the anticodon, the names of the genomes that have its
            genes, by the anticodons of these genes.

        seed_anticodon_dict : dict
            The anticodon in the sequence of each seed in which it differs from that of the gene.

        parameters : dict
            Attributes of `Affinitizer` that differ from those below.

        Returns
        =======
        isoacceptor_dict : dict
            The ratio to the reference and the variance of its logarithm by genome name, anticodon,
            and sample name.
        """
        seed_genes = [
            (seed_name, 0, anticodon, seed_genome_names)
            for seed_name, (anticodon, seed_genome_names) in seed_genes_dict.items()]
        for seed_name, anticodon_genomes_dict in fragment_genes_dict.items():
            for anticodon, seed_genome_names in anticodon_genomes_dict.items():
                seed_genes.append((seed_name, 36, anticodon, seed_genome_names))
        seed_sequence_dict = {}
        for seed_name, gene_alignment_start, anticodon, _ in seed_genes:
            trna_sequence = get_trna_sequence(seed_anticodon_dict.get(seed_name, anticodon))
            seed_sequence_dict[seed_name] = trna_sequence[gene_alignment_start:]
        self.write_seeds(seed_sequence_dict, read_counts_dict)

        rows = []
        genome_names = set()
        for seed_name, gene_alignment_start, anticodon, seed_genome_names in seed_genes:
            for genome_name in seed_genome_names:
                genome_names.add(genome_name)
                rows.append({
                    'entry_id': len(rows),
                    'seed_gene_callers_id': self.seed_id_dict[seed_name],
                    'seed_contig_name': seed_name,
                    'gene_contigs_db_hash': f'{genome_name}_hash',
                    'decoded_amino_acid': 'Xaa',
                    'anticodon': anticodon,
                    'gene_sequence': get_trna_sequence(anticodon),
                    'mismatch': 0,
                    'seed_alignment_start': 0,
                    'gene_alignment_start': gene_alignment_start})
        table_name = tables.trna_gene_hits_table_name
        table_structure = tables.trna_gene_hits_table_structure
        with self.trnaseq_contigs_db_info.load_db() as trnaseq_contigs_db:
            trnaseq_contigs_db.create_table(
                table_name, table_structure, tables.trna_gene_hits_table_types)
            trnaseq_contigs_db.insert_many(
                table_name,
                [tuple(row.get(column_name) for column_name in table_structure) for row in rows])

        affinitizer = Affinitizer.__new__(Affinitizer)
        affinitizer.trnaseq_contigs_db_info = self.trnaseq_contigs_db_info
        affinitizer.seeds_specific_txt_path = self.seeds_specific_txt_path
        affinitizer.genome_info_dict = {
            genome_name: {
                'contigs_db_info': SimpleNamespace(hash=f'{genome_name}_hash'),
                'profile_db_info': None,
                'collection_name': None,
                'bin_id': None}
            for genome_name in genome_names}
        affinitizer.seed_assignment = 'unambiguous_genome'
        affinitizer.min_coverage_ratio = 5
        affinitizer.min_coverage = 10
        affinitizer.min_isoacceptors = 1
        affinitizer.shared_isoacceptors = False
        affinitizer.exclude_unmodified_anticodons = []
        affinitizer.exclude_modified_anticodons = []
        affinitizer.sample_names = ['s1', 's2']
        affinitizer.analyzed_sample_names = ['s2']
        affinitizer.reference_sample_names = ['s1']
        for name, value in parameters.items():
            setattr(affinitizer, name, value)

        isoacceptors_df = affinitizer.get_isoacceptors()
        return {
            (row.genome_name, row.anticodon, row.trnaseq_sample_name):
                (row.abundance_ratio, row.log_supply_variance)
            for row in isoacceptors_df.itertuples(index=False)}


    def test_ratio_is_from_assigned_reads_and_variance_from_own_reads(self):
        isoacceptor_dict = self.get_isoacceptors(
            {'x': ('GTC', ['gA']), 'y': ('GTC', ['gA'])},
            {'x': {'s1': (60, 40), 's2': (80, 10)}, 'y': {'s1': (40, 0), 's2': (20, 10)}})
        self.assertEqual(list(isoacceptor_dict), [('gA', 'GTC', 's2')])
        # The isoacceptor has 100 reads in both samples, and all seeds have 1000 and 2000.
        ratio, variance = isoacceptor_dict['gA', 'GTC', 's2']
        self.assertAlmostEqual(ratio, 0.5)
        self.assertAlmostEqual(variance, K2 / 40 + K2 / 20)


    def test_isoacceptor_without_own_reads_is_treated_as_having_one(self):
        isoacceptor_dict = self.get_isoacceptors(
            {'x': ('GTC', ['gA'])}, {'x': {'s1': (100, 50), 's2': (100, 0)}})
        self.assertAlmostEqual(isoacceptor_dict['gA', 'GTC', 's2'][1], K2 / 50 + K2 / 1)


    def test_minimum_applies_to_assigned_reads(self):
        # 1.7, 8.1, and 0.2 add up to 9.999999999999998 rather than 10 if they are not rounded.
        for last_read_count, is_detected in ((0.2, True), (0.1, False)):
            read_counts = {'s1': (100, 100)}
            isoacceptor_dict = self.get_isoacceptors(
                {seed_name: ('GTC', ['gA']) for seed_name in 'xyz'},
                {'x': {'s2': (1.7, 0), **read_counts},
                 'y': {'s2': (8.1, 0), **read_counts},
                 'z': {'s2': (last_read_count, 0), **read_counts}})
            self.assertEqual(('gA', 'GTC', 's2') in isoacceptor_dict, is_detected)


    def test_minimum_applies_to_mean_of_reference_or_to_every_sample(self):
        for s2_read_count, shared_isoacceptors, is_detected in (
            (2, False, False), (8, False, True), (8, True, False), (10, True, True)):
            isoacceptor_dict = self.get_isoacceptors(
                {'x': ('GTC', ['gA'])},
                {'x': {'s1': (12, 1), 's2': (s2_read_count, 1), 's3': (100, 1)}},
                shared_isoacceptors=shared_isoacceptors,
                sample_names=['s1', 's2', 's3'],
                reference_sample_names=['s1', 's2'],
                analyzed_sample_names=['s3'])
            self.assertEqual(('gA', 'GTC', 's3') in isoacceptor_dict, is_detected)


    def test_reference_sample_is_not_compared_to_itself(self):
        # Of the reference samples, only 's1' has 'y', and only 's2' has 'z'. They still count for
        # the minimum number of isoacceptors, as otherwise 's2' would be lost from the reference.
        # Genome B is lost from 's2', where it only has 'v'.
        isoacceptor_dict = self.get_isoacceptors(
            {'x': ('GTC', ['gA']), 'y': ('GCC', ['gA']), 'z': ('TGC', ['gA']),
             'v': ('GTC', ['gB']), 'w': ('GCC', ['gB'])},
            {'x': {'s1': (100, 100), 's2': (100, 100), 's3': (100, 100)},
             'y': {'s1': (100, 100), 's2': (9, 9), 's3': (100, 100)},
             'z': {'s1': (9, 9), 's2': (100, 100), 's3': (9, 9)},
             'v': {'s1': (100, 100), 's2': (100, 100), 's3': (100, 100)},
             'w': {'s1': (100, 100), 's2': (9, 9), 's3': (100, 100)}},
            min_isoacceptors=2,
            sample_names=['s1', 's2', 's3'],
            reference_sample_names=['s1', 's2'],
            analyzed_sample_names=['s1', 's2', 's3'])
        self.assertEqual(
            set(isoacceptor_dict),
            {('gA', 'GTC', 's1'), ('gA', 'GTC', 's2'), ('gA', 'GTC', 's3'), ('gA', 'GCC', 's3'),
             ('gB', 'GTC', 's3'), ('gB', 'GCC', 's3')})
        # The reference is the geometric mean of 0.1 in 's1' and 0.05 in 's2'.
        ratio, variance = isoacceptor_dict['gA', 'GTC', 's3']
        self.assertAlmostEqual(ratio, 2 ** 0.5)
        self.assertAlmostEqual(variance, 1.5 * K2 / 100)


    def test_single_reference_sample_can_only_be_analyzed_along_with_others(self):
        for sample_names, is_compared_to_itself in ((['s1', 's2'], True), (['s1'], False)):
            isoacceptor_dict = self.get_isoacceptors(
                {'x': ('GTC', ['gA'])},
                {'x': {'s1': (100, 50), 's2': (100, 50)}},
                sample_names=sample_names,
                analyzed_sample_names=sample_names)
            self.assertEqual(('gA', 'GTC', 's1') in isoacceptor_dict, is_compared_to_itself)
            if is_compared_to_itself:
                ratio, variance = isoacceptor_dict['gA', 'GTC', 's1']
                self.assertAlmostEqual(ratio, 1)
                self.assertAlmostEqual(variance, 0)


    def test_shared_seed_is_given_to_genome_with_most_assigned_reads(self):
        # Genome B has more own reads.
        seed_genes_dict = {'a': ('GTC', ['gA']), 'b': ('GTC', ['gB']), 'ab': ('GCC', ['gA', 'gB'])}
        read_counts_dict = {
            'a': {'s1': (100, 10), 's2': (100, 10)},
            'b': {'s1': (20, 20), 's2': (20, 20)},
            'ab': {'s1': (50, 50), 's2': (50, 50)}}
        for min_coverage_ratio, genome_names in ((5, {'gA'}), (6, set())):
            isoacceptor_dict = self.get_isoacceptors(
                seed_genes_dict,
                read_counts_dict,
                seed_assignment='ambiguous_choose',
                min_coverage_ratio=min_coverage_ratio)
            self.assertEqual(
                {genome_name for genome_name, anticodon, _ in isoacceptor_dict
                 if anticodon == 'GCC'},
                genome_names)


    def test_seed_of_identical_genes_is_counted_once_in_genome(self):
        for seed_assignment in (
            'unambiguous_genome', 'unambiguous_db', 'ambiguous_all', 'ambiguous_choose'):
            for min_coverage, is_detected in ((15, True), (16, False)):
                isoacceptor_dict = self.get_isoacceptors(
                    {'x': ('GTC', ['gA', 'gA'])},
                    {'x': {'s1': (15, 15), 's2': (15, 15)}},
                    seed_assignment=seed_assignment,
                    min_coverage=min_coverage)
                self.assertEqual(('gA', 'GTC', 's2') in isoacceptor_dict, is_detected)


    def test_inosine_is_recognized_in_seed(self):
        # The gene has A34, and inosine is read as G.
        for seed_anticodon, anticodon in (('ACG', 'ACG'), ('GCG', 'ICG')):
            isoacceptor_dict = self.get_isoacceptors(
                {'x': ('ACG', ['gA'])},
                {'x': {'s1': (100, 100), 's2': (100, 100)}},
                seed_anticodon_dict={'x': seed_anticodon})
            self.assertEqual(list(isoacceptor_dict), [('gA', anticodon, 's2')])


    def test_inosine_is_assumed_in_fragment_after_anticodon(self):
        isoacceptor_dict = self.get_isoacceptors(
            {}, {'f': {'s1': (100, 100), 's2': (100, 100)}}, {'f': {'ACG': ['gA']}})
        self.assertEqual(list(isoacceptor_dict), [('gA', 'ICG', 's2')])


    def test_fragment_can_be_shared_by_isoacceptors_of_genome(self):
        # The fragment is only in 's2', where it adds 50 reads to the 100 of an isoacceptor.
        for seed_assignment, expected_ratio in (
            ('unambiguous_genome', 0.5), ('unambiguous_db', 0.5),
            ('ambiguous_all', 0.75), ('ambiguous_choose', 0.75)):
            isoacceptor_dict = self.get_isoacceptors(
                {'x': ('GTC', ['gA']), 'y': ('TGC', ['gA'])},
                {'x': {'s1': (100, 100), 's2': (100, 100)},
                 'y': {'s1': (100, 100), 's2': (100, 100)},
                 'f': {'s1': (0, 0), 's2': (50, 50)}},
                {'f': {'GTC': ['gA'], 'TGC': ['gA']}},
                seed_assignment=seed_assignment)
            self.assertEqual(set(isoacceptor_dict), {('gA', 'GTC', 's2'), ('gA', 'TGC', 's2')})
            for ratio, _ in isoacceptor_dict.values():
                self.assertAlmostEqual(ratio, expected_ratio)


    def test_fragment_shared_by_isoacceptors_is_counted_once_in_genome(self):
        # Genome A has 100 + 30 reads of seeds that are not in genome B, which has 30.
        read_counts_dict = {
            seed_name: {'s1': (read_count, 10), 's2': (read_count, 10)}
            for seed_name, read_count in (('a', 100), ('b', 30), ('ab', 50), ('f', 30))}
        for min_coverage_ratio, is_detected in ((4, True), (5, False)):
            isoacceptor_dict = self.get_isoacceptors(
                {'a': ('GTC', ['gA']), 'b': ('GTC', ['gB']), 'ab': ('TGC', ['gA', 'gB'])},
                read_counts_dict,
                {'f': {'GTC': ['gA'], 'GCC': ['gA']}},
                seed_assignment='ambiguous_choose',
                min_coverage_ratio=min_coverage_ratio)
            self.assertEqual(('gA', 'TGC', 's2') in isoacceptor_dict, is_detected)


if __name__ == '__main__':
    unittest.main()
