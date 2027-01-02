# pylint: disable=line-too-long
"""
Tests for the alignment of tRNA-seq seeds to tRNA genes in `anvio.genomictrnaseq` and for the
positions of nucleotides in seeds that are fragments in `anvio.trnaseq`.
"""

import unittest

import pandas as pd

from unittest import mock
from types import SimpleNamespace

import anvio
import anvio.tables as tables

from anvio.trnaseq import correct_fragment_features
from anvio.genomictrnaseq import Integrator, get_seed_wobble_position


__copyright__ = "Copyleft 2015-2026, The Anvi'o Project (http://anvio.org/)"
__credits__ = []
__license__ = "GPL 3.0"
__version__ = anvio.__version__
__maintainer__ = "Samuel Miller"
__email__ = "samuelmiller10@gmail.com"


# tRNA-Leu-GAG with a variable loop of 13 nucleotides
LEU_SEQUENCE = (
    'GCGGATGTGGTGGAATTGGTAGACACACACGTTTGAGGGGCGTGTGGCTTCGGCCTTGCGAGTTCAAGTCTCGCCATCCGCA')

COMPLEMENT_DICT = str.maketrans('ACGT', 'TGCA')

# Features from the 5' end to the 3' end with their lengths, except for the variable loop
FEATURE_LENGTH_DICT = {
    'fiveprime_acceptor_stem_sequence': 7,
    'position_8': 1,
    'position_9': 1,
    'fiveprime_d_stem_sequence': 4,
    'd_loop': 9,
    'threeprime_d_stem_sequence': 4,
    'position_26': 1,
    'fiveprime_anticodon_stem_sequence': 5,
    'anticodon_loop': 7,
    'threeprime_anticodon_stem_sequence': 5,
    'v_loop': None,
    'fiveprime_t_stem_sequence': 5,
    't_loop': 7,
    'threeprime_t_stem_sequence': 5,
    'threeprime_acceptor_stem_sequence': 7,
    'discriminator': 1}


class TestSeedAlignment(unittest.TestCase):
    """
    Seeds are aligned to tRNA genes without gaps, and can end before the end of genes called too
    long.
    """

    def get_hits(
        self, seed_sequence, *gene_sequences, decoded_amino_acid='Leu', variable_nts_dict={},
        full_gene=False):
        """Get the hits of a seed to genes, with nucleotides that can be substituted in the seed"""
        integrator = Integrator.__new__(Integrator)
        integrator.full_gene = full_gene
        integrator.max_mismatches = 3
        integrator.seed_permuter = SimpleNamespace(max_variable_positions=5)
        gene_df = pd.DataFrame(
            {'gene_sequence': gene_sequences, 'decoded_amino_acid': decoded_amino_acid})
        placement_dict = integrator.get_placement_dict(gene_df)
        return integrator.get_seed_hit_df(seed_sequence, variable_nts_dict, placement_dict)


    @mock.patch('anvio.hmmops.SequencesForHMMHits')
    def test_identical_genes_are_kept(self, hmm_hits_mock):
        # There are two copies of a gene in each of two genomes.
        gene_dict = {
            'gene_name': 'Leu_GAG', 'contig': 'contig', 'e_value': 50, 'start': 0, 'stop': 82,
            'sequence': LEU_SEQUENCE}
        hmm_hits_mock.return_value.get_sequences_dict_for_hmm_hits_in_splits.return_value = {
            0: {**gene_dict, 'gene_callers_id': 0}, 1: {**gene_dict, 'gene_callers_id': 1}}
        integrator = Integrator.__new__(Integrator)
        integrator.genome_info_dict = {
            name: {'contigs_db_info': mock.MagicMock(path=name, project_name=name, hash=name)}
            for name in ('gA', 'gB')}
        gene_df = integrator.get_gene_df()
        self.assertEqual(
            list(zip(gene_df['contigs_db_hash'], gene_df['gene_callers_id'])),
            [('gA', 0), ('gA', 1), ('gB', 0), ('gB', 1)])


    def test_seed_can_match_several_genes(self):
        # Two copies of the gene, one of them called too long, are among genes with a mismatch.
        other_sequence = 'A' + LEU_SEQUENCE[1: ]
        hits_df = self.get_hits(
            LEU_SEQUENCE, other_sequence, LEU_SEQUENCE + 'CA', other_sequence, LEU_SEQUENCE)
        self.assertEqual(hits_df['gene_index'].tolist(), [1, 3])
        self.assertEqual(hits_df['mismatch'].tolist(), [0, 0])


    def test_seed_can_have_three_mismatches(self):
        for mismatch_count, hit_count in ((3, 1), (4, 0)):
            seed_sequence = (
                LEU_SEQUENCE[: mismatch_count].translate(COMPLEMENT_DICT) +
                LEU_SEQUENCE[mismatch_count: ])
            self.assertEqual(len(self.get_hits(seed_sequence, LEU_SEQUENCE)), hit_count)


    def test_seed_is_permuted_to_match_gene(self):
        # Two modified G are read as T in the seed.
        seed_sequence = LEU_SEQUENCE[: 9] + 'T' + LEU_SEQUENCE[10: 37] + 'T' + LEU_SEQUENCE[38: ]
        hit = self.get_hits(
            seed_sequence, LEU_SEQUENCE, variable_nts_dict={9: ('G', ), 37: ('A', 'G')}).iloc[0]
        self.assertEqual((hit['seed_permutation'], hit['mismatch']), ('9G_37G', 0))


    def test_seed_must_start_at_start_of_gene_with_full_gene(self):
        for seed_sequence, hit_count in ((LEU_SEQUENCE, 1), (LEU_SEQUENCE[1: ], 0)):
            hits_df = self.get_hits(seed_sequence, LEU_SEQUENCE, full_gene=True)
            self.assertEqual(len(hits_df), hit_count)


    def test_seed_ends_up_to_four_nucleotides_before_end_of_gene(self):
        for seed_sequence in (LEU_SEQUENCE, LEU_SEQUENCE[30:]):
            for extra_nucleotides in ('', 'C', 'CA', 'CCA', 'CCAA'):
                hits_df = self.get_hits(seed_sequence, LEU_SEQUENCE + extra_nucleotides)
                self.assertEqual(len(hits_df), 1)
                hit = hits_df.iloc[0]
                self.assertEqual(hit['mismatch'], 0)
                self.assertEqual(hit['gene_alignment_stop'], len(LEU_SEQUENCE))
                self.assertEqual(
                    hit['gene_alignment_start'], len(LEU_SEQUENCE) - len(seed_sequence))
            self.assertTrue(self.get_hits(seed_sequence, LEU_SEQUENCE + 'CCAAA').empty)


    def test_seed_is_placed_before_cca_in_tie(self):
        # The seed also matches the end of the gene.
        gene_sequence = LEU_SEQUENCE + 'CCA' * 7
        hit = self.get_hits('CCA' * 6, gene_sequence).iloc[0]
        self.assertEqual(hit['mismatch'], 0)
        self.assertEqual(hit['gene_alignment_stop'], len(gene_sequence) - 3)


    def test_extra_nucleotide_at_start_of_histidine_seed_is_not_aligned(self):
        for extra_nucleotides in ('', 'CCA'):
            gene_sequence = LEU_SEQUENCE + extra_nucleotides
            for full_gene in (False, True):
                hit = self.get_hits(
                    'G' + LEU_SEQUENCE, gene_sequence, decoded_amino_acid='His',
                    full_gene=full_gene).iloc[0]
                self.assertEqual(
                    (hit['mismatch'], hit['seed_alignment_start'], hit['gene_alignment_start']),
                    (0, 1, 0))
            self.assertTrue(self.get_hits('G' + LEU_SEQUENCE, gene_sequence).empty)


class TestWobblePosition(unittest.TestCase):
    """Position 34 of a seed is found from the anticodon of the gene."""

    def test_position_depends_on_alignment(self):
        self.assertEqual(LEU_SEQUENCE[34: 37], 'GAG')
        for gene_start, seed_start, wobble_position in (
            (0, 0, 34), (0, 1, 35), (34, 0, 0), (35, 0, None)):
            self.assertEqual(
                get_seed_wobble_position(LEU_SEQUENCE, 'GAG', gene_start, seed_start),
                wobble_position)


    def test_anticodon_is_between_strands_of_stem(self):
        # 'GAG' is also in the D loop or the variable loop.
        for start in (15, 44):
            sequence = LEU_SEQUENCE[: start] + 'GAG' + LEU_SEQUENCE[start + 3: ]
            self.assertEqual(get_seed_wobble_position(sequence, 'GAG', 0, 0), 34)
        # The D loop is longer, and 'GAG' is also where the anticodon usually is.
        sequence = LEU_SEQUENCE[: 16] + 'A' + LEU_SEQUENCE[16: ]
        sequence = sequence[: 33] + 'GAG' + sequence[36: ]
        self.assertEqual(get_seed_wobble_position(sequence, 'GAG', 0, 0), 35)
        # In this tRNA-Pro-GGG, two more G follow the anticodon.
        sequence = (
            'CGGAGCGTAGCGCAGCCCGGTTAGCGCACTAGTCTGGGGGACTAGGGGTCGGAGGTTCGAATCCTCTCGCTCCGACCA')
        self.assertEqual(get_seed_wobble_position(sequence, 'GGG', 0, 0), 35)


    def test_anticodon_closest_to_usual_position(self):
        # Neither 'GAG' is between strands that pair.
        sequence = 'A' * 34 + 'GAG' + 'A' * 8 + 'GAG' + 'A' * 24
        self.assertEqual(get_seed_wobble_position(sequence, 'GAG', 0, 0), 34)


    def test_anticodon_of_gene_with_intron(self):
        # The intron is in the anticodon loop, and 'CAA' is also in the loop of the T arm.
        sequence = LEU_SEQUENCE[: 34] + 'CAAG' + 'AT' * 10 + LEU_SEQUENCE[38: ]
        self.assertEqual(get_seed_wobble_position(sequence, 'CAA', 0, 0), 34)


    def test_missing_anticodon(self):
        self.assertIsNone(get_seed_wobble_position(LEU_SEQUENCE, 'NNN', 0, 0))


class TestFragmentFeatures(unittest.TestCase):
    """Fragments take their features from the most similar complete seed."""

    def get_feature_dict(self, v_loop_length, start=0, first_feature=None):
        """
        Get the row of a seed in the table of features.

        Parameters
        ==========
        v_loop_length : int
            Length of the variable loop.

        start : int
            Position in the tRNA at which the seed starts.

        first_feature : str
            Features before this one are left empty.
        """
        feature_dict = dict.fromkeys(tables.trna_seed_feature_table_structure[1: ])
        position = -start
        is_included = first_feature is None
        for feature, length in FEATURE_LENGTH_DICT.items():
            stop = position + (v_loop_length if feature == 'v_loop' else length)
            is_included |= feature == first_feature
            if is_included:
                feature_dict[feature + '_start'] = position
                feature_dict[feature + '_stop'] = stop - 1
                if feature == 'd_loop':
                    # The lengths of two parts of the D loop vary. Here, each has 2 nucleotides.
                    feature_dict['alpha_start'] = position + 2
                    feature_dict['alpha_stop'] = position + 3
                    feature_dict['beta_start'] = position + 6
                    feature_dict['beta_stop'] = position + 7
            position = stop
        if not start:
            # The positions of both strands of a stem are in a string.
            feature_dict['acceptor_stem_start'] = f'0,{position - 8}'
            feature_dict['acceptor_stem_stop'] = f'6,{position - 2}'
        return feature_dict


    def test_fragment_takes_features_from_most_similar_complete_seed(self):
        start = 38
        fragment_sequence = LEU_SEQUENCE[start: ]
        # The end of the variable loop is taken to be the anticodon arm and a loop of 4.
        fragment_v_loop_length = 4
        fragment_start = len(LEU_SEQUENCE) - 13 + fragment_v_loop_length - len(fragment_sequence)
        other_sequence = (
            LEU_SEQUENCE[: 60] + LEU_SEQUENCE[60: 63].translate(COMPLEMENT_DICT) +
            LEU_SEQUENCE[63: ])
        shorter_sequence = LEU_SEQUENCE[: 20] + LEU_SEQUENCE[21: ]
        longer_sequence = LEU_SEQUENCE[: 20] + 'A' + LEU_SEQUENCE[20: ]
        # A complete seed can have 3 mismatches. The seeds with other variable loops are not used.
        # They are more abundant but have more mismatches, or are as similar but less abundant.
        for seeds in (
            [(LEU_SEQUENCE, 13)],
            [(other_sequence, 13)],
            [(other_sequence, 12), (LEU_SEQUENCE, 13)],
            [(LEU_SEQUENCE, 13), (shorter_sequence, 12), (longer_sequence, 14)]):
            feature_table_dict = {
                seed_id: self.get_feature_dict(v_loop_length)
                for seed_id, (_, v_loop_length) in enumerate(seeds)}
            seed_sequence_dict = {seed_id: sequence for seed_id, (sequence, _) in enumerate(seeds)}
            feature_table_dict['fragment'] = self.get_feature_dict(
                fragment_v_loop_length, fragment_start, 'anticodon_loop')
            seed_sequence_dict['fragment'] = fragment_sequence
            correct_fragment_features(feature_table_dict, seed_sequence_dict)
            self.assertEqual(feature_table_dict['fragment'], self.get_feature_dict(13, start))
            self.assertEqual(feature_table_dict[0], self.get_feature_dict(seeds[0][1]))


    def test_features_are_unknown_without_similar_complete_seed(self):
        other_sequence = (
            LEU_SEQUENCE[: 60] + LEU_SEQUENCE[60: 64].translate(COMPLEMENT_DICT) +
            LEU_SEQUENCE[64: ])
        # The other seed is missing, has 4 mismatches, or is not complete.
        for seed_sequence_dict, feature_table_dict in (
            ({}, {}),
            ({'other': other_sequence}, {'other': self.get_feature_dict(13)}),
            ({'other': LEU_SEQUENCE[11: ]}, {'other': self.get_feature_dict(13, 11, 'd_loop')})):
            seed_sequence_dict['fragment'] = LEU_SEQUENCE[30: ]
            feature_table_dict['fragment'] = self.get_feature_dict(13, 30, 'anticodon_loop')
            correct_fragment_features(feature_table_dict, seed_sequence_dict)
            self.assertEqual(
                feature_table_dict['fragment'],
                self.get_feature_dict(13, 30, 'fiveprime_t_stem_sequence'))


    def test_fragment_with_d_loop_takes_features_from_complete_seed(self):
        # The variable loop in the profile of each fragment is one nucleotide too short. The second
        # fragment has one nucleotide more than the complete seed, but its profile is not complete.
        for start in (12, -1):
            fragment_sequence = ('A' + LEU_SEQUENCE)[start + 1: ]
            feature_table_dict = {
                0: self.get_feature_dict(13), 1: self.get_feature_dict(12, start - 1, 'd_loop')}
            correct_fragment_features(feature_table_dict, {0: LEU_SEQUENCE, 1: fragment_sequence})
            self.assertEqual(feature_table_dict[1], self.get_feature_dict(13, start))


    def test_fragment_with_d_loop_keeps_features_without_similar_complete_seed(self):
        # Nucleotides before the first feature of the profile also get their positions.
        for start, first_feature in (
            (3, 'position_8'), (8, 'fiveprime_d_stem_sequence'), (9, 'd_loop'), (15, 'd_loop')):
            feature_table_dict = {0: self.get_feature_dict(13, start, first_feature)}
            correct_fragment_features(feature_table_dict, {0: LEU_SEQUENCE[start: ]})
            self.assertEqual(feature_table_dict[0], self.get_feature_dict(13, start))


if __name__ == '__main__':
    unittest.main()
