"""Tests for the command line arguments of anvi-dereplicate-genomes."""

import unittest

from unittest import mock

from anvio.cli import dereplicate_genomes


class DereplicateGenomesArgumentsTestCase(unittest.TestCase):
    def get_args(self, *extra_args):
        argv = ['anvi-dereplicate-genomes', '-o', 'OUTPUT', '--program', 'fastANI',
                '--similarity-threshold', '0.90', *extra_args]

        with mock.patch('sys.argv', argv):
            return dereplicate_genomes.get_args()


    def test_min_fraction_accepts_a_fraction(self):
        self.assertEqual(self.get_args('--min-fraction', '0.1').min_fraction, 0.1)


    def test_min_fraction_default(self):
        self.assertEqual(self.get_args().min_fraction, 0.25)


if __name__ == '__main__':
    unittest.main()
