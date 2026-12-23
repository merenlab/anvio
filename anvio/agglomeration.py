#!/usr/bin/env python

import os
import math
import argparse

from collections import defaultdict

import anvio
import anvio.terminal as terminal
import anvio.filesnpaths as filesnpaths

from anvio.drivers.vmatch import Vmatch


__copyright__ = "Copyleft 2015-2026, The Anvi'o Project (http://anvio.org/)"
__credits__ = []
__license__ = "GPL 3.0"
__version__ = anvio.__version__
__maintainer__ = "Samuel Miller"
__email__ = "samuelmiller10@gmail.com"
__status__ = "Development"


pp = terminal.pretty_print


class Agglomerator:
    def __init__(self, seq_names, seq_strings, num_threads=1):
        """This class agglomerates sequences into clusters.

        All sequences are aligned to each other. The cluster seeded by a sequence contains the
        sequences that align to it, the sequences that align to those, and so on, so members of a
        cluster can differ by more than is allowed in an alignment. Any sequence can be a seed, and
        a sequence can be in the clusters of several seeds.

        Parameters
        ==========
        seq_names : list
            List of name strings corresponding to the sequences in `seq_strings`

        seq_strings : list
            List of sequence strings corresponding to the names in `seq_names`

        num_threads : int, 1
            Number of threads available for alignment
        """
        self.seq_dict = dict(zip(seq_names, seq_strings))
        self.num_threads = num_threads
        # Keys are sequence names, and values are the names of the sequences that align to them.
        self.aligned_query_dict = defaultdict(set)


    def align(self, max_mismatch_freq):
        """Align each sequence, end to end and without gaps, to the 3' end of the others that are at
        least as long, filling `aligned_query_dict`.

        The Vmatch driver leaves out exact matches; for tRNA-seq, the sequences should be
        dereplicated from the 3' end. Alignments to the interior of a longer sequence are ignored.
        In tRNA-seq, this can occur when the sequence is a tRNA-tRNA chimera.

        Parameters
        ==========
        max_mismatch_freq : float
            The maximum mismatch frequency, lying in the interval (0, 1), allowed in alignments. The
            higher the value, the larger the agglomerated clusters.
        """
        progress = terminal.Progress()
        progress.new("Agglomerating")
        progress.update("Writing FASTA file of sequences")
        seq_dict = self.seq_dict
        temp_dir_path = filesnpaths.get_temp_directory_path()
        fasta_path = os.path.join(temp_dir_path, 'seqs.fa')
        with open(fasta_path, 'w') as fasta_file:
            for name, seq_string in seq_dict.items():
                fasta_file.write(f">{name}\n{seq_string}\n")
        progress.end()

        align_df = Vmatch(argparse.Namespace(match_mode='query_substring_with_mismatches',
                                             fasta_db_file=fasta_path,
                                             fasta_query_file=fasta_path,
                                             num_threads=self.num_threads,
                                             max_hamming_dist=math.ceil(max(map(len, seq_dict.values())) * max_mismatch_freq),
                                             min_ident=int(100 - 100 * max_mismatch_freq),
                                             align_output_length=10,
                                             temp_dir=temp_dir_path)).search_queries()

        progress.new("Agglomerating")
        progress.update(f"Parsing {pp(len(align_df))} alignments")
        for query_name, target_name, query_start_in_target in zip(align_df['query_name'],
                                                                  align_df['target_name'],
                                                                  align_df['query_start_in_target']):
            if query_start_in_target + len(seq_dict[query_name]) == len(seq_dict[target_name]):
                self.aligned_query_dict[target_name].add(query_name)
        progress.end()


    def get_cluster(self, seed_name):
        """Get the names of the sequences in the cluster of a seed, including the seed itself.

        Parameters
        ==========
        seed_name : str
            Name of any input sequence

        Returns
        =======
        set
        """
        cluster = {seed_name}
        unsearched_names = [seed_name]
        while unsearched_names:
            new_names = self.aligned_query_dict.get(unsearched_names.pop(), set()) - cluster
            cluster |= new_names
            unsearched_names.extend(new_names)
        return cluster
