#!/usr/bin/env python

import numpy as np

from collections import defaultdict

import anvio
import anvio.terminal as terminal


__copyright__ = "Copyleft 2015-2026, The Anvi'o Project (http://anvio.org/)"
__credits__ = []
__license__ = "GPL 3.0"
__version__ = anvio.__version__
__maintainer__ = "Samuel Miller"
__email__ = "samuelmiller10@gmail.com"
__status__ = "Development"


class Agglomerator:
    def __init__(self, seq_names, seq_strings):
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
        """
        self.seq_dict = dict(zip(seq_names, seq_strings))
        # Keys are sequence names, and values are the names of the sequences that align to them.
        self.aligned_query_dict = defaultdict(set)


    def align(self, max_mismatch_freq):
        """Align each sequence, end to end and without gaps, to the 3' end of the others that are at
        least as long, filling `aligned_query_dict`.

        Exact matches are left out; for tRNA-seq, the sequences should be dereplicated from the 3'
        end. Alignments to the interior of a longer sequence are ignored. In tRNA-seq, this can
        occur when the sequence is a tRNA-tRNA chimera.

        Parameters
        ==========
        max_mismatch_freq : float
            The maximum mismatch frequency, lying in the interval [0, 1), allowed in alignments. It
            is rounded to the nearest hundredth. The higher the value, the larger the agglomerated
            clusters.
        """
        progress = terminal.Progress()
        progress.new("Agglomerating")
        progress.update("Aligning sequences")

        # Sequences are compared from the 3' end, so nts are stored in reverse.
        names = list(self.seq_dict)
        reverse_strings = [seq_string[::-1] for seq_string in self.seq_dict.values()]
        lengths = np.array([len(reverse_string) for reverse_string in reverse_strings], dtype=int)
        nts = np.zeros((len(names), lengths.max(initial=0)), dtype=np.uint8)
        for seq_nts, reverse_string in zip(nts, reverse_strings):
            seq_nts[: len(reverse_string)] = np.frombuffer(reverse_string.encode(), dtype=np.uint8)

        max_mismatch_counts = round(100 * max_mismatch_freq) * lengths // 100
        for max_mismatch_count in np.unique(max_mismatch_counts[max_mismatch_counts > 0]):
            # Cut queries with this limit into one more piece than the mismatches allowed. A target
            # within the limit has no mismatches in at least one piece, so only the targets that
            # share a piece with the query need to be compared to it.
            queries = np.flatnonzero(max_mismatch_counts == max_mismatch_count)
            min_query_length = min(lengths[queries])
            piece_length = min_query_length // (max_mismatch_count + 1)
            pieces = [slice(num_piece * piece_length, (num_piece + 1) * piece_length)
                      for num_piece in range(max_mismatch_count + 1)]

            targets_dict = defaultdict(list)
            for target in np.flatnonzero(lengths >= min_query_length):
                for num_piece, piece in enumerate(pieces):
                    targets_dict[num_piece, reverse_strings[target][piece]].append(target)
            targets_dict = {key: np.array(targets) for key, targets in targets_dict.items()}

            for query in queries:
                query_length = lengths[query]
                targets = np.concatenate([targets_dict[num_piece, reverse_strings[query][piece]]
                                          for num_piece, piece in enumerate(pieces)])
                targets = np.unique(targets)
                targets = targets[lengths[targets] >= query_length]
                are_mismatches = nts[targets, : query_length] != nts[query, : query_length]
                mismatch_counts = np.count_nonzero(are_mismatches, axis=1)
                targets = targets[(mismatch_counts > 0) & (mismatch_counts <= max_mismatch_count)]
                for target in targets:
                    self.aligned_query_dict[names[target]].add(names[query])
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
