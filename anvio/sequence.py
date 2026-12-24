
"""Classes for sequence properties and manipulations"""

import itertools

from hashlib import sha1
from itertools import groupby
from operator import itemgetter
from collections import defaultdict

import anvio
import anvio.terminal as terminal
import anvio.constants as constants

from anvio.errors import ConfigError


__copyright__ = "Copyleft 2015-2024, The Anvi'o Project (http://anvio.org/)"
__credits__ = []
__license__ = "GPL 3.0"
__version__ = anvio.__version__
__maintainer__ = "Samuel Miller"
__email__ = "samuelmiller10@gmail.com"
__status__ = "Development"


pp = terminal.pretty_print


class Codon:
    def __init__(self):
        pass

    def get_codon_to_codon_sequence_trajectory(self, start_codon, end_codon, as_amino_acids=False):
        '''
        this returns a list of all possible sequence trajectories to get from one codon to another
        assuming the least amount of mutations necessary. if as_amino_acids, the trajectories will
        be converted into amino acid space
        '''
        indices_of_variation = []
        for i in range(3):
            if start_codon[i] != end_codon[i]:
                indices_of_variation.append(i)
        index_trajectories = list(itertools.permutations(indices_of_variation))

        all_trajectories = []
        for index_trajectory in index_trajectories:
            sequence_trajectory = [start_codon]
            mutate = list(start_codon)
            for index in index_trajectory:
                mutate[index] = end_codon[index]
                sequence_trajectory.append(''.join(mutate))
            all_trajectories.append(sequence_trajectory)

        if as_amino_acids:
            # each codon is converted to an amino acid. if two adjacent codons are the same amino
            # acid then only one is kept
            for i, trajectory in enumerate(all_trajectories):
                for j, node in enumerate(trajectory):
                    trajectory[j] = constants.codon_to_AA[node]

                # gets rid of duplicates
                all_trajectories[i] = list(dict.fromkeys(trajectory))

        return all_trajectories


    def get_codon_to_codon_dist_dictionary(self):
        """
        Returns a dictionary containing the number the nucleotide difference
        between two codons, and the number of transitions & transversions required to
        mutate from one codon to another.

        USAGE:
        =====
        >>> dist['TTC']['AAA']
        (3, 2, 1)

        Here, 3 is the total number of nucleotide differences, 2 is the number
        of transitions, and 1 is the number of transversions. Of course, the number of
        transitions added to the number of transversions is equal to the number of
        nucleotide differences.
        """

        codons = list(constants.codon_to_AA.keys())
        dist = {}

        mutation_type = {"AT": "transition",
                         "CG": "transition",
                         "AG": "transversion",
                         "AC": "transversion",
                         "CT": "transversion",
                         "GT": "transversion"}

        for start_codon in codons:
            dist[start_codon] = {}

            for end_codon in codons:

                # s = number transitions
                # v = number transversions
                s = 0; v = 0
                for nt_pos in range(3):

                    pair = ''.join(sorted(start_codon[nt_pos] + end_codon[nt_pos]))

                    if pair[0] == pair[1]:
                        continue
                    if mutation_type[pair] == "transition":
                        s += 1
                    if mutation_type[pair] == "transversion":
                        v += 1

                dist[start_codon][end_codon] = (s+v, s, v)

        return dist


class Composition:
    def __init__(self, sequence):
        self.sequence = sequence
        self.GC_content = 0.0

        self.report()


    def report(self):
        s = self.sequence
        raw_length = len(s)

        self.A = s.count('A')
        self.T = s.count('T')
        self.C = s.count('C')
        self.G = s.count('G')
        self.N = raw_length - (self.A + self.T + self.C + self.G)
        length = raw_length - self.N

        if not length:
            # sequence is composed of only N's
            self.GC_content = 0.0
        else:
            self.GC_content = (self.G + self.C) * 1.0 / length


class Kmerizer:
    def __init__(self, names, seqs):
        """Gets hashed k-mers from input sequences.

        Parameters
        ==========
        names : list
            Name strings corresponding to sequences in `seqs`

        seqs : list
            Sequence strings
        """
        if len(names) != len(seqs):
            raise ConfigError("Your Kmerizer input lists were not the same length. "
                              "`names` had a length of %s, while `seqs` had a length of %s."
                              % (pp(len(names)), pp(len(seqs))))

        self.names = names
        self.seqs = seqs


    def get_prefixes_full_seq_dict(self, kmer_sizes):
        kmer_sizes.sort()
        kmer_dict = {kmer_size: defaultdict(list) for kmer_size in kmer_sizes}
        targets = []
        for name, seq_string in zip(self.names, self.seqs):
            target = MappableAlignedTarget(seq_string, name=name)
            targets.append(target)
            seq_length = len(seq_string)
            for kmer_size in kmer_sizes:
                if kmer_size > seq_length:
                    break

                hashed_kmer = sha1(seq_string[: kmer_size].encode('utf-8'), usedforsecurity=False).hexdigest()
                kmer_dict[kmer_size][hashed_kmer].append(target)
        return kmer_dict, targets


    def get_prefix_target_dict(self, kmer_size):
        kmer_dict = defaultdict(dict)
        targets = []
        for name, seq_string in zip(self.names, self.seqs):
            if kmer_size > len(seq_string):
                continue

            target = MappableAlignedTarget(seq_string)
            targets.append(target)

            hashed_kmer = sha1(seq_string[: kmer_size].encode('utf-8'), usedforsecurity=False).hexdigest()
            kmer_dict[hashed_kmer][name] = target
        return kmer_dict, targets


    def get_prefix_kmer_dict(self, kmer_size, include_full_length=True):
        """Get k-mers of a given size from the beginning of input sequences.

        Parameters
        ==========
        kmer_size : int
            Length of the k-mers to be extracted

        include_full_length : bool, True
            Whether to include or ignore full-length input sequences among the hashed k-mers

        Returns
        =======
        kmer_dict : dict
            Keys are unique k-mer strings identified from the input sequences.
            Values are lists of the names of input sequences containing the k-mer.
            These lists are sorted in descending order of sequence length and then alphanumerically by ID.
        """
        kmer_dict = {}
        for name, seq in zip(self.names, self.seqs):
            if include_full_length:
                # Include input seqs as k-mers.
                if kmer_size > len(seq):
                    continue
            elif kmer_size >= len(seq):
                # Do not include input seqs as k-mers.
                continue

            hashed_kmer = sha1(seq[: kmer_size].encode('utf-8'), usedforsecurity=False).hexdigest()
            if hashed_kmer in kmer_dict:
                kmer_dict[hashed_kmer].append((name, len(seq)))
            else:
                kmer_dict[hashed_kmer] = [(name, len(seq))]

        for hashed_kmer, parent_seqs in kmer_dict.items():
            kmer_dict[hashed_kmer] = [name for name, seq_length
                                      in sorted(parent_seqs, key=lambda t: (-t[1], t[0]))]
        return kmer_dict


class Cluster:
    """The first item of each attribute in the cluster should be the seed, or representative,
    item."""

    __slots__ = (
        'member_names',
        'member_seqs',
        'member_extras'
    )

    def __init__(self):
        self.member_names = []
        self.member_seqs = []
        self.member_extras = []


class Dereplicator:
    def __init__(self, names, seq_strings, extras=None, num_threads=1):
        """This class has methods to dereplicate input sequences in different ways.

        Parameters
        ==========
        names : list
            Name strings corresponding to sequences in `seq_strings`

        seq_strings : list
            Sequence strings

        extras : list, None
            Extra items of any type associated with each input sequence

        num_threads : int, 1
            Threads available for multithreaded operations
        """
        if len(names) != len(seq_strings):
            raise ConfigError("Your Dereplicator input lists were not the same length. "
                              "`names` had a length of %s, while `seq_strings` had a length of %s."
                              % (pp(len(names)), pp(len(seq_strings))))

        if extras:
            if len(extras) != len(seq_strings):
                raise ConfigError("Your Dereplicator input lists were not the same length. "
                                  "`extras` had a length of %s, while `names` and `seq_strings` had a length of %s."
                                  % (pp(len(extras)), pp(len(seq_strings))))

        self.names = names
        self.seq_strings = seq_strings
        self.extras = extras
        self.num_threads = num_threads


    def full_length_dereplicate(self):
        """Cluster identical sequences.

        Returns
        =======
        clusters : list
            List of Cluster objects for each dereplicated sequence
        """
        clusters = []

        if self.extras:
            seq_info = sorted(zip(self.seq_strings, zip(self.names, self.extras)),
                              key=lambda x: (x[0], x[1][0]))
            for _, group in groupby(seq_info, key=itemgetter(0)):
                # Ex.: list(group) = [(<seq_string 1>, (<name 1>, <extra 1>)), (<seq_string 2>, (<name 2>, <extra 2>)), ...]
                cluster = Cluster()
                for member_info in group:
                    cluster.member_names.append(member_info[1][0])
                    cluster.member_seqs.append(member_info[0])
                    cluster.member_extras.append(member_info[1][1])
                clusters.append(cluster)

        else:
            seq_info = sorted(zip(self.seq_strings, self.names), key=itemgetter(0, 1))
            for _, group in groupby(seq_info, key=itemgetter(0)):
                # Ex.: list(group) = [(<seq_string 1>, <name 1>), (<seq_string 2>, <name 2>), ...]
                cluster = Cluster()
                for member_info in group:
                    cluster.member_names.append(member_info[1])
                    cluster.member_seqs.append(member_info[0])
                clusters.append(cluster)

        clusters.sort(key=lambda cluster: (-len(cluster.member_names), cluster.member_names[0]))
        return clusters


    def prefix_dereplicate(self):
        """Form clusters with member sequences being prefix subsequences of seed sequences.

        Member sequences can occur in multiple clusters.

        Returns
        =======
        clusters : list
            List of Cluster objects
        """
        kmer_size = min(map(len, self.seq_strings))

        kmer_dict, targets = Kmerizer(self.names, self.seq_strings).get_prefix_target_dict(kmer_size)

        hashed_prefixes = [sha1(seq_string[: kmer_size].encode('utf-8'), usedforsecurity=False).hexdigest()
                           for seq_string in self.seq_strings]

        if self.extras:
            for query_name, query_seq_string, query_extra_item, prefix_hash, query_as_target in zip(self.names, self.seq_strings, self.extras, hashed_prefixes, targets):
                # Record which target sequences contain the query sequence as a prefix subsequence.
                hit_found = False
                for target_name, candidate_target in kmer_dict[prefix_hash].items():
                    if query_seq_string == candidate_target.seq_string[: len(query_seq_string)]:
                        if len(query_seq_string) != len(candidate_target.seq_string):
                            candidate_target.alignments.append((query_name, query_seq_string, query_extra_item))
                            hit_found = True
                if hit_found:
                    query_as_target.hit_another_target = True

            clusters = []
            for query_name, query_seq_string, query_extra_item, query_as_target in zip(self.names, self.seq_strings, self.extras, targets):
                if query_as_target.hit_another_target:
                    continue

                cluster = Cluster()
                cluster.member_names.append(query_name)
                cluster.member_seqs.append(query_seq_string)
                cluster.member_extras.append(query_extra_item)
                if query_as_target.alignments:
                    for item_for_different_query in sorted(query_as_target.alignments,
                                                           key=lambda query_item: (-len(query_item[1]), query_item[0])):
                        cluster.member_names.append(item_for_different_query[0])
                        cluster.member_seqs.append(item_for_different_query[1])
                        cluster.member_extras.append(item_for_different_query[2])
                clusters.append(cluster)
        else:
            for query_name, query_seq_string, prefix_hash, query_as_target in zip(self.names, self.seq_strings, hashed_prefixes, targets):
                # Record which target sequences contain the query sequence as a prefix subsequence.
                hit_found = False
                for target_name, candidate_target in kmer_dict[prefix_hash].items():
                    if query_seq_string == candidate_target.seq_string[: len(query_seq_string)]:
                        if len(query_seq_string) != len(candidate_target.seq_string):
                            candidate_target.alignments.append((query_name, query_seq_string))
                            hit_found = True
                if hit_found:
                    query_as_target.hit_another_target = True

            clusters = []
            for query_name, query_seq_string, query_as_target in zip(self.names, self.seq_strings, targets):
                if query_as_target.hit_another_target:
                    continue

                cluster = Cluster()
                cluster.member_names.append(query_name)
                cluster.member_seqs.append(query_seq_string)
                if query_as_target.alignments:
                    for item_for_different_query in sorted(query_as_target.alignments,
                                                           key=lambda query_item: (-len(query_item[1]), query_item[0])):
                        cluster.member_names.append(item_for_different_query[0])
                        cluster.member_seqs.append(item_for_different_query[1])
                clusters.append(cluster)

        clusters.sort(key=lambda cluster: (-len(cluster.member_names), cluster.member_names[0]))
        return clusters


class AlignedTarget:
    __slots__ = ('seq_string', 'name', 'alignments')

    def __init__(self, seq_string, name=None):
        self.seq_string = seq_string
        self.name = name
        self.alignments = []


class MappableAlignedTarget(AlignedTarget):
    __slots__ = ('hit_another_target', )

    def __init__(self, seq_string, name=None):
        super().__init__(seq_string, name=name)
        self.hit_another_target = False
