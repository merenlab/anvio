"""Library for tRNA-seq dataset operations

`bin/anvi-trnaseq` and `bin/anvi-merge-trnaseq` are the default clients using this module.
`anvi-trnaseq` instantiates a `TRNASeqDataset` object. `anvi-merge-trnaseq` instantiates a
`DatabaseMerger` object. The clients call the objects' `process` methods to start the analytic
workflows.

Each sequence library in an experiment is processed separately as a `TRNASeqDataset`, storing an
information-rich anvi'o tRNA-seq database. `DatabaseMerger` finds reference seed sequences from a
set of tRNA-seq databases, storing seeds in an anvi'o contigs database and coverage patterns for
each dataset in anvi'o profile and auxiliary databases. Contigs and profile databases interface with
a range of other tools in the anvi'o platform.


GLOSSARY of essential terms
===========================
Feature: Canonical feature or structural element of tRNA, e.g., anticodon stem

Read: Synonymous with merged paired-end tRNA-seq read oriented 5'->3'

Feature profile (profile): 5'->3' features identified de novo from the 3' end in a merged tRNA-seq
    read

Profiled sequence: Sequence with an assigned feature profile, which may or may not span the whole
    length of the sequence from the 3' end, but which at minimum includes the T arm

Full profile (tRNA profile): Profile that spans (nearly) the full length of the sequence, with a
    small number of unprofiled nucleotides allowed at the 5' end when that number is less than the
    minimum length of a missing next 5' tRNA feature

Truncated profile: Profile that does not span (nearly) the full length of the sequence (e.g., a
    sequence is a chimera of two 3' tRNA fragments and the profile covers the 3' fragment but not
    the unexpected 5' fragment)

Potential modification-induced substitution (sub): Detected as 3-4 different nucleotides at a tRNA
    position, potentially the effect of semi-random nucleotide addition at the site of a modified
    nucleotide during reverse transcription

Potential modification-induced indel (indel): Detected by alignment of tRNA sequences with and
    without potential modification-induced substitutions, indels result from reverse transcriptase
    skipping or adding extra nucleotides due to interaction with a modification (substitutions are
    generally more common than deletions, which in turn are more common than insertions)

Unique sequence (U): Set of dereplicated merged paired-end tRNA-seq reads

Nontemplated nucleotide: Reverse transcription artifact typically added to the 5' end of a read

Trimmed sequence (T): Set of unique sequences that are identical after trimming sequence extensions
    5' of the acceptor stem and 3' of the discriminator nucleotide, e.g., nontemplated 5'
    nucleotides and 3'-CCA acceptor

Normalized sequence (N): The longest of a set of trimmed sequences, with shorter sequences being
    tRNA fragment subsequences

Nonspecific sequence: In contrast to a specific sequence, a trimmed sequence (or its component
    unique sequences and reads) that occurs in multiple normalized sequences (cannot be resolved to
    a single normalized sequence) due to it being a tRNA fragment

Mapped fragment: Sequence without a feature profile that maps to a normalized sequence and may
    include extra nucleotides beyond the trimmed 5' end of the normalized sequence but not
    nucleotides in the trimmed 3' terminus of the normalized sequence

Modified sequence (M): Set of normalized sequences differing by potential modification-induced
    substitutions and optionally indels


ABBREVIATIONS
=============
M: Modified seq

N: Normalized seq
-----------------
Nf: N with full profile
Nc: N with truncated profile
Nb: N with subs but not indels
Nqf: Nf with full profile but no subs (only important as queries in finding indels)
Nq: Nqf, Nc, or Nb of another M queried against Nb targets to find indels
Ni: N with indels and optionally subs, or without indels if it fits M at least as well that way
Nu: N that is not part of M, unlike Nb and Ni (only used in `anvi-merge-trnaseq`)

T: Trimmed seq
--------------
Tp: T with profile
Tf: T with full profile
Tc: T with truncated profile
Tm: Mapped T
Ti: T that is part of Ni (Ti does not necessarily contain indels, even if Ni does)
Tip: Ti derived from Tp
Tim: Ti derived from Tm

U: Unique seq
-------------
Un: U not found to have tRNA profile
Up: U with profile
Uc: U with truncated profile
Uf: U with full profile
Us: U with full profile transferred from another Uf
Um: Mapped U
Ui: U that is part of Ti and Ni (Ui does not necessarily contain indels, even if Ni does)
Uif: Ui derived from Uf
Uim: Ui derived from Um
"""

import os
import re
import sys
import time
import queue
import shutil
import argparse
import numpy as np
import pandas as pd
import pickle as pkl
import matplotlib.pyplot as plt

# multiprocess is a fork of multiprocessing that uses the dill serializer instead of pickle
# using the multiprocessing module directly results in a pickling error in Python 3.10 which
# goes like this:
#
#   >>> AttributeError: Can't pickle local object 'SOMEFUNCTION.<locals>.<lambda>' multiprocessing
#
import multiprocess as multiprocessing

from numba import jit
from hashlib import sha1
from functools import partial
from typing import NamedTuple
from bisect import bisect_left
from operator import itemgetter
from statistics import multimode
from itertools import chain, groupby
from matplotlib.gridspec import GridSpec
from matplotlib.ticker import MaxNLocator
from collections import ChainMap, Counter, defaultdict, OrderedDict

import anvio
import anvio.dbops as dbops
import anvio.utils as utils
import anvio.tables as tables
import anvio.fastalib as fastalib
import anvio.terminal as terminal
import anvio.constants as constants
import anvio.clustering as clustering
import anvio.filesnpaths as filesnpaths
import anvio.tables.miscdata as miscdata
import anvio.trnaidentifier as trnaidentifier
import anvio.auxiliarydataops as auxiliarydataops

from anvio.dbinfo import DBInfo
from anvio.errors import ConfigError
from anvio.sequence import Dereplicator
from anvio.agglomeration import Agglomerator
from anvio.tables.views import TablesForViews
from anvio.tables.miscdata import TableForLayerOrders


__copyright__ = "Copyleft 2015-2026, The Anvi'o Project (http://anvio.org/)"
__credits__ = []
__license__ = "GPL 3.0"
__version__ = anvio.__version__
__maintainer__ = "Samuel Miller"
__email__ = "samuelmiller10@gmail.com"


pp = terminal.pretty_print

MAXSIZE = sys.maxsize

ALL_NTS = tuple(constants.nucleotides)
UNAMBIG_NTS = ('A', 'C', 'G', 'T')
UNAMBIG_NTS_LIST = list(UNAMBIG_NTS)
NT_INT_DICT = {nt: i for i, nt in enumerate(UNAMBIG_NTS, start=1)}
INT_NT_DICT = {i: nt for i, nt in enumerate(UNAMBIG_NTS, start=1)}

AMINO_ACIDS = constants.amino_acids
ANTICODON_AA_DICT = constants.anticodon_to_AA
ANTICODONS = list(ANTICODON_AA_DICT)
AA_ANTICODON_DICT = constants.AA_to_anticodons
TRNA_FEATURE_NAMES = constants.TRNA_FEATURE_NAMES

# The user can specify in `anvi-trnaseq` what defines a long (biological vs. non-templated) 5'
# extension. The variable is set by `TRNASeqDataset.__init__`.
MIN_LENGTH_LONG_5PRIME_EXTENSION = 4
# The user can profile tRNA that does not end in any 3' terminus, such as CCA. Normally, such
# sequences are not profiled but may be mapped.
PROFILE_ABSENT_3PRIME_TERMINUS = False


class UniqueSequence(object):
    """A dereplicated tRNA-seq read."""
    # Instances of this class are called `seq_U`.

    __slots__ = ('string', 'name', 'read_count')

    def __init__(self, string, name, read_count):
        self.string = string
        self.name = name
        self.read_count = read_count


class UniqueProfileSequence(UniqueSequence):
    """A tRNA feature profile, either full or truncated, was assigned to the sequence."""
    # Instances of this class are called `seq_Up`.

    __slots__ = (
        'feature_starts',
        'feature_stops',
        'has_complete_feature_set',
        'has_His_G',
        'alpha_start',
        'alpha_stop',
        'beta_start',
        'beta_stop',
        'anticodon_string',
        'anticodon_aa',
        'contains_anticodon',
        'length_3prime_terminus',
        'num_conserved',
        'num_unconserved',
        'num_paired',
        'num_unpaired',
        'unconserved_info',
        'unpaired_info',
        'profiled_seq_length',
        'name_T'
    )

    def __init__(self, string, name, read_count, profile):
        super().__init__(string, name, read_count)

        self.feature_starts = tuple([f.start_pos if hasattr(f, 'start_pos') else f.start_positions for f in profile.features])
        self.feature_stops = tuple([f.stop_pos if hasattr(f, 'stop_pos') else f.stop_positions for f in profile.features])
        self.alpha_start = profile.alpha_start
        self.alpha_stop = profile.alpha_stop
        self.beta_start = profile.beta_start
        self.beta_stop = profile.beta_stop
        self.anticodon_string = anticodon = profile.anticodon_seq
        self.anticodon_aa = profile.anticodon_aa if profile.anticodon_aa else None
        self.contains_anticodon = True if anticodon else False
        self.length_3prime_terminus = len(profile.threeprime_terminus_seq)
        self.num_conserved = profile.num_conserved
        self.num_unconserved = profile.num_unconserved
        self.num_paired = profile.num_paired
        self.num_unpaired = profile.num_unpaired
        self.unconserved_info = tuple(profile.unconserved_info) if profile.unconserved_info else tuple()
        self.unpaired_info = tuple(profile.unpaired_info) if profile.unpaired_info else tuple()
        self.profiled_seq_length = len(profile.profiled_seq)
        self.name_T = None


class UniqueFullProfileSequence(UniqueProfileSequence):
    """A full tRNA feature profile was assigned to the sequence."""
    # Instances of this class are called `seq_Uf`.

    __slots__ = (
        'has_complete_feature_set',
        'has_His_G',
        'num_extrap_5prime_nts',
        'xtra_5prime_length'
    )

    def __init__(self, string, name, read_count, profile):
        super().__init__(string, name, read_count, profile)

        self.has_complete_feature_set = profile.has_complete_feature_set
        self.has_His_G = True if profile.features[0].name == 'tRNA-His position 0' else False
        self.num_extrap_5prime_nts = profile.num_in_extrapolated_fiveprime_feature
        self.xtra_5prime_length = 0 if profile.num_extra_fiveprime is None else profile.num_extra_fiveprime


class UniqueTruncatedProfileSequence(UniqueProfileSequence):
    """A truncated tRNA feature profile was assigned to the sequence."""
    # Instances of this class are called `seq_Uc`.

    __slots__ = ('trunc_profile_index', )

    def __init__(self, string, name, read_count, profile):
        super().__init__(string, name, read_count, profile)

        self.trunc_profile_index = profile.trunc_profile_index


class UniqueTransferredProfileSequence(UniqueFullProfileSequence):
    """This object is generated as part of the determination of Nf from Tf. This type of seq is
    produced in the special circumstance that the profile of a shorter Tf is transferred to a longer
    Tf, because the longer Tf was originally found to have a complete profile, but a shorter 3'
    subseq also had a complete profile; so, parsimoniously, the profile of the shorter Tf was
    transferred to the longer, and the additional 5' nts of the longer Tf reclassified as extra nts
    beyond the 5' end of a mature tRNA sequence."""
    # Instances of this class are called `seq_Us`.

    __slots__ = ('defunct_Uf', )

    def __init__(self, defunct_Uf, replacement_dict):
        UniqueSequence.__init__(self, defunct_Uf.string, defunct_Uf.name, defunct_Uf.read_count)

        string_U = defunct_Uf.string
        length_U = len(string_U)
        stop_T_in_U = length_U - string_U[::-1].index(replacement_dict['string_T'][::-1])

        feature_starts = []
        for feature_start_from_T_3prime in replacement_dict['feature_starts_from_T_3prime']:
            if isinstance(feature_start_from_T_3prime, int):
                feature_starts.append(stop_T_in_U + feature_start_from_T_3prime)
            else:
                feature_starts.append(tuple([stop_T_in_U + strand_start_from_T_3prime for strand_start_from_T_3prime in feature_start_from_T_3prime]))
        self.feature_starts = tuple(feature_starts)

        feature_stops = []
        for feature_stop_from_T_3prime in replacement_dict['feature_stops_from_T_3prime']:
            if isinstance(feature_stop_from_T_3prime, int):
                feature_stops.append(stop_T_in_U + feature_stop_from_T_3prime)
            else:
                feature_stops.append(tuple([stop_T_in_U + strand_stop_from_T_3prime for strand_stop_from_T_3prime in feature_stop_from_T_3prime]))
        self.feature_stops = tuple(feature_stops)

        self.has_complete_feature_set = True
        self.num_extrap_5prime_nts = 0
        self.has_His_G = replacement_dict['has_His_G']
        self.alpha_start = None if replacement_dict['alpha_start_from_T_3prime'] is None else stop_T_in_U + replacement_dict['alpha_start_from_T_3prime']
        self.alpha_stop = None if replacement_dict['alpha_stop_from_T_3prime'] is None else stop_T_in_U + replacement_dict['alpha_stop_from_T_3prime']
        self.beta_start = None if replacement_dict['beta_start_from_T_3prime'] is None else stop_T_in_U + replacement_dict['beta_start_from_T_3prime']
        self.beta_stop = None if replacement_dict['beta_stop_from_T_3prime'] is None else stop_T_in_U + replacement_dict['beta_stop_from_T_3prime']
        self.anticodon_string = replacement_dict['anticodon_string']
        self.anticodon_aa = replacement_dict['anticodon_aa']
        self.contains_anticodon = replacement_dict['contains_anticodon']
        self.length_3prime_terminus = length_U - stop_T_in_U
        self.num_conserved = replacement_dict['num_conserved']
        self.num_unconserved = replacement_dict['num_unconserved']
        self.num_paired = replacement_dict['num_paired']
        self.num_unpaired = replacement_dict['num_unpaired']

        unconserved_info = []
        for unconserved_tuple in replacement_dict['unconserved_info_from_T_3prime']:
            unconserved_info.append((stop_T_in_U + unconserved_tuple[0],
                                     unconserved_tuple[1],
                                     unconserved_tuple[2]))
        self.unconserved_info = tuple(unconserved_info)

        unpaired_info = []
        for unpaired_tuple in replacement_dict['unpaired_info_from_T_3prime']:
            unpaired_info.append((stop_T_in_U + unpaired_tuple[0],
                                  stop_T_in_U + unpaired_tuple[1],
                                  unpaired_tuple[2],
                                  unpaired_tuple[3]))
        self.unpaired_info = tuple(unpaired_info)

        self.profiled_seq_length = replacement_dict['profiled_seq_without_terminus_length'] + self.length_3prime_terminus
        self.xtra_5prime_length = length_U - self.profiled_seq_length
        self.name_T = None

        # Store the defunct profile information for posterity.
        self.defunct_Uf = defunct_Uf


class UniqueMappedSequence(UniqueSequence):
    """This object is generated in the identification of tRNA fragments by mapping."""
    # Instances of this class are called `seq_Um`.

    __slots__ = ('xtra_5prime_length', 'name_T')

    def __init__(self, string, name, read_count, xtra_5prime_length=0):
        super().__init__(string, name, read_count)

        self.xtra_5prime_length = xtra_5prime_length
        self.name_T = None


class UniqueIndelSequence(UniqueSequence):
    """This object is generated in the identification of tRNA sequences with indels. Nq are found to
    have indels, which can contradict feature profiles and the lengths of 5' extensions and 3'
    termini in existing U. No profile is assigned to this object."""
    # Instances of this class are called `seq_Ui`.

    __slots__ = ('orig_U', 'xtra_5prime_length', 'length_3prime_terminus', 'name_T')

    def __init__(self, seq_U, length_3prime_terminus=0, xtra_5prime_length=0):
        super().__init__(seq_U.string, seq_U.name, seq_U.read_count)

        self.orig_U = seq_U
        self.length_3prime_terminus = length_3prime_terminus
        self.xtra_5prime_length = xtra_5prime_length
        self.name_T = None


class TrimmedSequence(object):
    """A tRNA sequence with bases trimmed 5' of the acceptor stem (or 5'-G in the case of tRNA-His)
    and 3' of the discriminator.

    The purpose of trimming is to collapse non-biological variability prevalent at the ends of
    reads.

    EXAMPLE 1:
    E. coli tRNA-Ala-GGC-1-1
     GGGGCTATAGCTCAGCTGGGAGAGCGCTTGCATGGCATGCAAGAGGTCAGCGGTTCGATCCCGCTTAGCTCCACCA

    This collapses to the following T, removing the 3' terminus (the acceptor happens to be genomic
    rather than post-transcriptionally added in this example, but it doesn't matter):
     GGGGCTATAGCTCAGCTGGGAGAGCGCTTGCATGGCATGCAAGAGGTCAGCGGTTCGATCCCGCTTAGCTCCA

    Examples of possible Up that collapse to T:
    AGGGGCTATAGCTCAGCTGGGAGAGCGCTTGCATGGCATGCAAGAGGTCAGCGGTTCGATCCCGCTTAGCTCCACCA
     GGGGCTATAGCTCAGCTGGGAGAGCGCTTGCATGGCATGCAAGAGGTCAGCGGTTCGATCCCGCTTAGCTCCAC

    EXAMPLE 2:
    3' fragment of the same tRNA, ending in 3'-CC rather than canonical 3'-CCA
                                TTGCATGGCATGCAAGAGGTCAGCGGTTCGATCCCGCTTAGCTCCACC

    This collapses to the following T, removing 3'-CC:
                                TTGCATGGCATGCAAGAGGTCAGCGGTTCGATCCCGCTTAGCTCCA
    """
    # Instances of this class are called T.

    __slots__ = ('string', 'read_count', 'names_U', 'names_N')

    def __init__(self, string, seqs_U):
        self.string = string
        self.names_U = tuple([seq_U.name for seq_U in seqs_U])
        for seq_U in seqs_U:
            if seq_U.name_T is not None:
                raise ConfigError(f"The unique sequence with the name {seq_U.name} "
                                  f"was already assigned to a trimmed sequence with the name {seq_U.name_T} "
                                  "and so cannot be assigned to a new trimmed sequence.")
        self.read_count = sum([seq_U.read_count for seq_U in seqs_U])
        self.names_N = []


def get_representative_unique_sequence(seqs_U):
    """The representative U in Tf and Ti is chosen as follows:
    1. Most abundant full-length tRNA without extra 5' nts, ignoring the 3' terminus nts, OR
    2. Most abundant full-length tRNA with extra 5' nts, OR
    3. Most abundant 3' tRNA fragment
    Sort U such that the first is the most abundant+longest and the last is the least
    abundant+shortest."""
    seqs_U.sort(key=lambda seq_U: (-seq_U.xtra_5prime_length, -seq_U.read_count, seq_U.name))
    if seqs_U[0].xtra_5prime_length > 0:
        if seqs_U[-1].xtra_5prime_length == 0:
            # If the first U has extra 5' nts and the last has none, then the last U and others
            # without extra 5' nts must be a full-length tRNA (ignoring the 3' terminus). Therefore,
            # select the most abundant of these full-length tRNAs with extra 5' nts as the
            # representative seq.
            represent_seq_U = sorted(seqs_U, key=lambda seq_U: (-seq_U.xtra_5prime_length, seq_U.read_count, seq_U.name))[-1]
        else:
            represent_seq_U = seqs_U[0]
    else:
        # In this case, ALL U are EITHER full-length tRNA OR a 3' tRNA fragment.
        represent_seq_U = seqs_U[0]

    return represent_seq_U


def get_read_threeprime_terminus_count_dict(seqs_U):
    """Count the number of reads with each 3' terminus in U."""
    read_3prime_terminus_count_dict = defaultdict(int)
    for seq_U in seqs_U:
        if seq_U.length_3prime_terminus:
            read_3prime_terminus_count_dict[seq_U.string[-seq_U.length_3prime_terminus: ]] += seq_U.read_count
        else:
            read_3prime_terminus_count_dict[''] += seq_U.read_count

    return read_3prime_terminus_count_dict


def get_extra_fiveprime_info(seqs_U):
    """Get information on the extra 5' nucleotides in unique sequences."""
    uniq_with_xtra_5prime_count = 0
    read_with_xtra_5prime_count = 0
    # Find the number of reads containing each unique 5' extension.
    long_5prime_extension_dict = defaultdict(int)
    for seq_U in seqs_U:
        if seq_U.xtra_5prime_length:
            uniq_with_xtra_5prime_count += 1
            read_with_xtra_5prime_count += seq_U.read_count
            if seq_U.xtra_5prime_length >= MIN_LENGTH_LONG_5PRIME_EXTENSION:
                long_5prime_extension_dict[seq_U.string[: seq_U.xtra_5prime_length]] += seq_U.read_count

    return uniq_with_xtra_5prime_count, read_with_xtra_5prime_count, long_5prime_extension_dict


def get_trimmed_indel_sequence_placement(length_T, start_Ti_in_Ni, stop_Ti_in_Ni, length_3prime_cut, positions_Ni_in_M):
    """Find where M counts the reads of a T that is in one of its Ni.

    A start and stop are not enough if there is an indel in T or if nts were cut from the 3' end of
    T to fit M. A CIGAR string then shows which nt of T is at each position of M.

    Parameters
    ==========
    length_T : int
        Length of T.

    start_Ti_in_Ni, stop_Ti_in_Ni : int, int
        Location in Ni of the Ti made from T.

    length_3prime_cut : int
        Number of nts at the 3' end of T that are not in Ti.

    positions_Ni_in_M : numpy.ndarray
        Position in M of each nt of Ni, with -1 for an inserted nt.

    Returns
    =======
    tuple
        The start of T in M, the stop, and a CIGAR string of the alignment of T to M. The string has
        M for aligned nts, I for an insertion, D for a deletion, and S for nts at the ends of T that
        M does not count. It is None if the start and stop are enough. If no nts of T are aligned to
        M, None is returned instead of a tuple.
    """
    start, stop = start_Ti_in_Ni, stop_Ti_in_Ni
    # M does not count an insertion that is only partly in Ti.
    while 0 < start < stop and max(positions_Ni_in_M[start - 1: start + 1]) == -1:
        start += 1
    while start < stop < len(positions_Ni_in_M) and max(positions_Ni_in_M[stop - 1: stop + 1]) == -1:
        stop -= 1

    operations = 'S' * (length_T - length_3prime_cut - (stop_Ti_in_Ni - start))
    aligned_positions = []
    for pos_M in positions_Ni_in_M[start: stop].tolist():
        if pos_M == -1:
            operations += 'I'
            continue
        if aligned_positions:
            operations += 'D' * (pos_M - aligned_positions[-1] - 1)
        operations += 'M'
        aligned_positions.append(pos_M)
    operations += 'S' * (stop_Ti_in_Ni - stop + length_3prime_cut)

    if not aligned_positions:
        return None
    if re.fullmatch('S*M+', operations):
        cigar = None
    else:
        cigar = ''.join([f'{len(list(group))}{operation}' for operation, group in groupby(operations)])
    return aligned_positions[0], aligned_positions[-1] + 1, cigar


def get_aligned_positions(length, start, insert_starts, insert_lengths, del_starts, del_lengths):
    """Find the position in M of each nt of a seq that is aligned to M with indels.

    Parameters
    ==========
    length : int
        Length of the seq.

    start : int
        Position in M of the first nt of the seq, which is negative if the seq starts before M.

    insert_starts, insert_lengths : tuple, tuple
        Position in the seq of the first nt of each insertion, and the length of the insertion.

    del_starts, del_lengths : tuple, tuple
        Position in the seq of the nt before each deletion, and the length of the deletion.

    Returns
    =======
    numpy.ndarray
        Inserted nts and nts before M have negative numbers.
    """
    positions = np.arange(start, start + length)
    for insert_start, insert_length in zip(insert_starts, insert_lengths):
        positions[insert_start: ] -= insert_length
    for del_start, del_length in zip(del_starts, del_lengths):
        positions[del_start + 1: ] += del_length
    for insert_start, insert_length in zip(insert_starts, insert_lengths):
        positions[insert_start: insert_start + insert_length] = -1
    return positions


def get_indel_config(positions):
    """Find the indels in a seq from the position in M of each nt, the reverse of
    `get_aligned_positions`.

    This is needed for N that are aligned to M by way of another M, as their indels come from two
    alignments.

    Parameters
    ==========
    positions : numpy.ndarray
        Position in M of each nt of the seq. Inserted nts and nts before M have negative numbers.

    Returns
    =======
    tuple
        The first three items are tuples of the starts of insertions in the seq, their starts in M,
        and their lengths. The other three are the same for deletions. An insertion starts in M at
        the nt before it, and a deletion starts in the seq at the nt before it.
    """
    indices = np.flatnonzero(positions >= 0)
    insert_lengths = np.diff(indices) - 1
    del_lengths = np.diff(positions[indices]) - 1
    indices_before_insertions = indices[: -1][insert_lengths > 0]
    indices_before_deletions = indices[: -1][del_lengths > 0]
    indel_config = (indices_before_insertions + 1,
                    positions[indices_before_insertions],
                    insert_lengths[insert_lengths > 0],
                    indices_before_deletions,
                    positions[indices_before_deletions] + 1,
                    del_lengths[del_lengths > 0])
    return tuple(tuple(values.tolist()) for values in indel_config)


def choose_alignment(string, string_M, *alignments):
    """Choose the alignment of a seq to M with the fewest differences.

    Differences are mismatches, inserted and deleted nts, and 5' nts that are cut although M has nts
    there. Nts inserted next to a deletion are aligned to the deleted positions, so an indel is only
    left if the insertion and deletion differ in length.

    An alignment without indels is also considered, unless it starts before M. It ends at the same
    position in M as the last of the given alignments, and the same 5' nts are cut. In a tie, it is
    preferred, since substitutions are more common than indels, and then the alignment that is given
    first.

    Parameters
    ==========
    string : str
        The seq.

    string_M : str
        The representative seq of M.

    alignments : numpy.ndarray
        Position in M of each nt of the seq in each alignment, as found by `get_aligned_positions`.
        The positions can continue beyond the 3' end of the seq.

    Returns
    =======
    numpy.ndarray
        The chosen alignment.
    """
    for positions in alignments:
        # Nts beyond the 3' end of M will be cut, so there are no indels in them.
        last_index = np.flatnonzero((positions >= 0) & (positions < len(string_M)))[-1]
        positions[last_index: ] = positions[last_index] + np.arange(len(positions) - last_index)
        # Nts inserted next to a deletion take the deleted positions.
        for index in range(1, last_index):
            next_position = positions[index - 1] + 1
            if positions[index] < 0 < next_position and next_position not in positions:
                positions[index] = next_position

    positions = alignments[-1]
    first_index = np.argmax(positions >= 0)
    positions_without_indels = np.arange(len(positions)) + positions[-1] + 1 - len(positions)
    if positions_without_indels[first_index] >= 0:
        positions_without_indels[: first_index] = -1
        alignments = (positions_without_indels, ) + alignments

    def get_diff_count(positions):
        positions = positions[: len(string)]
        indices = np.flatnonzero((positions >= 0) & (positions < len(string_M)))
        positions = positions[indices]
        mismatch_count = sum([string[index] != string_M[position] for index, position in zip(indices, positions)])
        indel_length = sum(np.diff(indices) - 1) + sum(np.diff(positions) - 1)
        cut_length = min(indices[0], positions[0])
        return mismatch_count + indel_length + cut_length

    return min(alignments, key=get_diff_count)


class TrimmedFullProfileSequence(TrimmedSequence):
    """This object is formed from sequences with a full tRNA feature profile."""
    # Instances of this class are called `Tf` and can derive from `Uf` and optionally `Us` objects.

    __slots__ = (
        'name',
        'categories_U',
        'feature_starts',
        'feature_stops',
        'contains_anticodon',
        'read_3prime_terminus_count_dict',
        'has_complete_feature_set',
        'has_His_G',
        'num_extrap_5prime_nts',
        'uniq_with_xtra_5prime_count',
        'read_with_xtra_5prime_count',
        'long_5prime_extension_dict'
    )

    def __init__(self, string, seqs_U):
        # U are sorted in place when finding the representative unique sequence. Call the parent
        # class constructor after this to ensure recorded U names are in the correct order, with the
        # representative name coming first.
        represent_U = get_representative_unique_sequence(seqs_U)
        super().__init__(string, seqs_U)
        self.name = name = represent_U.name
        categories_U = []
        for seq_U in seqs_U:
            if isinstance(seq_U, UniqueTransferredProfileSequence):
                categories_U.append('Us')
            elif isinstance(seq_U, UniqueFullProfileSequence):
                categories_U.append('Uf')
            else:
                raise Exception(f"A unique sequence with name `{seq_U.name}` of class `{type(seq_U)}` was encountered.")
            seq_U.name_T = name
        self.categories_U = tuple(categories_U)

        # Assume that the feature profile indices of the representative U are the same as the other
        # U. The 3' terminus is the last feature in the profile and not part of T.
        self.feature_starts = represent_U.feature_starts[: -1] if represent_U.feature_starts else None
        self.feature_stops = represent_U.feature_stops[: -1] if represent_U.feature_stops else None
        self.contains_anticodon = represent_U.contains_anticodon
        self.has_complete_feature_set = represent_U.has_complete_feature_set
        self.has_His_G = represent_U.has_His_G
        self.num_extrap_5prime_nts = represent_U.num_extrap_5prime_nts

        self.read_3prime_terminus_count_dict = get_read_threeprime_terminus_count_dict(seqs_U)

        (self.uniq_with_xtra_5prime_count,
         self.read_with_xtra_5prime_count,
         self.long_5prime_extension_dict) = get_extra_fiveprime_info(seqs_U)


class TrimmedTruncatedProfileSequence(TrimmedSequence):
    """This object is formed from sequences with a truncated tRNA feature profile."""
    # Instances of this class are called `Tc` and derive from `Uc`. All instances are initially
    # categorized as `nontrna`, which can later change to `trna`. The category encompasses all
    # component `Uc`.

    __slots__ = (
        'name',
        'category',
        'feature_starts',
        'feature_stops',
        'contains_anticodon',
        'read_3prime_terminus_count_dict',
        'trunc_profile_index'
    )

    def __init__(self, string, seqs_U):
        # Make the most abundant U the representative sequence.
        seqs_U.sort(key=lambda seq_U: (-seq_U.read_count, seq_U.name))
        super().__init__(string, seqs_U)
        represent_U = seqs_U[0]
        self.name = name = represent_U.name
        self.category = 'nontrna'
        for seq_U in seqs_U:
            seq_U.name_T = name

        # Assume that the feature profile indices of the representative U are the same as the other
        # U. The 3' terminus is the last feature in the profile and not part of T.
        self.feature_starts = represent_U.feature_starts[: -1] if represent_U.feature_starts else None
        self.feature_stops = represent_U.feature_stops[: -1] if represent_U.feature_stops else None
        self.contains_anticodon = represent_U.contains_anticodon

        self.read_3prime_terminus_count_dict = get_read_threeprime_terminus_count_dict(seqs_U)

        self.trunc_profile_index = represent_U.trunc_profile_index


class TrimmedMappedSequence(TrimmedSequence):
    """This object is formed from a single Um in the process of mapping unique unprofiled seqs to N.
    It is not like the other T objects. Its purpose is to be one of the T objects added to an N,
    however, unliked Tp, no 5' nts are trimmed from the U string in creating the T string (and
    mapped seqs do not have extra 3' nts). The reason for this is that the 5' extension may
    represent all but a small number of nts in the seq, so it is best not to dereplicate mapped seqs
    identical in the non-5' section by lumping them together as the same T."""
    # Instances of this class are called `Tm` and derive from a single `Um`.

    __slots__ = (
        'name',
        'uniq_with_xtra_5prime_count',
        'read_with_xtra_5prime_count',
        'long_5prime_extension_dict'
    )

    def __init__(self, seq_U):
        super().__init__(seq_U.string, [seq_U])

        self.name = seq_U.name
        seq_U.name_T = self.name

        xtra_5prime_length = seq_U.xtra_5prime_length
        self.uniq_with_xtra_5prime_count = 1 if xtra_5prime_length else 0
        self.read_with_xtra_5prime_count = seq_U.read_count if xtra_5prime_length else 0
        self.long_5prime_extension_dict = {}
        if xtra_5prime_length >= MIN_LENGTH_LONG_5PRIME_EXTENSION:
            self.long_5prime_extension_dict[seq_U.string[: xtra_5prime_length]] = seq_U.read_count


class TrimmedIndelSequence(TrimmedSequence):
    """This object is formed in the identification of tRNA sequences with indels."""
    # Instances of this class are called `Ti` and derive from `Ui`.

    __slots__ = (
        'name',
        'from_nonspec_T',
        'read_3prime_terminus_count_dict',
        'uniq_with_xtra_5prime_count',
        'read_with_xtra_5prime_count',
        'long_5prime_extension_dict'
    )

    def __init__(self, string, seqs_U, from_nonspec_T=False):
        represent_U = get_representative_unique_sequence(seqs_U)
        super().__init__(string, seqs_U)
        self.name = name = represent_U.name
        for seq_U in seqs_U:
            seq_U.name_T = name
        # A Ti formed from a T that other N also hold is nonspecific, like the T in those N.
        self.from_nonspec_T = from_nonspec_T

        self.read_3prime_terminus_count_dict = get_read_threeprime_terminus_count_dict(seqs_U)

        (self.uniq_with_xtra_5prime_count,
         self.read_with_xtra_5prime_count,
         self.long_5prime_extension_dict) = get_extra_fiveprime_info(seqs_U)


class NormalizedSequence(object):
    """A tRNA sequence that can contain shorter tRNA fragment subsequences.

    N are derived from T. Tp are first prefix-dereplicated from the 3' end by the method,
    `TRNASeqDataset.dereplicate_threeprime`. The longest Tp in a cluster of dereplicated Tp becomes
    the representative seq of N. `TRNASeqDataset.map_fragments` subsequently maps unprofiled reads
    to the set of N. Mapped tRNA fragments are added as T, and the `init` method is called to
    finalize attributes of each N.

    EXAMPLE:
    Consider the full-length and fragmentary E. coli tRNA-Ala-GGC-1-1 used in T examples.
    GGGGCTATAGCTCAGCTGGGAGAGCGCTTGCATGGCATGCAAGAGGTCAGCGGTTCGATCCCGCTTAGCTCCA
                               TTGCATGGCATGCAAGAGGTCAGCGGTTCGATCCCGCTTAGCTCCA

    The seqs collapse into a single N when dereplicated from the 3' end. N is represented by the
    longer seq, which should be the first in the list of T added to N.
    """
    # Instances of this class are called `N`.

    __slots__ = (
        'name',
        'names_T',
        'string',
        'starts_T_in_N',
        'stops_T_in_N',
        'spec_read_count',
        'nonspec_read_count',
        'spec_covs',
        'nonspec_covs',
        'mean_spec_cov',
        'mean_nonspec_cov',
        'names_M'
    )

    def __init__(self, seqs_T, starts_T_in_N=None, stops_T_in_N=None, skip_init=False):
        represent_T = seqs_T[0]
        self.name = name = represent_T.name
        for seq_T in seqs_T:
            seq_T.names_N.append(name)
        self.names_T = [seq_T.name for seq_T in seqs_T]
        self.string = represent_T.string

        if starts_T_in_N and stops_T_in_N:
            self.starts_T_in_N = starts_T_in_N
            self.stops_T_in_N = stops_T_in_N
        elif not starts_T_in_N and not stops_T_in_N:
            # This is what occurs in `anvi-trnaseq` for the instantiation of
            # `NormalizedFullProfileSequence` and `NormalizedTruncatedProfileSequence` objects. All
            # Tp provided as input are aligned from the 3' end. Tm that can be aligned to other
            # places in N are added later.
            length_N = len(self.string)
            self.starts_T_in_N = [length_N - len(seq_T.string) for seq_T in seqs_T]
            self.stops_T_in_N = [length_N] * len(seqs_T)
        else:
            self.starts_T_in_N = None
            self.stops_T_in_N = None

        # It is useful to know which M, if any, contain this N. Though Ni can theoretically be
        # assigned to multiple M, this is not allowed for simplicity's sake.
        self.names_M = []

        if skip_init:
            self.spec_read_count = None
            self.nonspec_read_count = None
            self.spec_covs = None
            self.nonspec_covs = None
            self.mean_spec_cov = None
            self.mean_nonspec_cov = None
        else:
            self.init(seqs_T)


    def init(self, seqs_T):
        """Set attributes for a "finalized" set of input T, potentially including those that were
        added after object instantiation, such as Tm."""
        self.names_T = tuple(self.names_T)

        # Specific reads are those that are only contained in this N.
        spec_read_count = 0
        nonspec_read_count = 0
        spec_covs = np.zeros(len(self.string), dtype=int)
        nonspec_covs = np.zeros(len(self.string), dtype=int)

        for seq_T, start_T_in_N, stop_T_in_N in zip(seqs_T, self.starts_T_in_N, self.stops_T_in_N):
            if len(seq_T.names_N) == 1:
                spec_read_count += seq_T.read_count
                spec_covs[start_T_in_N: stop_T_in_N] += seq_T.read_count
            else:
                nonspec_read_count += seq_T.read_count
                nonspec_covs[start_T_in_N: stop_T_in_N] += seq_T.read_count

        self.spec_read_count = spec_read_count
        self.nonspec_read_count = nonspec_read_count
        self.spec_covs = spec_covs
        self.nonspec_covs = nonspec_covs
        self.mean_spec_cov = spec_covs.mean()
        self.mean_nonspec_cov = nonspec_covs.mean()


class NormalizedFullProfileSequence(NormalizedSequence):
    """This object is instantiated with `TrimmedFullProfileSequence` objects in the workflow.
    `TrimmedTruncatedProfileSequence` and `TrimmedMappedSequence` objects are potentially added
    after instantiation."""
    # Instances of this class are called `Nf`.

    __slots__ = (
        'categories_T',
        'feature_starts',
        'feature_stops',
        'contains_anticodon',
        'has_complete_feature_set',
        'has_His_G',
        'spec_read_xtra_5prime_count',
        'nonspec_read_xtra_5prime_count',
        'spec_map_seq_count',
        'nonspec_map_seq_count',
        'spec_map_read_count',
        'nonspec_map_read_count',
        'absent_3prime_terminus_seq_count',
        'absent_3prime_terminus_read_count',
        'spec_long_5prime_extension_dict',
        'nonspec_long_5prime_extension_dict',
        'spec_read_3prime_terminus_count_dict',
        'nonspec_read_3prime_terminus_count_dict'
    )

    def __init__(self, seqs_T, starts_T_in_N=None, stops_T_in_N=None):
        super().__init__(seqs_T, starts_T_in_N=None, stops_T_in_N=None, skip_init=True)

        categories_T = []
        for seq_T in seqs_T:
            if isinstance(seq_T, TrimmedFullProfileSequence):
                categories_T.append('Tf')
            elif isinstance(seq_T, TrimmedTruncatedProfileSequence):
                categories_T.append('Tc_trna')
            else:
                raise Exception(f"A trimmed seq ({seq_T.name}) of the unexpected class `{type(seq_T)}` was used to instantiate `Nf`.")
        self.categories_T = categories_T

        represent_T = seqs_T[0]
        self.feature_starts = represent_T.feature_starts
        self.feature_stops = represent_T.feature_stops
        self.contains_anticodon = represent_T.contains_anticodon
        self.has_complete_feature_set = represent_T.has_complete_feature_set
        self.has_His_G = represent_T.has_His_G

        self.spec_read_xtra_5prime_count = None
        self.nonspec_read_xtra_5prime_count = None
        self.spec_map_read_count = None
        self.nonspec_map_read_count = None
        self.spec_long_5prime_extension_dict = None
        self.nonspec_long_5prime_extension_dict = None
        self.spec_read_3prime_terminus_count_dict = None
        self.nonspec_read_3prime_terminus_count_dict = None


    def init(self, seqs_T):
        """Set attributes for a "finalized" set of input trimmed sequences."""
        super().init(seqs_T)
        self.categories_T = tuple(self.categories_T)

        spec_map_seq_count = 0
        nonspec_map_seq_count = 0
        spec_map_read_count = 0
        nonspec_map_read_count = 0
        absent_3prime_terminus_seq_count = 0
        absent_3prime_terminus_read_count = 0
        spec_read_xtra_5prime_count = 0
        nonspec_read_xtra_5prime_count = 0
        spec_long_5prime_extension_dict = defaultdict(int)
        nonspec_long_5prime_extension_dict = defaultdict(int)
        spec_read_3prime_terminus_count_dict = defaultdict(int)
        nonspec_read_3prime_terminus_count_dict = defaultdict(int)

        length_N = len(self.string)
        for seq_T, start_T_in_N, stop_T_in_N in zip(seqs_T, self.starts_T_in_N, self.stops_T_in_N):
            if len(seq_T.names_N) == 1:
                if isinstance(seq_T, TrimmedMappedSequence):
                    spec_map_seq_count += 1
                    spec_map_read_count += seq_T.read_count
                    if not PROFILE_ABSENT_3PRIME_TERMINUS:
                        if start_T_in_N == 0 and stop_T_in_N == length_N:
                            absent_3prime_terminus_seq_count += 1
                            absent_3prime_terminus_read_count += seq_T.read_count
                    spec_read_xtra_5prime_count += seq_T.read_with_xtra_5prime_count
                    for string_5prime_extension, read_count in seq_T.long_5prime_extension_dict.items():
                        spec_long_5prime_extension_dict[string_5prime_extension] += read_count
                else:
                    for string_3prime_terminus, read_count in seq_T.read_3prime_terminus_count_dict.items():
                        spec_read_3prime_terminus_count_dict[string_3prime_terminus] += read_count

                    if not isinstance(seq_T, TrimmedTruncatedProfileSequence):
                        spec_read_xtra_5prime_count += seq_T.read_with_xtra_5prime_count
                        for string_5prime_extension, read_count in seq_T.long_5prime_extension_dict.items():
                            spec_long_5prime_extension_dict[string_5prime_extension] += read_count
            else:
                if isinstance(seq_T, TrimmedMappedSequence):
                    nonspec_map_seq_count += 1
                    nonspec_map_read_count += seq_T.read_count
                    nonspec_read_xtra_5prime_count += seq_T.read_with_xtra_5prime_count
                    for string_5prime_extension, read_count in seq_T.long_5prime_extension_dict.items():
                        nonspec_long_5prime_extension_dict[string_5prime_extension] += read_count
                else:
                    for string_3prime_terminus, read_count in seq_T.read_3prime_terminus_count_dict.items():
                        nonspec_read_3prime_terminus_count_dict[string_3prime_terminus] += read_count

                    if not isinstance(seq_T, TrimmedTruncatedProfileSequence):
                        nonspec_read_xtra_5prime_count += seq_T.read_with_xtra_5prime_count
                        for string_5prime_extension, read_count in seq_T.long_5prime_extension_dict.items():
                            nonspec_long_5prime_extension_dict[string_5prime_extension] += read_count

        self.spec_map_seq_count = spec_map_seq_count
        self.nonspec_map_seq_count = nonspec_map_seq_count
        self.spec_map_read_count = spec_map_read_count
        self.nonspec_map_read_count = nonspec_map_read_count
        self.absent_3prime_terminus_seq_count = absent_3prime_terminus_seq_count
        self.absent_3prime_terminus_read_count = absent_3prime_terminus_read_count
        self.spec_read_xtra_5prime_count = spec_read_xtra_5prime_count
        self.nonspec_read_xtra_5prime_count = nonspec_read_xtra_5prime_count
        self.spec_long_5prime_extension_dict = spec_long_5prime_extension_dict
        self.nonspec_long_5prime_extension_dict = nonspec_long_5prime_extension_dict
        self.spec_read_3prime_terminus_count_dict = spec_read_3prime_terminus_count_dict
        self.nonspec_read_3prime_terminus_count_dict = nonspec_read_3prime_terminus_count_dict


class NormalizedTruncatedProfileSequence(NormalizedSequence):
    """This object is formed exclusively from `TrimmedTruncatedProfileSequence` objects."""
    # Instances of this class are called `Nc`.

    __slots__ = (
        'feature_starts',
        'feature_stops',
        'contains_anticodon',
        'trunc_profile_index',
        'spec_read_3prime_terminus_count_dict',
        'nonspec_read_3prime_terminus_count_dict'
    )

    def __init__(self, seqs_T, starts_T_in_N=None, stops_T_in_N=None):
        super().__init__(seqs_T, starts_T_in_N=None, stops_T_in_N=None, skip_init=False)

        represent_T = seqs_T[0]
        self.feature_starts = represent_T.feature_starts
        self.feature_stops = represent_T.feature_stops
        self.contains_anticodon = represent_T.contains_anticodon
        self.trunc_profile_index = represent_T.trunc_profile_index

        spec_read_3prime_terminus_count_dict = defaultdict(int)
        nonspec_read_3prime_terminus_count_dict = defaultdict(int)
        for seq_T in seqs_T:
            if len(seq_T.names_N) == 1:
                for string_3prime_terminus, read_count in seq_T.read_3prime_terminus_count_dict.items():
                    spec_read_3prime_terminus_count_dict[string_3prime_terminus] += read_count
            else:
                for string_3prime_terminus, read_count in seq_T.read_3prime_terminus_count_dict.items():
                    nonspec_read_3prime_terminus_count_dict[string_3prime_terminus] += read_count
        self.spec_read_3prime_terminus_count_dict = spec_read_3prime_terminus_count_dict
        self.nonspec_read_3prime_terminus_count_dict = nonspec_read_3prime_terminus_count_dict


class NormalizedIndelSequence(NormalizedSequence):
    """This object is formed exclusively from `TrimmedIndelSequence` objects."""
    # Instances of this class are called `Ni`.

    __slots__ = (
        'insert_starts_Ni',
        'insert_starts_M',
        'insert_lengths',
        'del_starts_Ni',
        'del_starts_M',
        'del_lengths',
        'contains_anticodon',
        'spec_insert_covs',
        'nonspec_insert_covs',
        'spec_del_covs',
        'nonspec_del_covs',
        'spec_read_xtra_5prime_count',
        'nonspec_read_xtra_5prime_count',
        'spec_map_read_count',
        'nonspec_map_read_count',
        'spec_long_5prime_extension_dict',
        'nonspec_long_5prime_extension_dict',
        'spec_read_3prime_terminus_count_dict',
        'nonspec_read_3prime_terminus_count_dict'
    )

    def __init__(self,
                 string,
                 seqs_T,
                 starts_T_in_N,
                 name_M,
                 insert_starts_Ni,
                 insert_starts_M,
                 insert_lengths,
                 del_starts_Ni,
                 del_starts_M,
                 del_lengths,
                 contains_anticodon):
        self.name = name = seqs_T[0].name
        for seq_Ti in seqs_T:
            seq_Ti.names_N.append(name)
        self.names_T = [seq_T.name for seq_T in seqs_T]
        self.string = string
        self.starts_T_in_N = starts_T_in_N
        self.names_M = [name_M]
        self.insert_starts_Ni = insert_starts_Ni
        self.insert_starts_M = insert_starts_M
        self.insert_lengths = insert_lengths
        self.del_starts_Ni = del_starts_Ni
        self.del_starts_M = del_starts_M
        self.del_lengths = del_lengths
        self.contains_anticodon = contains_anticodon


    def init(self, seqs_T, dict_Ui):
        """Set attributes for a "finalized" set of input Ti."""
        self.names_T = tuple(self.names_T)
        self.starts_T_in_N = tuple(self.starts_T_in_N)
        spec_read_count = 0
        nonspec_read_count = 0
        length_Ni = len(self.string)
        spec_covs = np.zeros(length_Ni, dtype=int)
        nonspec_covs = np.zeros(length_Ni, dtype=int)
        insert_starts_Ni = self.insert_starts_Ni
        insert_stops_Ni = [insert_start + insert_length for insert_start, insert_length in zip(insert_starts_Ni, self.insert_lengths)]
        spec_insert_covs = np.zeros(len(insert_starts_Ni), dtype=int)
        nonspec_insert_covs = np.zeros(len(insert_starts_Ni), dtype=int)
        del_starts_Ni = self.del_starts_Ni
        spec_del_covs = np.zeros(len(del_starts_Ni), dtype=int)
        nonspec_del_covs = np.zeros(len(del_starts_Ni), dtype=int)
        spec_read_xtra_5prime_count = 0
        nonspec_read_xtra_5prime_count = 0
        spec_map_read_count = 0
        nonspec_map_read_count = 0
        spec_long_5prime_extension_dict = defaultdict(int)
        nonspec_long_5prime_extension_dict = defaultdict(int)
        spec_read_3prime_terminus_count_dict = defaultdict(int)
        nonspec_read_3prime_terminus_count_dict = defaultdict(int)
        for seq_Ti, start_Ti_in_Ni in zip(seqs_T, self.starts_T_in_N):
            read_count = seq_Ti.read_count
            is_mapped = isinstance(dict_Ui[seq_Ti.names_U[0]].orig_U, UniqueMappedSequence)
            if len(seq_Ti.names_N) == 1 and not seq_Ti.from_nonspec_T:
                spec_read_count += read_count
                if seq_Ti.read_with_xtra_5prime_count:
                    spec_read_xtra_5prime_count += seq_Ti.read_with_xtra_5prime_count
                if is_mapped:
                    spec_map_read_count += read_count
                covs = spec_covs
                insert_covs = spec_insert_covs
                del_covs = spec_del_covs
                long_5prime_extension_dict = spec_long_5prime_extension_dict
                read_3prime_terminus_count_dict = spec_read_3prime_terminus_count_dict
            else:
                nonspec_read_count += read_count
                if seq_Ti.read_with_xtra_5prime_count:
                    nonspec_read_xtra_5prime_count += seq_Ti.read_with_xtra_5prime_count
                if is_mapped:
                    nonspec_map_read_count += read_count
                covs = nonspec_covs
                insert_covs = nonspec_insert_covs
                del_covs = nonspec_del_covs
                long_5prime_extension_dict = nonspec_long_5prime_extension_dict
                read_3prime_terminus_count_dict = nonspec_read_3prime_terminus_count_dict

            stop_Ti_in_Ni = start_Ti_in_Ni + len(seq_Ti.string)
            covs[start_Ti_in_Ni: stop_Ti_in_Ni] += read_count

            insert_index = 0
            for insert_start, insert_stop in zip(insert_starts_Ni, insert_stops_Ni):
                if start_Ti_in_Ni <= insert_start and stop_Ti_in_Ni >= insert_stop:
                    insert_covs[insert_index] += read_count
                insert_index += 1

            for del_index, del_start in enumerate(del_starts_Ni):
                if start_Ti_in_Ni <= del_start and stop_Ti_in_Ni > del_start + 1:
                    del_covs[del_index] += read_count

            for string_5prime, extension_read_count in seq_Ti.long_5prime_extension_dict.items():
                long_5prime_extension_dict[string_5prime] += extension_read_count

            # As in Nf, mapped fragments, which lack the 3' end, add no 3' termini.
            if not is_mapped:
                for string_3prime, terminus_read_count in seq_Ti.read_3prime_terminus_count_dict.items():
                    read_3prime_terminus_count_dict[string_3prime] += terminus_read_count
        self.spec_read_count = spec_read_count
        self.nonspec_read_count = nonspec_read_count
        self.spec_covs = spec_covs
        self.nonspec_covs = nonspec_covs
        self.mean_spec_cov = spec_covs.mean()
        self.mean_nonspec_cov = nonspec_covs.mean()
        self.spec_insert_covs = spec_insert_covs
        self.nonspec_insert_covs = nonspec_insert_covs
        self.spec_del_covs = spec_del_covs
        self.nonspec_del_covs = nonspec_del_covs
        self.spec_read_xtra_5prime_count = spec_read_xtra_5prime_count
        self.nonspec_read_xtra_5prime_count = nonspec_read_xtra_5prime_count
        self.spec_map_read_count = spec_map_read_count
        self.nonspec_map_read_count = nonspec_map_read_count
        self.spec_long_5prime_extension_dict = spec_long_5prime_extension_dict
        self.nonspec_long_5prime_extension_dict = nonspec_long_5prime_extension_dict
        self.spec_read_3prime_terminus_count_dict = spec_read_3prime_terminus_count_dict
        self.nonspec_read_3prime_terminus_count_dict = nonspec_read_3prime_terminus_count_dict


class ModifiedSequence(object):
    """This object represents a tRNA sequence with sites of predicted potential mod-induced subs
    and, optionally, indels.

    The `anvi-trnaseq` workflow clusters similar Nf around a seed Nf. The seed and the Nf in its
    cluster that only differ from it by potential mod-induced subs (3-4 different nts at ≥1 aligned
    positions) make an M. An Nf can only be in one M. M is instantiated with the list of these Nf,
    starting with the seed, which is longest or tied for longest, and with the sub positions in M.
    The workflow later finds Ni and adds them to M. These can include the members of another M that
    is an indel variant of the same tRNA. Ni add their mismatches to the sub positions, even where
    there are only 2 different nts. Lists of indel positions in M and indel lengths are needed. The
    `init` method of M is called to calculate coverages and other information from nts, subs, and
    indels, if present.

    The workflow requires that Ni be assigned to 1 M for simplicity's sake. If the same Ni can arise
    from indels in multiple M, then Ni is assigned to the M with the most reads, and to M with a
    complete feature profile before any without.

    M EXAMPLE:
    Consider E. coli tRNA-Ala-GGC-1-1, with detected mods at positions 17 and 46. As seen in the N
    example, the first sequence is the N with unmutated nucleotides. The next set of N include
    possible mod-induced subs. The next set of N are Ni with insertions, and the last set are Ni
    with deletions.

                     |                              |
    GGGGCTATAGCTCAGC T GGGAGAGCGCTTGCATGGCATGCAAGAG G TCAGCGGTTCGATCCCGCTTAGCTCCA

    GGGGCTATAGCTCAGC A GGGAGAGCGCTTGCATGGCATGCAAGAG G TCAGCGGTTCGATCCCGCTTAGCTCCA
    GGGGCTATAGCTCAGC A GGGAGAGCGCTTGCATGGCATGCAAGAG A TCAGCGGTTCGATCCCGCTTAGCTCCA
    GGGGCTATAGCTCAGC A GGGAGAGCGCTTGCATGGCATGCAAGAG C TCAGCGGTTCGATCCCGCTTAGCTCCA
    GGGGCTATAGCTCAGC C GGGAGAGCGCTTGCATGGCATGCAAGAG G TCAGCGGTTCGATCCCGCTTAGCTCCA
              CTCAGC G GGGAGAGCGCTTGCATGGCATGCAAGAG G TCAGCGGTTCGATCCCGCTTAGCTCCA
                                    CATGGCATGCAAGAG T TCAGCGGTTCGATCCCGCTTAGCTCCA

    GGGGCTATAGCTCAGC T GGGAGAGCGCTTGCATGGCATGCAAGAGAG TCAGCGGTTCGATCCCGCTTAGCTCCA
    GGGGCTATAGCTCAGC T GGGAGAGCGCTTGCATGGCATGCAAGAGGG TCAGCGGTTCGATCCCGCTTAGCTCCA
    GGGGCTATAGCTCAGC A GGGAGAGCGCTTGCATGGCATGCAAGAGGAATCAGCGGTTCGATCCCGCTTAGCTCCA

    GGGGCTATAGCTCAGC T GGGAGAGCGCTTGCATGGCATGCAAGAG - TCAGCGGTTCGATCCCGCTTAGCTCCA
    GGGGCTATAGCTCAGC T GGGAGAGCGCTTGCATGGCATGCAAGA- - TCAGCGGTTCGATCCCGCTTAGCTCCA
    GGGGCTATAGCTCAGC T GGGAGAGCGCTTGCATGGCATGCAAGA- G TCAGCGGTTCGATCCCGCTTAGCTCCA
    """

    __slots__ = (
        'names_Nb',
        'sub_positions',
        'name',
        'length',
        'names_Nq',
        'names_Ni',
        'starts_Ni_in_M',
        'insert_starts',
        'insert_strings',
        'del_starts',
        'del_lengths',
        'spec_read_count',
        'nonspec_read_count',
        'spec_map_read_count',
        'nonspec_map_read_count',
        'spec_read_xtra_5prime_count',
        'nonspec_read_xtra_5prime_count',
        'spec_long_5prime_extension_dict',
        'nonspec_long_5prime_extension_dict',
        'spec_read_3prime_terminus_count_dict',
        'nonspec_read_3prime_terminus_count_dict',
        'spec_covs',
        'nonspec_covs',
        'mean_spec_cov',
        'mean_nonspec_cov',
        'spec_sub_covs',
        'nonspec_sub_covs',
        'spec_insert_covs',
        'nonspec_insert_covs',
        'spec_del_covs',
        'nonspec_del_covs',
        'consensus_string',
        'T_placement_dict'
    )

    def __init__(self, seqs_Nb, sub_positions):
        self.names_Nb = [seq_Nb.name for seq_Nb in seqs_Nb]
        self.sub_positions = sub_positions
        self.name = name = self.names_Nb[0]
        for seq_Nb in seqs_Nb:
            seq_Nb.names_M.append(name)
        self.length = len(seqs_Nb[0].string)
        # Nq are the N aligned to M with indels, from which Ni are made.
        self.names_Nq = tuple()
        self.names_Ni = tuple()
        self.starts_Ni_in_M = tuple()
        self.insert_starts = None
        self.insert_strings = None
        self.del_starts = None
        self.del_lengths = None
        self.spec_read_count = None
        self.nonspec_read_count = None
        self.spec_map_read_count = None
        self.nonspec_map_read_count = None
        self.spec_read_xtra_5prime_count = None
        self.nonspec_read_xtra_5prime_count = None
        self.spec_long_5prime_extension_dict = None
        self.nonspec_long_5prime_extension_dict = None
        self.spec_read_3prime_terminus_count_dict = None
        self.nonspec_read_3prime_terminus_count_dict = None
        self.spec_covs = None
        self.nonspec_covs = None
        self.mean_spec_cov = None
        self.mean_nonspec_cov = None
        self.spec_sub_covs = None
        self.nonspec_sub_covs = None
        self.spec_insert_covs = None
        self.nonspec_insert_covs = None
        self.spec_del_covs = None
        self.nonspec_del_covs = None
        self.consensus_string = None
        self.T_placement_dict = None


    def init(self, seqs_Nb, seqs_Ni, dict_T, seqs_Ti_with_Ui_in_Ni):
        """Set attributes for a "finalized" set of input Nb and Ni objects.

        A T can be in more than one member of M, but its reads are counted once, where the T is first
        found: in the Nb in the order of M, then in the Ni. The Ui of a Ti can come from more than one
        T, and those of a T already counted are skipped. Reads are specific to M when every N
        containing their T is an Nb or Nq of M. Reads are otherwise counted as in the `init` methods
        of Nf and Ni.

        The location of each T in M is recorded. Nonspecific reads are also counted in other N, and
        `anvi-merge-trnaseq` can join these with M in a seed. It uses the locations to find and
        remove the extra counts of these reads."""
        self.names_Nb = tuple(self.names_Nb)
        names_N_in_M = set(self.names_Nb + self.names_Nq)

        spec_read_count = 0
        nonspec_read_count = 0
        spec_map_read_count = 0
        nonspec_map_read_count = 0
        spec_read_xtra_5prime_count = 0
        nonspec_read_xtra_5prime_count = 0
        spec_long_5prime_extension_dict = defaultdict(int)
        nonspec_long_5prime_extension_dict = defaultdict(int)
        spec_read_3prime_terminus_count_dict = defaultdict(int)
        nonspec_read_3prime_terminus_count_dict = defaultdict(int)
        length_M = self.length
        spec_covs_M = np.zeros(length_M, dtype=int)
        nonspec_covs_M = np.zeros(length_M, dtype=int)
        names_counted_T = set()
        T_placement_dict = {}


        # Find the covs of nts and subs in Nb.
        sub_positions = self.sub_positions
        spec_sub_covs = np.zeros((len(sub_positions), len(UNAMBIG_NTS)), dtype=int)
        nonspec_sub_covs = np.zeros((len(sub_positions), len(UNAMBIG_NTS)), dtype=int)

        reverse_sub_positions = sub_positions[::-1]
        for seq_Nb in seqs_Nb:
            string_Nb = seq_Nb.string
            # N are aligned with the 3' end of M.
            start_Nb_in_M = length_M - len(string_Nb)
            spec_covs_Nb = np.zeros(len(string_Nb), dtype=int)
            nonspec_covs_Nb = np.zeros(len(string_Nb), dtype=int)
            for name_T, start_T_in_Nb, stop_T_in_Nb in zip(seq_Nb.names_T, seq_Nb.starts_T_in_N, seq_Nb.stops_T_in_N):
                if name_T in names_counted_T:
                    continue
                names_counted_T.add(name_T)
                seq_T = dict_T[name_T]
                read_count = seq_T.read_count
                T_placement_dict[name_T] = (
                    start_Nb_in_M + start_T_in_Nb, start_Nb_in_M + stop_T_in_Nb, None)
                if names_N_in_M.issuperset(seq_T.names_N):
                    spec_read_count += read_count
                    spec_covs_Nb[start_T_in_Nb: stop_T_in_Nb] += read_count
                    if isinstance(seq_T, TrimmedMappedSequence):
                        spec_map_read_count += read_count
                        spec_read_xtra_5prime_count += seq_T.read_with_xtra_5prime_count
                        for string_5prime, extension_read_count in seq_T.long_5prime_extension_dict.items():
                            spec_long_5prime_extension_dict[string_5prime] += extension_read_count
                    else:
                        for string_3prime, terminus_read_count in seq_T.read_3prime_terminus_count_dict.items():
                            spec_read_3prime_terminus_count_dict[string_3prime] += terminus_read_count
                        if not isinstance(seq_T, TrimmedTruncatedProfileSequence):
                            spec_read_xtra_5prime_count += seq_T.read_with_xtra_5prime_count
                            for string_5prime, extension_read_count in seq_T.long_5prime_extension_dict.items():
                                spec_long_5prime_extension_dict[string_5prime] += extension_read_count
                else:
                    nonspec_read_count += read_count
                    nonspec_covs_Nb[start_T_in_Nb: stop_T_in_Nb] += read_count
                    if isinstance(seq_T, TrimmedMappedSequence):
                        nonspec_map_read_count += read_count
                        nonspec_read_xtra_5prime_count += seq_T.read_with_xtra_5prime_count
                        for string_5prime, extension_read_count in seq_T.long_5prime_extension_dict.items():
                            nonspec_long_5prime_extension_dict[string_5prime] += extension_read_count
                    else:
                        for string_3prime, terminus_read_count in seq_T.read_3prime_terminus_count_dict.items():
                            nonspec_read_3prime_terminus_count_dict[string_3prime] += terminus_read_count
                        if not isinstance(seq_T, TrimmedTruncatedProfileSequence):
                            nonspec_read_xtra_5prime_count += seq_T.read_with_xtra_5prime_count
                            for string_5prime, extension_read_count in seq_T.long_5prime_extension_dict.items():
                                nonspec_long_5prime_extension_dict[string_5prime] += extension_read_count

            spec_covs_M[start_Nb_in_M: ] += spec_covs_Nb
            nonspec_covs_M[start_Nb_in_M: ] += nonspec_covs_Nb

            # Find the covs of subs in Nb. Loop through subs from the 3' end of Nb and M.
            for sub_index, sub_pos_M in enumerate(reverse_sub_positions, 1):
                if sub_pos_M < start_Nb_in_M:
                    # Remaining subs are 5' of Nb.
                    break
                sub_pos_Nb = sub_pos_M - start_Nb_in_M
                nt_col = NT_INT_DICT[string_Nb[sub_pos_Nb]] - 1
                spec_sub_covs[-sub_index, nt_col] += spec_covs_Nb[sub_pos_Nb]
                nonspec_sub_covs[-sub_index, nt_col] += nonspec_covs_Nb[sub_pos_Nb]


        # Find the covs of M positions, subs, and indels.
        insert_covs_dict = {}
        del_covs_dict = {}
        for seq_Ni, start_Ni_in_M, seqs_Ti_with_Ui in zip(seqs_Ni, self.starts_Ni_in_M, seqs_Ti_with_Ui_in_Ni):
            string_Ni = seq_Ni.string
            insert_starts_Ni = seq_Ni.insert_starts_Ni
            insert_stops_Ni = [insert_start + insert_length for insert_start, insert_length in zip(insert_starts_Ni, seq_Ni.insert_lengths)]
            del_starts_Ni = seq_Ni.del_starts_Ni
            spec_covs_Ni = np.zeros(len(string_Ni), dtype=int)
            nonspec_covs_Ni = np.zeros(len(string_Ni), dtype=int)
            spec_insert_covs_Ni = np.zeros(len(insert_starts_Ni), dtype=int)
            nonspec_insert_covs_Ni = np.zeros(len(insert_starts_Ni), dtype=int)
            spec_del_covs_Ni = np.zeros(len(del_starts_Ni), dtype=int)
            nonspec_del_covs_Ni = np.zeros(len(del_starts_Ni), dtype=int)
            T_in_Ni_dict = {}
            for (seq_Ti, seqs_Ui), start_Ti_in_Ni in zip(seqs_Ti_with_Ui, seq_Ni.starts_T_in_N):
                names_uncounted_T = set([seq_Ui.orig_U.name_T for seq_Ui in seqs_Ui]).difference(names_counted_T)
                if not names_uncounted_T:
                    continue
                names_counted_T.update(names_uncounted_T)
                stop_Ti_in_Ni = start_Ti_in_Ni + len(seq_Ti.string)
                is_mapped = isinstance(seqs_Ui[0].orig_U, UniqueMappedSequence)
                spec_seqs_Ui = []
                nonspec_seqs_Ui = []
                for seq_Ui in seqs_Ui:
                    name_T = seq_Ui.orig_U.name_T
                    if name_T not in names_uncounted_T:
                        continue
                    if names_N_in_M.issuperset(dict_T[name_T].names_N):
                        spec_seqs_Ui.append(seq_Ui)
                    else:
                        nonspec_seqs_Ui.append(seq_Ui)
                    # The 3' terminus of Ui includes the nts cut from the 3' end of T.
                    length_3prime_cut = seq_Ui.length_3prime_terminus
                    if not is_mapped:
                        length_3prime_cut -= seq_Ui.orig_U.length_3prime_terminus
                    T_in_Ni_dict[name_T] = (start_Ti_in_Ni, stop_Ti_in_Ni, length_3prime_cut)
                for is_spec, seqs_Ui_to_count in ((True, spec_seqs_Ui), (False, nonspec_seqs_Ui)):
                    if not seqs_Ui_to_count:
                        continue
                    read_count = sum([seq_Ui.read_count for seq_Ui in seqs_Ui_to_count])
                    _, read_xtra_5prime_count, long_5prime_extension_dict_Ui = get_extra_fiveprime_info(seqs_Ui_to_count)
                    if is_spec:
                        spec_read_count += read_count
                        spec_read_xtra_5prime_count += read_xtra_5prime_count
                        if is_mapped:
                            spec_map_read_count += read_count
                        covs_Ni = spec_covs_Ni
                        insert_covs_Ni = spec_insert_covs_Ni
                        del_covs_Ni = spec_del_covs_Ni
                        long_5prime_extension_dict = spec_long_5prime_extension_dict
                        read_3prime_terminus_count_dict = spec_read_3prime_terminus_count_dict
                    else:
                        nonspec_read_count += read_count
                        nonspec_read_xtra_5prime_count += read_xtra_5prime_count
                        if is_mapped:
                            nonspec_map_read_count += read_count
                        covs_Ni = nonspec_covs_Ni
                        insert_covs_Ni = nonspec_insert_covs_Ni
                        del_covs_Ni = nonspec_del_covs_Ni
                        long_5prime_extension_dict = nonspec_long_5prime_extension_dict
                        read_3prime_terminus_count_dict = nonspec_read_3prime_terminus_count_dict

                    covs_Ni[start_Ti_in_Ni: stop_Ti_in_Ni] += read_count
                    for insert_index, (insert_start, insert_stop) in enumerate(zip(insert_starts_Ni, insert_stops_Ni)):
                        if start_Ti_in_Ni <= insert_start and stop_Ti_in_Ni >= insert_stop:
                            insert_covs_Ni[insert_index] += read_count
                    for del_index, del_start in enumerate(del_starts_Ni):
                        if start_Ti_in_Ni <= del_start and stop_Ti_in_Ni > del_start + 1:
                            del_covs_Ni[del_index] += read_count
                    for string_5prime, extension_read_count in long_5prime_extension_dict_Ui.items():
                        long_5prime_extension_dict[string_5prime] += extension_read_count
                    if not is_mapped:
                        for string_3prime, terminus_read_count in get_read_threeprime_terminus_count_dict(seqs_Ui_to_count).items():
                            read_3prime_terminus_count_dict[string_3prime] += terminus_read_count

            # Find insertion covs in Ni.
            for insert_Ni_start, insert_M_start, insert_length, spec_insert_cov, nonspec_insert_cov in zip(insert_starts_Ni,
                                                                                                           seq_Ni.insert_starts_M,
                                                                                                           seq_Ni.insert_lengths,
                                                                                                           spec_insert_covs_Ni,
                                                                                                           nonspec_insert_covs_Ni):
                try:
                    insert_covs = insert_covs_dict[(insert_M_start, seq_Ni.string[insert_Ni_start: insert_Ni_start + insert_length])]
                    insert_covs[0] += spec_insert_cov
                    insert_covs[1] += nonspec_insert_cov
                except KeyError:
                    insert_covs_dict[(insert_M_start, seq_Ni.string[insert_Ni_start: insert_Ni_start + insert_length])] = np.array((spec_insert_cov, nonspec_insert_cov))

            # Find deletion covs in Ni.
            for del_M_start, del_length, spec_del_cov, nonspec_del_cov in zip(seq_Ni.del_starts_M,
                                                                              seq_Ni.del_lengths,
                                                                              spec_del_covs_Ni,
                                                                              nonspec_del_covs_Ni):
                try:
                    del_covs = del_covs_dict[(del_M_start, del_length)]
                    del_covs[0] += spec_del_cov
                    del_covs[1] += nonspec_del_cov
                except KeyError:
                    del_covs_dict[(del_M_start, del_length)] = np.array((spec_del_cov, nonspec_del_cov))

            # Find nt and sub covs in Ni. Loop through each nt of Ni to account for the positions of
            # indels, a more complex process than that used for Nb.

            # Make an iterator of the positions of inserted nts in Ni.
            iter_Ni_insert_positions = iter(chain.from_iterable(
                [range(insert_start, insert_start + insert_length)
                 for insert_start, insert_length in zip(seq_Ni.insert_starts_Ni, seq_Ni.insert_lengths)]))
            try:
                next_Ni_insert_pos = next(iter_Ni_insert_positions)
            except StopIteration:
                next_Ni_insert_pos = -1

            # Make iterators of the positions and lengths of deletions in Ni.
            iter_Ni_del_positions = iter([del_Ni_start + 1 for del_Ni_start in seq_Ni.del_starts_Ni])
            iter_Ni_del_lengths = iter(seq_Ni.del_lengths)
            try:
                next_Ni_del_pos = next(iter_Ni_del_positions)
                next_Ni_del_length = next(iter_Ni_del_lengths)
            except StopIteration:
                next_Ni_del_pos = -1
                next_Ni_del_length = -1

            nt_pos_M = start_Ni_in_M
            positions_Ni_in_M = np.full(len(string_Ni), -1, dtype=int)
            sub_index = bisect_left(sub_positions, start_Ni_in_M)
            iter_M_sub_positions = iter(sub_positions[sub_index: ])
            try:
                next_M_sub_pos = next(iter_M_sub_positions)
            except StopIteration:
                next_M_sub_pos = MAXSIZE
            for nt_pos_Ni, nt in enumerate(string_Ni):
                if nt_pos_Ni == next_Ni_insert_pos:
                    try:
                        next_Ni_insert_pos = next(iter_Ni_insert_positions)
                    except StopIteration:
                        next_Ni_insert_pos = -1
                    # Since insertions are not nts in M, do not increment the nt position in M.
                    continue

                if nt_pos_Ni == next_Ni_del_pos:
                    # Increment the nt position in M by the size of the del.
                    nt_pos_M += next_Ni_del_length
                    try:
                        next_Ni_del_pos = next(iter_Ni_del_positions)
                        next_Ni_del_length = next(iter_Ni_del_lengths)
                    except StopIteration:
                        next_Ni_del_pos = -1
                        next_Ni_del_length = -1
                    while nt_pos_M > next_M_sub_pos:
                        # The del contained a sub. Find the position of the next sub after the del.
                        try:
                            next_M_sub_pos = next(iter_M_sub_positions)
                            sub_index += 1
                        except StopIteration:
                            break

                # To make it to this point, the position is not an insertion.
                positions_Ni_in_M[nt_pos_Ni] = nt_pos_M
                if nt_pos_M == next_M_sub_pos:
                    spec_cov_Ni = spec_covs_Ni[nt_pos_Ni]
                    nonspec_cov_Ni = nonspec_covs_Ni[nt_pos_Ni]
                    spec_covs_M[nt_pos_M] += spec_cov_Ni
                    nonspec_covs_M[nt_pos_M] += nonspec_cov_Ni
                    nt_col = NT_INT_DICT[string_Ni[nt_pos_Ni]] - 1
                    spec_sub_covs[sub_index, nt_col] += spec_cov_Ni
                    nonspec_sub_covs[sub_index, nt_col] += nonspec_cov_Ni
                    try:
                        next_M_sub_pos = next(iter_M_sub_positions)
                        sub_index += 1
                    except StopIteration:
                        next_M_sub_pos = -1
                else:
                    spec_covs_M[nt_pos_M] += spec_covs_Ni[nt_pos_Ni]
                    nonspec_covs_M[nt_pos_M] += nonspec_covs_Ni[nt_pos_Ni]

                nt_pos_M += 1

            for name_T, (start_Ti_in_Ni, stop_Ti_in_Ni, length_3prime_cut) in T_in_Ni_dict.items():
                T_placement_dict[name_T] = get_trimmed_indel_sequence_placement(
                    len(dict_T[name_T].string), start_Ti_in_Ni, stop_Ti_in_Ni, length_3prime_cut, positions_Ni_in_M)

        # Record the positions, lengths, and coverages of insertions in M.
        insert_starts = []
        insert_strings = []
        spec_insert_covs = []
        nonspec_insert_covs = []
        for insert_config, insert_covs in sorted(insert_covs_dict.items()):
            insert_starts.append(insert_config[0])
            insert_strings.append(insert_config[1])
            spec_insert_covs.append(insert_covs[0])
            nonspec_insert_covs.append(insert_covs[1])

        # Record the positions, lengths, and coverages of deletions in M.
        del_starts = []
        del_lengths = []
        spec_del_covs = []
        nonspec_del_covs = []
        for del_config, del_covs in sorted(del_covs_dict.items()):
            del_starts.append(del_config[0])
            del_lengths.append(del_config[1])
            spec_del_covs.append(del_covs[0])
            nonspec_del_covs.append(del_covs[1])

        # Set a consensus seq using the nts with the highest specific cov at each sub position.
        consensus_string = seqs_Nb[0].string
        for sub_pos, sub_nt_covs in zip(sub_positions, spec_sub_covs):
            nt_int = sub_nt_covs.argmax() + 1
            consensus_string = consensus_string[: sub_pos] + INT_NT_DICT[nt_int] + consensus_string[sub_pos + 1: ]

        self.insert_starts = tuple(insert_starts)
        self.insert_strings = tuple(insert_strings)
        self.del_starts = tuple(del_starts)
        self.del_lengths = tuple(del_lengths)
        self.spec_read_count = spec_read_count
        self.nonspec_read_count = nonspec_read_count
        self.spec_map_read_count = spec_map_read_count
        self.nonspec_map_read_count = nonspec_map_read_count
        self.spec_read_xtra_5prime_count = spec_read_xtra_5prime_count
        self.nonspec_read_xtra_5prime_count = nonspec_read_xtra_5prime_count
        self.spec_long_5prime_extension_dict = spec_long_5prime_extension_dict
        self.nonspec_long_5prime_extension_dict = nonspec_long_5prime_extension_dict
        self.spec_read_3prime_terminus_count_dict = spec_read_3prime_terminus_count_dict
        self.nonspec_read_3prime_terminus_count_dict = nonspec_read_3prime_terminus_count_dict
        self.spec_covs = tuple(spec_covs_M)
        self.nonspec_covs = tuple(nonspec_covs_M)
        self.mean_spec_cov = spec_covs_M.mean()
        self.mean_nonspec_cov = nonspec_covs_M.mean()
        self.spec_sub_covs = spec_sub_covs
        self.nonspec_sub_covs = nonspec_sub_covs
        self.spec_insert_covs = tuple(spec_insert_covs)
        self.nonspec_insert_covs = tuple(nonspec_insert_covs)
        self.spec_del_covs = tuple(spec_del_covs)
        self.nonspec_del_covs = tuple(nonspec_del_covs)
        self.consensus_string = consensus_string
        self.T_placement_dict = T_placement_dict


class TRNASeqDataset(object):
    """Processes reads from a tRNA-seq library. `bin/anvi-trnaseq` is the client."""

    RELATIVE_ANTICODON_LOOP_INDEX = TRNA_FEATURE_NAMES.index('anticodon_loop') - len(TRNA_FEATURE_NAMES) + 1

    # Column headers for supplementary tables written to text files
    UNIQ_NONTRNA_HEADER = [
        "name",
        "read_count",
        "truncated_profile_index",
        "sequence"
    ]
    TRIMMED_ENDS_HEADER = [
        "name",
        "unique_name",
        "fiveprime_sequence",
        "threeprime_sequence",
        "read_count"
    ]

    def __init__(self, args=None, run=terminal.Run(), progress=terminal.Progress()):
        self.run = run
        self.progress = progress

        A = lambda x: args.__dict__[x] if x in args.__dict__ else None
        # Argument group 1A: MANDATORY
        self.input_fasta_path = A('trnaseq_fasta')
        self.sample_id = A('sample_name')
        self.out_dir = os.path.abspath(A('output_dir')) if A('output_dir') else None
        self.checkpoint_dir = os.path.join(self.out_dir, "CHECKPOINT")
        get_checkpoint_subdir = partial(os.path.join, self.checkpoint_dir)
        self.checkpoint_subdir_dict = {checkpoint: get_checkpoint_subdir(checkpoint.upper()) for checkpoint in constants.TRNASEQ_CHECKPOINTS}

        # Argument group 1B: EXTRAS
        self.treatment = A('treatment')
        self.overwrite_out_dest = A('overwrite_output_destinations')
        self.descrip_path = os.path.abspath(A('description')) if A('description') else None

        # Argument group 1C: ADVANCED
        self.write_checkpoints = A('write_checkpoints')
        self.load_checkpoint = A('load_checkpoint')
        self.feature_param_path = os.path.abspath(A('feature_param_file')) if A('feature_param_file') else None
        self.param_3prime_termini = A('threeprime_termini')
        global MIN_LENGTH_LONG_5PRIME_EXTENSION
        MIN_LENGTH_LONG_5PRIME_EXTENSION = A('min_length_long_fiveprime')
        self.min_trna_frag_size = A('min_trna_fragment_size')
        agglom_max_mismatch_freq = A('agglomeration_max_mismatch_freq')
        self.agglom_max_mismatch_freq = round(agglom_max_mismatch_freq * 100) / 100
        self.skip_indel_profiling = A('skip_INDEL_profiling')
        max_indel_freq = A('max_indel_freq')
        self.max_indel_freq = round(max_indel_freq * 100) / 100
        self.left_indel_buffer = A('left_indel_buffer')
        self.right_indel_buffer = A('right_indel_buffer')

        # Argument group 1D: PERFORMANCE
        self.num_threads = A('num_threads')
        self.skip_fasta_check = A('skip_fasta_check')
        self.profiling_chunk_size = A('profiling_chunk_size')

        if not self.input_fasta_path:
            raise ConfigError("Please specify the path to a FASTA file of tRNA-seq reads using `--fasta-file` or `-f`.")
        if not self.sample_id:
            raise ConfigError("Please provide a sample name using `--sample-name` or `-S`.")
        if not self.out_dir:
            raise ConfigError("Please provide an output directory using `--output-dir` or `-o`.")

        self.descrip = None

        get_out_file_path = partial(os.path.join, self.out_dir)

        self.trnaseq_db_path = get_out_file_path(self.sample_id + "-TRNASEQ.db")

        self.analysis_summary_path = get_out_file_path(self.sample_id + "-ANALYSIS_SUMMARY.txt")

        # Supplementary text file paths produced by DEBUG flag
        self.path_Un_supplement = get_out_file_path(self.sample_id + "-UNIQUED_NONTRNA.txt")
        self.path_Tf_ends = get_out_file_path(self.sample_id + "-TRIMMED_ENDS.txt")
        self.consol_seqs_with_inconsis_profiles_path = get_out_file_path(self.sample_id + "-CONSOLIDATED_SEQS_WITH_INCONSISTENT_PROFILES.txt")
        self.count_consol_Tf = None

        # The identification of sequences as tRNA occurs through different means. By the time of the
        # first "profile" checkpoint, only Uf are recognized as tRNA. Further processing before the
        # second "normalize" checkpoint can show some Ut to be tRNA; mapping can reveal some Un to
        # be tRNA by the third "mapping" checkpoint. The changing classification of sequences over
        # the workflow means that the contents of the dictionaries and intermediate files storing U,
        # T, and N also change. It is important to note that object names do not correspond to these
        # classifications. For example, all Ut will be in `uniq_trunc_dict` before the "profile"
        # checkpoint, but some Ut can move to `uniq_trna_dict` after being confirmed as tRNA by the
        # "normalize" checkpoint. The underlying sequences encapsulated in Ut objects stay in these
        # objects despite being recognized as tRNA.

        # Not every dict of seq objects changes between checkpoints, yet all existing dicts are
        # written at every checkpoint. The alternative would be to reduce the number of intermediate
        # files stored at later checkpoints by relying on any unchanged intermediate files from
        # earlier checkpoints.

        self.intermed_file_path_dict = {}
        get_intermed_file_path = partial(os.path.join, self.checkpoint_subdir_dict['profile'])
        self.intermed_file_path_dict['profile'] = {
            'dict_Uf': get_intermed_file_path("Uf.pkl"),
            'dict_Uc_nontrna': get_intermed_file_path("Uc_nontRNA.pkl"),
            'dict_Un': get_intermed_file_path("Un.pkl")
        }
        get_intermed_file_path = partial(os.path.join, self.checkpoint_subdir_dict['normalize'])
        self.intermed_file_path_dict['normalize'] = {
            'dict_Uf': get_intermed_file_path("Uf.pkl"),
            'dict_Us': get_intermed_file_path("Us.pkl"),
            'dict_Uc_trna': get_intermed_file_path("Uc_tRNA.pkl"),
            'dict_Uc_nontrna': get_intermed_file_path("Uc_nontRNA.pkl"),
            'dict_Un': get_intermed_file_path("Un.pkl"),
            'dict_Tf': get_intermed_file_path("Tf.pkl"),
            'dict_Tc_trna': get_intermed_file_path("Tc_tRNA.pkl"),
            'dict_Tc_nontrna': get_intermed_file_path("Tc_nontrna.pkl"),
            'dict_Nf': get_intermed_file_path("Nf.pkl"),
            'dict_Nc': get_intermed_file_path("Nc.pkl")
        }
        get_intermed_file_path = partial(os.path.join, self.checkpoint_subdir_dict['map_fragments'])
        self.intermed_file_path_dict['map_fragments'] = {
            'dict_Uf': get_intermed_file_path("Uf.pkl"),
            'dict_Us': get_intermed_file_path("Us.pkl"),
            'dict_Uc_trna': get_intermed_file_path("Uc_tRNA.pkl"),
            'dict_Um': get_intermed_file_path("Um.pkl"),
            'dict_Uc_nontrna': get_intermed_file_path("Uc_nontRNA.pkl"),
            'dict_Un': get_intermed_file_path("Un.pkl"),
            'dict_Tf': get_intermed_file_path("Tf.pkl"),
            'dict_Tc_trna': get_intermed_file_path("Tc_tRNA.pkl"),
            'dict_Tc_nontrna': get_intermed_file_path("Tc_nontrna.pkl"),
            'dict_Tm': get_intermed_file_path("Tm.pkl"),
            'dict_Nf': get_intermed_file_path("Nf.pkl"),
            'dict_Nc': get_intermed_file_path("Nc.pkl")
        }
        get_intermed_file_path = partial(os.path.join, self.checkpoint_subdir_dict['substitutions'])
        self.intermed_file_path_dict['substitutions'] = {
            'dict_Uf': get_intermed_file_path("Uf.pkl"),
            'dict_Us': get_intermed_file_path("Us.pkl"),
            'dict_Uc_trna': get_intermed_file_path("Uc_tRNA.pkl"),
            'dict_Um': get_intermed_file_path("Um.pkl"),
            'dict_Uc_nontrna': get_intermed_file_path("Uc_nontRNA.pkl"),
            'dict_Un': get_intermed_file_path("Un.pkl"),
            'dict_Tf': get_intermed_file_path("Tf.pkl"),
            'dict_Tc_trna': get_intermed_file_path("Tc_tRNA.pkl"),
            'dict_Tc_nontrna': get_intermed_file_path("Tc_nontrna.pkl"),
            'dict_Tm': get_intermed_file_path("Tm.pkl"),
            'dict_Nf': get_intermed_file_path("Nf.pkl"),
            'dict_Nc': get_intermed_file_path("Nc.pkl"),
            'dict_M': get_intermed_file_path("M.pkl")
        }
        get_intermed_file_path = partial(os.path.join, self.checkpoint_subdir_dict['indels'])
        self.intermed_file_path_dict['indels'] = {
            'dict_Uf': get_intermed_file_path("Uf.pkl"),
            'dict_Us': get_intermed_file_path("Us.pkl"),
            'dict_Uc_trna': get_intermed_file_path("Uc_tRNA.pkl"),
            'dict_Um': get_intermed_file_path("Um.pkl"),
            'dict_Ui': get_intermed_file_path("Ui.pkl"),
            'dict_Uc_nontrna': get_intermed_file_path("Uc_nontRNA.pkl"),
            'dict_Un': get_intermed_file_path("Un.pkl"),
            'dict_Tf': get_intermed_file_path("Tf.pkl"),
            'dict_Tc_trna': get_intermed_file_path("Tc_tRNA.pkl"),
            'dict_Tc_nontrna': get_intermed_file_path("Tc_nontrna.pkl"),
            'dict_Tm': get_intermed_file_path("Tm.pkl"),
            'dict_Ti': get_intermed_file_path("Ti.pkl"),
            'dict_Nf': get_intermed_file_path("Nf.pkl"),
            'dict_Nc': get_intermed_file_path("Nc.pkl"),
            'dict_Ni': get_intermed_file_path("Ni.pkl"),
            'dict_M': get_intermed_file_path("M.pkl")
        }

        self.dict_Uf = {}
        self.dict_Uc_trna = {}
        self.dict_Uc_nontrna = {}
        self.dict_Un = {}
        self.dict_Us = {}
        self.dict_Um = {}
        self.dict_Ui = {}
        self.dict_Tf = {}
        self.dict_Tc_trna = {}
        self.dict_Tc_nontrna = {}
        self.dict_Tm = {}
        self.dict_Ti = {}
        self.dict_Nf = {}
        self.dict_Nc = {}
        self.dict_Ni = {}
        self.dict_M = {}
        # Ti and Ui made from a T in different M share names, and `dict_Ti` and `dict_Ui` keep only
        # the last, so the Ti of each Ni and their Ui are kept here for `ModifiedSequence.init`.
        self.dict_Ti_with_Ui_in_Ni = {}


    def process(self):
        """The entry method of TRNASeqDataset, called by `anvi-trnaseq`."""
        total_time_start = time.time()

        self.sanity_check()
        if '' in self.parsed_3prime_termini:
            global PROFILE_ABSENT_3PRIME_TERMINUS
            PROFILE_ABSENT_3PRIME_TERMINUS = True

        load_checkpoint = self.load_checkpoint
        if not load_checkpoint:
            # Do the steps before the "profile" checkpoint.

            self.create_trnaseq_database()

            if self.feature_param_path:
                # The user provided an optional tRNA feature parameterization file.
                trnaidentifier.TRNAFeatureParameterizer().set_params_from_file(self.feature_param_path)

            # Add the user parameterizations as meta-values in the "self" table of the tRNA-seq
            # database.
            self.report_profiling_parameters()
            self.report_fragment_mapping_parameters()
            self.report_substitution_analysis_parameters()
            self.report_indel_analysis_parameters()

            # Profile each (unique) read for tRNA features.
            self.profile_trna()
            self.report_profile_stats()

            if self.write_checkpoints:
                self.write_checkpoint_files('profile')
        elif load_checkpoint == 'profile':
            self.load_checkpoint_files('profile')
            self.report_fragment_mapping_parameters()
            self.report_substitution_analysis_parameters()
            self.report_indel_analysis_parameters()


        if (load_checkpoint == 'profile'
            or not load_checkpoint):
            # Do the steps between the "profile" and "normalize" checkpoints.

            if not self.dict_Uf:
                raise ConfigError(f"None of the reads in '{self.input_fasta_path}' was recognized "
                                  "as tRNA. Recognition starts from the 3' end of a read, so "
                                  "please make sure that the reads are not reverse complements, "
                                  "that they do not end in adapters, and that "
                                  "`--threeprime-termini` contains the 3' ends that you expect.")

            # Trim 5' and 3' ends of Uf, forming Tf.
            self.trim_trna_ends()
            # Trim 3' ends of Uc, forming Tc.
            self.trim_truncated_profile_ends()
            self.report_trim_stats()

            # Consolidate 3' fragments of longer Tf, forming Nf.
            self.threeprime_dereplicate_profiled_trna()

            # Recover Tc as tRNA by comparing to Nf.
            self.threeprime_dereplicate_truncated_sequences()
            self.report_threeprime_dereplication_statistics()

            if self.write_checkpoints:
                self.write_checkpoint_files('normalize')
        elif load_checkpoint == 'normalize':
            self.load_checkpoint_files('normalize')
            self.report_fragment_mapping_parameters()
            self.report_substitution_analysis_parameters()
            self.report_indel_analysis_parameters()


        if (load_checkpoint == 'normalize'
            or load_checkpoint == 'profile'
            or not load_checkpoint):
            # Do the steps between the "normalize" and "map_fragments" checkpoints.

            if not PROFILE_ABSENT_3PRIME_TERMINUS:
                # Recover 3' tRNA sequences lacking a 3' terminus.
                self.threeprime_dereplicate_sequences_without_terminus()

            # Map fragments derived from the interior and 5' end of tRNA.
            self.map_fragments()

            # Finalize Nf now that all T found through various means have been added to them.
            self.progress.new("Finalizing normalized tRNA sequences")
            self.progress.update("...")
            for seq_Nf in self.dict_Nf.values():
                seq_Nf.init([getattr(self, 'dict_' + category_T)[name_T]
                             for category_T, name_T in zip(seq_Nf.categories_T, seq_Nf.names_T)])
            self.progress.end()
            self.report_mapping_statistics()
            self.report_initialized_normalized_sequence_coverage_statistics()

            if self.write_checkpoints:
                self.write_checkpoint_files('map_fragments')
        elif load_checkpoint == 'map_fragments':
            self.load_checkpoint_files('map_fragments')
            self.report_substitution_analysis_parameters()
            self.report_indel_analysis_parameters()


        if (load_checkpoint == 'map_fragments'
            or load_checkpoint == 'normalize'
            or load_checkpoint == 'profile'
            or not load_checkpoint):
            # Do the steps between the "map_fragments" and "substitutions" checkpoints.

            # Find modified nucleotides, grouping normalized sequences into modified sequences.
            self.find_substitutions()

            self.report_sub_stats()

            if self.write_checkpoints:
                self.write_checkpoint_files('substitutions')
        elif load_checkpoint == 'substitutions':
            self.load_checkpoint_files('substitutions')
            self.report_indel_analysis_parameters()


        if (load_checkpoint == 'substitutions'
            or load_checkpoint == 'map_fragments'
            or load_checkpoint == 'normalize'
            or load_checkpoint == 'profile'
            or not load_checkpoint):
            # Do the steps between the "substitutions" and "indels" checkpoint.

            if self.skip_indel_profiling or not self.dict_M:
                # Indels are found by comparison to modified sequences.
                trnaseq_db = dbops.TRNASeqDatabase(self.trnaseq_db_path, quiet=True)
                set_meta_value = trnaseq_db.db.set_meta_value
                set_meta_value('count_Nqf_with_indels', 0)
                set_meta_value('count_Nc_with_indels', 0)
                trnaseq_db.disconnect()
            else:
                self.find_indels()

            # "Finalize" M now that all Nf and Ni have been added to them.
            self.progress.new("Finalizing modified tRNA sequences")
            self.progress.update("...")
            dict_Nf = self.dict_Nf
            dict_Ni = self.dict_Ni
            dict_T = ChainMap(self.dict_Tf, self.dict_Tc_trna, self.dict_Tc_nontrna, self.dict_Tm)
            dict_Ti_with_Ui_in_Ni = self.dict_Ti_with_Ui_in_Ni
            for seq_M in self.dict_M.values():
                seqs_Nb = [dict_Nf[name_Nb] for name_Nb in seq_M.names_Nb]
                seqs_Ni = [dict_Ni[name_Ni] for name_Ni in seq_M.names_Ni]
                seqs_Ti_with_Ui_in_Ni = [dict_Ti_with_Ui_in_Ni[name_Ni] for name_Ni in seq_M.names_Ni]
                seq_M.init(seqs_Nb, seqs_Ni, dict_T, seqs_Ti_with_Ui_in_Ni)
            self.progress.end()

            self.report_M_stats()

            if self.write_checkpoints:
                self.write_checkpoint_files('indels')
        elif load_checkpoint == 'indels':
            self.load_checkpoint_files('indels')


        self.report_stats()

        self.write_feature_table()
        self.write_unconserved_table()
        self.write_unpaired_table()
        self.write_sequences_table()
        self.write_trimmed_table()
        self.write_normalized_table()
        self.write_modified_table()
        self.write_trimmed_placements_table()

        # Write supplementary text files.
        self.write_nontrna_supplement()
        self.write_Tf_ends_supplement()

        with open(self.analysis_summary_path, 'a') as f:
            f.write(self.get_summary_line("Total time elapsed (min)",
                                          time.time() - total_time_start,
                                          is_time_value=True))
            # Write an empty line to separate this run from any subsequent run starting from a
            # checkpoint writing to the same summary file.
            f.write("\n")


    def sanity_check(self):
        """Check `anvi-trnaseq` arguments."""
        if os.path.exists(self.out_dir):
            self.existing_output_directory_sanity_check()

        if self.load_checkpoint:
            self.load_checkpoint_sanity_check()
        elif not os.path.exists(self.out_dir):
            os.mkdir(self.out_dir)

        filesnpaths.is_output_dir_writable(self.out_dir)

        if self.descrip_path:
            filesnpaths.is_file_plain_text(self.descrip_path)
            self.descrip = open(self.descrip_path).read()

        if self.num_threads < 1:
            raise ConfigError("Surely you must be joking, Mr. Feynman! "
                              "`--num-threads` wants a value greater than 0. "
                              f"Last we checked, {self.num_threads} is not greater than 0.")

        if not 0 < self.agglom_max_mismatch_freq < 1:
            raise ConfigError(f"The value of `--agglomeration-max-mismatch-freq` should be at "
                              f"least 0.01 and less than 1. It is rounded to the nearest "
                              f"hundredth, and yours is {self.agglom_max_mismatch_freq}.")

        self.parsed_3prime_termini = self.threeprime_termini_sanity_check()
        trnaidentifier.TRNAFeatureParameterizer.set_threeprime_termini(self.parsed_3prime_termini)
        # The following variable is only used as part of a heuristic in `find_indels`.
        self.max_length_3prime_terminus = max([len(t) for t in self.parsed_3prime_termini])

        if not self.skip_indel_profiling and not 0 < self.max_indel_freq <= 0.5:
            raise ConfigError(f"The value of `--max-indel-freq` should be at least 0.01 and at "
                              f"most 0.5. It is rounded to the nearest hundredth, and yours is "
                              f"{self.max_indel_freq}.")

        self.run.info("Input FASTA file", self.input_fasta_path, nl_after=1)

        if not self.skip_fasta_check and not self.load_checkpoint:
            self.progress.new("Checking input FASTA defline format")
            self.progress.update("...")

            utils.check_fasta_id_formatting(self.input_fasta_path)

            self.progress.end()

            self.run.info_single("FASTA deflines were found to be anvi'o-compliant", mc='green', nl_after=1)


    def existing_output_directory_sanity_check(self):
        """Conditions must be fulfilled for the `anvi-trnaseq` output directory to already exist."""
        if len(os.listdir(self.out_dir)) == 0:
            # There is nothing in the output directory.
            pass
        elif self.overwrite_out_dest:
            if self.load_checkpoint:
                raise ConfigError("You cannot use `--load-checkpoint` in conjunction with `--overwrite-output-destinations`. "
                                  "Starting at a checkpoint requires loading intermediate files written to the output "
                                  "directory in a previous `anvi-trnaseq` run, but this directory would be removed with "
                                  "`--overwrite-output-destinations`.")
            shutil.rmtree(self.out_dir)
        else:
            if not self.load_checkpoint:
                raise ConfigError(f"The directory that was specified by --output-dir or -o, {self.out_dir}, already exists. "
                                  "Use the flag --overwrite-output-destinations to overwrite this directory.")


    def load_checkpoint_sanity_check(self):
        """Needed intermediate files must exist to load from a checkpoint."""
        checkpoint_dir = self.checkpoint_dir
        load_checkpoint = self.load_checkpoint
        intermed_file_path_dict = self.intermed_file_path_dict

        checkpoint_subdir = os.path.join(checkpoint_dir, load_checkpoint.upper())
        if not os.path.exists(checkpoint_subdir):
            raise ConfigError("Intermediate files needed for running `anvi-trnaseq` with `--load-checkpoint` "
                              f"should be located in {checkpoint_subdir}, but this directory path does not exist. "
                              "You should probably run `anvi-trnaseq` from the beginning without `--load-checkpoint`. "
                              "To generate necessary intermediate files for future use of `--load-checkpoint`, use the flag `--write-checkpoints`.")

        missing_intermed_files = []
        for intermed_file_path in intermed_file_path_dict[load_checkpoint].values():
            if not os.path.exists(intermed_file_path):
                missing_intermed_files.append(intermed_file_path)
        if missing_intermed_files:
            raise ConfigError(f"Intermediate files needed for running `anvi-trnaseq` "
                              f"with `--load-checkpoint {load_checkpoint}` are missing: {', '.join(missing_intermed_files)}. "
                              "You should probably run `anvi-trnaseq` from the beginning without `--load-checkpoint`. "
                              "To generate necessary intermediate files for future use of `--load-checkpoint`, use the flag `--write-checkpoints`.")


    def threeprime_termini_sanity_check(self):
        """Check validity of provided tRNA 3' termini, returning a list of terminus strings."""
        valid_3prime_termini = []
        invalid_3prime_termini = []
        for terminus_3prime in self.param_3prime_termini.split(','):
            if terminus_3prime == '_':
                valid_3prime_termini.append('')
                continue

            for nt in terminus_3prime:
                if nt not in ALL_NTS:
                    invalid_3prime_termini.append(terminus_3prime)
                    break
            valid_3prime_termini.append(terminus_3prime)

        if invalid_3prime_termini:
            raise ConfigError(f"3' termini can consist of A, C, G, T, and N (any nucleotide) "
                              "or the discriminator nucleotide with no extension, symbolized by a single underscore, \"_\". "
                              f"The following invalid 3' sequence parameterizations were provided: {', '.join(invalid_3prime_termini)}")

        return valid_3prime_termini


    def create_trnaseq_database(self):
        """Create an empty tRNA-seq database."""
        meta_values = {'sample_id': self.sample_id,
                       'treatment': self.treatment,
                       'description': self.descrip if self.descrip else '_No description is provided_',
                       'INDELs_profiled': not self.skip_indel_profiling}
        dbops.TRNASeqDatabase(self.trnaseq_db_path, quiet=True).create(meta_values)
        self.run.info("New tRNA-seq db", self.trnaseq_db_path, nl_after=1)


    def report_profiling_parameters(self):
        """Add profiling parameters to the database."""
        trnaseq_db = dbops.TRNASeqDatabase(self.trnaseq_db_path, quiet=True)
        set_meta_value = trnaseq_db.db.set_meta_value
        parameterizer = trnaidentifier.TRNAFeatureParameterizer()
        for param_tuple in parameterizer.list_accessible_param_tuples():
            set_meta_value(param_tuple[0], param_tuple[1])
        set_meta_value('min_length_long_5prime_extension', MIN_LENGTH_LONG_5PRIME_EXTENSION)
        trnaseq_db.disconnect()

        get_summary_line = self.get_summary_line
        with open(self.analysis_summary_path, 'a') as f:
            for param_name, param_value in parameterizer.list_accessible_param_tuples(pretty=True):
                if 'Conserved nucleotides' in param_name:
                    f.write(get_summary_line(param_name.replace('Conserved nucleotides', "Conserved nts"), param_value))
                    continue
                elif 'Number allowed unconserved' in param_name:
                    f.write(get_summary_line(param_name.replace('Number allowed unconserved', "Allowed number of unconserved nts"), param_value))
                    continue
                elif 'Number allowed unpaired' in param_name:
                    f.write(get_summary_line(param_name.replace('Number allowed unpaired', "Allowed number of unpaired bps"), param_value))
                    continue
                f.write(get_summary_line(param_name, param_value))
            # Use `param_3prime_termini` rather than `parsed_3prime_termini` here to write "_"
            # rather than "" for an absent 3' terminus.
            f.write(get_summary_line("Allowed 3' termini", ",".join(self.param_3prime_termini)))
            f.write(get_summary_line("Min length of \"long\" 5' extension", MIN_LENGTH_LONG_5PRIME_EXTENSION))


    def report_fragment_mapping_parameters(self):
        """Add fragment mapping parameters to the database."""
        trnaseq_db = dbops.TRNASeqDatabase(self.trnaseq_db_path, quiet=True)
        trnaseq_db.db.set_meta_value('min_map_trna_fragment_size', self.min_trna_frag_size)
        trnaseq_db.disconnect()

        with open(self.analysis_summary_path, 'a') as f:
            f.write(self.get_summary_line("Min length of mapped tRNA fragment", self.min_trna_frag_size))


    def report_substitution_analysis_parameters(self):
        """Add modification-induced substitution analysis parameters to the database."""
        trnaseq_db = dbops.TRNASeqDatabase(self.trnaseq_db_path, quiet=True)
        trnaseq_db.db.set_meta_value('agglomeration_max_mismatch_freq', self.agglom_max_mismatch_freq)
        trnaseq_db.disconnect()

        get_summary_line = self.get_summary_line
        with open(self.analysis_summary_path, 'a') as f:
            f.write(get_summary_line("Agglomeration max mismatch frequency", self.agglom_max_mismatch_freq))


    def report_indel_analysis_parameters(self):
        """Add modification-induced indel analysis parameters to the database."""
        trnaseq_db = dbops.TRNASeqDatabase(self.trnaseq_db_path, quiet=True)
        set_meta_value = trnaseq_db.db.set_meta_value
        set_meta_value('max_indel_freq', self.max_indel_freq)
        set_meta_value('left_indel_buffer', self.left_indel_buffer)
        set_meta_value('right_indel_buffer', self.right_indel_buffer)
        trnaseq_db.disconnect()

        get_summary_line = self.get_summary_line
        with open(self.analysis_summary_path, 'a') as f:
            f.write(get_summary_line("INDELs profiled", not self.skip_indel_profiling))
            f.write(get_summary_line("Max indel frequency", self.max_indel_freq))
            f.write(get_summary_line("Left indel buffer", self.left_indel_buffer))
            f.write(get_summary_line("Right indel buffer", self.right_indel_buffer))


    def get_summary_line(self, label, value, is_time_value=False, padding=68):
        """Return a string formatted to be written to the summary statistics file."""
        # Report elapsed time in seconds in minutes.
        if is_time_value:
            value = "%.2f" % round(value / 60, 2)
        return '%s%s\t%s\n' % (label, ' ' + '.' * (padding - len(label)), value)


    def profile_trna(self):
        """Profile tRNA features in reads, finding Uf, Uc, and Un."""
        uniq_read_infos = self.unique_reads()

        start_time = time.time()

        pid = "Profiling tRNA features in unique reads"
        self.progress.new(pid)
        self.progress.update("...")

        # Count the number of reads and unique reads that have been added to the multiprocessing
        # input queue.
        total_read_count = 0
        total_uniq_count = len(uniq_read_infos)

        manager = multiprocessing.Manager()
        input_queue = manager.Queue()
        output_queue = manager.Queue()
        profiler = trnaidentifier.Profiler()
        processes = [multiprocessing.Process(target=profile_worker, args=(input_queue, output_queue, profiler))
                     for _ in range(self.num_threads)]
        for p in processes:
            p.start()

        # Count the number of unique sequences that have been profiled and fetched from the
        # multiprocessing output queue.
        fetched_profile_count = 0
        input_count = 0
        interval_start = 0
        profiling_chunk_size = self.profiling_chunk_size
        interval_stop = profiling_chunk_size if profiling_chunk_size < total_uniq_count else total_uniq_count
        dict_Uf = self.dict_Uf
        dict_Uc_nontrna = self.dict_Uc_nontrna
        dict_Un = self.dict_Un
        pp_total_uniq_count = pp(len(uniq_read_infos))
        while fetched_profile_count < total_uniq_count:
            self.progress.update_pid(pid)
            self.progress.update(f"{pp(input_count + 1)}-{pp(interval_stop)}/{pp_total_uniq_count}")

            while input_count < interval_stop:
                for uniq_read_info in uniq_read_infos[interval_start: interval_stop]:
                    input_queue.put(uniq_read_info)
                    total_read_count += uniq_read_info[2]
                    input_count += 1

            while fetched_profile_count < interval_stop:
                raise_if_process_failed(processes, "finding tRNA features in reads", self.progress)
                try:
                    # Check the processes again after 1 s without a result.
                    profile, read_count = output_queue.get(timeout=1)
                except queue.Empty:
                    continue
                fetched_profile_count += 1

                name = profile.name
                if profile.is_predicted_trna:
                    dict_Uf[name] = UniqueFullProfileSequence(profile.input_seq, name, read_count, profile)
                else:
                    if profile.trunc_profile_index:
                        dict_Uc_nontrna[name] = UniqueTruncatedProfileSequence(profile.input_seq, name, read_count, profile)
                    else:
                        dict_Un[name] = UniqueSequence(profile.input_seq, name, read_count)

            interval_start = interval_stop
            interval_stop += profiling_chunk_size if interval_stop + profiling_chunk_size < total_uniq_count else total_uniq_count - interval_stop

        for p in processes:
            p.terminate()
            p.join()

        # Profiled seqs were added to the output queue as they were processed, so sort by name.
        self.dict_Uf = {name: seq for name, seq in sorted(dict_Uf.items())}
        self.dict_Uc_nontrna = {name: seq for name, seq in sorted(dict_Uc_nontrna.items())}
        self.dict_Un = {name: seq for name, seq in sorted(dict_Un.items())}

        get_summary_line = self.get_summary_line
        with open(self.analysis_summary_path, 'a') as f:
            f.write(get_summary_line("Time elapsed profiling tRNA (min)", time.time() - start_time, is_time_value=True))
            f.write(get_summary_line("Reads left out due to ambiguous nts", self.ambig_read_count))
            f.write(get_summary_line("Reads processed", total_read_count))
            f.write(get_summary_line("Unique seqs processed", total_uniq_count))

        self.progress.end()

        self.run.info("Reads left out due to ambiguous nts", self.ambig_read_count, mc='green')
        self.run.info("Reads processed", total_read_count, mc='green')
        self.run.info("Unique seqs processed", total_uniq_count, mc='green')

        trnaseq_db = dbops.TRNASeqDatabase(self.trnaseq_db_path, quiet=True)
        set_meta_value = trnaseq_db.db.set_meta_value
        set_meta_value('input_reads', total_read_count)
        set_meta_value('input_U', total_uniq_count)
        trnaseq_db.disconnect()


    def unique_reads(self):
        """Dereplicate input reads.

        Reads with letters other than A, C, G, and T, such as N, are left out, as neither base pairs
        nor substitutions are defined for them."""
        self.progress.new("Loading reads")
        self.progress.update("...")

        fasta = fastalib.SequenceSource(self.input_fasta_path)
        names = []
        seqs = []
        read_count = 0
        ambig_read_count = 0
        unambig_nts = set(UNAMBIG_NTS)
        while next(fasta):
            if not unambig_nts.issuperset(fasta.seq):
                ambig_read_count += 1
                continue
            names.append(fasta.id)
            seqs.append(fasta.seq)
            read_count += 1
        fasta.close()
        self.read_count = read_count
        self.ambig_read_count = ambig_read_count

        self.progress.end()

        if not seqs:
            raise ConfigError(f"All of the reads in '{self.input_fasta_path}' have letters other "
                              "than A, C, G, and T, such as N. `anvi-trnaseq` leaves out these "
                              "reads, so there is nothing to analyze.")

        self.progress.new("Dereplicating reads")
        self.progress.update("...")
        uniq_read_infos = []
        for cluster in Dereplicator(names, seqs).full_length_dereplicate():
            uniq_read_infos.append((cluster.member_seqs[0], cluster.member_names[0], len(cluster.member_names)))

        self.progress.end()
        return uniq_read_infos


    def report_profile_stats(self):
        """Report to terminal stats on Uf, Uc, and Un immediately after profiling."""
        seq_count_Uf = len(self.dict_Uf)
        read_count_Uf = 0
        seq_anticodon_count_Uf = 0
        read_anticodon_count_Uf = 0
        seq_complete_count_Uf = 0
        read_complete_count_Uf = 0
        max_reads_Uf = 0
        mean_read_3prime_length_Uf = 0
        seq_short_5prime_count_Uf = 0
        read_short_5prime_count_Uf = 0
        seq_long_5prime_count_Uf = 0
        read_long_5prime_count_Uf = 0
        mean_read_5prime_length_Uf = 0
        mean_seq_profiled_freq_Uf = 0
        mean_read_profiled_freq_Uf = 0
        mean_seq_unconserved_freq_Uf = 0
        mean_read_unconserved_freq_Uf = 0
        mean_seq_unpaired_freq_Uf = 0
        mean_read_unpaired_freq_Uf = 0
        mean_seq_extrap_freq_Uf = 0
        mean_read_extrap_freq_Uf = 0
        for seq_Uf in self.dict_Uf.values():
            read_count = seq_Uf.read_count
            read_count_Uf += read_count
            if seq_Uf.anticodon_string:
                seq_anticodon_count_Uf += 1
                read_anticodon_count_Uf += read_count
                if seq_Uf.has_complete_feature_set:
                    seq_complete_count_Uf += 1
                    read_complete_count_Uf += read_count
            if read_count > max_reads_Uf:
                max_reads_Uf = read_count

            mean_read_3prime_length_Uf += read_count * seq_Uf.length_3prime_terminus
            if seq_Uf.xtra_5prime_length:
                if seq_Uf.xtra_5prime_length < MIN_LENGTH_LONG_5PRIME_EXTENSION:
                    seq_short_5prime_count_Uf += 1
                    read_short_5prime_count_Uf += read_count
                else:
                    seq_long_5prime_count_Uf += 1
                    read_long_5prime_count_Uf += read_count
                    mean_read_5prime_length_Uf += read_count * seq_Uf.xtra_5prime_length

            profiled_freq = seq_Uf.profiled_seq_length / len(seq_Uf.string)
            mean_seq_profiled_freq_Uf += profiled_freq
            mean_read_profiled_freq_Uf += read_count * profiled_freq
            unconserved_freq = seq_Uf.num_unconserved / seq_Uf.profiled_seq_length
            mean_seq_unconserved_freq_Uf += unconserved_freq
            mean_read_unconserved_freq_Uf += read_count * unconserved_freq
            unpaired_freq = seq_Uf.num_unpaired / (seq_Uf.num_paired + seq_Uf.num_unpaired)
            mean_seq_unpaired_freq_Uf += unpaired_freq
            mean_read_unpaired_freq_Uf += read_count * unpaired_freq
            mean_seq_extrap_freq_Uf += seq_Uf.num_extrap_5prime_nts
            mean_read_extrap_freq_Uf += read_count * seq_Uf.num_extrap_5prime_nts
        div_zero_as_nan = lambda x, y: x / y if y != 0 else np.nan
        mean_reads_Uf = div_zero_as_nan(read_count_Uf, seq_count_Uf)
        mean_read_3prime_length_Uf = div_zero_as_nan(mean_read_3prime_length_Uf, read_count_Uf)
        mean_read_5prime_length_Uf = div_zero_as_nan(mean_read_5prime_length_Uf, read_long_5prime_count_Uf)
        mean_seq_profiled_freq_Uf = div_zero_as_nan(mean_seq_profiled_freq_Uf, seq_count_Uf)
        mean_read_profiled_freq_Uf = div_zero_as_nan(mean_read_profiled_freq_Uf, read_count_Uf)
        mean_seq_unconserved_freq_Uf = div_zero_as_nan(mean_seq_unconserved_freq_Uf, seq_count_Uf)
        mean_read_unconserved_freq_Uf = div_zero_as_nan(mean_read_unconserved_freq_Uf, read_count_Uf)
        mean_seq_unpaired_freq_Uf = div_zero_as_nan(mean_seq_unpaired_freq_Uf, seq_count_Uf)
        mean_read_unpaired_freq_Uf = div_zero_as_nan(mean_read_unpaired_freq_Uf, read_count_Uf)
        mean_seq_extrap_freq_Uf = div_zero_as_nan(mean_seq_extrap_freq_Uf, seq_count_Uf)
        mean_read_extrap_freq_Uf = div_zero_as_nan(mean_read_extrap_freq_Uf, read_count_Uf)

        seq_count_Uc = len(self.dict_Uc_nontrna)
        read_count_Uc = 0
        seq_anticodon_count_Uc = 0
        read_anticodon_count_Uc = 0
        max_reads_Uc = 0
        mean_read_3prime_length_Uc = 0
        mean_seq_profiled_freq_Uc = 0
        mean_read_profiled_freq_Uc = 0
        mean_seq_unconserved_freq_Uc = 0
        mean_read_unconserved_freq_Uc = 0
        mean_seq_unpaired_freq_Uc = 0
        mean_read_unpaired_freq_Uc = 0
        for seq_Uc in self.dict_Uc_nontrna.values():
            read_count = seq_Uc.read_count
            read_count_Uc += read_count
            if seq_Uc.anticodon_string:
                seq_anticodon_count_Uc += 1
                read_anticodon_count_Uc += read_count
            if read_count > max_reads_Uc:
                max_reads_Uc = read_count

            mean_read_3prime_length_Uc += read_count * seq_Uc.length_3prime_terminus

            profiled_freq = seq_Uc.profiled_seq_length / len(seq_Uc.string)
            mean_seq_profiled_freq_Uc += profiled_freq
            mean_read_profiled_freq_Uc += read_count * profiled_freq
            unconserved_freq = seq_Uc.num_unconserved / seq_Uc.profiled_seq_length
            mean_seq_unconserved_freq_Uc += unconserved_freq
            mean_read_unconserved_freq_Uc += read_count * unconserved_freq
            unpaired_freq = seq_Uc.num_unpaired / (seq_Uc.num_paired + seq_Uc.num_unpaired)
            mean_seq_unpaired_freq_Uc += unpaired_freq
            mean_read_unpaired_freq_Uc += read_count * unpaired_freq
        mean_reads_Uc = div_zero_as_nan(read_count_Uc, seq_count_Uc)
        mean_read_3prime_length_Uc = div_zero_as_nan(mean_read_3prime_length_Uc, read_count_Uc)
        mean_seq_profiled_freq_Uc = div_zero_as_nan(mean_seq_profiled_freq_Uc, seq_count_Uc)
        mean_read_profiled_freq_Uc = div_zero_as_nan(mean_read_profiled_freq_Uc, read_count_Uc)
        mean_seq_unconserved_freq_Uc = div_zero_as_nan(mean_seq_unconserved_freq_Uc, seq_count_Uc)
        mean_read_unconserved_freq_Uc = div_zero_as_nan(mean_read_unconserved_freq_Uc, read_count_Uc)
        mean_seq_unpaired_freq_Uc = div_zero_as_nan(mean_seq_unpaired_freq_Uc, seq_count_Uc)
        mean_read_unpaired_freq_Uc = div_zero_as_nan(mean_read_unpaired_freq_Uc, read_count_Uc)

        seq_count_Un = len(self.dict_Un)
        read_count_Un = 0
        max_reads_Un = 0
        for seq_Un in self.dict_Un.values():
            read_count = seq_Un.read_count
            read_count_Un += read_count
            if read_count > max_reads_Un:
                max_reads_Un = read_count
        mean_reads_Un = div_zero_as_nan(read_count_Un, seq_count_Un)

        warning = self.run.warning
        info_single = self.run.info_single
        info = self.run.info

        warning(None, "PROFILING RESULTS", lc='green', nl_before=1)
        info_single("subject to change -- see summary output file for final results")

        warning(None, "Unique seq counts", lc='cyan')
        info("tRNA profile", seq_count_Uf)
        info("Truncated tRNA profile", seq_count_Uc)
        info("No tRNA profile", seq_count_Un)

        warning(None, "Read counts", lc='cyan')
        info("tRNA profile", read_count_Uf)
        info("Truncated tRNA profile", read_count_Uc)
        info("No tRNA profile", read_count_Un)

        warning(None, "Unique seqs with tRNA profile", lc='cyan')
        info("Count with anticodon", seq_anticodon_count_Uf)
        info("Count with complete feature set", seq_complete_count_Uf)
        info("Mean reads per seq", round(mean_reads_Uf, 1))
        info("Max reads per seq", max_reads_Uf)
        info(f"Count with 1-{MIN_LENGTH_LONG_5PRIME_EXTENSION - 1} extra 5' nts", seq_short_5prime_count_Uf)
        info(f"Count with ≥{MIN_LENGTH_LONG_5PRIME_EXTENSION} extra 5' nts", seq_long_5prime_count_Uf)
        info("Mean profiled nt freq", round(mean_seq_profiled_freq_Uf, 3))
        info("Mean freq of unconserved in profiled nts", round(mean_seq_unconserved_freq_Uf, 4))
        info("Mean freq of unpaired in stem nts", round(mean_seq_unpaired_freq_Uf, 4))
        info("Mean extrapolated 5' nt freq", round(mean_seq_extrap_freq_Uf, 3))

        warning(None, "Unique seqs with truncated tRNA profile", lc='cyan')
        info("Count with anticodon", seq_anticodon_count_Uc)
        info("Mean reads per seq", round(mean_reads_Uc, 1))
        info("Max reads per seq", max_reads_Uc)
        info("Mean profiled nt freq", round(mean_seq_profiled_freq_Uc, 3))
        info("Mean freq of unconserved in profiled nts", round(mean_seq_unconserved_freq_Uc, 4))
        info("Mean freq of unpaired in stem nts", round(mean_seq_unpaired_freq_Uc, 4))

        warning(None, "Unique seqs with no tRNA profile", lc='cyan')
        info("Mean reads per seq", round(mean_reads_Un, 1))
        info("Max reads per seq", max_reads_Un)

        warning(None, "Reads with tRNA profile", lc='cyan')
        info("Count with anticodon", read_anticodon_count_Uf)
        info("Count with complete feature set", read_complete_count_Uf)
        info("Mean length 3' terminus", round(mean_read_3prime_length_Uf, 1))
        info(f"Count with 1-{MIN_LENGTH_LONG_5PRIME_EXTENSION - 1} extra 5' nts", read_short_5prime_count_Uf)
        info(f"Count with ≥{MIN_LENGTH_LONG_5PRIME_EXTENSION} extra 5' nts", read_long_5prime_count_Uf)
        info(f"Mean length ≥{MIN_LENGTH_LONG_5PRIME_EXTENSION} nt extension", round(mean_read_5prime_length_Uf, 1))
        info("Mean profiled nt freq", round(mean_read_profiled_freq_Uf, 3))
        info("Mean freq of unconserved in profiled nts", round(mean_read_unconserved_freq_Uf, 4))
        info("Mean freq of unpaired in stem nts", round(mean_read_unpaired_freq_Uf, 4))
        info("Mean extrapolated 5' nt freq", round(mean_read_extrap_freq_Uf, 3))

        warning(None, "Reads with truncated tRNA profile", lc='cyan')
        info("Spans anticodon", read_anticodon_count_Uc)
        info("Mean length 3' terminus", round(mean_read_3prime_length_Uc, 1))
        info("Mean profiled nt freq", round(mean_read_profiled_freq_Uc, 3))
        info("Mean freq of unconserved in profiled nts", round(mean_read_unconserved_freq_Uc, 4))
        info("Mean freq of unpaired in stem nts", round(mean_read_unpaired_freq_Uc, 4), nl_after=2 if self.write_checkpoints else 1)


    def trim_trna_ends(self):
        """Trim any nts 5' of the acceptor stem and 3' of the discriminator from Uf, forming Tf."""
        start_time = time.time()
        self.progress.new("Trimming the 3' and 5' ends of profiled tRNA")
        self.progress.update("...")

        seqs_Tf = self.get_trimmed_seqs([seq_Uf for seq_Uf in self.dict_Uf.values()], TrimmedFullProfileSequence)
        dict_Tf = self.dict_Tf
        for seq_Tf in sorted(seqs_Tf, key=lambda seq_Tf: seq_Tf.name):
            dict_Tf[seq_Tf.name] = seq_Tf

        with open(self.analysis_summary_path, 'a') as f:
            f.write(self.get_summary_line("Time elapsed trimming profiled tRNA (min)", time.time() - start_time, is_time_value=True))

        self.progress.end()


    def get_trimmed_seqs(self, seqs_U, class_T):
        """Find Tf or Tc from Uf or Uc, respectively."""
        names = [seq_U.name for seq_U in seqs_U]
        if class_T == TrimmedFullProfileSequence:
            strings_T = [seq_U.string[seq_U.xtra_5prime_length: len(seq_U.string) - seq_U.length_3prime_terminus] for seq_U in seqs_U]
        elif class_T == TrimmedTruncatedProfileSequence:
            strings_T = [seq_U.string[: len(seq_U.string) - seq_U.length_3prime_terminus] for seq_U in seqs_U]

        clusters = Dereplicator(names, strings_T, extras=seqs_U).full_length_dereplicate()

        seqs_T = [class_T(cluster.member_seqs[0], cluster.member_extras) for cluster in clusters]
        return seqs_T


    def trim_truncated_profile_ends(self):
        """Trim any nts 3' of the discriminator from Uc, forming Tc."""
        start_time = time.time()
        self.progress.new("Trimming the 3' ends of seqs with truncated tRNA profiles")
        self.progress.update("...")

        seqs_Tc = self.get_trimmed_seqs([seq_Uc for seq_Uc in self.dict_Uc_nontrna.values()], TrimmedTruncatedProfileSequence)
        dict_Tc_nontrna = self.dict_Tc_nontrna
        for seq_Tc in sorted(seqs_Tc, key=lambda seq_Tc: seq_Tc.name):
            dict_Tc_nontrna[seq_Tc.name] = seq_Tc

        with open(self.analysis_summary_path, 'a') as f:
            f.write(self.get_summary_line("Time elapsed trimming seqs with truncated feature profile (min)", time.time() - start_time, is_time_value=True))

        self.progress.end()


    def report_trim_stats(self):
        """Report to terminal stats to the terminal on Tf and Tc immediately after trimming steps."""
        count_Tf = len(self.dict_Tf)
        anticodon_count_Tf = 0
        complete_count_Tf = 0
        div_zero_as_nan = lambda x, y: x / y if y != 0 else np.nan
        mean_uniq_seqs_Tf = div_zero_as_nan(len(self.dict_Uf), count_Tf)
        single_count_Tf = 0
        mean_reads_Tf = 0
        max_reads_Tf = 0
        long_5prime_count_Tf = 0
        for seq_Tf in self.dict_Tf.values():
            if seq_Tf.contains_anticodon:
                anticodon_count_Tf += 1
                if seq_Tf.has_complete_feature_set:
                    complete_count_Tf += 1
            if len(seq_Tf.names_U) == 1:
                single_count_Tf += 1
            read_count = seq_Tf.read_count
            mean_reads_Tf += read_count
            if read_count > max_reads_Tf:
                max_reads_Tf = read_count
            if seq_Tf.long_5prime_extension_dict:
                long_5prime_count_Tf += 1
        mean_reads_Tf = div_zero_as_nan(mean_reads_Tf, count_Tf)

        count_Tc = len(self.dict_Tc_nontrna)
        anticodon_count_Tc = 0
        mean_uniq_seqs_Tc = div_zero_as_nan(len(self.dict_Uc_nontrna), count_Tc)
        single_uniq_seq_count_Tc = 0
        mean_reads_Tc = 0
        max_reads_Tc = 0
        for seq_Tc in self.dict_Tc_nontrna.values():
            if seq_Tc.contains_anticodon:
                anticodon_count_Tc += 1
            if len(seq_Tc.names_U) == 1:
                single_uniq_seq_count_Tc += 1
            read_count = seq_Tc.read_count
            mean_reads_Tc += read_count
            if read_count > max_reads_Tc:
                max_reads_Tc = read_count
        mean_reads_Tc = div_zero_as_nan(mean_reads_Tc, count_Tc)

        warning = self.run.warning
        info_single = self.run.info_single
        info = self.run.info

        warning(None, "TRIMMING RESULTS", lc='green', nl_before=1)
        info_single("subject to change -- see summary output file for final results")

        warning(None, "Trimmed seq counts", lc='cyan')
        info("tRNA profile", count_Tf)
        info("Truncated tRNA profile", count_Tc)

        warning(None, "Trimmed seqs with tRNA profile", lc='cyan')
        info("Count with anticodon", anticodon_count_Tf)
        info("Count with complete feature set", complete_count_Tf)
        info("Mean unique seqs per seq", round(mean_uniq_seqs_Tf, 1))
        info("Count with single unique seq", single_count_Tf)
        info("Mean reads per seq", round(mean_reads_Tf, 1))
        info("Max reads per seq", max_reads_Tf)
        info(f"Count with ≥{MIN_LENGTH_LONG_5PRIME_EXTENSION} extra 5' nts", long_5prime_count_Tf)

        warning(None, "Trimmed seqs with truncated tRNA profile", lc='cyan')
        info("Count with anticodon", anticodon_count_Tc)
        info("Mean unique seqs per seq", round(mean_uniq_seqs_Tc, 1))
        info("Count with single unique seq", single_uniq_seq_count_Tc)
        info("Mean reads per seq", round(mean_reads_Tc, 1))
        info("Max reads per seq", max_reads_Tc, nl_after=1)


    def threeprime_dereplicate_profiled_trna(self):
        """Dereplicate Tf from the 3' end of longer Tf.

        EXAMPLE:
        Nf (Tf 1): TCCGTGATAGTTTAATGGTCAGAATGGGCGCTTGTCGCGTGCCAGATCGGGGTTCAATTCCCCGTCGCGGAG
        Tf 2     :                       AATGGGCGCTTGTCGCGTGCCAGATCGGGGTTCAATTCCCCGTCGCGGAG
        Tf 3     :                                     GCGTGCCAGATCGGGGTTCAATTCCCCGTCGCGGAG
        """
        start_time = time.time()
        pid = "Dereplicating trimmed tRNA seqs from the 3' end"
        self.progress.new(pid)
        self.progress.update("...")

        # Prefix dereplicate Tf from the 3' end.
        names = []
        reverse_strings = []
        seqs_Tf = []
        for name, seq_Tf in self.dict_Tf.items():
            names.append(name)
            reverse_strings.append(seq_Tf.string[::-1])
            seqs_Tf.append(seq_Tf)
        clusters = Dereplicator(names, reverse_strings, extras=seqs_Tf).prefix_dereplicate()

        # Profiling may have found multiple Tf that would here be 3'-dereplicated as having
        # complete, but different, feature profiles. Assume that the shortest "completely profiled"
        # Tf in the cluster has the correct profile (with an exception explained with an asterisk
        # below). Reclassify discrepant 5' nts from Uf in longer Tf as extra 5' nts. Transfer the
        # profile information from the representative Uf of the shortest Tf to Uf of longer Tf,
        # replacing these longer Uf with Us objects. Produce a new Tf object from these Uf and Us.

        # Similarly, the longest Tf in the cluster may have an erroneous "incomplete profile." If
        # there is a shorter Tf in the cluster with a complete profile, then any longer Tf with an
        # incomplete profile can be reevaluated in the same manner.

        # This step, which likely affects a tiny number of Tf, helps reduce the number of extra,
        # wrong nts at the 5' end of downstream seed sequences. In debug mode, consolidated Tf are
        # written to a file.

        # Nota bene: A complete profile may be extrapolated at the 5' end of the 5' strand of the
        # acceptor stem. By default, only 1 nt may be extrapolated in the stem when all other nts
        # form base pairs. So it is hard to see how an extrapolated complete profile is more likely
        # to be inaccurate than the removed profiles of longer sequences in the cluster.

        # Do not check for feature-by-feature agreement among clustered profiles here, as 3' tRNA
        # fragments occasionally have some incorrect feature positions due to a paucity of sequence
        # information available in fragment profiling. It is conceivable that the seed sequence of
        # the cluster is assigned a wrong complete or incomplete profile while all of the shorter
        # sequences in the cluster are assigned correct incomplete profiles -- presumably a rare
        # inaccuracy that goes unchecked.
        self.progress.update_pid(pid)
        self.progress.update("Inspecting normalized seq clusters")

        dict_Nf = self.dict_Nf
        dict_Uf = self.dict_Uf

        # It is possible that trimmed sequences from multiple clusters can consolidate.
        dict_consol_Tf = {}

        # This dict is for an edge case explained below.
        dict_Tf_His = {}

        unrepresent_complete_profile_Tf_names = []
        for cluster in clusters:
            # Skip initialization of Nf objects, as additional Tf members are later added to the
            # objects after dereplicating Tc and mapping Tm.
            seqs_Tf = cluster.member_extras
            represent_name = seqs_Tf[0].name
            if len(seqs_Tf) == 1:
                dict_Nf[represent_name] = NormalizedFullProfileSequence(seqs_Tf)
                continue

            # Check that there are no shorter Tf in the cluster with a "complete profile".
            complete_profile_indices = []
            for index_Tf, seq_Tf in enumerate(seqs_Tf):
                if seq_Tf.has_complete_feature_set:
                    complete_profile_indices.append(index_Tf)

            if not complete_profile_indices:
                dict_Nf[represent_name] = NormalizedFullProfileSequence(seqs_Tf)
                continue

            if len(complete_profile_indices) == 1:
                # * Most frequently, the longest sequence has a complete profile. An edge case can
                # occur when the longest sequence does not have a complete profile while a shorter
                # sequence does. The shorter sequence may appear as a member of another cluster and
                # become the representative sequence due to consolidation. Prevent that
                # consolidation from happening, forming a normalized sequence as per usual from the
                # trimmed sequences, with the longest being representative. *
                dict_Nf[represent_name] = NormalizedFullProfileSequence(seqs_Tf)
                if complete_profile_indices != [0]:
                    unrepresent_complete_profile_Tf_names.append(seqs_Tf[complete_profile_indices[0]].name)
                continue

            # Reaching this point means that there are multiple Tf with "complete profiles" in the
            # cluster.

            # If the two shortest Tf with complete feature profiles differ by the 5'-G of tRNA-His
            # (G-1), the Tf with G-1 represents an Nf that also holds the Tf lacking it only when it
            # has more reads. Otherwise, it is consolidated into the Tf lacking G-1, like other
            # longer Tf with complete profiles.
            if seqs_Tf[complete_profile_indices[-2]].has_His_G:
                if seqs_Tf[complete_profile_indices[-1]].string == seqs_Tf[complete_profile_indices[-2]].string[1: ]:

                    if len(complete_profile_indices) == 2:
                        assert complete_profile_indices[-2] == 0
                        if seqs_Tf[0].read_count > seqs_Tf[1].read_count:
                            dict_Tf_His[seqs_Tf[1].name] = seqs_Tf
                            continue

                    # Perhaps more than two Tf in the cluster have "complete" profiles, though this
                    # has not been checked. In this case, consolidate the Tf, retaining the profile
                    # of the shortest.

            short_seq_Tf = seqs_Tf[complete_profile_indices[-1]]
            if short_seq_Tf.name in dict_consol_Tf:
                # Tf from multiple clusters consolidate with the same shorter Tf with a complete
                # profile.

                # Some of the longer Tf with rejected "complete" profiles occur in multiple
                # clusters. Clearly, the longest seed Tf, which is also being consolidated, must
                # differ between the clusters. Tf in the clusters that are shorter than the Tf with
                # the selected complete profile must be the same in each cluster.
                long_seqs_Tf = dict_consol_Tf[short_seq_Tf.name]['long_seqs_Tf']
                encountered_long_Tf_names = [seq_Tf.name for seq_Tf in long_seqs_Tf]
                for long_seq_Tf in seqs_Tf[: complete_profile_indices[-1]]:
                    if long_seq_Tf.name not in encountered_long_Tf_names:
                        long_seqs_Tf.append(long_seq_Tf)
            else:
                # This is the first time the shortest Tf with a complete profile has been processed
                # from a cluster.
                dict_consol_Tf[short_seq_Tf.name] = {'short_seq_Tf': short_seq_Tf,
                                                     'long_seqs_Tf': seqs_Tf[: complete_profile_indices[-1]],
                                                     'Nf_members': seqs_Tf[complete_profile_indices[-1] + 1: ]}

        # Consider the following edge case. One cluster had two Tf with complete profiles, Tf1 and
        # Tf2, so the two were consolidated, forming Nf1.
        # Tf1:        GGTGGGAGAATTCCCGAGTGGCCAAGGGGGGCAGACTGTGTATCTGTTGCGTTTCGCTTCGATGGTTCGAATCCATCTTCTCCCA
        # Tf2 == Nf1:    GGGAGAATTCCCGAGTGGCCAAGGGGGGCAGACTGTGTATCTGTTGCGTTTCGCTTCGATGGTTCGAATCCATCTTCTCCCA
        # Another cluster had two Tf, Tf3 and the same Tf2, only differing by a supposed tRNA-His
        # 5'-G.
        # Tf3:          GGGGAGAATTCCCGAGTGGCCAAGGGGGGCAGACTGTGTATCTGTTGCGTTTCGCTTCGATGGTTCGAATCCATCTTCTCCCA
        # Tf2:           GGGAGAATTCCCGAGTGGCCAAGGGGGGCAGACTGTGTATCTGTTGCGTTTCGCTTCGATGGTTCGAATCCATCTTCTCCCA
        # Rather than creating another Nf, Nf2, seeded by Tf3, consolidate Tf from the two clusters.
        # This avoids producing two Nf, one of which is a 3' subsequence of the other.
        for name, seqs_Tf in dict_Tf_His.items():
            if name in dict_consol_Tf:
                dict_consol_Tf[name]['long_seqs_Tf'].append(seqs_Tf[0])
            else:
                dict_Nf[seqs_Tf[0].name] = NormalizedFullProfileSequence(seqs_Tf)

        consol_seqs_with_inconsis_profiles_file = open(self.consol_seqs_with_inconsis_profiles_path, 'w')
        consol_seqs_with_inconsis_profiles_file.write("Index\tTrimmed (0) or Unique (1)\tSequence\n")

        count_consol_Tf = 0
        dict_Us = self.dict_Us
        for subdict_consol_Tf in dict_consol_Tf.values():
            if subdict_consol_Tf['short_seq_Tf'].name in unrepresent_complete_profile_Tf_names:
                long_seqs_Tf = subdict_consol_Tf['long_seqs_Tf']
                dict_Nf[long_seqs_Tf[0].name] = NormalizedFullProfileSequence(long_seqs_Tf + [subdict_consol_Tf['short_seq_Tf']])
                continue

            count_consol_Tf += 1
            consol_seq_Tf = self.consolidate_trimmed_sequences(subdict_consol_Tf['short_seq_Tf'], subdict_consol_Tf['long_seqs_Tf'])
            dict_Nf[consol_seq_Tf.name] = NormalizedFullProfileSequence([consol_seq_Tf] + subdict_consol_Tf['Nf_members'])

            # Report consolidated Tf with different complete feature profiles.
            first_field = str(count_consol_Tf) + "\t"
            for seq_Tf in subdict_consol_Tf['long_seqs_Tf']:
                consol_seqs_with_inconsis_profiles_file.write(first_field)
                consol_seqs_with_inconsis_profiles_file.write("0\t")
                consol_seqs_with_inconsis_profiles_file.write(seq_Tf.string + "\n")
                for name_Us in seq_Tf.names_U:
                    consol_seqs_with_inconsis_profiles_file.write(first_field)
                    consol_seqs_with_inconsis_profiles_file.write("1\t")
                    consol_seqs_with_inconsis_profiles_file.write(dict_Us[name_Us].string + "\n")
            seq_Tf = subdict_consol_Tf['short_seq_Tf']
            consol_seqs_with_inconsis_profiles_file.write(first_field)
            consol_seqs_with_inconsis_profiles_file.write("0\t")
            consol_seqs_with_inconsis_profiles_file.write(seq_Tf.string + "\n")
            for name_Uf in seq_Tf.names_U:
                consol_seqs_with_inconsis_profiles_file.write(first_field)
                consol_seqs_with_inconsis_profiles_file.write("1\t")
                consol_seqs_with_inconsis_profiles_file.write(dict_Uf[name_Uf].string + "\n")

        self.count_consol_Tf = count_consol_Tf
        consol_seqs_with_inconsis_profiles_file.close()

        with open(self.analysis_summary_path, 'a') as f:
            f.write(self.get_summary_line("Time elapsed 3'-dereplicating trimmed profiled seqs", time.time() - start_time, is_time_value=True))

        self.progress.end()


    def consolidate_trimmed_sequences(self, short_seq_Tf, long_seqs_Tf):
        """Consolidate longer Tf with a shorter Tf by pooling all of their Uf -- changing their
        profile information -- and generating a new Tf object."""
        short_seq_Tf_string = short_seq_Tf.string
        dict_Uf = self.dict_Uf
        short_seq_Uf = dict_Uf[short_seq_Tf.names_U[0]]

        # To transfer profile information from the representative short Uf to longer Uf, determine
        # where features are relative to the 3' end of the short Uf, which is found in the other Uf.
        replacement_info_dict = {'string_T': short_seq_Tf.string}
        feature_index_adjustment = -short_seq_Uf.xtra_5prime_length - len(short_seq_Tf_string)
        feature_starts_from_T_3prime = []
        for feature_start in short_seq_Uf.feature_starts:
            if isinstance(feature_start, int):
                feature_starts_from_T_3prime.append(feature_start + feature_index_adjustment)
            else:
                feature_starts_from_T_3prime.append(tuple([strand_start + feature_index_adjustment for strand_start in feature_start]))
        replacement_info_dict['feature_starts_from_T_3prime'] = feature_starts_from_T_3prime
        feature_stops_from_T_3prime = []
        for feature_stop in short_seq_Uf.feature_stops:
            if isinstance(feature_stop, int):
                feature_stops_from_T_3prime.append(feature_stop + feature_index_adjustment)
            else:
                feature_stops_from_T_3prime.append(tuple([strand_stop + feature_index_adjustment for strand_stop in feature_stop]))
        replacement_info_dict['feature_stops_from_T_3prime'] = feature_stops_from_T_3prime
        replacement_info_dict['has_His_G'] = short_seq_Uf.has_His_G
        replacement_info_dict['alpha_start_from_T_3prime'] = None if short_seq_Uf.alpha_start is None else short_seq_Uf.alpha_start + feature_index_adjustment
        replacement_info_dict['alpha_stop_from_T_3prime'] = None if short_seq_Uf.alpha_stop is None else short_seq_Uf.alpha_stop + feature_index_adjustment
        replacement_info_dict['beta_start_from_T_3prime'] = None if short_seq_Uf.beta_start is None else short_seq_Uf.beta_start + feature_index_adjustment
        replacement_info_dict['beta_stop_from_T_3prime'] = None if short_seq_Uf.beta_stop is None else short_seq_Uf.beta_stop + feature_index_adjustment
        replacement_info_dict['anticodon_string'] = short_seq_Uf.anticodon_string
        replacement_info_dict['anticodon_aa'] = short_seq_Uf.anticodon_aa
        replacement_info_dict['contains_anticodon'] = short_seq_Uf.contains_anticodon
        replacement_info_dict['num_conserved'] = short_seq_Uf.num_conserved
        replacement_info_dict['num_unconserved'] = short_seq_Uf.num_unconserved
        replacement_info_dict['num_paired'] = short_seq_Uf.num_paired
        replacement_info_dict['num_unpaired'] = short_seq_Uf.num_unpaired
        unconserved_info_from_T_3prime = []
        for unconserved_tuple in short_seq_Uf.unconserved_info:
            unconserved_info_from_T_3prime.append((unconserved_tuple[0] + feature_index_adjustment,
                                                   unconserved_tuple[1],
                                                   unconserved_tuple[2]))
        replacement_info_dict['unconserved_info_from_T_3prime'] = unconserved_info_from_T_3prime
        unpaired_info_from_T_3prime = []
        for unpaired_tuple in short_seq_Uf.unpaired_info:
            unpaired_info_from_T_3prime.append((unpaired_tuple[0] + feature_index_adjustment,
                                                unpaired_tuple[1] + feature_index_adjustment,
                                                unpaired_tuple[2],
                                                unpaired_tuple[3]))
        replacement_info_dict['unpaired_info_from_T_3prime'] = unpaired_info_from_T_3prime
        replacement_info_dict['profiled_seq_without_terminus_length'] = short_seq_Uf.profiled_seq_length - short_seq_Uf.length_3prime_terminus

        dict_Tf = self.dict_Tf
        dict_Tf.pop(short_seq_Tf.name)
        seqs_U = [dict_Uf[name_Uf] for name_Uf in short_seq_Tf.names_U]
        for seq_Uf in seqs_U:
            seq_Uf.name_T = None
        dict_Us = self.dict_Us
        for long_seq_Tf in long_seqs_Tf:
            dict_Tf.pop(long_seq_Tf.name)

            for seq_Uf in [dict_Uf[name_Uf] for name_Uf in long_seq_Tf.names_U]:
                seq_Uf.name_T = None
                dict_Uf.pop(seq_Uf.name)
                seq_Us = UniqueTransferredProfileSequence(seq_Uf, replacement_info_dict)
                seqs_U.append(seq_Us)
                dict_Us[seq_Us.name] = seq_Us

        consol_seqs_Tf = self.get_trimmed_seqs(seqs_U, TrimmedFullProfileSequence)

        if len(consol_seqs_Tf) > 1:
            raise ConfigError(f"Consolidation should have produced only 1 trimmed profiled tRNA sequence, not {len(consol_seqs_Tf)}.")

        consol_seq_Tf = consol_seqs_Tf[0]
        dict_Tf[consol_seq_Tf.name] = consol_seq_Tf

        return consol_seq_Tf


    def threeprime_dereplicate_truncated_sequences(self):
        """Recover Tc that are found to be 3' subseqs of Nf and thus legitimate 3' tRNA fragments.
        These Tc are folded into Nf, while unrecovered Tc are themselves 3'-dereplicated, forming
        another pool of Nc."""
        start_time = time.time()
        self.progress.new("Dereplicating trimmed seqs with a truncated feature profile")
        self.progress.update("...")

        # Prefix dereplicate both Tc and Nf from the 3' end.
        names_Tc = []
        reverse_Tc_strings = []
        seqs_Tc = []
        for name, seq_Tc in self.dict_Tc_nontrna.items():
            names_Tc.append(name)
            reverse_Tc_strings.append(seq_Tc.string[::-1])
            seqs_Tc.append(seq_Tc)
        names_Nf = []
        reverse_Nf_strings = []
        seqs_Nf = []
        for name, seq_Nf in self.dict_Nf.items():
            names_Nf.append(name)
            reverse_Nf_strings.append(seq_Nf.string[::-1])
            seqs_Nf.append(seq_Nf)
        clusters = Dereplicator(names_Tc + names_Nf,
                                reverse_Tc_strings + reverse_Nf_strings,
                                extras=seqs_Tc + seqs_Nf).prefix_dereplicate()

        # Associate each Tc with any Nf that contain it as a 3' subseq. Since a Tc can be a 3'
        # subseq of multiple Nf, do not reconstruct a feature profile for the Tc. (Similarly, the
        # seed Tf in an Nf need not have the same profile as other Tf in the Nf.) Uc in the Tc are
        # therefore not included in the features table of the tRNA-seq database.

        # Clusters cannot contain > 1 Nf, as these have already been 3'-dereplicated (by
        # definition). Nf can seed clusters and also be members of clusters seeded by a Tc. In the
        # latter case, only Tc that are shorter than the Nf in the cluster (3' subseqs of the Nf)
        # are incorporated as members of the Nf.

        # There are three types of cluster: 1. clusters consisting of a single Nf (ignore), 2.
        # clusters containing an Nf as seed or member with shorter Tc members, and 3. clusters
        # seeded by Tc. If a Tc is found in group 2 (part of one or more longer Nf) then ignore it
        # in group 3 (do not include it in Nc formed from group 3 clusters). The alternatives do not
        # make sense -- including the Tc in Nc but not Nf; or withholding the Tc from both Nc and
        # Nf, perhaps as a new category of sequence.

        # This dict relates Tc to Nf containing them.
        dict_Tc_Nf = defaultdict(list)
        # This dict relates Tc to other Tc found to be subseqs of the former.
        dict_Tc_Tc = {}
        for cluster in clusters:
            if len(cluster.member_names) == 1:
                if isinstance(cluster.member_extras[0], NormalizedSequence):
                    continue

            seq_Nf = None
            seed_seq_Tc = cluster.member_extras[0] if isinstance(cluster.member_extras[0], TrimmedTruncatedProfileSequence) else None
            if seed_seq_Tc:
                members_seed_seq_Tc = []
                dict_Tc_Tc[seed_seq_Tc.name] = (seed_seq_Tc, members_seed_seq_Tc)
            for seq in cluster.member_extras:
                # Members of each cluster are pre-sorted in descending order of seq length. There
                # cannot be an Nf and Tc of the same length.
                if seq_Nf:
                    if isinstance(seq, TrimmedTruncatedProfileSequence):
                        dict_Tc_Nf[seq.name].append(seq_Nf)
                        continue
                    else:
                        raise ConfigError("It appears that a cluster in the 3' dereplication "
                                          "of trimmed sequences with truncated profiles and normalized sequences with full profiles "
                                          "contains >1 normalized sequence, when it should only contain 0 or 1.")

                if isinstance(seq, NormalizedSequence):
                    seq_Nf = seq
                    continue

                # The cluster is seeded by a Tc.
                members_seed_seq_Tc.append(seq)

        # Add Tc to matching Nf.
        dict_Tc_nontrna = self.dict_Tc_nontrna
        dict_Tc_trna = self.dict_Tc_trna
        dict_Uc_nontrna = self.dict_Uc_nontrna
        dict_Uc_trna = self.dict_Uc_trna
        # It is important to determine whether Tc contain an anticodon to enable the later
        # measurement of isoacceptor abundances. A truncated profile may stop 3' of the anticodon,
        # but the anticodon may still be in the sequence. The presence of the anticodon in Tc is
        # therefore inferred from the longest Tf in the matching Nf.
        dict_Nf_anticodon = {} # This dict saves time finding the position of the anticodon relative to the 3' terminus of Nf
        RELATIVE_ANTICODON_LOOP_INDEX = self.RELATIVE_ANTICODON_LOOP_INDEX
        dict_Tf = self.dict_Tf
        dict_Uf = self.dict_Uf
        for name_Tc, seqs_Nf in dict_Tc_Nf.items():
            seq_Tc = dict_Tc_nontrna.pop(name_Tc)
            # Tc has been confirmed as tRNA, so transfer the object between dicts.
            seq_Tc.category = 'trna'
            dict_Tc_trna[seq_Tc.name] = seq_Tc
            length_Tc = len(seq_Tc.string)

            seqs_Uc = []
            for name_Uc in seq_Tc.names_U:
                # Uc has been confirmed as tRNA.
                seq_Uc = dict_Uc_nontrna.pop(name_Uc)
                dict_Uc_trna[name_Uc] = seq_Uc
                seqs_Uc.append(seq_Uc)

            # The same Nf can be in the clusters of multiple longer Tc, so it can be represented
            # multiple times in `seqs_Nf`.
            for seq_Nf in dict.fromkeys(seqs_Nf):
                seq_Nf.names_T.append(seq_Tc.name)
                seq_Nf.categories_T.append('Tc_trna')
                length_Nf = len(seq_Nf.string)
                seq_Nf.starts_T_in_N.append(length_Nf - length_Tc)
                seq_Nf.stops_T_in_N.append(length_Nf)
                seq_Tc.names_N.append(seq_Nf.name)

                if not seq_Tc.contains_anticodon:
                    # Determine from the first Nf in which Tc is found whether Tc contains the
                    # anticodon.
                    seq_Tf = dict_Tf[seq_Nf.names_T[0]]
                    try:
                        # The position of the anticodon in Nf has already been found.
                        anticodon_start_relative_to_3prime_terminus = dict_Nf_anticodon[seq_Nf.name]
                    except KeyError:
                        try:
                            anticodon_loop_start = seq_Tf.feature_starts[RELATIVE_ANTICODON_LOOP_INDEX]
                        except IndexError:
                            # The anticodon loop was not reached in the profile.
                            anticodon_loop_start = -1
                        if anticodon_loop_start > -1:
                            # The anticodon loop was profiled.
                            anticodon_start = anticodon_loop_start + 2
                            # The position of the anticodon relative to the 3' terminus is a negative number.
                            anticodon_start_relative_to_3prime_terminus = anticodon_start - dict_Uf[seq_Tf.names_U[0]].feature_starts[-1]
                        else:
                            # The anticodon loop was not profiled, indicated by a positive number.
                            anticodon_start_relative_to_3prime_terminus = 1
                        dict_Nf_anticodon[seq_Nf.name] = anticodon_start_relative_to_3prime_terminus
                    if anticodon_start_relative_to_3prime_terminus == 1:
                        continue
                    if length_Tc + anticodon_start_relative_to_3prime_terminus >= 0:
                        seq_Tc.contains_anticodon = True
                        for seq_Uc in seqs_Uc:
                            seq_Uc.contains_anticodon = True

        # Tc that don't match Nf are grouped into Nc.
        dict_Nc = self.dict_Nc
        for seed_Tc_name, entry in dict_Tc_Tc.items():
            seed_seq_Tc, member_seqs_Tc = entry

            # If a Tc is a 3' subseq of an Nf, then it and all shorter Tc should be excluded from
            # the new Nc.
            for index_Tc, seq_Tc in enumerate(member_seqs_Tc):
                if seq_Tc.name in dict_Tc_Nf:
                    member_seqs_Tc = member_seqs_Tc[: index_Tc]
                    break

            dict_Nc[seed_Tc_name] = NormalizedTruncatedProfileSequence(member_seqs_Tc)

        with open(self.analysis_summary_path, 'a') as f:
            f.write(self.get_summary_line("Time elapsed recovering tRNA with truncated feature profile (min)", time.time() - start_time, is_time_value=True))

        self.progress.end()


    def report_threeprime_dereplication_statistics(self):
        """Report to terminal stats regarding 3'-dereplication immediately after these steps."""
        count_Nf = len(self.dict_Nf)
        anticodon_count_Nf = 0
        complete_count_Nf = 0
        mean_spec_T_Nf = 0
        mean_nonspec_T_Nf = 0
        mean_spec_U_Nf = 0
        mean_nonspec_U_Nf = 0
        spec_reads_Nf = 0
        nonspec_reads_Nf = 0
        max_spec_reads_Nf = 0
        max_nonspec_reads_Nf = 0
        max_total_reads_Nf = 0
        dict_Uc_trna = self.dict_Uc_trna
        for seq_Nf in self.dict_Nf.values():
            if seq_Nf.contains_anticodon:
                anticodon_count_Nf += 1
                if seq_Nf.has_complete_feature_set:
                    complete_count_Nf += 1
            spec_reads = 0
            nonspec_reads = 0
            for category_T, name_T in zip(seq_Nf.categories_T, seq_Nf.names_T):
                seq_T = getattr(self, 'dict_' + category_T)[name_T]
                if category_T == 'Tf':
                    read_counts = []
                    for name_U, category_U in zip(seq_T.names_U, seq_T.categories_U):
                        read_counts.append(getattr(self, 'dict_' + category_U)[name_U].read_count)
                elif category_T == 'Tc_trna':
                    read_counts = [dict_Uc_trna[name_U].read_count for name_U in seq_T.names_U]
                else:
                    raise Exception(f"The trimmed seq ({seq_T.name}) in the normalized seq ({seq_Nf.name}) has the unexpected class, `{type(seq_T)}`.")
                if len(seq_T.names_N) == 1:
                    mean_spec_T_Nf += 1
                    for read_count in read_counts:
                        mean_spec_U_Nf += 1
                        spec_reads += read_count
                        spec_reads_Nf += read_count
                else:
                    mean_nonspec_T_Nf += 1
                    for read_count in read_counts:
                        mean_nonspec_U_Nf += 1
                        nonspec_reads += read_count
                        nonspec_reads_Nf += read_count
            if spec_reads > max_spec_reads_Nf:
                max_spec_reads_Nf = spec_reads
            if nonspec_reads > max_nonspec_reads_Nf:
                max_nonspec_reads_Nf = nonspec_reads
            if spec_reads + nonspec_reads > max_total_reads_Nf:
                max_total_reads_Nf = spec_reads + nonspec_reads
        div_zero_as_nan = lambda x, y: x / y if y != 0 else np.nan
        mean_spec_T_Nf = div_zero_as_nan(mean_spec_T_Nf, count_Nf)
        mean_nonspec_T_Nf = div_zero_as_nan(mean_nonspec_T_Nf, count_Nf)
        mean_spec_U_Nf = div_zero_as_nan(mean_spec_U_Nf, count_Nf)
        mean_nonspec_U_Nf = div_zero_as_nan(mean_nonspec_U_Nf, count_Nf)
        spec_reads_Nf = div_zero_as_nan(spec_reads_Nf, count_Nf)
        nonspec_reads_Nf = div_zero_as_nan(nonspec_reads_Nf, count_Nf)
        count_Tc_trna_Nf = len(self.dict_Tc_trna)
        count_Uc_trna_Nf = len(self.dict_Uc_trna)
        read_count_Uc_trna_Nf = 0
        for seq_Uc_trna in self.dict_Uc_trna.values():
            read_count_Uc_trna_Nf += seq_Uc_trna.read_count
        mean_Tc_trna_Nf = div_zero_as_nan(count_Tc_trna_Nf, count_Nf)
        mean_Uc_trna_Nf = div_zero_as_nan(count_Uc_trna_Nf, count_Nf)
        mean_Uc_reads_Nf = div_zero_as_nan(read_count_Uc_trna_Nf, count_Nf)

        count_Nc = len(self.dict_Nc)
        anticodon_count_Nc = 0
        mean_spec_T_Nc = 0
        mean_nonspec_T_Nc = 0
        mean_spec_U_Nc = 0
        mean_nonspec_U_Nc = 0
        mean_spec_reads_Nc = 0
        mean_nonspec_reads_Nc = 0
        dict_Tc_nontrna = self.dict_Tc_nontrna
        dict_Uc_nontrna = self.dict_Uc_nontrna
        for seq_Nc in self.dict_Nc.values():
            if seq_Nc.contains_anticodon:
                anticodon_count_Nc += 1
            for name_T in seq_Nc.names_T:
                seq_T = dict_Tc_nontrna[name_T]
                if len(seq_T.names_N) == 1:
                    mean_spec_T_Nc += 1
                    for name_U in seq_T.names_U:
                        mean_spec_U_Nc += 1
                        mean_spec_reads_Nc += dict_Uc_nontrna[name_U].read_count
                else:
                    mean_nonspec_T_Nc += 1
                    for name_U in seq_T.names_U:
                        mean_nonspec_U_Nc += 1
                        mean_nonspec_reads_Nc += dict_Uc_nontrna[name_U].read_count
        mean_spec_T_Nc = div_zero_as_nan(mean_spec_T_Nc, count_Nc)
        mean_nonspec_T_Nc = div_zero_as_nan(mean_nonspec_T_Nc, count_Nc)
        mean_spec_U_Nc = div_zero_as_nan(mean_spec_U_Nc, count_Nc)
        mean_nonspec_U_Nc = div_zero_as_nan(mean_nonspec_U_Nc, count_Nc)
        mean_spec_reads_Nc = div_zero_as_nan(mean_spec_reads_Nc, count_Nc)
        mean_nonspec_reads_Nc = div_zero_as_nan(mean_nonspec_reads_Nc, count_Nc)

        warning = self.run.warning
        info_single = self.run.info_single
        info = self.run.info

        warning(None, "3' DEREPLICATION RESULTS", lc='green')
        info_single("subject to change -- see summary output file for final results")

        warning(None, "Normalized seq counts", lc='cyan')
        info("tRNA profile", count_Nf)
        info("Truncated tRNA profile", count_Nc)

        warning(None, "Normalized seqs with tRNA profile", lc='cyan')
        info("Containing anticodon", anticodon_count_Nf)
        info("Containing complete feature set", complete_count_Nf)
        info("Mean specific trimmed seqs per seq", round(mean_spec_T_Nf, 1))
        info("Mean nonspecific trimmed seqs per seq", round(mean_nonspec_T_Nf, 1))
        info("Mean specific unique seqs per seq", round(mean_spec_U_Nf, 1))
        info("Mean nonspecific unique seqs per seq", round(mean_nonspec_U_Nf, 1))
        info("Mean specific reads per seq", round(spec_reads_Nf, 1))
        info("Mean nonspecific reads per seq", round(nonspec_reads_Nf, 1))
        info("Max specific reads per seq", max_spec_reads_Nf)
        info("Max nonspecific reads per seq", max_nonspec_reads_Nf)
        info("Max total reads per seq", max_total_reads_Nf)
        info("Recovered trimmed seqs with truncated profile", count_Tc_trna_Nf)
        info("Recovered unique seqs with truncated profile", count_Uc_trna_Nf)
        info("Recovered reads with truncated profile", read_count_Uc_trna_Nf)
        info("Mean recovered trunc trimmed seqs per seq", round(mean_Tc_trna_Nf, 2))
        info("Mean recovered trunc unique seqs per seq", round(mean_Uc_trna_Nf, 2))
        info("Mean recovered trunc reads per seq", round(mean_Uc_reads_Nf, 2))
        info("Consolidated trimmed tRNA seqs", self.count_consol_Tf, nl_after=1)

        warning(None, "Normalized seqs with truncated tRNA profile", lc='cyan')
        info("Containing anticodon", anticodon_count_Nc)
        info("Mean specific trimmed seqs per seq", round(mean_spec_T_Nc, 1))
        info("Mean nonspecific trimmed seqs per seq", round(mean_nonspec_T_Nc, 1))
        info("Mean specific unique seqs per seq", round(mean_spec_U_Nc, 1))
        info("Mean nonspecific unique seqs per seq", round(mean_nonspec_U_Nc, 1))
        info("Mean specific reads per seq", round(mean_spec_reads_Nc, 1))
        info("Mean nonspecific reads per seq", round(mean_nonspec_reads_Nc, 1), nl_after=2 if self.write_checkpoints else 1)


    def write_checkpoint_files(self, checkpoint_name):
        self.progress.new(f"Writing intermediate files for the \"{checkpoint_name}\" checkpoint")

        if not os.path.exists(self.checkpoint_dir):
            os.mkdir(self.checkpoint_dir)

        checkpoint_subdir_path = self.checkpoint_subdir_dict[checkpoint_name]
        if not os.path.exists(checkpoint_subdir_path):
            os.mkdir(checkpoint_subdir_path)

        for intermed_file_key, intermed_file_path in self.intermed_file_path_dict[checkpoint_name].items():
            self.progress.update(f"{os.path.basename(intermed_file_path)}")
            # The key, e.g., "dict_Uf", corresponds to the attribute to be saved to file.
            with open(intermed_file_path, 'wb') as intermed_file:
                pkl.dump(getattr(self, intermed_file_key), intermed_file, protocol=pkl.HIGHEST_PROTOCOL)

        self.progress.end()
        self.run.info_single(f"Wrote \"{checkpoint_name}\" checkpoint intermediate files to {checkpoint_subdir_path}", cut_after=200)


    def load_checkpoint_files(self, checkpoint_name):
        pid = f"Loading intermediate files at the \"{checkpoint_name}\" checkpoint"
        self.progress.new(pid)

        for intermed_file_key, intermed_file_path in self.intermed_file_path_dict[checkpoint_name].items():
            self.progress.update_pid(pid)
            self.progress.update(f"{os.path.basename(intermed_file_path)}")
            with open(intermed_file_path, 'rb') as f:
                setattr(self, intermed_file_key, pkl.load(f))

        # Earlier versions of `anvi-trnaseq` only recorded where M has T that are also in other
        # seqs, or did not record this at all. The T that M is named after is only in this M.
        if checkpoint_name == 'indels' and any(
            name_M not in (getattr(seq_M, 'T_placement_dict', None) or {})
            for name_M, seq_M in self.dict_M.items()):
            self.progress.end()
            raise ConfigError("The \"indels\" checkpoint was written by an earlier version of `anvi-trnaseq`, and lacks "
                              "information that is now stored in the tRNA-seq database. Please use "
                              "`--load-checkpoint profile` instead, with the parameters of the original run. Add "
                              "`--write-checkpoints` to replace the old files.")

        # The database is incomplete until this run has replaced the tables of the previous one.
        trnaseq_db = dbops.TRNASeqDatabase(self.trnaseq_db_path, quiet=True)
        trnaseq_db.db.remove_meta_key_value_pair('all_trimmed_placements_recorded')
        trnaseq_db.disconnect()

        with open(self.analysis_summary_path, 'a') as f:
            f.write(f"\nAnalysis restarted from the \"{checkpoint_name}\" checkpoint\n")

        self.progress.end()
        self.run.info_single(f"Loaded \"{checkpoint_name}\" checkpoint intermediate files from {self.checkpoint_subdir_dict[checkpoint_name]}")


    def threeprime_dereplicate_sequences_without_terminus(self):
        """Find tRNA sequences missing a 3' terminus. By default, U required a 3' terminus to have
        been profiled as tRNA. Un are searched against Nf. Un is recovered as tRNA when it is a 3'
        subseq of Nf or is longer than Nf with a complete profile and thus is shown to have a 5'
        extension. Recovered Un each generate a Um object."""
        self.progress.new("Dereplicating tRNA seqs ending in discriminator nt")
        self.progress.update("...")

        # 3'-dereplicate Nf and Un.
        names = []
        reverse_strings = []
        extras = []
        # Nf are added first to the dereplicator so that they appear first in the clusters. This
        # allows Un that are identical to the Nf (due to prior trimming of the 3' terminus from the
        # Nf) to always be recovered.
        for name_Nf, seq_Nf in self.dict_Nf.items():
            names.append(name_Nf)
            reverse_strings.append(seq_Nf.string[::-1])
            extras.append(seq_Nf)
        for name_Un, seq_Un in self.dict_Un.items():
            if len(seq_Un.string) >= self.min_trna_frag_size:
                names.append(name_Un)
                reverse_strings.append(seq_Un.string[::-1])
                extras.append(seq_Un)
        clusters = Dereplicator(names, reverse_strings, extras=extras).prefix_dereplicate()

        # Search clusters for Nf and qualifying Un. Some Un may be 3' subseqs of > 1 Nf. Un cannot
        # be longer than > 1 Nf, as Nf have already been dereplicated. The same Nf can be found in
        # multiple clusters as subseqs of different longer Un.
        dict_Un_Nf = defaultdict(list)
        dict_Un = self.dict_Un
        dict_Um = self.dict_Um
        dict_Tm = self.dict_Tm
        for cluster in clusters:
            if len(cluster.member_seqs) == 1:
                continue

            # Check that there is an Nf in the cluster -- there cannot be more than one.
            cluster_Nf_index = None
            seq_Nf = None
            length_Nf = None
            complete_feature_set_in_Nf = None
            for member_index, seq in enumerate(cluster.member_extras):
                if isinstance(seq, NormalizedFullProfileSequence):
                    cluster_Nf_index = member_index
                    seq_Nf = seq
                    length_Nf = len(seq_Nf.string)
                    if member_index > 0:
                        complete_feature_set_in_Nf = seq_Nf.has_complete_feature_set
                    break
            else:
                continue

            # To reach this point, an Nf must have been found in the cluster. Now process any longer
            # Un.
            for seq_Un in cluster.member_extras[: cluster_Nf_index]:
                # If the Nf has a complete feature profile (is a full-length tRNA), then the
                # overhanging 5' bases in the recovered Un can be trimmed as "extra" 5' bases.
                # Otherwise, it is possible the overhanging bases are part of an artifact joined to
                # the 5' end of a tRNA fragment, so conservatively ignore the Un.
                if not complete_feature_set_in_Nf:
                    break

                name_Un = seq_Un.name
                try:
                    dict_Un.pop(name_Un)
                except KeyError:
                    # The Un has already been recovered in another cluster, necessarily as a
                    # supersequence of the same Nf.
                    continue

                seq_Um = UniqueMappedSequence(seq_Un.string, name_Un, seq_Un.read_count, xtra_5prime_length=len(seq_Un.string) - length_Nf)
                dict_Um[name_Un] = seq_Um

                seq_Tm = TrimmedMappedSequence(seq_Um)
                seq_Nf.names_T.append(name_Un)
                seq_Nf.categories_T.append('Tm')
                seq_Tm.names_N.append(seq_Nf.name)
                seq_Nf.starts_T_in_N.append(0)
                seq_Nf.stops_T_in_N.append(length_Nf)
                dict_Tm[name_Un] = seq_Tm

            # Find all Un in the cluster ≤ Nf length.
            for seq_Un in cluster.member_extras[cluster_Nf_index + 1: ]:
                dict_Un_Nf[seq_Un.name].append(seq_Nf)

        for name_Un, seqs_Nf in dict_Un_Nf.items():
            seq_Un = dict_Un.pop(name_Un)

            seq_Um = UniqueMappedSequence(seq_Un.string, name_Un, seq_Un.read_count)
            dict_Um[name_Un] = seq_Um

            seq_Tm = TrimmedMappedSequence(seq_Um)
            length_Um = len(seq_Um.string)
            # The same Nf can be found in multiple clusters, so it can be represented multiple times
            # in `seqs_Nf`.
            for seq_Nf in set(seqs_Nf):
                seq_Nf.names_T.append(name_Un)
                seq_Nf.categories_T.append('Tm')
                seq_Tm.names_N.append(seq_Nf.name)
                length_Nf = len(seq_Nf.string)
                seq_Nf.starts_T_in_N.append(length_Nf - length_Um)
                seq_Nf.stops_T_in_N.append(length_Nf)
            dict_Tm[name_Un] = seq_Tm

        self.progress.end()


    def map_fragments(self):
        """Map unprofiled tRNA fragments to longer profiled tRNA sequences. Fragments only missing a
        3' terminus were already found with `threeprime_dereplicate_sequences_without_terminus` or
        by profiling if '' was an accepted 3' terminus.

        EXAMPLE:
        Nf:                   (GT)TCCGTGATAGTTTAATGGTCAGAATGGGCGCTTGTCGCGTGCCAGATCGGGGTTCAATTCCCCGTCGCGGAG
        Um1 (extra 5' bases) :  T TCCGTGATAGTTTAATGGTCAGAATGG
        Um2 (interior)       :           TAGTTTAATGGTCAGAATGGGCGCTTGTCGCGTGCCAGATCGGGG
        """
        start_time = time.time()

        self.progress.new("Mapping unprofiled reads to profiled tRNA")
        self.progress.update("...")

        # Un are mapped to Nf with extra 5' bases added when present in underlying U. Nf is searched
        # alone and with each of its different 5' extensions.
        targets = []
        dict_Tf = self.dict_Tf
        dict_Uf = self.dict_Uf
        dict_Us = self.dict_Us
        dict_Nf = self.dict_Nf
        for name_Nf, seq_Nf in dict_Nf.items():
            strings_5prime = {''}
            # The longest Tf (the first in the list) is by design the only one of the Tf forming Nf
            # that may have extra 5' bases.
            longest_Tf = dict_Tf[seq_Nf.names_T[0]]
            if longest_Tf.uniq_with_xtra_5prime_count > 0:
                for name_U in longest_Tf.names_U:
                    try:
                        seq_U = dict_Uf[name_U]
                    except KeyError:
                        seq_U = dict_Us[name_U]
                    if seq_U.xtra_5prime_length > 0:
                        strings_5prime.add(seq_U.string[: seq_U.xtra_5prime_length])
            for string_5prime in sorted(strings_5prime):
                targets.append((name_Nf, len(string_5prime), string_5prime + seq_Nf.string))

        # A target can only contain Un that start like one of its stretches of nts with the minimum
        # length of a fragment. Find these Un, and relate their first nts to their lengths.
        target_stretches = set()
        min_trna_frag_size = self.min_trna_frag_size
        for _, _, string_target in targets:
            for start in range(len(string_target) - min_trna_frag_size + 1):
                target_stretches.add(string_target[start: start + min_trna_frag_size])
        dict_Un = self.dict_Un
        dict_Un_from_string = {}
        dict_lengths_from_first_nts = defaultdict(set)
        for seq_Un in dict_Un.values():
            string_Un = seq_Un.string
            first_nts = string_Un[: min_trna_frag_size]
            if first_nts in target_stretches:
                dict_Un_from_string[string_Un] = seq_Un
                dict_lengths_from_first_nts[first_nts].add(len(string_Un))

        # Relate Un names to the names of the Nf containing them and their start positions in Nf,
        # which are negative if Un start in the extra 5' bases of Nf.
        dict_starts_in_Nf_from_Un_name = defaultdict(dict)
        for name_Nf, length_5prime, string_target in targets:
            for start in range(len(string_target) - min_trna_frag_size + 1):
                first_nts = string_target[start: start + min_trna_frag_size]
                for length_Un in dict_lengths_from_first_nts.get(first_nts, ()):
                    seq_Un = dict_Un_from_string.get(string_target[start: start + length_Un])
                    if seq_Un is None:
                        continue

                    start_Un_in_Nf = start - length_5prime
                    if start_Un_in_Nf + len(seq_Un.string) <= 0:
                        # Ignore Un that align entirely to extra 5' bases. Un mapping exclusively to
                        # the 5' extension that are long enough to fulfill the minimum length
                        # requirement may be mapping to an artifactual chimeric sequence.
                        continue

                    # Ensure that Un maps to Nf only once.
                    dict_starts_in_Nf_from_Un_name[seq_Un.name].setdefault(name_Nf, start_Un_in_Nf)

        # Each Un with a match yields a Um and Tm. Each Un can match more than one Nf.
        dict_Um = self.dict_Um
        dict_Tm = self.dict_Tm
        for name_Un, dict_starts_in_Nf in sorted(dict_starts_in_Nf_from_Un_name.items()):
            seq_Un = dict_Un.pop(name_Un)

            # Assume that 5' extensions are the same for Un regardless of Nf, using the most common
            # one, or the shortest of those that are equally common. This could be false when
            # 1. tRNA profiling erroneously identified the end of the acceptor stem
            # or 2. Un mapped to different places at the end of the acceptor stem in different
            # tRNAs.
            xtra_5prime_lengths = [max(0, -start_Un_in_Nf)
                                   for start_Un_in_Nf in dict_starts_in_Nf.values()]
            xtra_5prime_length = min(multimode(xtra_5prime_lengths))

            seq_Um = UniqueMappedSequence(seq_Un.string,
                                          name_Un,
                                          seq_Un.read_count,
                                          xtra_5prime_length=xtra_5prime_length)
            dict_Um[name_Un] = seq_Um
            seq_Tm = TrimmedMappedSequence(seq_Um)
            dict_Tm[name_Un] = seq_Tm

            for name_Nf, start_Un_in_Nf in dict_starts_in_Nf.items():
                seq_Nf = dict_Nf[name_Nf]
                seq_Nf.names_T.append(name_Un)
                seq_Nf.categories_T.append('Tm')
                seq_Nf.starts_T_in_N.append(max(0, start_Un_in_Nf))
                seq_Nf.stops_T_in_N.append(start_Un_in_Nf + len(seq_Un.string))
                seq_Tm.names_N.append(name_Nf)
        self.progress.end()

        with open(self.analysis_summary_path, 'a') as f:
            f.write(self.get_summary_line("Time elapsed mapping tRNA fragments (min)", time.time() - start_time, is_time_value=True))


    def report_mapping_statistics(self):
        """Report to terminal stats on fragment mapping immediately after these steps."""
        count_spec_Nf = 0
        count_nonspec_Nf = 0
        count_any_Nf = 0
        mean_spec_Tm_Nf = 0
        mean_nonspec_Tm_Nf = 0
        spec_reads_Nf = 0
        nonspec_reads_Nf = 0
        absent_3prime_terminus_seqs_Tm = 0
        absent_3prime_terminus_reads_Tm = 0
        for seq_Nf in self.dict_Nf.values():
            if seq_Nf.spec_map_seq_count:
                count_spec_Nf += 1
                mean_spec_Tm_Nf += seq_Nf.spec_map_seq_count
                spec_reads_Nf += seq_Nf.spec_map_read_count
                if not PROFILE_ABSENT_3PRIME_TERMINUS:
                    absent_3prime_terminus_seqs_Tm += seq_Nf.absent_3prime_terminus_seq_count
                    absent_3prime_terminus_reads_Tm += seq_Nf.absent_3prime_terminus_read_count
            if seq_Nf.nonspec_map_seq_count:
                count_nonspec_Nf += 1
                mean_nonspec_Tm_Nf += seq_Nf.nonspec_map_seq_count
                nonspec_reads_Nf += seq_Nf.nonspec_map_read_count
            if seq_Nf.spec_map_seq_count or seq_Nf.nonspec_map_seq_count:
                count_any_Nf += 1
        count_Nf = len(self.dict_Nf)
        div_zero_as_nan = lambda x, y: x / y if y != 0 else np.nan
        mean_spec_Tm_Nf = div_zero_as_nan(mean_spec_Tm_Nf, count_Nf)
        mean_nonspec_Tm_Nf = div_zero_as_nan(mean_nonspec_Tm_Nf, count_Nf)
        spec_reads_Nf = div_zero_as_nan(spec_reads_Nf, count_Nf)
        nonspec_reads_Nf = div_zero_as_nan(nonspec_reads_Nf, count_Nf)

        count_spec_Tm = 0
        reads_spec_Tm = 0
        spec_short_5prime_seq_Tm = 0
        spec_long_5prime_seq_Tm = 0
        spec_short_5prime_read_Tm = 0
        spec_long_5prime_read_Tm = 0
        spec_short_5prime_Nf_names = []
        spec_long_5prime_Nf_names = []
        nonspec_short_5prime_Nf_names = []
        nonspec_long_5prime_Nf_names = []
        for seq_Tm in self.dict_Tm.values():
            if len(seq_Tm.names_N) == 1:
                count_spec_Tm += 1
                reads_spec_Tm += seq_Tm.read_count
                if seq_Tm.read_with_xtra_5prime_count:
                    if seq_Tm.long_5prime_extension_dict:
                        spec_long_5prime_seq_Tm += 1
                        spec_long_5prime_read_Tm += seq_Tm.read_count
                        spec_long_5prime_Nf_names.append(seq_Tm.names_N[0])
                    else:
                        spec_short_5prime_seq_Tm += 1
                        spec_short_5prime_read_Tm += seq_Tm.read_count
                        spec_short_5prime_Nf_names.append(seq_Tm.names_N[0])
            else:
                if seq_Tm.read_with_xtra_5prime_count:
                    if seq_Tm.long_5prime_extension_dict:
                        nonspec_long_5prime_Nf_names.extend(seq_Tm.names_N)
                    else:
                        nonspec_short_5prime_Nf_names.extend(seq_Tm.names_N)
        spec_short_5prime_Nf = len(set(spec_short_5prime_Nf_names))
        spec_long_5prime_Nf = len(set(spec_long_5prime_Nf_names))
        nonspec_short_5prime_Nf = len(set(nonspec_short_5prime_Nf_names))
        nonspec_long_5prime_Nf = len(set(nonspec_long_5prime_Nf_names))

        warning = self.run.warning
        info_single = self.run.info_single
        info = self.run.info

        warning(None, "FRAGMENT MAPPING RESULTS", lc='green', nl_before=1 if self.write_checkpoints else 0)
        info_single("subject to change -- see summary output file for final results")

        warning(None, "Normalized seqs with tRNA profile", lc='cyan')
        info("With specific mapping", count_spec_Nf)
        info("With nonspecific mapping", count_nonspec_Nf)
        info("With any mapping", count_any_Nf)
        info("Mean specific mapped seqs per seq", round(mean_spec_Tm_Nf, 2))
        info("Mean nonspecific mapped seqs per seq", round(mean_nonspec_Tm_Nf, 2))
        info("Mean specific mapped reads per seq", round(spec_reads_Nf, 2))
        info("Mean nonspecific mapped reads per seq", round(nonspec_reads_Nf, 2))
        info(f"With specific mapping to 1-{MIN_LENGTH_LONG_5PRIME_EXTENSION - 1} extra 5' nts", spec_short_5prime_Nf)
        info(f"With specific mapping to ≥{MIN_LENGTH_LONG_5PRIME_EXTENSION} extra 5' nts", spec_long_5prime_Nf)
        info(f"With nonspecific mapping to 1-{MIN_LENGTH_LONG_5PRIME_EXTENSION - 1} extra 5' nts", nonspec_short_5prime_Nf)
        info(f"With nonspecific mapping to ≥{MIN_LENGTH_LONG_5PRIME_EXTENSION} extra 5' nts", nonspec_long_5prime_Nf)

        warning(None, "Mapped seq counts", lc='cyan')
        info("Specific seqs", count_spec_Tm)
        info("Specific reads", reads_spec_Tm)
        info(f"Specific seqs with 1-{MIN_LENGTH_LONG_5PRIME_EXTENSION - 1} extra 5' nts", spec_short_5prime_seq_Tm)
        info(f"Specific seqs with ≥{MIN_LENGTH_LONG_5PRIME_EXTENSION} extra 5' nts", spec_long_5prime_seq_Tm)
        info(f"Specific reads with 1-{MIN_LENGTH_LONG_5PRIME_EXTENSION - 1} extra 5' nts", spec_short_5prime_read_Tm)
        info(f"Specific reads with ≥{MIN_LENGTH_LONG_5PRIME_EXTENSION} extra 5' nts", spec_long_5prime_read_Tm)
        if not PROFILE_ABSENT_3PRIME_TERMINUS:
            info("Seqs only missing a 3' terminus", absent_3prime_terminus_seqs_Tm)
            info("Reads only missing a 3' terminus", absent_3prime_terminus_reads_Tm)
            info_single("Consider including an absent 3' terminus (by using '_') "
                        "in the `anvi-trnaseq` parameterization of allowed 3' termini "
                        "if the number of mapped seqs identical to a normalized seq but missing a 3' terminus seems high.",
                        mc='red')


    def report_initialized_normalized_sequence_coverage_statistics(self):
        """Report to terminal stats on N coverages immediately after N initialization."""
        spec_read_Nf = 0
        mean_spec_cov_Nf = 0
        mean_nonspec_cov_Nf = 0
        total_length_Nf = 0
        max_spec_cov_Nf = 0
        max_nonspec_cov_Nf = 0
        max_total_cov_Nf = 0
        for seq_Nf in self.dict_Nf.values():
            spec_read_Nf += seq_Nf.spec_read_count
            length_Nf = len(seq_Nf.string)
            mean_spec_cov = seq_Nf.mean_spec_cov
            mean_nonspec_cov = seq_Nf.mean_nonspec_cov
            mean_spec_cov_Nf += mean_spec_cov * length_Nf
            mean_nonspec_cov_Nf += mean_nonspec_cov * length_Nf
            total_length_Nf += length_Nf
            if mean_spec_cov > max_spec_cov_Nf:
                max_spec_cov_Nf = mean_spec_cov
            if mean_nonspec_cov > max_nonspec_cov_Nf:
                max_nonspec_cov_Nf = mean_nonspec_cov
            if mean_spec_cov + mean_nonspec_cov > max_total_cov_Nf:
                max_total_cov_Nf = mean_spec_cov + mean_nonspec_cov
        div_zero_as_nan = lambda x, y: x / y if y != 0 else np.nan
        mean_spec_cov_Nf = div_zero_as_nan(mean_spec_cov_Nf, total_length_Nf)
        mean_nonspec_cov_Nf = div_zero_as_nan(mean_nonspec_cov_Nf, total_length_Nf)

        spec_read_Nc = 0
        mean_spec_cov_Nc = 0
        mean_nonspec_cov_Nc = 0
        total_length_Nc = 0
        max_spec_cov_Nc = 0
        max_nonspec_cov_Nc = 0
        max_total_cov_Nc = 0
        for seq_Nc in self.dict_Nc.values():
            spec_read_Nc += seq_Nc.spec_read_count
            length_Nc = len(seq_Nc.string)
            mean_spec_cov = seq_Nc.mean_spec_cov
            mean_nonspec_cov = seq_Nc.mean_nonspec_cov
            mean_spec_cov_Nc += mean_spec_cov * length_Nc
            mean_nonspec_cov_Nc += mean_nonspec_cov * length_Nc
            total_length_Nc += length_Nc
            if mean_spec_cov > max_spec_cov_Nc:
                max_spec_cov_Nc = mean_spec_cov
            if mean_nonspec_cov > max_nonspec_cov_Nc:
                max_nonspec_cov_Nc = mean_nonspec_cov
            if mean_spec_cov + mean_nonspec_cov > max_total_cov_Nc:
                max_total_cov_Nc = mean_spec_cov + mean_nonspec_cov
        mean_spec_cov_Nc = div_zero_as_nan(mean_spec_cov_Nc, total_length_Nc)
        mean_nonspec_cov_Nc = div_zero_as_nan(mean_nonspec_cov_Nc, total_length_Nc)

        warning = self.run.warning
        info_single = self.run.info_single
        info = self.run.info

        warning(None, "NORMALIZATION RESULTS", lc='green', nl_before=1)
        info_single("subject to change -- see summary output file for final results")

        warning(None, "Normalized seqs with tRNA profile", lc='cyan')
        info("Specific reads", spec_read_Nf)
        info("Mean specific coverage", round(mean_spec_cov_Nf, 2))
        info("Mean nonspecific coverage", round(mean_nonspec_cov_Nf, 2))
        info("Max specific coverage", round(max_spec_cov_Nf, 2))
        info("Max nonspecific coverage", round(max_nonspec_cov_Nf, 2))
        info("Max total coverage", round(max_total_cov_Nf, 2))

        warning(None, "Normalized seqs with truncated tRNA profile", lc='cyan')
        info("Specific reads", spec_read_Nc)
        info("Mean specific coverage", round(mean_spec_cov_Nc, 2))
        info("Mean nonspecific coverage", round(mean_nonspec_cov_Nc, 2))
        info("Max specific coverage", round(max_spec_cov_Nc, 2))
        info("Max nonspecific coverage", round(max_nonspec_cov_Nc, 2))
        info("Max total coverage", round(max_total_cov_Nc, 2), nl_after=2)


    def find_substitutions(self):
        """Find sites of potential modification-induced substitutions.

        An Nf to which others align seeds a cluster of similar Nf, unless it is already in an M. The
        seed and the Nf that only differ from it by potential substitutions make an M. An Nf can be
        in several clusters but only one M, so M are made in the rank order of their seeds, and an
        Nf stays in the first M that it joins."""
        start_time = time.time()

        # Clusters agglomerate Nf that differ from at least one other Nf in the cluster by no more
        # than 3 nts in 100 (by default) in a gapless end-to-end alignment with no clipping.
        dict_Nf = self.dict_Nf
        strings_Nf = [seq_Nf.string for seq_Nf in dict_Nf.values()]
        agglomerator = Agglomerator(list(dict_Nf), strings_Nf)
        agglomerator.align(max_mismatch_freq=self.agglom_max_mismatch_freq)
        aligned_query_dict = agglomerator.aligned_query_dict

        pid = "Decomposing clusters"
        self.progress.new(pid)
        self.progress.update("...")

        def get_rank(seq_Nf):
            # Favor, in order:
            # 1. Nf with a complete set of tRNA features,
            # 2. longer Nf, not counting the 5'-G of tRNA-His, as other tRNAs with an extra 5' G and
            #    a misread anticodon can be profiled as tRNA-His,
            # 3. Nf with more specific reads,
            # 4. Nf with more alignments in the all-against-all search,
            # 5. alphanumeric order of the Nf name.
            return (-seq_Nf.has_complete_feature_set,
                    -(len(seq_Nf.string) - seq_Nf.has_His_G),
                    -seq_Nf.spec_read_count,
                    -len(aligned_query_dict[seq_Nf.name]),
                    seq_Nf.name)

        seqs_seed_Nf = sorted([dict_Nf[name] for name in aligned_query_dict], key=get_rank)

        dict_M = self.dict_M
        decomposition_progress_interval = 1000
        total_seed_count = len(seqs_seed_Nf)
        pp_total_seed_count = pp(total_seed_count)
        for num_processed_seeds, seq_seed_Nf in enumerate(seqs_seed_Nf):
            if num_processed_seeds % decomposition_progress_interval == 0:
                pp_progress_interval_end = pp(min(num_processed_seeds + decomposition_progress_interval, total_seed_count))
                self.progress.update_pid(pid)
                self.progress.update(f"{pp(num_processed_seeds + 1)}-{pp_progress_interval_end}/{pp_total_seed_count}")

            if seq_seed_Nf.names_M:
                continue

            names_other_Nf = agglomerator.get_cluster(seq_seed_Nf.name) - {seq_seed_Nf.name}
            seqs_other_Nf = [dict_Nf[name] for name in names_other_Nf]
            seqs_other_Nf.sort(key=lambda seq_Nf: (-len(seq_Nf.string), -seq_Nf.has_complete_feature_set, seq_Nf.name))
            seqs_Nb, sub_positions = self.decompose_substitution_cluster([seq_seed_Nf] + seqs_other_Nf)

            # Nf already in an M are only removed now, as they help to show which positions
            # distinguish tRNAs. Without them, the rest of a cluster can make an M that mixes tRNAs.
            seqs_free_Nb = [seq_Nb for seq_Nb in seqs_Nb if not seq_Nb.names_M]
            if sub_positions and len(seqs_free_Nb) < len(seqs_Nb):
                seqs_Nb, sub_positions = self.decompose_substitution_cluster(seqs_free_Nb)

            if sub_positions:
                seq_M = ModifiedSequence(seqs_Nb, sub_positions)
                dict_M[seq_M.name] = seq_M

        with open(self.analysis_summary_path, 'a') as f:
            f.write(self.get_summary_line("Time elapsed finding modification-induced substitutions (min)", time.time() - start_time, is_time_value=True))

        self.progress.end()


    def decompose_substitution_cluster(self, seqs_Nf):
        """Find the Nf in a cluster that differ from the first by potential substitutions alone.

        Positions with 3-4 different nts are potential modification-induced substitutions. Positions
        with 2 nts are treated as SNVs that distinguish tRNAs, so only the Nf with the same nt as
        the first are kept. Shorter Nf that do not reach such a position are dropped too, as they
        can come from either tRNA. The Nf that are dropped can be found from other seeds.

        Parameters
        ==========
        seqs_Nf : list
            Nf aligned at the 3' end, none longer than the first

        Returns
        =======
        tuple
            The list of Nf that are kept, and a tuple of the potential substitution positions in the
            first Nf. Without positions, the Nf do not make an M.
        """
        length_M = len(seqs_Nf[0].string)
        # Spaces fill the positions that shorter Nf do not reach.
        aligned_strings = [seq_Nf.string.rjust(length_M) for seq_Nf in seqs_Nf]
        nt_array = np.frombuffer(''.join(aligned_strings).encode(), dtype=np.uint8).reshape(-1, length_M)
        seq_indices = np.arange(len(seqs_Nf))

        def count_uniq_nts(positions):
            aligned_nts = nt_array[np.ix_(seq_indices, positions)]
            return sum((aligned_nts == ord(nt)).any(axis=0).astype(int) for nt in UNAMBIG_NTS)

        uniq_nt_counts = count_uniq_nts(np.arange(length_M))
        positions_2_nts = (uniq_nt_counts == 2).nonzero()[0]
        positions_3_4_nts = (uniq_nt_counts > 2).nonzero()[0]

        # Nf dropped at one position can leave fewer nts at others, so positions that began with 3-4
        # nts can come to have 2.
        for positions in (positions_2_nts, positions_3_4_nts):
            uniq_nt_counts = count_uniq_nts(positions)
            while (uniq_nt_counts == 2).any():
                pos = positions[uniq_nt_counts == 2][0]
                seq_indices = seq_indices[nt_array[seq_indices, pos] == nt_array[0, pos]]
                uniq_nt_counts = count_uniq_nts(positions)

        sub_positions = tuple(positions_3_4_nts[uniq_nt_counts > 2])
        return [seqs_Nf[seq_index] for seq_index in seq_indices], sub_positions


    def report_sub_stats(self):
        """Report to terminal stats on potential modification-induced substitutions."""
        count_M = len(self.dict_M)
        dict_Nf = self.dict_Nf
        total_sub_count = 0
        total_length_M = 0
        for seq_M in self.dict_M.values():
            length_M = len(dict_Nf[seq_M.name].string)
            total_sub_count += len(seq_M.sub_positions)
            total_length_M += length_M
        div_zero_as_nan = lambda x, y: x / y if y != 0 else np.nan
        mean_sub_per_seq = div_zero_as_nan(total_sub_count, count_M)
        mean_sub_per_nt = div_zero_as_nan(total_sub_count, total_length_M)

        warning = self.run.warning
        info = self.run.info

        warning(None, "SUBSTITUTION SEARCH RESULTS", lc='green', nl_before=1)
        info("Modified seqs", count_M)
        info("Mean (*potential*) subs per modified seq", round(mean_sub_per_seq, 1))
        info("Mean subs per nt in modified seq", round(mean_sub_per_nt, 3), nl_after=2)


    def find_indels(self):
        """Find mod-induced indels among Nq normalized seqs not known to be modified, notated *Nq*.
        These seqs form *Ni* objects, which are incorporated into corresponding mod seq objects,
        notated *M*.

        Nq are aligned to N with potential mod-induced subs comprising M, notated *Nb*. Alignments
        are conducted with Nq as queries and Nb as targets and vice versa, with Nb as queries and Nq
        as targets. Query seqs must be found fully in the target seq. M may be shorter than Nq due
        to unknown, untrimmed 5' and 3' nts in Nq.

        Two pools of Nq are searched for indels:
        1. normalized seqs with a full feature profile and not assigned to M, notated *Nqf*, and
        2. normalized "non-tRNA" seqs with truncated tRNA profiles, notated *Nc*.
        Then M are compared with each other. An M that is an indel variant of the tRNA of another M
        joins it, and its Nb and Nq are treated as Nq of the other M.

        Why these two pools?
        1. Why are Nqf considered at all, when they have been successfully profiled, and therefore,
           presumably, do not have indels interrupting the profile? Indels can be erroneously
           accommodated by flexibility in feature lengths. For example, an indel associated with a
           mod in the D loop can cause the variable-length α or β sections of the D loop to be
           assigned one fewer or one more nt than is correct in order to optimize the profile.
        2. Why not all "non-tRNAs," why just those with a truncated feature profile (Nc)? Indels can
           cause truncation of the profile. "Non-tRNAs" without even a truncated profile (seqs that
           were not profiled past the min length threshold of the T arm) also have fewer
           opportunities for mod-induced mutations.

        Nq seqs rather than constituent T or U are searched for the sake of speed and simplicity.
        Ideally, Ni would be further processed, finding which of their constituent T and U actually
        contain the indels. However, *nonspecific* T and U in Nq are, by definition, in other Nq,
        theoretically permitting the ambiguity that a T would be marked as having an indel in one
        but not another Nq. This would not necessarily be an error, as identical underlying reads
        could theoretically originate from different cDNA seqs, with some containing an indel, and
        others, representing a different tRNA, not containing it."""
        pid = "Finding seqs with mod-induced indels"
        self.progress.new(pid)

        align = partial(align_with_indels,
                        max_indel_freq=self.max_indel_freq,
                        left_buffer=self.left_indel_buffer,
                        right_buffer=self.right_indel_buffer)
        # Nq may have as many untrimmed 3' nts as the longest 3' terminus allowed in profiling. With
        # more, Nb could align to the 5' part of a chimeric Nc, which is not counted as tRNA
        # elsewhere.
        max_overhang = self.max_length_3prime_terminus
        results_dict = {}

        # Search Nqf against Nb.
        self.progress.update("Searching for norm tRNA seqs within mod tRNA seqs")
        strings_Nb = self.get_strings_Nb()
        strings_Nqf = self.get_strings_Nqf()
        match_df = align(strings_Nqf, strings_Nb)
        self.organize_alignment_table(match_df, False)
        # The following method updates `results_dict`.
        count_Nqf_with_indels = self.process_Nq_with_indels(match_df, self.dict_Nf, results_dict, False)
        self.progress.end()
        self.run.info_single("Completed indel search Stage 1/5: norm tRNA seqs within mod tRNA seqs", nl_before=2 if self.write_checkpoints else 0)


        # Search Nb against Nqf, excluding those in which indels were found.
        self.progress.new(pid)
        self.progress.update("Searching for mod tRNA seqs within norm tRNA seqs")
        strings_Nqf = self.get_strings_Nqf()
        match_df = align(strings_Nb, strings_Nqf, max_overhang=max_overhang)
        self.organize_alignment_table(match_df, True)
        count_Nqf_with_indels += self.process_Nq_with_indels(match_df, self.dict_Nf, results_dict, True)
        self.progress.end()
        self.run.info_single("Completed indel search Stage 2/5: mod tRNA seqs within norm tRNA seqs")


        # Search Nc against Nb.
        self.progress.new(pid)
        self.progress.update("Searching for trunc tRNA seqs within mod tRNA seqs")
        strings_Nc = self.get_strings_Nc()
        match_df = align(strings_Nc, strings_Nb)
        self.organize_alignment_table(match_df, False)
        count_Nc_with_indels = self.process_Nq_with_indels(match_df, self.dict_Nc, results_dict, False)
        self.progress.end()
        self.run.info_single("Completed indel search Stage 3/5: trunc tRNA seqs within mod tRNA seqs")


        # Search Nb against Nc, excluding those in which indels were found.
        self.progress.new(pid)
        self.progress.update("Searching for mod tRNA seqs within trunc tRNA seqs")
        strings_Nc = self.get_strings_Nc()
        match_df = align(strings_Nb, strings_Nc, max_overhang=max_overhang)
        self.organize_alignment_table(match_df, True)
        count_Nc_with_indels += self.process_Nq_with_indels(match_df, self.dict_Nc, results_dict, True)
        self.progress.end()
        self.run.info_single("Completed indel search Stage 4/5: mod tRNA seqs within trunc tRNA seqs")


        # Search Nb against each other to find M that are indel variants of others. Nb that move to
        # another M are counted with Nqf, as both are Nf.
        self.progress.new(pid)
        self.progress.update("Searching for mod tRNA seqs that are variants of others")
        count_M = len(self.dict_M)
        count_Nqf_with_indels += self.join_indel_variant_M(align, max_overhang, results_dict)
        count_joined_M = count_M - len(self.dict_M)
        self.progress.end()
        self.run.info_single(f"Completed indel search Stage 5/5: mod tRNA seqs joined with others ({count_joined_M})")


        # Consolidate Nq differing by 5' and 3' extensions into a new Ni object.
        self.progress.new(pid)
        self.progress.update("Finalizing norm seqs added in indel search")
        self.add_Ni_to_M(results_dict)
        self.progress.end()

        trnaseq_db = dbops.TRNASeqDatabase(self.trnaseq_db_path, quiet=True)
        set_meta_value = trnaseq_db.db.set_meta_value
        set_meta_value('count_Nqf_with_indels', count_Nqf_with_indels)
        set_meta_value('count_Nc_with_indels', count_Nc_with_indels)
        trnaseq_db.disconnect()


    def get_strings_Nb(self):
        """This helper method for `find_indels` gets the strings of Nb constituting M. Keys are
        tuples of the names of M and Nb and the start position of Nb in M."""
        strings_Nb = {}
        for name_M, seq_M in self.dict_M.items():
            for name_Nb in seq_M.names_Nb:
                string_Nb = self.dict_Nf[name_Nb].string
                strings_Nb[name_M, name_Nb, seq_M.length - len(string_Nb)] = string_Nb
        return strings_Nb


    def get_strings_Nqf(self):
        """This helper method for `find_indels` gets the strings of Nqf, keyed by name."""
        return {name_Nf: seq_Nf.string
                for name_Nf, seq_Nf in self.dict_Nf.items() if not seq_Nf.names_M}


    def get_strings_Nc(self):
        """This helper method for `find_indels` gets the strings of Nc, keyed by name."""
        return {name_Nc: seq_Nc.string for name_Nc, seq_Nc in self.dict_Nc.items()}


    def organize_alignment_table(self, match_df, queries_are_Nb):
        """This helper method for `find_indels` organizes a table of alignment data for further
        analysis."""
        if queries_are_Nb:
            col_name_Nb = 'query_name'
            col_name_N = 'target_name'
        else:
            col_name_Nb = 'target_name'
            col_name_N = 'query_name'

        # Nb are identified by tuples from `get_strings_Nb`.
        for index, col_name in enumerate(['M_name', 'Nb_name', 'Nb_start_in_M']):
            match_df[col_name] = [identifier[index] for identifier in match_df[col_name_Nb]]
        match_df.drop(col_name_Nb, axis=1, inplace=True)
        match_df.rename({col_name_N: 'Nq_name'}, axis=1, inplace=True)

        if queries_are_Nb:
            match_df.rename({'query_start_in_target': 'Nb_start_in_Nq',
                             'del_lengths': 'insert_lengths',
                             'target_align_del_starts': 'Nq_align_insert_starts',
                             'query_align_del_starts': 'Nb_align_insert_starts',
                             'insert_lengths': 'del_lengths',
                             'target_align_insert_starts': 'Nq_align_del_starts',
                             'query_align_insert_starts': 'Nb_align_del_starts'}, axis=1, inplace=True)
        else:
            match_df.rename({'query_start_in_target': 'Nq_start_in_Nb',
                             'query_align_insert_starts': 'Nq_align_insert_starts',
                             'target_align_insert_starts': 'Nb_align_insert_starts',
                             'query_align_del_starts': 'Nq_align_del_starts',
                             'target_align_del_starts': 'Nb_align_del_starts'}, axis=1, inplace=True)


    def process_Nq_with_indels(self, match_df, dict_N, results_dict, queries_are_Nb):
        """This helper method for `find_indels` finds indels in Nq from alignments. This method is
        generalized to handle Nq (Nqf, Nc, or Nb of a variant M) as queries and Nb as targets (Nq
        length ≤ Nb length in alignments) and vice versa (Nb as queries, Nq as targets, Nb length ≤
        Nq length in alignments).

        A mod-induced insertion in Nq is a gap in Nb (or M), whereas a del in Nq corresponds to nts
        in Nb (or M). The position of an insertion in Nq or a del in M is marked as the first nt of
        the insertion or del. The position of an insertion in M or a del in Nq is marked by the
        position of the adjacent 5' nt."""
        count_of_Nq_with_indels = 0
        dict_M = self.dict_M
        match_df = self.rank_indel_alignments(match_df, dict_N, queries_are_Nb)
        for name_Nq, match_df_Nq in match_df.groupby('Nq_name'):
            best_match = match_df_Nq.iloc[0]
            name_M = best_match['M_name']
            start_Nq_in_M = best_match['Nq_start_in_M']
            stop_Nq_in_M = best_match['Nq_stop_in_M']
            # Ni lacks the nts of Nq 5' of the most 5' alignment that places Nq the same way in M.
            match_df_Nq = match_df_Nq[(match_df_Nq['M_name'] == name_M)
                                      & (match_df_Nq['Nq_start_in_M'] == start_Nq_in_M)
                                      & (match_df_Nq['Nq_stop_in_M'] == stop_Nq_in_M)]
            xtra_5prime_Nq = match_df_Nq['Nb_start_in_Nq'].min() if queries_are_Nb else 0
            # Alignments with the same Nb can be equally good but have indels at other positions.
            match_df_Nq = match_df_Nq[(match_df_Nq['Nb_name'] == best_match['Nb_name'])
                                      & (match_df_Nq['unmatched_nt_count'] == best_match['unmatched_nt_count'])]

            # Nq joins M. The locations of its indels, if it has any, are to be determined.
            seq_Nq = dict_N.pop(name_Nq)
            count_of_Nq_with_indels += 1

            indel_configs = set()
            if queries_are_Nb:
                align_starts_in_Nq = match_df_Nq['Nb_start_in_Nq']
                align_starts_in_Nb = [0] * len(match_df_Nq)
            else:
                align_starts_in_Nq = [0] * len(match_df_Nq)
                align_starts_in_Nb = match_df_Nq['Nq_start_in_Nb']
            for (align_start_in_Nq,
                 align_start_in_Nb,
                 start_Nb_in_M,
                 align_insert_starts_Nq,
                 align_insert_starts_Nb,
                 insert_lengths,
                 align_del_starts_Nq,
                 align_del_starts_Nb,
                 del_lengths) in zip(align_starts_in_Nq,
                                     align_starts_in_Nb,
                                     match_df_Nq['Nb_start_in_M'],
                                     match_df_Nq['Nq_align_insert_starts'],
                                     match_df_Nq['Nb_align_insert_starts'],
                                     match_df_Nq['insert_lengths'],
                                     match_df_Nq['Nq_align_del_starts'],
                                     match_df_Nq['Nb_align_del_starts'],
                                     match_df_Nq['del_lengths']):
                align_start_in_M = align_start_in_Nb + start_Nb_in_M
                insert_starts_Nq = tuple(start + align_start_in_Nq
                                         for start in align_insert_starts_Nq)
                insert_starts_M = tuple(start + align_start_in_M
                                        for start in align_insert_starts_Nb)
                del_starts_Nq = tuple(start + align_start_in_Nq for start in align_del_starts_Nq)
                del_starts_M = tuple(start + align_start_in_M for start in align_del_starts_Nb)
                indel_configs.add((insert_starts_Nq,
                                   insert_starts_M,
                                   insert_lengths,
                                   del_starts_Nq,
                                   del_starts_M,
                                   del_lengths))

            if len(indel_configs) > 1:
                # Determine the configuration of indels in Nq from the different possibilities
                # suggested by the alignments.
                indel_config = self.select_indel_config(indel_configs, dict_M[name_M].sub_positions)
            else:
                # Only one configuration of indels in N was found.
                indel_config = indel_configs.pop()

            self.record_Nq_in_M(
                results_dict, name_M, seq_Nq, start_Nq_in_M, stop_Nq_in_M, xtra_5prime_Nq, indel_config)

        return count_of_Nq_with_indels


    def record_Nq_in_M(self, results_dict, name_M, seq_Nq, start_Nq_in_M, stop_Nq_in_M, xtra_5prime_Nq, indel_config):
        """This helper method for `find_indels` records where Nq and its indels are in M."""
        if name_M not in results_dict:
            results_dict[name_M] = defaultdict(list)
            results_dict[name_M]['M_seq'] = self.dict_M[name_M]
        results_M_dict = results_dict[name_M]
        results_M_dict['Nq_seqs'].append(seq_Nq)
        results_M_dict['Nq_starts_in_M'].append(start_Nq_in_M)
        results_M_dict['Nq_stops_in_M'].append(stop_Nq_in_M)
        results_M_dict['Nq_xtra_5primes'].append(xtra_5prime_Nq)
        results_M_dict['Nq_insert_starts'].append(indel_config[0])
        results_M_dict['M_insert_starts'].append(indel_config[1])
        results_M_dict['insert_lengths'].append(indel_config[2])
        results_M_dict['Nq_del_starts'].append(indel_config[3])
        results_M_dict['M_del_starts'].append(indel_config[4])
        results_M_dict['del_lengths'].append(indel_config[5])


    def rank_indel_alignments(self, match_df, dict_N, queries_are_Nb):
        """This helper method for `process_Nq_with_indels` and `join_indel_variant_M` removes
        alignments that do not show Nq to be a variant of M with indels, and sorts the others to put
        the best one of each Nq first.

        Nq can align with multiple M, as variants of a tRNA with indels can form M of their own. It
        can align with multiple Nb of M, which can require different indels and so place Nq
        differently in M. The best alignment is chosen by the following criteria, in order.
        1. M has a complete feature profile.
        2. M has more reads, making it a more likely source of Nq.
        3. The alignment leaves fewer nts of Nq and M unmatched.
        4. Nb has more reads. A rare Nb can place an indel away from its true position, which shifts
           the nts between the two and adds false subs to M."""
        dict_Nf = self.dict_Nf
        dict_M = self.dict_M

        insert_nt_counts = match_df['insert_lengths'].map(sum)
        del_nt_counts = match_df['del_lengths'].map(sum)
        if queries_are_Nb:
            # Nq may start before M.
            starts_Nq_in_M = match_df['Nb_start_in_M'] - match_df['Nb_start_in_Nq']
            # Nq and M can both have nts 5' of Nb, which do not match.
            unmatched_5prime_nt_counts = np.minimum(match_df['Nb_start_in_M'], match_df['Nb_start_in_Nq'])
        else:
            # Nq is found fully in Nb.
            starts_Nq_in_M = match_df['Nq_start_in_Nb'] + match_df['Nb_start_in_M']
            unmatched_5prime_nt_counts = 0
        lengths_Nq = match_df['Nq_name'].map(lambda name_Nq: len(dict_N[name_Nq].string))
        stops_Nq_in_M = starts_Nq_in_M + lengths_Nq - insert_nt_counts + del_nt_counts
        match_df['Nq_start_in_M'] = starts_Nq_in_M
        match_df['Nq_stop_in_M'] = stops_Nq_in_M
        match_df['unmatched_nt_count'] = match_df['diff_count'] + unmatched_5prime_nt_counts
        match_df['Nb_read_count'] = [dict_Nf[name_Nb].spec_read_count for name_Nb in match_df['Nb_name']]

        dict_M_is_complete = {}
        dict_M_read_count = {}
        for name_M in match_df['M_name'].unique():
            dict_M_is_complete[name_M] = bool(dict_Nf[name_M].has_complete_feature_set)
            dict_M_read_count[name_M] = sum([dict_Nf[name_Nb].spec_read_count for name_Nb in dict_M[name_M].names_Nb])
        match_df['M_is_complete'] = match_df['M_name'].map(dict_M_is_complete)
        match_df['M_read_count'] = match_df['M_name'].map(dict_M_read_count)
        if queries_are_Nb and dict_N is dict_Nf:
            # Do not trim Nf that hold more of a tRNA than M or Nb: those that start before an
            # incomplete M, and complete ones that start before Nb in M. Other Nf can have extra 5'
            # nts before Nb.
            are_Nq_complete = match_df['Nq_name'].map(
                lambda name_Nq: bool(dict_Nf[name_Nq].has_complete_feature_set))
            are_variants = (starts_Nq_in_M >= 0) | match_df['M_is_complete']
            are_variants &= (unmatched_5prime_nt_counts == 0) | ~are_Nq_complete
            match_df = match_df[are_variants]

        # The names and the last criteria break ties, so the choice does not depend on the order of
        # alignments.
        sort_criteria = [('M_is_complete', False),
                         ('M_read_count', False),
                         ('M_name', True),
                         ('unmatched_nt_count', True),
                         ('Nb_read_count', False),
                         ('Nb_name', True),
                         ('Nq_start_in_M', True),
                         ('Nq_stop_in_M', True)]
        col_names, are_ascending = zip(*sort_criteria)
        return match_df.sort_values(list(col_names), ascending=list(are_ascending))


    def select_indel_config(self, indel_configs, sub_positions):
        """This helper method for `process_Nq_with_indels` is called when multiple possible indel
        configurations are found for a given N aligned with M. The configuration that best fits the
        substitution configuration of M is selected. Fit is determined by the distance of indels to
        the closest substitution sites and the positions of indels relative to those substitutions
        -- when choosing between two indel candidates the same distance from a substitution, choose
        the more 5' indel. Configurations that still tie are decided in favor of the most 5'."""
        # Sorting puts the configuration with the most 5' indels first, so that it wins ties.
        indel_configs = sorted(indel_configs)
        sum_sub_distances = []
        counts_5prime_indels = []
        for _, M_insert_starts, _, _, M_del_starts, del_lengths in indel_configs:
            # Count the number of indels that occur to the 5' rather than 3' side of the closest sub.
            count_5prime_indels = 0
            # Analyze insertions.
            sum_sub_dist = 0
            for insert_start_pos in M_insert_starts:
                insert_midpoint_pos = insert_start_pos + 0.5
                sub_index = bisect_left(sub_positions, insert_midpoint_pos)
                if sub_index == 0:
                    sum_sub_dist += sub_positions[sub_index] - insert_midpoint_pos
                    count_5prime_indels += 1
                elif sub_index == len(sub_positions):
                    sum_sub_dist += insert_midpoint_pos - sub_positions[sub_index - 1]
                else:
                    sub_pos_5prime = sub_positions[sub_index - 1]
                    sub_pos_3prime = sub_positions[sub_index]
                    sub_dist_5prime = insert_midpoint_pos - sub_pos_5prime
                    sub_dist_3prime = sub_pos_3prime - insert_midpoint_pos
                    if sub_dist_5prime >= sub_dist_3prime:
                        sum_sub_dist += sub_dist_3prime
                        count_5prime_indels += 1
                    else:
                        sum_sub_dist += sub_dist_5prime

            # Analyze deletions.
            for del_start_pos, del_length in zip(M_del_starts, del_lengths):
                del_midpoint_pos = del_start_pos + (del_length - 1) / 2
                sub_index = bisect_left(sub_positions, del_midpoint_pos)
                if sub_index == 0:
                    sum_sub_dist += sub_positions[sub_index] - del_midpoint_pos
                    count_5prime_indels += 1
                elif sub_index == len(sub_positions):
                    sum_sub_dist += del_midpoint_pos - sub_positions[sub_index - 1]
                else:
                    sub_pos_5prime = sub_positions[sub_index - 1]
                    sub_pos_3prime = sub_positions[sub_index]
                    sub_dist_5prime = del_midpoint_pos - sub_pos_5prime
                    sub_dist_3prime = sub_pos_3prime - del_midpoint_pos
                    if sub_dist_5prime >= sub_dist_3prime:
                        sum_sub_dist += sub_dist_3prime
                        count_5prime_indels += 1
                    else:
                        sum_sub_dist += sub_dist_5prime
            sum_sub_distances.append(sum_sub_dist)
            counts_5prime_indels.append(count_5prime_indels)

        min_sum_sub_dist = min(sum_sub_distances)
        max_5prime_indel_count = -1
        selected_config_index = -1
        config_index = 0
        for sub_sum_dist, count_5prime_indels in zip(sum_sub_distances, counts_5prime_indels):
            if min_sum_sub_dist == sub_sum_dist:
                if count_5prime_indels > max_5prime_indel_count:
                    # If multiple indel configurations somehow have both the same distance of indels
                    # from subs AND the same count of indels to the 5' side of the closest
                    # subs, then the first configuration is selected.
                    max_5prime_indel_count = count_5prime_indels
                    selected_config_index = config_index
            config_index += 1

        return indel_configs[selected_config_index]


    def join_indel_variant_M(self, align, max_overhang, results_dict):
        """This helper method for `find_indels` joins M of the same tRNA that differ by an indel.

        Nf with the same mod-induced indel align with each other without gaps, so the search for
        subs can group them in an M of their own. This M is called a variant, and the M of the same
        tRNA without the indel is its source. All Nb and Nq of the variant are moved to the source,
        even Nb that do not fit it by themselves. The number of moved Nb is returned.

        Different tRNAs can also differ by an indel, and these must stay apart. M is therefore only
        treated as a variant if another M meets the following conditions.
        1. The other M is the more likely tRNA and not a variant itself. As when an Nq fits multiple
           M, a complete feature profile counts first, and then the number of specific reads.
        2. Most of M fits the other M, but only with an indel. Each Nb of M is checked like an Nq,
           and those that fit in this way must have at least three-fourths of the specific reads of
           all Nb in M. Not all have to fit, as an Nb can have a sub that is not found in the other
           M.
        3. M has a worse feature profile, as defined in `is_profile_worse`. A mod-induced indel
           usually damages the profile, while tRNAs that differ by an indel mostly do so in the D or
           V loop, where the profile stays intact.

        If there are similar tRNAs, multiple M can meet these conditions, but only the closest one
        can be the source. This is the M that differs by the fewest nts from the Nb with the most
        specific reads, out of those that fit.

        Even if a possible source is found, M stays apart in the following cases.
        1. Without an indel, the same Nb is even closer to an M that meets the first condition. M is
           then better explained by mismatches than by an indel.
        2. M extends beyond the 5' end of a source with an incomplete profile. M then holds more of
           the tRNA than the source, and the extra nts would be cut.
        3. Apart from indels, M and the source differ at a position without subs in either. As in
           the search for subs, this is a sign of different tRNAs. Nb that do not fit the source
           could then bring nts of another tRNA into it."""
        dict_Nf = self.dict_Nf
        dict_M = self.dict_M

        # Align Nb with each other in the same way as Nqf and Nb.
        strings_Nb = self.get_strings_Nb()
        strings_Nq = {name_Nb: string_Nb for (_, name_Nb, _), string_Nb in strings_Nb.items()}
        match_dfs = {}
        for queries_are_Nb in (False, True):
            if queries_are_Nb:
                match_df = align(strings_Nb, strings_Nq, max_overhang=max_overhang)
            else:
                match_df = align(strings_Nq, strings_Nb)
            self.organize_alignment_table(match_df, queries_are_Nb)
            match_dfs[queries_are_Nb] = self.rank_indel_alignments(match_df, dict_Nf, queries_are_Nb)

        # Find the M that each Nb only fits with an indel, and the unmatched nts in the best
        # alignment.
        dict_unmatched_nt_count = {}
        pairs_without_indels = set()
        for match_df in match_dfs.values():
            for name_Nb, name_M, insert_lengths, del_lengths, count in zip(match_df['Nq_name'],
                                                                           match_df['M_name'],
                                                                           match_df['insert_lengths'],
                                                                           match_df['del_lengths'],
                                                                           match_df['unmatched_nt_count']):
                pair = (name_Nb, name_M)
                if not insert_lengths and not del_lengths:
                    pairs_without_indels.add(pair)
                dict_unmatched_nt_count[pair] = min(count, dict_unmatched_nt_count.get(pair, count))
        dict_M_names_from_Nb_name = defaultdict(list)
        for name_Nb, name_M in dict_unmatched_nt_count.keys() - pairs_without_indels:
            dict_M_names_from_Nb_name[name_Nb].append(name_M)

        dict_M_read_count = {}
        dict_M_rank = {}
        for name_M, seq_M in dict_M.items():
            read_count = sum([dict_Nf[name_Nb].spec_read_count for name_Nb in seq_M.names_Nb])
            dict_M_read_count[name_M] = read_count
            dict_M_rank[name_M] = (not dict_Nf[name_M].has_complete_feature_set, -read_count, name_M)

        count_of_moved_Nb = 0
        names_possible_source_M = set()
        for name_M in sorted(dict_M, key=dict_M_rank.get):
            seq_M = dict_M[name_M]
            dict_Nb_names_from_source_name = defaultdict(list)
            for name_Nb in seq_M.names_Nb:
                for name_source_M in dict_M_names_from_Nb_name[name_Nb]:
                    if name_source_M in names_possible_source_M:
                        dict_Nb_names_from_source_name[name_source_M].append(name_Nb)

            possible_sources = []
            for name_source_M, names_fitting_Nb in dict_Nb_names_from_source_name.items():
                read_count = sum([dict_Nf[name_Nb].spec_read_count for name_Nb in names_fitting_Nb])
                if read_count < 0.75 * dict_M_read_count[name_M]:
                    continue
                if not self.is_profile_worse(name_M, name_source_M):
                    continue
                # The Nb with the most specific reads decides how close the source is and where M
                # and its indels are placed.
                name_Nb = max(names_fitting_Nb, key=lambda name_Nb: dict_Nf[name_Nb].spec_read_count)
                possible_sources.append((dict_unmatched_nt_count[(name_Nb, name_source_M)],
                                         dict_M_rank[name_source_M],
                                         name_source_M,
                                         name_Nb))

            positions_M_in_source = None
            if possible_sources:
                unmatched_nt_count, _, name_source_M, name_Nb = min(possible_sources)
                if not self.is_closer_without_indels(name_Nb, unmatched_nt_count, names_possible_source_M):
                    positions_M_in_source = self.align_variant_M(
                        name_M, name_Nb, name_source_M, match_dfs, max_overhang)

            if positions_M_in_source is None:
                names_possible_source_M.add(name_M)
            else:
                self.move_variant_M(name_M, name_source_M, positions_M_in_source, match_dfs, results_dict)
                count_of_moved_Nb += len(seq_M.names_Nb)

        return count_of_moved_Nb


    def is_profile_worse(self, name_M, name_source_M):
        """This helper method for `join_indel_variant_M` checks if the feature profile of M is worse
        than that of a possible source, or equally good but incomplete with another anticodon.

        A worse profile has more unconserved and unpaired nts. These are only counted in the
        features that both profiles have, as an incomplete profile lacks features at the 5' end. In
        an incomplete profile, an indel can also shift the anticodon without adding such nts. A
        complete profile that is equally good with another anticodon is more likely that of another
        tRNA. A missing anticodon does not count as another one, as an incomplete profile may not
        reach the anticodon."""
        dict_U = ChainMap(self.dict_Uf, self.dict_Us)
        seq_U = dict_U[name_M]
        seq_source_U = dict_U[name_source_M]
        shared_feature_count = min(len(seq_U.feature_starts), len(seq_source_U.feature_starts))
        flaw_counts = []
        for seq in (seq_U, seq_source_U):
            start = seq.feature_starts[-shared_feature_count]
            if isinstance(start, tuple):
                # A stem has the starts of both strands.
                start = start[0]
            flaw_positions = [info[0] for info in seq.unconserved_info + seq.unpaired_info]
            flaw_counts.append(sum([position >= start for position in flaw_positions]))
        flaw_count, source_flaw_count = flaw_counts
        if flaw_count != source_flaw_count:
            return flaw_count > source_flaw_count
        if self.dict_Nf[name_M].has_complete_feature_set:
            return False
        if not seq_U.anticodon_string or not seq_source_U.anticodon_string:
            return False
        return seq_U.anticodon_string != seq_source_U.anticodon_string


    def is_closer_without_indels(self, name_Nb, unmatched_nt_count, names_M):
        """This helper method for `join_indel_variant_M` checks if Nb aligns without indels to an Nb
        of the given M with fewer mismatches than the nts that are unmatched in its alignment to a
        possible source. Shorter Nb of these M are left out, as they do not cover all of Nb."""
        string_Nb = self.dict_Nf[name_Nb].string
        for name_M in names_M:
            for name_other_Nb in self.dict_M[name_M].names_Nb:
                string_other_Nb = self.dict_Nf[name_other_Nb].string
                if len(string_other_Nb) < len(string_Nb):
                    continue
                aligned_string = string_other_Nb[-len(string_Nb): ]
                if sum([nt != other_nt for nt, other_nt in zip(string_Nb, aligned_string)]) < unmatched_nt_count:
                    return True
        return False


    def process_variant_Nb(self, names_Nb, name_source_M, match_dfs, dict_N, results_dict):
        """This helper method for `join_indel_variant_M` places Nb of M in a possible source by the
        same rules as Nq. Nb that fit the source are moved from `dict_N` to `results_dict`."""
        for queries_are_Nb, match_df in match_dfs.items():
            names_left = [name_Nb for name_Nb in names_Nb if name_Nb in dict_N]
            is_match = match_df['Nq_name'].isin(names_left) & (match_df['M_name'] == name_source_M)
            self.process_Nq_with_indels(match_df[is_match].copy(), dict_N, results_dict, queries_are_Nb)


    def align_variant_M(self, name_M, name_Nb, name_source_M, match_dfs, max_overhang):
        """This helper method for `join_indel_variant_M` aligns M to a possible source, by way of an
        Nb that fits the source. M is aligned without indels if this is as good, since an insertion
        and a deletion can hide a sub that distinguishes two tRNAs.

        The position in the source of each nt of M is returned, as found by `get_aligned_positions`.
        The positions continue beyond the 3' end of M, where Nq can have untrimmed nts. None is
        returned if M starts before a source with an incomplete profile, or if the two differ at a
        position that is not a sub position of either."""
        dict_Nf = self.dict_Nf
        seq_M = self.dict_M[name_M]
        seq_source_M = self.dict_M[name_source_M]

        # M may turn out not to be a variant, so Nb is not taken from `self.dict_Nf` yet.
        dict_Nb = {name_Nb: dict_Nf[name_Nb]}
        results_dict = {}
        self.process_variant_Nb([name_Nb], name_source_M, match_dfs, dict_Nb, results_dict)
        results_source_dict = results_dict[name_source_M]

        start_Nb_in_M = seq_M.length - len(dict_Nf[name_Nb].string)
        start_Nb_in_source = results_source_dict['Nq_starts_in_M'][0]
        positions_M_in_source = get_aligned_positions(
            seq_M.length + max_overhang,
            start_Nb_in_source - start_Nb_in_M,
            [start + start_Nb_in_M for start in results_source_dict['Nq_insert_starts'][0]],
            results_source_dict['insert_lengths'][0],
            [start + start_Nb_in_M for start in results_source_dict['Nq_del_starts'][0]],
            results_source_dict['del_lengths'][0])
        string_M = dict_Nf[name_M].string
        string_source_M = dict_Nf[name_source_M].string
        positions_M_in_source = choose_alignment(string_M, string_source_M, positions_M_in_source)

        if positions_M_in_source[0] < 0 and not dict_Nf[name_source_M].has_complete_feature_set:
            return None

        for position_in_M, (nt, position_in_source) in enumerate(zip(string_M, positions_M_in_source)):
            if not 0 <= position_in_source < seq_source_M.length or nt == string_source_M[position_in_source]:
                continue
            if position_in_M not in seq_M.sub_positions and position_in_source not in seq_source_M.sub_positions:
                return None
        return positions_M_in_source


    def move_variant_M(self, name_M, name_source_M, positions_M_in_source, match_dfs, results_dict):
        """This helper method for `join_indel_variant_M` moves the Nb and Nq of a variant M to its
        source, where they are treated as Nq.

        N are placed by the alignment of the two M. Nb that fit the source can also be aligned to it
        by themselves, like Nqf, since the indels are not always at the same position in all Nb of
        M. The alignment with fewer differences is used. An alignment without indels is used if it
        is as good, since the indels of an Nq in M and those of M in the source can cancel out. The
        5' nts of an Nq that were cut to fit M stay cut, since they are often not from the tRNA and
        could add false subs.

        An Nq can also have indels from both alignments, and together these can exceed
        `max_indel_freq`. The Nq is still kept, since it fits M within the limit, and M fits the
        source."""
        dict_Nf = self.dict_Nf
        seq_M = self.dict_M.pop(name_M)
        dict_Nb = {name_Nb: dict_Nf.pop(name_Nb) for name_Nb in seq_M.names_Nb}

        # Find the position in M of each nt of N.
        N_in_M = [(seq_Nb, np.arange(seq_M.length - len(seq_Nb.string), seq_M.length))
                  for seq_Nb in dict_Nb.values()]
        if name_M in results_dict:
            N_in_M += self.get_Nq_positions(results_dict.pop(name_M))

        results_Nb_dict = {}
        self.process_variant_Nb(seq_M.names_Nb, name_source_M, match_dfs, dict_Nb, results_Nb_dict)
        dict_Nb_positions = {seq_Nb.name: positions for seq_Nb, positions
                             in self.get_Nq_positions(results_Nb_dict[name_source_M])}

        string_source_M = dict_Nf[name_source_M].string
        for seq_N, positions_in_M in N_in_M:
            string_N = seq_N.string
            alignments = [np.where(positions_in_M >= 0, positions_M_in_source[positions_in_M], -1)]
            if seq_N.name in dict_Nb_positions:
                alignments.insert(0, dict_Nb_positions[seq_N.name])
            positions = choose_alignment(string_N, string_source_M, *alignments)

            xtra_5prime_N = np.argmax(positions >= 0)
            self.record_Nq_in_M(results_dict,
                                name_source_M,
                                seq_N,
                                positions[xtra_5prime_N] - xtra_5prime_N,
                                positions[-1] + 1,
                                xtra_5prime_N,
                                get_indel_config(positions))


    def get_Nq_positions(self, results_M_dict):
        """This helper method for `move_variant_M` finds the position in M of each nt of its Nq.
        Inserted nts and 5' nts that are cut to fit M have negative numbers. A tuple of Nq and an
        array of positions is returned for each Nq."""
        Nq_positions = []
        for seq_Nq, start_Nq_in_M, xtra_5prime_Nq, *indels in zip(results_M_dict['Nq_seqs'],
                                                                  results_M_dict['Nq_starts_in_M'],
                                                                  results_M_dict['Nq_xtra_5primes'],
                                                                  results_M_dict['Nq_insert_starts'],
                                                                  results_M_dict['insert_lengths'],
                                                                  results_M_dict['Nq_del_starts'],
                                                                  results_M_dict['del_lengths']):
            positions = get_aligned_positions(len(seq_Nq.string), start_Nq_in_M, *indels)
            positions[: xtra_5prime_Nq] = -1
            Nq_positions.append((seq_Nq, positions))
        return Nq_positions


    def add_Ni_to_M(self, results_dict):
        """This helper method for `find_indels` generates Ni from Nq and adds them to M."""
        dict_Ni_string = {}
        for name_M, results_M_dict in results_dict.items():
            names_Ni, starts_Ni_in_M = self.make_Ni(results_M_dict, dict_Ni_string)
            seq_M = results_M_dict['M_seq']
            seq_M.names_Nq = tuple([seq_Nq.name for seq_Nq in results_M_dict['Nq_seqs']])
            seq_M.names_Ni = tuple(names_Ni)
            seq_M.starts_Ni_in_M = tuple(starts_Ni_in_M)


    def make_Ni(self, results_M_dict, dict_Ni_string):
        """Given an M with mapped Nq containing indels, make Ni from Nq.

        Nq may be Nqf, Nc, or the Nb of an M that joined this one. Each Nf must contain ≥ 1 Tf, each
        of which is formed from ≥ 1 Uf. Each Nc must contain ≥ 1 Tc, each of which is formed from 1
        Uc. Some Nq may contain Tm, each of which can only contain 1 Um. Uf/Uc are adjusted for
        extra 5'/3' nts, forming new Uip objects. Uip are pooled and trimmed, forming new Tip. 3'
        dereplication of Tip strings produces clusters of Tip in each new Ni. Ni strings are
        *already known* from mapping Nq to M (Nb). Ni objects can then be instantiated from their
        component Tip objects. Tim objects, derived from Tm adjusted for extra 5'/3' nts, are then
        added to Ni. Tim membership in Ni was known from the relation of Nq to Ni: Tm are part of
        Nq, and each Tm yields one Tim, trimmed as in the first Nq holding Tm. The Tim joins each Ni
        ending in the trimmed string of an Nq in which Tm is trimmed the same way."""
        # Indels have not been added to M, which only has subs.
        seq_M = results_M_dict['M_seq']
        # From the search against M, Nq may have been found to have extra 5'/3' nts. The following
        # lists store information on Ni created from Nq.
        strings_Ni = []
        xtra_5primes_Nq = []
        xtra_3primes_Nq = []
        length_M = seq_M.length

        # Relate Tp names to the Tip strings and Uip made from Tp.
        dict_Uip_from_Tp = {}
        # Relate Tm names to the Uim and Tim made from Tm and the starts of Tim in the trimmed
        # strings of the Nq holding Tm.
        dict_Tim = {}
        for seq_Nq, stop_Nq_in_M, xtra_5prime_Nq in zip(results_M_dict['Nq_seqs'],
                                                        results_M_dict['Nq_stops_in_M'],
                                                        results_M_dict['Nq_xtra_5primes']):
            string_Nq = seq_Nq.string
            length_Nq = len(string_Nq)
            # If Nq has 3' nts overhanging M, indicating an adjustment is needed in the 3'
            # terminus, the stop position of Nq in M lies beyond the length of M.
            xtra_3prime_Nq = stop_Nq_in_M - length_M if stop_Nq_in_M > length_M else 0
            string_Ni = string_Nq[xtra_5prime_Nq: length_Nq - xtra_3prime_Nq]

            strings_Ni.append(string_Ni)
            xtra_5primes_Nq.append(xtra_5prime_Nq)
            xtra_3primes_Nq.append(xtra_3prime_Nq)

            self.process_T_in_Nq(seq_Nq,
                                 string_Ni,
                                 xtra_5prime_Nq,
                                 xtra_3prime_Nq,
                                 dict_Uip_from_Tp,
                                 dict_Tim)

        # Pool Uip by Tip string and by whether other N hold their T.
        dict_Uip_in_Tip = defaultdict(lambda: {False: [], True: []})
        for string_Tip, seqs_Uip, from_nonspec_T in dict_Uip_from_Tp.values():
            dict_Uip_in_Tip[string_Tip][from_nonspec_T] += seqs_Uip

        # 3' dereplicate Tip strings to form Ni clusters and then Ni objects. A string can have a Tip
        # from specific T and a Tip from nonspecific T.
        seqs_Tip_of_strings = []
        # Ti are named after a U in them, so Ti made from the same T in Nq of different M can share a
        # name. `dict_Ti` and `dict_Ui` keep only the last of these, so the trimmed and unique
        # sequence tables of the database lack the others. Ni and M coverages, found from the Ti and
        # Ui objects themselves, are unaffected.
        dict_Ti = self.dict_Ti
        dict_Ui = self.dict_Ui
        dict_Ui_in_Ti = {}
        for string_Tip, dict_Uip_by_specificity in dict_Uip_in_Tip.items():
            seqs_Tip = []
            for from_nonspec_T, seqs_Uip in dict_Uip_by_specificity.items():
                if not seqs_Uip:
                    continue
                seq_Tip = TrimmedIndelSequence(string_Tip, seqs_Uip, from_nonspec_T)
                seqs_Tip.append(seq_Tip)
                dict_Ti[seq_Tip.name] = seq_Tip
                dict_Ui_in_Ti[seq_Tip.name] = seqs_Uip
                for seq_Uip in seqs_Uip:
                    dict_Ui[seq_Uip.name] = seq_Uip
            seqs_Tip_of_strings.append(seqs_Tip)

        names_Tip = [seqs_Tip[0].name for seqs_Tip in seqs_Tip_of_strings]
        reverse_Tip_strings = [seqs_Tip[0].string[::-1] for seqs_Tip in seqs_Tip_of_strings]
        clusters = Dereplicator(names_Tip, reverse_Tip_strings, extras=seqs_Tip_of_strings).prefix_dereplicate()
        names_Ni = []
        starts_Ni_in_M = []
        seqs_Ni = []
        seqs_Ti_in_Ni = []
        dict_Ni = self.dict_Ni
        for cluster in clusters:
            seqs_Tip = [seq_Tip for seqs_Tip_of_string in cluster.member_extras for seq_Tip in seqs_Tip_of_string]
            string_Ni = seqs_Tip[0].string
            length_Ni = len(string_Ni)
            # Tip are 3' subseqs of Ni.
            starts_Tip_in_Ni = [length_Ni - len(seq_Tip.string) for seq_Tip in seqs_Tip]
            index_Ni = strings_Ni.index(string_Ni)
            xtra_5prime_Nq = xtra_5primes_Nq[index_Ni]
            start_Ni_in_M = results_M_dict['Nq_starts_in_M'][index_Ni] + xtra_5prime_Nq
            # Find the positions of insertions in Ni adjusting for extra 5' nts.
            insert_starts_Ni = tuple([insert_start_Nq - xtra_5prime_Nq for insert_start_Nq in results_M_dict['Nq_insert_starts'][index_Ni]])
            # Find the positions of deletions in Ni adjusting for extra 5' nts.
            del_starts_Ni = tuple([del_start_Nq - xtra_5prime_Nq for del_start_Nq in results_M_dict['Nq_del_starts'][index_Ni]])
            contains_anticodon = self.check_normalized_indel_sequence_for_anticodon(seq_M, start_Ni_in_M)
            seq_Ni = NormalizedIndelSequence(string_Ni,
                                             seqs_Tip,
                                             starts_Tip_in_Ni,
                                             seq_M.name,
                                             insert_starts_Ni,
                                             tuple(results_M_dict['M_insert_starts'][index_Ni]),
                                             tuple(results_M_dict['insert_lengths'][index_Ni]),
                                             del_starts_Ni,
                                             tuple(results_M_dict['M_del_starts'][index_Ni]),
                                             tuple(results_M_dict['del_lengths'][index_Ni]),
                                             contains_anticodon)
            # Add Tim to Ni.
            seqs_Tim = []
            for seq_Uim, seq_Tim, starts_Tim_in_Nq_Ni in dict_Tim.values():
                for string_Nq_Ni, start_Tim_in_Nq_Ni in starts_Tim_in_Nq_Ni.items():
                    if string_Ni.endswith(string_Nq_Ni):
                        name_Tim = seq_Tim.name
                        seqs_Tim.append(seq_Tim)
                        seq_Tim.names_N.append(seq_Ni.name)
                        seq_Ni.names_T.append(name_Tim)
                        seq_Ni.starts_T_in_N.append(length_Ni - len(string_Nq_Ni) + start_Tim_in_Nq_Ni)
                        dict_Ui[name_Tim] = seq_Uim
                        dict_Ti[name_Tim] = seq_Tim
                        dict_Ui_in_Ti[name_Tim] = [seq_Uim]
                        break
            dict_Ni[seq_Ni.name] = seq_Ni
            names_Ni.append(seq_Ni.name)
            starts_Ni_in_M.append(start_Ni_in_M)
            seqs_Ni.append(seq_Ni)
            seqs_Ti_in_Ni.append(seqs_Tip + seqs_Tim)

        # Ni aligned without indels, or taken from a variant M, can have mismatches. Add these to
        # the subs of M.
        string_M = self.dict_Nf[seq_M.name].string
        sub_positions = set(seq_M.sub_positions)
        for seq_Ni, start_Ni_in_M in zip(seqs_Ni, starts_Ni_in_M):
            positions = get_aligned_positions(len(seq_Ni.string),
                                              start_Ni_in_M,
                                              seq_Ni.insert_starts_Ni,
                                              seq_Ni.insert_lengths,
                                              seq_Ni.del_starts_Ni,
                                              seq_Ni.del_lengths)
            for position, nt_Ni in zip(positions.tolist(), seq_Ni.string):
                if position >= 0 and nt_Ni != string_M[position]:
                    sub_positions.add(position)
        seq_M.sub_positions = tuple(sorted(sub_positions))

        # Ti can be in more than one Ni of M, so the specificity of Ti is only known once all Ni of
        # M are formed.
        dict_Ti_with_Ui_in_Ni = self.dict_Ti_with_Ui_in_Ni
        for seq_Ni, seqs_Ti in zip(seqs_Ni, seqs_Ti_in_Ni):
            seq_Ni.init(seqs_Ti, dict_Ui)
            dict_Ti_with_Ui_in_Ni[seq_Ni.name] = [(seq_Ti, dict_Ui_in_Ti[seq_Ti.name]) for seq_Ti in seqs_Ti]

        return names_Ni, starts_Ni_in_M


    def process_T_in_Nq(self,
                        seq_Nq,
                        string_Ni,
                        xtra_5prime_Nq,
                        xtra_3prime_Nq,
                        dict_Uip_from_Tp,
                        dict_Tim):
        """Process T in an Nq mapped to M with indels. Generate Ui and Tim objects. Gather
        information to generate Tip objects, which can come from multiple Ni."""
        length_Nq = len(seq_Nq.string)
        dict_Um = self.dict_Um
        try:
            # Nq is Nf.
            categories_T = seq_Nq.categories_T
        except AttributeError:
            # Nq is Nc.
            categories_T = ['Tc_nontrna'] * len(seq_Nq.names_T)
        for name_T, category_T, start_T_in_Nq, stop_T_in_Nq in zip(seq_Nq.names_T,
                                                                    categories_T,
                                                                    seq_Nq.starts_T_in_N,
                                                                    seq_Nq.stops_T_in_N):
            seq_T = getattr(self, 'dict_' + category_T)[name_T]
            string_T = seq_T.string
            type_T = type(seq_T)
            # Nts of T in the trimmed ends of Nq are trimmed in Ti.
            if type_T is TrimmedMappedSequence:
                # Tm can lie anywhere in Nq, and its string includes any nts 5' of Nq.
                xtra_5prime_T = len(string_T) - stop_T_in_Nq + max(start_T_in_Nq, xtra_5prime_Nq)
                xtra_3prime_T = max(stop_T_in_Nq - (length_Nq - xtra_3prime_Nq), 0)
            else:
                xtra_5prime_T = xtra_5prime_Nq - start_T_in_Nq if start_T_in_Nq < xtra_5prime_Nq else 0
                # Tp ends at the same point as Nq, so the number of extra 3' nts is the same in
                # each.
                xtra_3prime_T = xtra_3prime_Nq
            string_Ti = string_T[xtra_5prime_T: len(string_T) - xtra_3prime_T]
            if not string_Ti:
                # T lies wholly in a trimmed end of Nq.
                continue
            from_nonspec_T = len(seq_T.names_N) > 1

            start_Ti_in_Ni = 0 if start_T_in_Nq < xtra_5prime_Nq else start_T_in_Nq - xtra_5prime_Nq

            if name_T in dict_Uip_from_Tp or name_T in dict_Tim:
                # Ui were already made from T in an earlier Nq, so its reads are not added again,
                # even if T is trimmed differently here. A Tim that is trimmed the same way also
                # joins the Ni of this Nq.
                if type_T is TrimmedMappedSequence:
                    seq_Tim, starts_Tim_in_Nq_Ni = dict_Tim[name_T][1:]
                    if seq_Tim.string == string_Ti:
                        starts_Tim_in_Nq_Ni.setdefault(string_Ni, start_Ti_in_Ni)
                continue

            # Make Ui objects.
            seqs_Uip = []
            for index_U, name_U in enumerate(seq_T.names_U):
                if type_T == TrimmedMappedSequence:
                    seq_Ui = UniqueIndelSequence(dict_Um[name_U], xtra_3prime_T, xtra_5prime_T)
                    # There is only 1 Um per Tm, so the loop can be terminated after the first
                    # iteration.
                    break

                # Only Up are considered after this point in the loop. Due to 5'/3' adjustments, Up
                # from different Tp and Np can end up in the same Tip. Therefore, initialize Tip
                # after processing all Nq.
                if type_T == TrimmedTruncatedProfileSequence:
                    seq_U = getattr(self, 'dict_Uc_' + seq_T.category)[name_U]
                    # Uc are flush with Tc at the 5' end, so they undergo the same 5' adjustment
                    # when converted into Ui and Ti.
                    length_5prime_U = xtra_5prime_T
                else:
                    seq_U = getattr(self, 'dict_' + seq_T.categories_U[index_U])[name_U]
                    # Adjust the nts beyond the 5' tRNA terminus as needed in Up.
                    length_5prime_U = xtra_5prime_T + seq_U.xtra_5prime_length

                length_3prime_U = xtra_3prime_T + seq_U.length_3prime_terminus
                seq_Uip = UniqueIndelSequence(seq_U, length_3prime_U, length_5prime_U)
                seqs_Uip.append(seq_Uip)
            else:
                # This point is reached for Tp.
                dict_Uip_from_Tp[name_T] = (string_Ti, seqs_Uip, from_nonspec_T)
                continue

            # This point is reached for Tm. Each Tim is formed from a single Uim, as each Tm is
            # formed from a single Um.
            seq_Tim = TrimmedIndelSequence(string_Ti, [seq_Ui], from_nonspec_T)
            dict_Tim[name_T] = (seq_Ui, seq_Tim, {string_Ni: start_Ti_in_Ni})


    def check_normalized_indel_sequence_for_anticodon(self, seq_M, start_Ni_in_M):
        # Determine whether Ni contains the anticodon.
        seq_Tf = self.dict_Tf[self.dict_Nf[seq_M.name].names_T[0]]
        try:
            anticodon_loop_start = seq_Tf.feature_starts[self.RELATIVE_ANTICODON_LOOP_INDEX]
        except IndexError:
            # The anticodon loop was not reached in the profile.
            return False
        if anticodon_loop_start >= start_Ni_in_M:
            return True
        else:
            return False


    def report_M_stats(self):
        """Report to terminal stats on M. Stats on subs were already reported."""
        spec_read_count_M = 0
        spec_short_5prime_read_count_M = 0
        spec_long_5prime_read_count_M = 0
        mean_spec_cov_M = 0
        mean_nonspec_cov_M = 0
        total_length_M = 0
        max_spec_cov_M = 0
        max_nonspec_cov_M = 0
        max_total_cov_M = 0
        for seq_M in self.dict_M.values():
            spec_read_count_M += seq_M.spec_read_count
            if seq_M.spec_read_xtra_5prime_count:
                if seq_M.spec_long_5prime_extension_dict:
                    spec_long_5prime_read_count = sum(seq_M.spec_long_5prime_extension_dict.values())
                    spec_long_5prime_read_count_M += spec_long_5prime_read_count
                    spec_short_5prime_read_count_M += seq_M.spec_read_xtra_5prime_count - spec_long_5prime_read_count
                else:
                    spec_short_5prime_read_count_M += seq_M.spec_read_xtra_5prime_count
            length_M = len(seq_M.consensus_string)
            mean_spec_cov = seq_M.mean_spec_cov
            mean_nonspec_cov = seq_M.mean_nonspec_cov
            mean_spec_cov_M += mean_spec_cov * length_M
            mean_nonspec_cov_M += mean_nonspec_cov * length_M
            total_length_M += length_M
            if mean_spec_cov > max_spec_cov_M:
                max_spec_cov_M = mean_spec_cov
            if mean_nonspec_cov > max_nonspec_cov_M:
                max_nonspec_cov_M = mean_nonspec_cov
            if mean_spec_cov + mean_nonspec_cov > max_total_cov_M:
                max_total_cov_M = mean_spec_cov + mean_nonspec_cov
        div_zero_as_nan = lambda x, y: x / y if y != 0 else np.nan
        mean_spec_cov_M = div_zero_as_nan(mean_spec_cov_M, total_length_M)
        mean_nonspec_cov_M = div_zero_as_nan(mean_nonspec_cov_M, total_length_M)

        if not self.skip_indel_profiling:
            count_indel_M = 0
            count_insert_M = 0
            count_del_M = 0
            for seq_M in self.dict_M.values():
                if seq_M.insert_starts:
                    count_insert_M += 1
                if seq_M.del_starts:
                    count_del_M += 1
                if seq_M.insert_starts or seq_M.del_starts:
                    count_indel_M += 1

        warning = self.run.warning
        info = self.run.info

        warning(None, "MODIFICATION ANALYSIS RESULTS", lc='green', nl_before=1)

        warning(None, "Modified seqs", lc='cyan')
        info("Specific reads", spec_read_count_M)
        info(f"Specific reads with 1-{MIN_LENGTH_LONG_5PRIME_EXTENSION - 1} extra 5' nts", spec_short_5prime_read_count_M)
        info(f"Specific reads with ≥{MIN_LENGTH_LONG_5PRIME_EXTENSION} extra 5' nts", spec_long_5prime_read_count_M)
        info("Mean specific coverage", round(mean_spec_cov_M, 2))
        info("Mean nonspecific coverage", round(mean_nonspec_cov_M, 2))
        info("Max specific coverage", round(max_spec_cov_M, 2))
        info("Max nonspecific coverage", round(max_nonspec_cov_M, 2))
        info("Max total coverage", round(max_total_cov_M, 2), nl_after=2 if self.skip_indel_profiling else 0)

        if not self.skip_indel_profiling:
            warning(None, "Results of indel search", lc='cyan')
            info("Modified seqs with indels", count_indel_M)
            info("Modified seqs with insertions", count_insert_M)
            info("Modified seqs with deletions", count_del_M)

            trnaseq_db = dbops.TRNASeqDatabase(self.trnaseq_db_path, quiet=True)
            get_meta_value = trnaseq_db.db.get_meta_value
            count_Nqf_with_indels = get_meta_value('count_Nqf_with_indels')
            count_Nc_with_indels = get_meta_value('count_Nc_with_indels')
            trnaseq_db.disconnect()
            info("Normalized tRNA seqs added in indel search", count_Nqf_with_indels)
            info("Normalized trunc seqs added in indel search", count_Nc_with_indels, nl_after=2)


    def report_stats(self):
        """Add final stats to the db and write them to a summary file."""
        # Define Ntrna to encompass Nf and Ni.
        anticodon_profiled_trna_reads = 0
        complete_profiled_trna_reads = 0
        spec_reads_Ntrna = 0
        nonspec_reads_Ntrna = 0

        for seq_Tf in self.dict_Tf.values():
            if seq_Tf.contains_anticodon:
                anticodon_profiled_trna_reads += seq_Tf.read_count
                if seq_Tf.has_complete_feature_set:
                    complete_profiled_trna_reads += seq_Tf.read_count
            if len(seq_Tf.names_N) == 1:
                spec_reads_Ntrna += seq_Tf.read_count
            else:
                nonspec_reads_Ntrna += seq_Tf.read_count

        for seq_Tc_trna in self.dict_Tc_trna.values():
            if seq_Tc_trna.contains_anticodon:
                anticodon_profiled_trna_reads += seq_Tc_trna.read_count
            if len(seq_Tc_trna.names_N) == 1:
                spec_reads_Ntrna += seq_Tc_trna.read_count
            else:
                nonspec_reads_Ntrna += seq_Tc_trna.read_count
        profiled_trna_reads = spec_reads_Ntrna + nonspec_reads_Ntrna

        for seq_Tm in self.dict_Tm.values():
            if len(seq_Tm.names_N) == 1:
                spec_reads_Ntrna += seq_Tm.read_count
            else:
                nonspec_reads_Ntrna += seq_Tm.read_count
        # The reads of Ti were counted in the T that Ti are made from, except for reads from Nc found
        # to have indels. Count each of these once.
        dict_Ti = self.dict_Ti
        dict_Uc_nontrna = self.dict_Uc_nontrna
        for seq_Ui in self.dict_Ui.values():
            if seq_Ui.name not in dict_Uc_nontrna:
                continue
            seq_Ti = dict_Ti[seq_Ui.name_T]
            if len(seq_Ti.names_N) == 1 and not seq_Ti.from_nonspec_T:
                spec_reads_Ntrna += seq_Ui.read_count
            else:
                nonspec_reads_Ntrna += seq_Ui.read_count
        trna_reads = spec_reads_Ntrna + nonspec_reads_Ntrna

        # Define Nfu to be Nf not in M.
        count_M = len(self.dict_M)
        count_Nfu = 0
        for seq_Nf in self.dict_Nf.values():
            if not seq_Nf.names_M:
                count_Nfu += 1

        trnaseq_db = dbops.TRNASeqDatabase(self.trnaseq_db_path, quiet=True)
        set_meta_value = trnaseq_db.db.set_meta_value
        set_meta_value('trna_reads', trna_reads)
        set_meta_value('profiled_trna_reads', profiled_trna_reads)
        set_meta_value('anticodon_profiled_trna_reads', anticodon_profiled_trna_reads)
        set_meta_value('complete_profiled_trna_reads', complete_profiled_trna_reads)
        set_meta_value('spec_reads_Ntrna', spec_reads_Ntrna)
        set_meta_value('nonspec_reads_Ntrna', nonspec_reads_Ntrna)
        set_meta_value('count_M', count_M)
        set_meta_value('count_Nfu', count_Nfu)

        get_summary_line = self.get_summary_line
        get_meta_value = trnaseq_db.db.get_meta_value
        with open(self.analysis_summary_path, 'a') as f:
            f.write(get_summary_line("Input reads", get_meta_value('input_reads')))
            f.write(get_summary_line("Input uniq seqs", get_meta_value('input_U')))
            f.write(get_summary_line("tRNA reads", trna_reads))
            f.write(get_summary_line("Profiled tRNA reads", profiled_trna_reads))
            f.write(get_summary_line("Profiled tRNA reads with anticodon", anticodon_profiled_trna_reads))
            f.write(get_summary_line("Profiled reads with complete features", complete_profiled_trna_reads))
            f.write(get_summary_line("Reads specific to normalized tRNA seqs", spec_reads_Ntrna))
            f.write(get_summary_line("Reads nonspecific to normalized tRNA seqs", nonspec_reads_Ntrna))
            f.write(get_summary_line("Potentially modified seqs", count_M))
            f.write(get_summary_line("Normalized tRNA seqs without detected modifications", count_Nfu))

        trnaseq_db.disconnect()

        self.run.info("Summary", self.analysis_summary_path, nl_before=2)


    def write_feature_table(self):
        self.progress.new("Writing tRNA-seq db table of profiled tRNA features")
        self.progress.update("...")

        rows = []
        for dict_name, dict_U in zip(('dict_Uf', 'dict_Us', 'dict_Uc_trna'),
                                     (self.dict_Uf, self.dict_Us, self.dict_Uc_trna)):
            for seq_U in dict_U.values():
                if dict_name == 'dict_Uc_trna':
                    has_complete_feature_set = False
                    num_extrap_5prime_nts = 0
                    xtra_5prime_length = 0
                else:
                    has_complete_feature_set = seq_U.has_complete_feature_set
                    num_extrap_5prime_nts = seq_U.num_extrap_5prime_nts
                    xtra_5prime_length = seq_U.xtra_5prime_length
                length_U = len(seq_U.string)

                row = (
                    (seq_U.name,
                     has_complete_feature_set,
                     seq_U.anticodon_string,
                     seq_U.anticodon_aa,
                     length_U,
                     length_U - seq_U.profiled_seq_length,
                     seq_U.num_conserved,
                     seq_U.num_unconserved,
                     seq_U.num_paired,
                     seq_U.num_unpaired,
                     num_extrap_5prime_nts,
                     xtra_5prime_length,
                     seq_U.length_3prime_terminus)
                    # When tRNA features are not found at the 5' end of the read, the start and stop
                    # positions of these features also are not found.
                    + tuple([None for _ in range((len(TRNA_FEATURE_NAMES) - len(seq_U.feature_starts)))]) * 2
                    + tuple(chain(*zip(
                        [str(start) if isinstance(start, int)
                         else ','.join(map(str, start))
                         for start in seq_U.feature_starts],
                        # Convert pythonic stop position to real stop position of feature.
                        [str(stop - 1) if isinstance(stop, int)
                         else ','.join(str(strand_stop - 1) for strand_stop in stop)
                         for stop in seq_U.feature_stops])))
                    # The α and β sections of the D loop are "subfeatures," not "features," so add them
                    # to the row after the features.
                    + (seq_U.alpha_start,
                       seq_U.alpha_stop - 1 if seq_U.alpha_stop else None,
                       seq_U.beta_start,
                       seq_U.beta_stop - 1 if seq_U.beta_stop else None)
                )
                rows.append(row)

        trnaseq_db = dbops.TRNASeqDatabase(self.trnaseq_db_path, quiet=True)
        # Overwrite the existing table if starting from a checkpoint.
        if self.load_checkpoint:
            trnaseq_db.db.drop_table('feature')
            trnaseq_db.db.create_table('feature',
                                       tables.trnaseq_feature_table_structure,
                                       tables.trnaseq_feature_table_types)
        if rows:
            trnaseq_db.db._exec_many(
                f'''INSERT INTO feature VALUES ({','.join('?' * len(tables.trnaseq_feature_table_structure))})''',
                rows)
        trnaseq_db.disconnect()

        self.progress.end()


    def write_unconserved_table(self):
        self.progress.new("Writing tRNA-seq db table of unconserved nts in fully profiled tRNA")
        self.progress.update("...")

        rows = []
        for seq_Uf in self.dict_Uf.values():
            for unconserved_tuple in seq_Uf.unconserved_info:
                rows.append((seq_Uf.name, ) + unconserved_tuple)

        trnaseq_db = dbops.TRNASeqDatabase(self.trnaseq_db_path, quiet=True)
        # Overwrite the existing table if starting from a checkpoint.
        if self.load_checkpoint:
            trnaseq_db.db.drop_table('unconserved')
            trnaseq_db.db.create_table('unconserved',
                                       tables.trnaseq_unconserved_table_structure,
                                       tables.trnaseq_unconserved_table_types)
        if rows:
            trnaseq_db.db._exec_many(
                f'''INSERT INTO unconserved VALUES ({','.join('?' * len(tables.trnaseq_unconserved_table_structure))})''',
                rows)
        trnaseq_db.disconnect()

        self.progress.end()


    def write_unpaired_table(self):
        self.progress.new("Writing tRNA-seq db table of unpaired nts in fully profiled tRNA")
        self.progress.update("...")

        rows = []
        for seq_Uf in self.dict_Uf.values():
            for unpaired_tuple in seq_Uf.unpaired_info:
                rows.append((seq_Uf.name, ) + unpaired_tuple)

        trnaseq_db = dbops.TRNASeqDatabase(self.trnaseq_db_path, quiet=True)
        # Overwrite the existing table if starting from a checkpoint.
        if self.load_checkpoint:
            trnaseq_db.db.drop_table('unpaired')
            trnaseq_db.db.create_table('unpaired',
                                       tables.trnaseq_unpaired_table_structure,
                                       tables.trnaseq_unpaired_table_types)
        if rows:
            trnaseq_db.db._exec_many(
                f'''INSERT INTO unpaired VALUES ({','.join('?' * len(tables.trnaseq_unpaired_table_structure))})''',
                rows)
        trnaseq_db.disconnect()

        self.progress.end()


    def write_sequences_table(self):
        self.progress.new("Writing tRNA-seq db table of unique tRNA seqs")
        self.progress.update("...")

        rows = []
        for info_U, dict_U in zip(('full_profile', 'transferred_profile', 'truncated_profile', 'mapped', 'indel_aligned'),
                                  (self.dict_Uf, self.dict_Us, self.dict_Uc_trna, self.dict_Um, self.dict_Ui)):
            for seq_U in dict_U.values():
                rows.append((seq_U.name, seq_U.read_count, info_U, seq_U.string))

        trnaseq_db = dbops.TRNASeqDatabase(self.trnaseq_db_path, quiet=True)
        # Overwrite the existing table if starting from a checkpoint.
        if self.load_checkpoint:
            trnaseq_db.db.drop_table('sequences')
            trnaseq_db.db.create_table('sequences',
                                       tables.trnaseq_sequences_table_structure,
                                       tables.trnaseq_sequences_table_types)
        if rows:
            trnaseq_db.db._exec_many(
                f'''INSERT INTO sequences VALUES ({','.join('?' * len(tables.trnaseq_sequences_table_structure))})''',
                rows)
        trnaseq_db.disconnect()

        self.progress.end()


    def write_trimmed_table(self):
        self.progress.new("Writing tRNA-seq db table of trimmed tRNA seqs")
        self.progress.update("...")

        # Tc_nontrna count as tRNA if their Nc joined M.
        names_Nq = {name_Nq for seq_M in self.dict_M.values() for name_Nq in seq_M.names_Nq}
        dict_Tc_in_M = {name_T: seq_T for name_T, seq_T in self.dict_Tc_nontrna.items()
                        if names_Nq.intersection(seq_T.names_N)}

        rows = []
        for info_T, dict_T in (('full_profile', self.dict_Tf),
                               ('truncated_profile', self.dict_Tc_trna),
                               ('truncated_profile_indel_aligned', dict_Tc_in_M),
                               ('mapped', self.dict_Tm),
                               ('indel_aligned', self.dict_Ti)):
            for seq_T in dict_T.values():
                termini_3prime = ''
                read_counts_3prime_termini = ''
                if info_T != 'mapped':
                    for string_3prime_terminus, read_count in seq_T.read_3prime_terminus_count_dict.items():
                        termini_3prime += string_3prime_terminus + ','
                        read_counts_3prime_termini += str(read_count) + ','

                if not isinstance(seq_T, TrimmedTruncatedProfileSequence):
                    uniq_with_xtra_5prime_count = seq_T.uniq_with_xtra_5prime_count
                    read_with_xtra_5prime_count = seq_T.read_with_xtra_5prime_count
                else:
                    uniq_with_xtra_5prime_count = 0
                    read_with_xtra_5prime_count = 0

                rows.append(
                    (seq_T.name,
                     len(seq_T.names_U),
                     seq_T.read_count,
                     info_T,
                     seq_T.string,
                     len(seq_T.names_N),
                     uniq_with_xtra_5prime_count,
                     read_with_xtra_5prime_count,
                     termini_3prime,
                     read_counts_3prime_termini)
                )

        trnaseq_db = dbops.TRNASeqDatabase(self.trnaseq_db_path, quiet=True)
        # Overwrite the existing table if starting from a checkpoint.
        if self.load_checkpoint:
            trnaseq_db.db.drop_table('trimmed')
            trnaseq_db.db.create_table('trimmed',
                                       tables.trnaseq_trimmed_table_structure,
                                       tables.trnaseq_trimmed_table_types)
        if rows:
            trnaseq_db.db._exec_many(
                f'''INSERT INTO trimmed VALUES ({','.join('?' * len(tables.trnaseq_trimmed_table_structure))})''',
                rows)
        trnaseq_db.disconnect()

        self.progress.end()


    def write_normalized_table(self):
        self.progress.new("Writing tRNA-seq db table of fragment-dereplicated (\"normalized\") tRNA seqs")
        self.progress.update("...")

        rows = []
        for info_N, dict_N in zip(('full_profile', 'indel_aligned'),
                                  (self.dict_Nf, self.dict_Ni)):
            for seq_N in dict_N.values():
                spec_long_5prime_extensions = ''
                spec_long_5prime_read_counts = ''
                for string_5prime, read_count in sorted(seq_N.spec_long_5prime_extension_dict.items(),
                                                        key=lambda item: -len(item[0])):
                    spec_long_5prime_extensions += string_5prime + ','
                    spec_long_5prime_read_counts += str(read_count) + ','

                nonspec_long_5prime_extensions = ''
                nonspec_long_5prime_read_counts = ''
                for string_5prime, read_count in sorted(seq_N.nonspec_long_5prime_extension_dict.items(),
                                                        key=lambda item: -len(item[0])):
                    nonspec_long_5prime_extensions += string_5prime + ','
                    nonspec_long_5prime_read_counts += str(read_count) + ','

                spec_3prime_termini = ''
                spec_3prime_terminus_read_counts = ''
                for string_3prime_terminus, read_count in seq_N.spec_read_3prime_terminus_count_dict.items():
                    spec_3prime_termini += string_3prime_terminus + ','
                    spec_3prime_terminus_read_counts += str(read_count) + ','

                nonspec_3prime_termini = ''
                nonspec_3prime_terminus_read_counts = ''
                for string_3prime_terminus, read_count in seq_N.nonspec_read_3prime_terminus_count_dict.items():
                    nonspec_3prime_termini += string_3prime_terminus + ','
                    nonspec_3prime_terminus_read_counts += str(read_count) + ','

                rows.append(
                    (seq_N.name,
                     len(seq_N.names_T),
                     info_N,
                     seq_N.mean_spec_cov,
                     seq_N.mean_nonspec_cov,
                     ','.join(map(str, seq_N.spec_covs)) + ',',
                     ','.join(map(str, seq_N.nonspec_covs)) + ',',
                     seq_N.spec_read_count,
                     seq_N.nonspec_read_count,
                     seq_N.spec_read_xtra_5prime_count,
                     seq_N.nonspec_read_xtra_5prime_count,
                     seq_N.spec_map_read_count,
                     seq_N.nonspec_map_read_count,
                     spec_long_5prime_extensions,
                     spec_long_5prime_read_counts,
                     nonspec_long_5prime_extensions,
                     nonspec_long_5prime_read_counts,
                     spec_3prime_termini,
                     spec_3prime_terminus_read_counts,
                     nonspec_3prime_termini,
                     nonspec_3prime_terminus_read_counts)
                )

        trnaseq_db = dbops.TRNASeqDatabase(self.trnaseq_db_path, quiet=True)
        # Overwrite the existing table if starting from a checkpoint.
        if self.load_checkpoint:
            trnaseq_db.db.drop_table('normalized')
            trnaseq_db.db.create_table('normalized',
                                       tables.trnaseq_normalized_table_structure,
                                       tables.trnaseq_normalized_table_types)
        if rows:
            trnaseq_db.db._exec_many(
                f'''INSERT INTO normalized VALUES ({','.join('?' * len(tables.trnaseq_normalized_table_structure))})''',
                rows)
        trnaseq_db.disconnect()

        self.progress.end()


    def write_modified_table(self):
        self.progress.new("Writing tRNA-seq db table of potentially modified tRNA seqs")
        self.progress.update("...")

        rows = []
        for seq_M in self.dict_M.values():
            spec_long_5prime_extensions = ''
            spec_long_5prime_read_counts = ''
            for string_5prime, read_count in sorted(seq_M.spec_long_5prime_extension_dict.items(),
                                                    key=lambda item: -len(item[0])):
                spec_long_5prime_extensions += string_5prime + ','
                spec_long_5prime_read_counts += str(read_count) + ','

            nonspec_long_5prime_extensions = ''
            nonspec_long_5prime_read_counts = ''
            for string_5prime, read_count in sorted(seq_M.nonspec_long_5prime_extension_dict.items(),
                                                    key=lambda item: -len(item[0])):
                nonspec_long_5prime_extensions += string_5prime + ','
                nonspec_long_5prime_read_counts += str(read_count) + ','

            spec_3prime_termini = ''
            spec_3prime_terminus_read_counts = ''
            for string_3prime_terminus, read_count in seq_M.spec_read_3prime_terminus_count_dict.items():
                spec_3prime_termini += string_3prime_terminus + ','
                spec_3prime_terminus_read_counts += str(read_count) + ','

            nonspec_3prime_termini = ''
            nonspec_3prime_terminus_read_counts = ''
            for string_3prime_terminus, read_count in seq_M.nonspec_read_3prime_terminus_count_dict.items():
                nonspec_3prime_termini += string_3prime_terminus + ','
                nonspec_3prime_terminus_read_counts += str(read_count) + ','

            rows.append(
                (seq_M.name,
                 seq_M.mean_spec_cov,
                 seq_M.mean_nonspec_cov,
                 ','.join(map(str, seq_M.spec_covs)) + ',',
                 ','.join(map(str, seq_M.nonspec_covs)) + ',',
                 ','.join([str(sub_pos) for sub_pos in seq_M.sub_positions]) + ',')
                + tuple([','.join(map(str, seq_M.spec_sub_covs[:, nt_index - 1])) + ',' for nt_index in INT_NT_DICT])
                + tuple([','.join(map(str, seq_M.nonspec_sub_covs[:, nt_index - 1])) + ',' for nt_index in INT_NT_DICT])
                + (','.join([str(insert_start) for insert_start in seq_M.insert_starts]) + ',',
                   ','.join([insert_string for insert_string in seq_M.insert_strings]) + ',',
                   ','.join([str(spec_insert_cov) for spec_insert_cov in seq_M.spec_insert_covs]) + ',',
                   ','.join([str(nonspec_insert_cov) for nonspec_insert_cov in seq_M.nonspec_insert_covs]) + ',',
                   ','.join([str(del_start) for del_start in seq_M.del_starts]) + ',',
                   ','.join([str(del_length) for del_length in seq_M.del_lengths]) + ',',
                   ','.join([str(spec_del_cov) for spec_del_cov in seq_M.spec_del_covs]) + ',',
                   ','.join([str(nonspec_del_cov) for nonspec_del_cov in seq_M.nonspec_del_covs]) + ',',
                   seq_M.consensus_string,
                   len(seq_M.names_Nb),
                   ','.join(seq_M.names_Nb),
                   len(seq_M.names_Ni),
                   ','.join(seq_M.names_Ni),
                   seq_M.spec_read_count,
                   seq_M.nonspec_read_count,
                   seq_M.spec_read_xtra_5prime_count,
                   seq_M.nonspec_read_xtra_5prime_count,
                   seq_M.spec_map_read_count,
                   seq_M.nonspec_map_read_count,
                   spec_long_5prime_extensions,
                   spec_long_5prime_read_counts,
                   nonspec_long_5prime_extensions,
                   nonspec_long_5prime_read_counts,
                   spec_3prime_termini,
                   spec_3prime_terminus_read_counts,
                   nonspec_3prime_termini,
                   nonspec_3prime_terminus_read_counts)
            )

        trnaseq_db = dbops.TRNASeqDatabase(self.trnaseq_db_path, quiet=True)
        # Overwrite the existing table if starting from a checkpoint.
        if self.load_checkpoint:
            trnaseq_db.db.drop_table('modified')
            trnaseq_db.db.create_table('modified',
                                       tables.trnaseq_modified_table_structure,
                                       tables.trnaseq_modified_table_types)
        if rows:
            trnaseq_db.db._exec_many(
                f'''INSERT INTO modified VALUES ({','.join('?' * len(tables.trnaseq_modified_table_structure))})''',
                rows)
        trnaseq_db.disconnect()

        self.progress.end()


    def write_trimmed_placements_table(self):
        """Write a table of the Nu and M that each T is in. If T is in several, each of them counts
        the reads of T. If `anvi-merge-trnaseq` joins some of these in a seed, it uses the table to
        count the reads only once. It also uses the table to assign reads to seeds.

        There is a row for each Nu or M that T is in, with the start and stop of T in that seq. A
        CIGAR string is added if T has an indel compared to M, or if T extends past the 3' end of M.
        The start and stop are empty if M does not count the reads of T, which is rare. When an N is
        added to M with indels, nts at its ends that were not aligned to M are cut off. M does not
        count T if T is only in these ends.

        Tc_nontrna are in the table if their Nc joined M. Other Nc are not in the database, so the
        table does not show if T is also in one of these."""
        self.progress.new("Writing tRNA-seq db table of trimmed tRNA seq placements")
        self.progress.update("...")

        dict_M = self.dict_M
        # Relate each N to the Nu or M that has it. Nq are no longer in the dict of Nf.
        name_holder_of_N_dict = {name_Nq: seq_M.name
                                 for seq_M in dict_M.values() for name_Nq in seq_M.names_Nq}
        placement_in_Nu_dict = {}
        for name_Nf, seq_Nf in self.dict_Nf.items():
            if seq_Nf.names_M:
                name_holder_of_N_dict[name_Nf] = seq_Nf.names_M[0]
                continue
            name_holder_of_N_dict[name_Nf] = name_Nf
            for name_T, start_T_in_Nu, stop_T_in_Nu in zip(seq_Nf.names_T, seq_Nf.starts_T_in_N, seq_Nf.stops_T_in_N):
                placement_in_Nu_dict[(name_T, name_Nf)] = (start_T_in_Nu, stop_T_in_Nu, None)

        rows = []
        for name_T, seq_T in chain(self.dict_Tf.items(), self.dict_Tc_trna.items(),
                                   self.dict_Tc_nontrna.items(), self.dict_Tm.items()):
            names_holders = [name_holder_of_N_dict[name_N] for name_N in seq_T.names_N
                             if name_N in name_holder_of_N_dict]
            for name_holder in dict.fromkeys(names_holders):
                if name_holder in dict_M:
                    placement = dict_M[name_holder].T_placement_dict.get(name_T) or (None, None, None)
                else:
                    placement = placement_in_Nu_dict[(name_T, name_holder)]
                rows.append((name_T, name_holder, *placement))

        trnaseq_db = dbops.TRNASeqDatabase(self.trnaseq_db_path, quiet=True)
        # Overwrite the existing table if starting from a checkpoint.
        if self.load_checkpoint:
            trnaseq_db.db.drop_table('trimmed_placements')
            trnaseq_db.db.create_table('trimmed_placements',
                                       tables.trnaseq_trimmed_placements_table_structure,
                                       tables.trnaseq_trimmed_placements_table_types)
        if rows:
            trnaseq_db.db._exec_many(
                f'''INSERT INTO trimmed_placements VALUES ({','.join('?' * len(tables.trnaseq_trimmed_placements_table_structure))})''',
                rows)
        # This is False in a database migrated from an earlier version, which has an empty table. It
        # has to be written last, because `anvi-merge-trnaseq` refuses a database without it.
        trnaseq_db.db.set_meta_value('all_trimmed_placements_recorded', True)
        trnaseq_db.disconnect()

        self.progress.end()


    def write_nontrna_supplement(self):
        """Write a supplementary file on Un and Uc_nontrna."""
        self.progress.new("Writing file of unique seqs not identified as tRNA")
        self.progress.update("...")

        with open(self.path_Un_supplement, 'w') as file_Un_supplement:
            file_Un_supplement.write("\t".join(self.UNIQ_NONTRNA_HEADER) + "\n")
            for seq_Un in self.dict_Un.values():
                file_Un_supplement.write(seq_Un.name + "\t"
                                         + str(seq_Un.read_count) + "\t"
                                         + "\t"
                                         + seq_Un.string + "\n")

            for seq_Uc_nontrna in self.dict_Uc_nontrna.values():
                file_Un_supplement.write(seq_Uc_nontrna.name + "\t"
                                         + str(seq_Uc_nontrna.read_count) + "\t"
                                         + str(seq_Uc_nontrna.trunc_profile_index) + "\t"
                                         + seq_Uc_nontrna.string + "\n")

        self.progress.end()

        self.run.info("Unique non-tRNA supplement", self.path_Un_supplement)


    def write_Tf_ends_supplement(self):
        """Write a supplementary file showing the spectrum of 5'/3' extensions of Tf."""
        self.progress.new("Writing file showing 5'/3' ends of trimmed, fully profiled tRNA seqs")
        self.progress.update("...")

        with open(self.path_Tf_ends, 'w') as file_Tf_ends:
            file_Tf_ends.write("\t".join(self.TRIMMED_ENDS_HEADER) + "\n")
            for seq_Tf in sorted(self.dict_Tf.values(), key=lambda seq_Tf: -seq_Tf.read_count):
                name_Tf = seq_Tf.name
                seqs_U = [getattr(self, 'dict_' + category_U)[name_U] for category_U, name_U in zip(seq_Tf.categories_U, seq_Tf.names_U)]
                for seq_U in sorted(seqs_U, key=lambda seq_U: (-seq_U.xtra_5prime_length, -seq_U.length_3prime_terminus)):
                    file_Tf_ends.write(name_Tf + "\t"
                                       + seq_U.name + "\t"
                                       + seq_U.string[: seq_U.xtra_5prime_length] + "\t"
                                       + seq_U.string[len(seq_U.string) - seq_U.length_3prime_terminus: ] + "\t"
                                       + str(seq_U.read_count) + "\n")

        self.progress.end()

        self.run.info("Trimmed tRNA supplement", self.path_Tf_ends)


def profile_worker(input_queue, output_queue, profiler):
    """This client for `trnaidentifier.Profiler.profile` is located outside the `TRNASeqDataset`
    class to allow multiprocessing."""
    while True:
        seq_string, represent_name, read_count = input_queue.get()
        output_queue.put((profiler.profile(seq_string, name=represent_name), read_count))


def raise_if_process_failed(processes, task, progress):
    """Raise an error if one of the processes that share a task has failed.

    The processes run until they are terminated, so a process that has ended has failed. Without
    this check, the main process would wait forever for the results of the failed process."""
    exit_codes = [p.exitcode for p in processes if p.exitcode is not None]
    if not exit_codes:
        return

    for p in processes:
        p.terminate()
        p.join()

    progress.end()

    raise ConfigError(f"One of the processes {task} failed with exit code {exit_codes[0]}. The "
                      "error message of this process should be shown above. If there is none, the "
                      "process may have been killed because the computer ran out of memory.")


def align_with_indels(query_dict,
                      target_dict,
                      max_indel_freq,
                      left_buffer=0,
                      right_buffer=0,
                      max_overhang=0):
    """Find queries that differ from targets by indels but not by mismatches.

    Whole queries are aligned to the 3' ends of targets. Of all alignments of a query and target,
    including those with mismatches, only the ones with the fewest differences count, where a
    difference is a mismatch or an inserted or deleted nt. The pair is reported if one of these
    alignments has no mismatches, even if others do. If one of the others has no indels, only this
    one is returned, since substitutions are more common than indels.

    An indel in a repeat can be placed at different positions. Of the alignments without mismatches,
    the ones with the fewest separate indels are returned, in all their placements. If one of these
    has an indel within a buffer at either end, the pair is not reported, since the query may just
    have extra or different nts at the end.

    Parameters
    ==========
    query_dict : dict
        Query strings keyed by name

    target_dict : dict
        Target strings keyed by name

    max_indel_freq : float
        Maximum number of inserted and deleted nts relative to the length of the query or the
        aligned part of the target, whichever is longer. It is rounded to the nearest hundredth.
        Above 0.5, the search can take too much time and memory.

    left_buffer : int, 0
        Minimum number of nts between the 5' end of the alignment and an indel

    right_buffer : int, 0
        Minimum number of nts between the 3' end of the alignment and an indel

    max_overhang : int, 0
        Maximum number of nts in the target beyond the 3' end of the query

    Returns
    =======
    pandas.DataFrame
        Each row is an alignment. Indels are given by tuples of their lengths and their starts in
        the aligned parts of the query and target. The start of an insertion is its first nt in the
        query and the nt before it in the target, and vice versa for a deletion. The last column is
        the number of differences, which are mismatches if there are no indels.
    """
    # Sequences are aligned from the 3' end, so nts are stored in reverse.
    target_names = list(target_dict)
    target_lengths = np.array([len(string) for string in target_dict.values()], dtype=int)
    targets = np.zeros((len(target_lengths), target_lengths.max(initial=0)), dtype=np.uint8)
    for target, target_string in zip(targets, target_dict.values()):
        target[: len(target_string)] = np.frombuffer(target_string[::-1].encode(), dtype=np.uint8)

    max_indel_percent = round(100 * max_indel_freq)
    rows = []
    for query_name, query_string in query_dict.items():
        query = np.frombuffer(query_string[::-1].encode(), dtype=np.uint8)
        indels = get_indels_in_alignments(query,
                                          targets,
                                          target_lengths,
                                          max_indel_percent,
                                          left_buffer,
                                          right_buffer,
                                          max_overhang)

        alignments = groupby(indels, key=itemgetter(0, 1, 2, 3))
        for (target_index, diff_count, query_start, _), alignment_indels in alignments:
            insertions = []
            deletions = []
            for *_, is_insertion, query_indel_start, target_indel_start, length in alignment_indels:
                if length == 0:
                    continue
                typed_indels = insertions if is_insertion else deletions
                typed_indels.append((query_indel_start, target_indel_start, length))

            row = [query_name, target_names[target_index], query_start]
            for typed_indels in (insertions, deletions):
                row.extend(zip(*typed_indels) if typed_indels else [(), (), ()])
            row.append(diff_count)
            rows.append(row)

    return pd.DataFrame(rows, columns=['query_name',
                                       'target_name',
                                       'query_start_in_target',
                                       'query_align_insert_starts',
                                       'target_align_insert_starts',
                                       'insert_lengths',
                                       'query_align_del_starts',
                                       'target_align_del_starts',
                                       'del_lengths',
                                       'diff_count'])


@jit(nopython=True)
def get_indels_in_alignments(query,
                             targets,
                             target_lengths,
                             max_indel_percent,
                             left_buffer,
                             right_buffer,
                             max_overhang):
    """This helper function for `align_with_indels` compares a query to every target. It returns a
    tuple for each indel in the alignments, with the index of the target and the number of
    differences followed by what `place_indels` returns. An alignment without indels has one tuple,
    with an indel of length 0."""
    indels = []
    # The aligned part of the target can be longer than the query by this number of deleted nts.
    max_diff_count = max_indel_percent * len(query) // (100 - max_indel_percent)
    reach = np.full((2, max_diff_count + 1, 2 * max_diff_count + max_overhang + 3), -1)
    for target_index in range(len(target_lengths)):
        target = targets[target_index, : target_lengths[target_index]]
        if len(target) < len(query) - max_diff_count:
            continue

        diff_count = count_differences(query, target, max_overhang, max_diff_count, 0, reach)
        if diff_count == 0 or diff_count > max_diff_count:
            continue
        if count_differences(query, target, max_overhang, diff_count, 1, reach) < diff_count:
            # Mismatches explain the differences better than indels alone.
            continue

        placed_indels = place_indels(query,
                                     target,
                                     diff_count,
                                     max_indel_percent,
                                     left_buffer,
                                     right_buffer,
                                     reach[0])
        if placed_indels:
            query_start = find_gapless_alignment(query, target, diff_count, max_overhang)
            if query_start >= 0:
                indels.append((target_index, diff_count, query_start, 0, False, 0, 0, 0))
                continue
        for indel in placed_indels:
            indels.append((target_index, diff_count) + indel)
    return indels


@jit(nopython=True)
def find_gapless_alignment(query, target, mismatch_count, max_overhang):
    """This helper function for `get_indels_in_alignments` returns the start of the query in the
    target in an alignment with this number of mismatches and no indels, or -1 if there is none."""
    for overhang in range(min(max_overhang, len(target) - len(query)) + 1):
        if np.sum(query != target[overhang: overhang + len(query)]) == mismatch_count:
            return len(target) - overhang - len(query)
    return -1


@jit(nopython=True)
def count_differences(query, target, max_overhang, max_diff_count, has_mismatches, reach):
    """This helper function for `get_indels_in_alignments` returns the fewest differences in
    alignments of the whole query, either without mismatches (`has_mismatches` is 0) or with at
    least one (1). It returns a higher number than `max_diff_count` if there are more differences.

    Sequences start at the 3' end. Matches are free, so what matters is how far into the query an
    alignment with a certain number of differences can get, as in the algorithms of Ukkonen and
    Myers. This number of query nts is stored in `reach`, which has a table of alignments without
    mismatches and one of those with mismatches, filled in this order. Rows are for the number of
    differences. Columns are for the number of target nts, including any overhang, minus the number
    of query nts. The first and last columns stay at -1, which stands for no alignment."""
    # In this column, the numbers of target and query nts are equal.
    zero_column = reach.shape[1]
    for diff_count in range(max_diff_count + 1):
        is_query_aligned = False
        for column in range(1, reach.shape[2] - 1):
            offset = column - zero_column
            query_count = -1
            if diff_count == 0:
                if not has_mismatches and 0 <= offset <= min(max_overhang, len(target)):
                    query_count = 0
            else:
                # Add a difference to alignments with one fewer.
                prev_reach = reach[has_mismatches, diff_count - 1]
                if prev_reach[column + 1] >= 0:
                    # insertion
                    query_count = prev_reach[column + 1] + 1
                if prev_reach[column - 1] + offset <= len(target):
                    # deletion
                    query_count = max(query_count, prev_reach[column - 1])
                if has_mismatches:
                    prev_query_count = max(prev_reach[column], reach[0, diff_count - 1, column])
                    if prev_query_count >= 0 and prev_query_count + offset < len(target):
                        query_count = max(query_count, prev_query_count + 1)

            if query_count >= 0:
                while (query_count < len(query)
                       and query_count + offset < len(target)
                       and query[query_count] == target[query_count + offset]):
                    query_count += 1
                if query_count == len(query):
                    is_query_aligned = True
            reach[has_mismatches, diff_count, column] = query_count
        if is_query_aligned:
            return diff_count
    return max_diff_count + 1


class IndelStep(NamedTuple):
    """A step of `place_indels`, which adds an indel to an alignment. The first step of an alignment
    has no indel."""
    query_count: int # query nts on the 3' side of the indel
    column: int # column of `reach` for that side
    diffs_left: int # differences on that side
    length: int # length of the indel, negative for a deletion
    prev_step: int # index of the previous step, -1 in the first step
    first_column: int # column of the first step


@jit(nopython=True)
def place_indels(query, target, diff_count, max_indel_percent, left_buffer, right_buffer, reach):
    """This helper function for `get_indels_in_alignments` places indels in alignments of the query
    with `diff_count` inserted and deleted nts, using `reach` from `count_differences`.

    Indels are placed from the 5' end. Each round adds an indel to every incomplete alignment, so
    the first alignments to be completed have the fewest separate indels.

    A tuple is returned for each indel, with the start of the query in the target, a number shared
    by the indels of an alignment, whether the indel is an insertion, its starts in the aligned
    parts of the query and target, and its length. Nothing is returned if an indel is within a
    buffer."""
    steps = []
    zero_column = len(reach)
    for column in range(1, reach.shape[1] - 1):
        if reach[diff_count, column] == len(query):
            steps.append(IndelStep(len(query), column, diff_count, 0, -1, column))
    first_step = 0
    is_complete = False
    while first_step < len(steps) and not is_complete:
        stop_step = len(steps)
        for prev_step in range(first_step, stop_step):
            query_count, column, diffs_left, length, _, first_column = steps[prev_step]
            # Separate indels have a match between them.
            can_place_indel = length == 0
            while True:
                if can_place_indel:
                    start_column = max(1, column - diffs_left)
                    stop_column = min(reach.shape[1] - 1, column + diffs_left + 1)
                    for next_column in range(start_column, stop_column):
                        length = next_column - column
                        next_query_count = query_count - max(0, length)
                        next_diffs_left = diffs_left - abs(length)
                        # Query nts up to `reach` can be aligned with the differences that are left.
                        next_reach = reach[next_diffs_left, next_column]
                        if length == 0 or not 0 <= next_query_count <= next_reach:
                            continue
                        # The last column is that of the overhang. The aligned part of the target is
                        # longest if all of the differences that are left are deletions.
                        last_column = max(zero_column, next_column - next_diffs_left)
                        max_length = len(query) + max(0, first_column - last_column)
                        if 100 * diff_count > max_indel_percent * max_length:
                            continue
                        if next_diffs_left == 0:
                            is_complete = True
                        steps.append(IndelStep(next_query_count,
                                               next_column,
                                               next_diffs_left,
                                               length,
                                               prev_step,
                                               first_column))
                target_count = query_count + column - zero_column
                if query_count == 0 or target_count == 0:
                    break
                if query[query_count - 1] != target[target_count - 1]:
                    break
                query_count -= 1
                can_place_indel = True
        first_step = stop_step

    indels = []
    for last_step in range(first_step, len(steps)):
        if steps[last_step].diffs_left > 0:
            # The alignment is incomplete.
            continue
        alignment_steps = []
        step = steps[last_step]
        while step.prev_step >= 0:
            alignment_steps.append(step)
            step = steps[step.prev_step]
        # Target nts are counted from the 3' end of the target.
        first_target_count = len(query) + step.column - zero_column
        for step in alignment_steps[::-1]:
            is_insertion = step.length > 0
            length = abs(step.length)
            query_nts_5prime = len(query) - step.query_count - (length if is_insertion else 0)
            if query_nts_5prime < left_buffer or step.query_count < right_buffer:
                # Numba needs an empty list with the right type.
                return indels[:0]
            target_count = step.query_count + step.column - zero_column
            target_nts_5prime = first_target_count - target_count - (0 if is_insertion else length)
            indels.append((len(target) - first_target_count,
                           last_step,
                           is_insertion,
                           query_nts_5prime - (0 if is_insertion else 1),
                           target_nts_5prime - (1 if is_insertion else 0),
                           length))
    return indels


class NormalizedSequenceSummary(object):
    """Relevant data from a normalized sequence stored in a tRNA-seq database is reloaded into this
    object."""

    __slots__ = (
        'name',
        'sample_id',
        'string',
        'db_string',
        'string_without_his_position_0',
        'anticodon_string',
        'feature_dict',
        'feature_threshold_start',
        'mean_spec_cov',
        'spec_covs',
        'nonspec_covs',
        'spec_nt_covs_dict',
        'nonspec_nt_covs_dict',
        'summary_M'
    )

    def __init__(self):
        for attr_name in NormalizedSequenceSummary.__slots__:
            setattr(self, attr_name, None)


class NormalizedIndelSequenceSummary(NormalizedSequenceSummary):
    """Relevant data from a normalized sequence with indels stored in a tRNA-seq database is
    reloaded into this object."""

    __slots__ = (
        'insert_starts',
        'insert_strings',
        'spec_insert_covs',
        'nonspec_insert_covs',
        'del_starts',
        'del_lengths',
        'spec_del_covs',
        'nonspec_del_covs'
    )

    def __init__(self):
        super().__init__()
        for attr_name in NormalizedIndelSequenceSummary.__slots__:
            setattr(self, attr_name, None)


class ModifiedSequenceSummary(object):
    """Relevant data from a modified sequence stored in a tRNA-seq database is reloaded into this
    object."""

    __slots__ = (
        'name',
        'sample_id',
        'consensus_string',
        'db_consensus_string',
        'has_removed_Nb',
        'sub_positions',
        'spec_nt_covs_dict',
        'nonspec_nt_covs_dict',
        'spec_covs',
        'nonspec_covs',
        'insert_starts',
        'insert_strings',
        'spec_insert_covs',
        'nonspec_insert_covs',
        'del_starts',
        'del_lengths',
        'spec_del_covs',
        'nonspec_del_covs',
        'summaries_Nb',
        'summaries_Ni'
    )

    def __init__(self):
        for attr_name in ModifiedSequenceSummary.__slots__:
            setattr(self, attr_name, None)


class SeedSequence(object):

    __slots__ = (
        'name',
        'string',
        'meets_feature_threshold',
        'summaries_Nu',
        'summaries_M',
        'original_summaries',
        'anticodon_string',
        'feature_dict',
        'total_spec_covs',
        'total_nonspec_covs',
        'total_mean_spec_cov',
        'total_mean_nonspec_cov',
        'sample_spec_covs_dict',
        'sample_nonspec_covs_dict',
        'sample_summed_covs_dict',
        'sample_spec_nt_covs_dict',
        'sample_nonspec_nt_covs_dict',
        'sample_summed_nt_covs_dict',
        'sample_mean_spec_cov_dict',
        'sample_mean_nonspec_cov_dict',
        'sample_mean_summed_cov_dict',
        'sample_std_spec_cov_dict',
        'sample_std_nonspec_cov_dict',
        'sample_std_summed_cov_dict',
        'sample_spec_abund_dict',
        'sample_nonspec_abund_dict',
        'sample_summed_abund_dict',
        'sample_spec_detection_dict',
        'sample_nonspec_detection_dict',
        'sample_summed_detection_dict',
        'sample_mean_Q2Q3_spec_cov_dict',
        'sample_mean_Q2Q3_nonspec_cov_dict',
        'sample_mean_Q2Q3_summed_cov_dict',
        'sample_assigned_read_count_dict',
        'sample_own_read_count_dict',
        'gc_fraction',
        'sample_sub_positions_dict',
        'total_sub_positions',
        'sample_variability_dict',
        'sample_insert_dict',
        'sample_del_dict'
    )

    def __init__(self):
        for attr_name in SeedSequence.__slots__:
            setattr(self, attr_name, None)


class DatabaseMerger(object):
    """Merges tRNA-seq database(s) into contigs, auxiliary, and profile databases. "Contigs" in
    this context are tRNA seed sequences representing tRNA identified in the samples."""

    # The following constants are columns needed from tables of a tRNA-seq database.
    # Load all feature positional indices but the 3' terminus start and stop indices.
    FEATURE_INDEX_COLS_OF_INTEREST = list(chain(*zip([f + '_start' for f in TRNA_FEATURE_NAMES[: -1]],
                                                     [f + '_stop' for f in TRNA_FEATURE_NAMES[: -1]]))) + ['alpha_start', 'alpha_stop', 'beta_start', 'beta_stop']
    FEATURE_TABLE_COLS_OF_INTEREST = [
        'name',
        'anticodon_sequence',
        'num_extra_fiveprime',
    ] + FEATURE_INDEX_COLS_OF_INTEREST
    TRIMMED_TABLE_COLS_OF_INTEREST = [
        'name',
        'sequence'
    ]
    NORM_TABLE_COLS_OF_INTEREST = [
        'name',
        'id_info',
        'mean_specific_coverage',
        'specific_coverages',
        'nonspecific_coverages'
    ]
    MOD_TABLE_COLS_OF_INTEREST = [
        'name',
        'specific_coverages',
        'nonspecific_coverages',
        'names_of_normalized_seqs_without_indels',
        'names_of_normalized_seqs_with_indels',
        'substitution_positions',
        'substitution_A_specific_coverage',
        'substitution_C_specific_coverage',
        'substitution_G_specific_coverage',
        'substitution_T_specific_coverage',
        'substitution_A_nonspecific_coverage',
        'substitution_C_nonspecific_coverage',
        'substitution_G_nonspecific_coverage',
        'substitution_T_nonspecific_coverage',
        'insertion_starts',
        'insertion_seqs',
        'insertion_specific_coverages',
        'insertion_nonspecific_coverages',
        'deletion_starts',
        'deletion_lengths',
        'deletion_specific_coverages',
        'deletion_nonspecific_coverages',
        'consensus_sequence'
    ]

    # The longest N of a seed are only removed when the shorter N contradicting their 5' end have at
    # least this many times the coverage of the N supporting it.
    CONTRADICTION_COVERAGE_RATIO = 1.0

    def __init__(self, args=None, run=terminal.Run(), progress=terminal.Progress()):
        self.run = run
        self.progress = progress

        A = lambda x: args.__dict__[x] if x in args.__dict__ else None

        # Argument group A: MANDATORY
        self.trnaseq_db_paths = A('input')
        self.out_dir = A('output_dir')
        self.project_name = A('project_name')

        # Argument group B: EXTRAS
        self.num_threads = A('num_threads')
        self.seed_limit = A('max_reported_trna_seeds')
        self.overwrite_out_dest = A('overwrite_output_destinations')
        self.descrip_path = os.path.abspath(A('description')) if A('description') else None

        # Argument group C: ADVANCED
        self.feature_threshold = A('feature_threshold')
        self.preferred_treatment = A('preferred_treatment')
        self.nonspec_output = A('nonspecific_output')
        self.min_variation = A('min_variation')
        self.min_third_fourth_nt = A('min_third_fourth_nt')
        self.min_indel_fraction = A('min_indel_fraction')
        self.distance = A('distance') or constants.distance_metric_default
        self.linkage = A('linkage') or constants.linkage_method_default

        if not self.project_name:
            raise ConfigError("Please specify a name for the collection of input tRNA-seq dbs using --project-name or -n.")
        if not self.out_dir:
            raise ConfigError("Please provide an output directory using --output-dir or -o.")

        self.contigs_db_path = None
        self.contigs_db_hash = None

        self.spec_out_dir = None
        self.spec_profile_db_path = None
        self.spec_auxiliary_db_path = None

        self.nonspec_out_dir = None
        self.nonspec_profile_db_path = None
        self.nonspec_auxiliary_db_path = None
        self.summed_out_dir = None
        self.summed_profile_db_path = None
        self.summed_auxiliary_db_path = None
        self.combined_out_dir = None
        self.combined_profile_db_path = None
        self.combined_auxiliary_db_path = None

        self.descrip = None

        self.preferred_trnaseq_db_sample_ids = None
        self.preferred_trnaseq_db_nums = None

        self.trnaseq_dbs_info_dict = OrderedDict()
        self.num_trnaseq_dbs = None
        self.trnaseq_db_sample_ids = None
        self.dict_summaries_Nu = defaultdict(list)
        self.dict_summaries_M = defaultdict(list)

        self.sample_total_mean_spec_cov_dict = None
        self.sample_total_discriminator_spec_cov_dict = None
        self.sample_total_assigned_read_count_dict = None

        self.seeds = None
        self.total_seed_length = None

        self.sample_total_spec_cov_dict = None
        self.sample_total_nonspec_cov_dict = None
        self.sample_total_summed_cov_dict = None
        self.sample_overall_mean_spec_cov_dict = None
        self.sample_mean_nonspec_cov_dict = None
        self.sample_mean_summed_cov_dict = None

        self.overall_mean_spec_cov = None
        self.overall_mean_nonspec_cov = None

        self.variable_nts_table_entries = None
        self.spec_indels_table_entries = None
        self.nonspec_indels_table_entries = None
        self.summed_indels_table_entries = None


    def process(self):
        """Orchestrate the steps needed to create contigs, profile and auxiliary databases."""
        self.sanity_check()
        filesnpaths.gen_output_directory(self.out_dir, delete_if_exists=self.overwrite_out_dest)

        self.load_trnaseq_dbs()

        self.form_seeds()

        filesnpaths.gen_output_directory(self.spec_out_dir)
        self.generate_contigs_database()
        self.generate_auxiliary_database('specific')

        self.set_sample_total_coverages()
        self.set_sample_overall_mean_coverages()
        self.set_sample_mean_coverages()
        self.set_sample_coverage_standard_deviations()
        self.set_sample_abundances()
        self.set_sample_detections()
        self.set_variable_nucleotides_table_entries()
        self.set_indels_table_entries()
        self.generate_profile_database('specific')

        if self.nonspec_out_dir:
            filesnpaths.gen_output_directory(self.nonspec_out_dir, delete_if_exists=self.overwrite_out_dest)
            self.generate_auxiliary_database('nonspecific')
            self.generate_profile_database('nonspecific')
        if self.combined_out_dir:
            filesnpaths.gen_output_directory(self.combined_out_dir, delete_if_exists=self.overwrite_out_dest)
            self.generate_auxiliary_database('combined')
            self.generate_profile_database('combined')
        if self.summed_out_dir:
            filesnpaths.gen_output_directory(self.summed_out_dir, delete_if_exists=self.overwrite_out_dest)
            self.generate_auxiliary_database('summed')
            self.generate_profile_database('summed')


    def sanity_check(self):
        """Check `anvi-merge-trnaseq` arguments."""
        for trnaseq_db_path in self.trnaseq_db_paths:
            utils.is_trnaseq_db(trnaseq_db_path)
        self.populate_trnaseq_dbs_info_dict()
        self.trnaseq_db_sample_ids = [trnaseq_db_info_dict['sample_id'] for trnaseq_db_info_dict in self.trnaseq_dbs_info_dict.values()]
        if len(self.trnaseq_dbs_info_dict) != len(set(self.trnaseq_db_sample_ids)):
            raise ConfigError("Sample IDs in each input tRNA-seq db must be unique. "
                              "This is not the case with your input. "
                              "Here are the sample names so you can see which ones occur more than once: "
                              f"'{', '.join(self.trnaseq_db_sample_ids)}'")
        self.num_trnaseq_dbs = len(self.trnaseq_db_sample_ids)

        self.check_trnaseq_db_versions()
        self.check_trnaseq_dbs_are_complete()

        self.out_dir = filesnpaths.check_output_directory(self.out_dir, ok_if_exists=self.overwrite_out_dest)
        self.out_dir = os.path.abspath(self.out_dir)

        self.contigs_db_path = os.path.join(self.out_dir, 'CONTIGS.db')
        self.contigs_db_hash = utils.get_random_hash()

        self.spec_out_dir = filesnpaths.check_output_directory(os.path.join(self.out_dir, 'SPECIFIC_COVERAGE'), ok_if_exists=self.overwrite_out_dest)
        self.spec_profile_db_path = os.path.join(self.spec_out_dir, 'PROFILE.db')
        self.spec_auxiliary_db_path = os.path.join(self.spec_out_dir, 'AUXILIARY-DATA.db')

        if not 1 <= self.num_threads <= multiprocessing.cpu_count():
            raise ConfigError(f"The number of threads to use must be a positive integer less than or equal to {multiprocessing.cpu_count()}. Try again!")

        self.set_treatment_preference()

        self.set_nonspecific_database_info()

        utils.check_sample_id(self.project_name)

        if self.descrip_path:
            filesnpaths.is_file_plain_text(self.descrip_path)
            self.descrip_path = os.path.abspath(self.descrip_path)
            self.descrip = open(self.descrip_path).read()

        if self.seed_limit == -1:
            self.seed_limit = MAXSIZE
        elif self.seed_limit < 1:
            raise ConfigError(f"{self.seed_limit} is an invalid value for `--max-reported-seed-seqs`. "
                              "To remove the limit on tRNA seeds reported to the contigs db, provide a value of -1. "
                              "Otherwise provide an integer greater than 0.")

        self.run.info("Input tRNA-seq dbs", ", ".join(self.trnaseq_db_paths))
        if self.preferred_treatment:
            self.run.info("Databases preferred for seed formation",
                          ", ".join([trnaseq_db_path for trnaseq_db_num, trnaseq_db_path in enumerate(self.trnaseq_db_paths)
                                     if trnaseq_db_num in self.preferred_trnaseq_db_nums]))
        self.run.info("Output directory", self.out_dir)


    def populate_trnaseq_dbs_info_dict(self):
        """Get the meta-data from the input tRNA-seq databases."""
        for trnaseq_db_path in self.trnaseq_db_paths:
            trnaseq_db = dbops.TRNASeqDatabase(trnaseq_db_path)
            self.trnaseq_dbs_info_dict[trnaseq_db_path] = trnaseq_db.meta


    def check_trnaseq_db_versions(self):
        if len(set([trnaseq_db_info_dict['version'] for trnaseq_db_info_dict in self.trnaseq_dbs_info_dict.values()])) > 1:
            trnaseq_db_version_report = "\n".join(
                [trnaseq_db_path + " : " + trnaseq_db_info_dict['version']
                 for trnaseq_db_path, trnaseq_db_info_dict in self.trnaseq_dbs_info_dict.items()])
            if anvio.FORCE:
                self.run.warning("Not all input tRNA-seq dbs have the same version number, but since you have used the `--force` flag, "
                                 "`anvi-merge-trnaseq` will proceed though this is dangerous and may lead to errors. "
                                 f"Here is the version number of each database:\n{trnaseq_db_version_report}")
            else:
                raise ConfigError("Not all input tRNA-seq dbs have the same version number. "
                                  f"Here is the version number of each db:\n{trnaseq_db_version_report}")


    def check_trnaseq_dbs_are_complete(self):
        """Check that `anvi-trnaseq` finished the input tRNA-seq databases."""
        incomplete_db_paths = []
        for trnaseq_db_path, trnaseq_db_info_dict in self.trnaseq_dbs_info_dict.items():
            trnaseq_db = dbops.TRNASeqDatabase(trnaseq_db_path)
            row_count_M = trnaseq_db.db.get_row_counts_from_table('modified')
            trnaseq_db.disconnect()

            # `anvi-trnaseq` writes `all_trimmed_placements_recorded` last. A database migrated from
            # an earlier version always has it, so also check the table of M, the last in that
            # version.
            if ('all_trimmed_placements_recorded' not in trnaseq_db_info_dict
                or 'count_M' not in trnaseq_db_info_dict
                or row_count_M < int(trnaseq_db_info_dict['count_M'])):
                incomplete_db_paths.append(trnaseq_db_path)

        if incomplete_db_paths:
            raise ConfigError("These tRNA-seq databases are incomplete: "
                              f"{', '.join(incomplete_db_paths)}. `anvi-trnaseq` is either still "
                              "working on them, or it was stopped before it finished. If it was "
                              "stopped, please run it again on these samples.")


    def set_treatment_preference(self):
        if not self.preferred_treatment:
            return

        input_treatments = [trnaseq_db_info_dict['treatment'] for trnaseq_db_info_dict in self.trnaseq_dbs_info_dict.values()]
        self.preferred_trnaseq_db_sample_ids = []
        self.preferred_trnaseq_db_nums = []
        if self.preferred_treatment not in input_treatments:
            raise ConfigError(f"You provided a preferred treatment type, {self.preferred_treatment}, "
                              "but it was not found in any of the input dbs, "
                              f"which were found to have the following treatments: {', '.join(input_treatments)}.")
        for trnaseq_db_num, treatment in enumerate(input_treatments):
            if self.preferred_treatment == treatment:
                self.preferred_trnaseq_db_sample_ids.append(self.trnaseq_db_sample_ids[trnaseq_db_num])
                self.preferred_trnaseq_db_nums.append(trnaseq_db_num)


    def set_nonspecific_database_info(self):
        self.nonspec_db_types = self.nonspec_output.split(',')
        for nonspec_db_type in self.nonspec_db_types:
            if nonspec_db_type not in ['nonspecific_db', 'combined_db', 'summed_db']:
                raise ConfigError("The nonspecific profile db types provided by `--nonspecific-output` are not recognized. "
                                  "The db types must be comma separated without spaces, e.g., 'nonspecific_db,combined_db,summed_db'. "
                                  f"Your argument was: {self.nonspec_output}'")

        if 'nonspecific_db' in self.nonspec_db_types:
            self.nonspec_out_dir = filesnpaths.check_output_directory(os.path.join(self.out_dir, 'NONSPECIFIC_COVERAGE'), ok_if_exists=self.overwrite_out_dest)
            self.nonspec_profile_db_path = os.path.join(self.nonspec_out_dir, 'PROFILE.db')
            self.nonspec_auxiliary_db_path = os.path.join(self.nonspec_out_dir, 'AUXILIARY-DATA.db')

        if 'combined_db' in self.nonspec_db_types:
            self.combined_out_dir = filesnpaths.check_output_directory(os.path.join(self.out_dir, 'COMBINED_COVERAGE'), ok_if_exists=self.overwrite_out_dest)
            self.combined_profile_db_path = os.path.join(self.combined_out_dir, 'PROFILE.db')
            self.combined_auxiliary_db_path = os.path.join(self.combined_out_dir, 'AUXILIARY-DATA.db')

        if 'summed_db' in self.nonspec_db_types:
            self.summed_out_dir = filesnpaths.check_output_directory(os.path.join(self.out_dir, 'SUMMED_COVERAGE'), ok_if_exists=self.overwrite_out_dest)
            self.summed_profile_db_path = os.path.join(self.summed_out_dir, 'PROFILE.db')
            self.summed_auxiliary_db_path = os.path.join(self.summed_out_dir, 'AUXILIARY-DATA.db')


    def load_trnaseq_dbs(self):
        """Load information from input tRNA-seq databases."""
        loaded_db_count = 0
        trnaseq_db_paths = self.trnaseq_db_paths
        num_trnaseq_db_paths = len(trnaseq_db_paths)
        pid = "Loading seq info from tRNA-seq dbs"
        self.progress.new(pid)
        self.progress.update(f"{loaded_db_count}/{num_trnaseq_db_paths} dbs loaded")

        manager = multiprocessing.Manager()
        input_queue = manager.Queue()
        output_queue_Nu_summaries = manager.Queue()
        output_queue_M_summaries = manager.Queue()
        processes = [multiprocessing.Process(target=trnaseq_db_loader,
                                args=(input_queue, output_queue_Nu_summaries, output_queue_M_summaries, self))
                     for _ in range(self.num_threads)]
        for p in processes:
            p.start()

        for trnaseq_db_path in trnaseq_db_paths:
            input_queue.put(trnaseq_db_path)

        poison_pill_count = 0
        dict_summaries_Nu = self.dict_summaries_Nu
        dict_summaries_M = self.dict_summaries_M
        empty = queue.Empty
        db_completion_dict = {}
        while poison_pill_count < len(trnaseq_db_paths) * 2:
            raise_if_process_failed(processes, "loading the tRNA-seq databases", self.progress)

            # For each input db, one poison pill is put at the end of the Nu queue and another at
            # the end of the M queue.
            try:
                summary_item = output_queue_Nu_summaries.get_nowait()
                try:
                    trnaseq_db_path, summary_Nu = summary_item
                    dict_summaries_Nu[trnaseq_db_path].append(summary_Nu)
                except ValueError:
                    # The poison pill indicates there are no more Nu to be retrieved.
                    trnaseq_db_path = summary_item
                    poison_pill_count += 1
                    try:
                        # The poison pill was already returned in the db's M queue, so all Nu and M
                        # have been retrieved, and the db has been fully processed.
                        db_completion_dict[trnaseq_db_path] += 1
                        loaded_db_count += 1
                        self.progress.update_pid(pid)
                        self.progress.update(f"{loaded_db_count}/{num_trnaseq_db_paths} dbs loaded")
                    except KeyError:
                        # The poison pill has not been returned in the db's M queue.
                        db_completion_dict[trnaseq_db_path] = 1
            except empty:
                pass # waiting on items in the Nu queue

            try:
                summary_item = output_queue_M_summaries.get_nowait()
                try:
                    trnaseq_db_path, summary_M = summary_item
                    dict_summaries_M[trnaseq_db_path].append(summary_M)
                except ValueError:
                    trnaseq_db_path = summary_item
                    poison_pill_count += 1
                    try:
                        db_completion_dict[trnaseq_db_path] += 1
                        loaded_db_count += 1
                        self.progress.update_pid(pid)
                        self.progress.update(f"{loaded_db_count}/{num_trnaseq_db_paths} dbs loaded")
                    except KeyError:
                        db_completion_dict[trnaseq_db_path] = 1
            except empty:
                pass # waiting on items in the M queue

        for p in processes:
            p.terminate()
            p.join()

        self.progress.end()


    def load_trnaseq_database_sequence_summaries(self, trnaseq_db_path):
        """Load necessary tRNA sequence data from the input tRNA-seq database.

        Unmodified normalized sequences and "modified" sequences, comprising clustered normalized
        sequences, are stored in distinct data structures.
        """
        trnaseq_db_num = list(self.trnaseq_dbs_info_dict.keys()).index(trnaseq_db_path)
        sample_id = self.trnaseq_db_sample_ids[trnaseq_db_num]

        trnaseq_db = dbops.TRNASeqDatabase(trnaseq_db_path)

        dict_N_summary = {} # Used to link N to M summaries

        # Load columns from the "normalized", "features", and "trimmed" tables.
        df_N = pd.merge(
            pd.DataFrame(
                trnaseq_db.db.get_some_columns_from_table('normalized', ', '.join(self.NORM_TABLE_COLS_OF_INTEREST)),
                columns=self.NORM_TABLE_COLS_OF_INTEREST
            ).set_index('name'),
            pd.merge(pd.DataFrame(
                        trnaseq_db.db.get_some_columns_from_table('feature', ', '.join(self.FEATURE_TABLE_COLS_OF_INTEREST)),
                        columns=self.FEATURE_TABLE_COLS_OF_INTEREST
                     ).set_index('name'),
                     pd.DataFrame(
                        trnaseq_db.db.get_some_columns_from_table('trimmed', ', '.join(self.TRIMMED_TABLE_COLS_OF_INTEREST)),
                        columns=self.TRIMMED_TABLE_COLS_OF_INTEREST
                     ).set_index('name'),
                     left_index=True,
                     right_index=True),
            left_index=True,
            right_index=True)

        FEATURE_INDEX_COLS_OF_INTEREST = self.FEATURE_INDEX_COLS_OF_INTEREST
        threshold_feature = self.feature_threshold + '_start'
        # The starts of both strands of the stem are recorded, so pick the start of the 5' strand.
        # Single strands, such as `fiveprime_acceptor_stem_sequence`, have one numerical start.
        is_threshold_feature_stem = self.feature_threshold.endswith('_stem')
        for info_N in df_N.itertuples():
            if info_N.id_info == 'indel_aligned':
                # Ignore Ni. The coverage of indels themselves is recorded in the parent M, but the
                # contribution of Ni to nt coverage is ignored. Inclusion of Ni would produce
                # numerous complications (e.g., they don't have feature profiles).
                continue

            summary_N = NormalizedSequenceSummary()
            summary_N.name = info_N.Index
            summary_N.sample_id = sample_id
            summary_N.mean_spec_cov = info_N.mean_specific_coverage
            # There is a trailing comma in the coverage strings.
            summary_N.spec_covs = np.fromiter(map(int, info_N.specific_coverages.split(',')[: -1]), int)
            summary_N.nonspec_covs = np.fromiter(map(int, info_N.nonspecific_coverages.split(',')[: -1]), int)
            summary_N.string = summary_N.db_string = info_N.sequence
            summary_N.anticodon_string = info_N.anticodon_sequence if info_N.anticodon_sequence else ''
            length_N = len(summary_N.string)
            summary_N.spec_nt_covs_dict = spec_nt_covs_dict = {nt: np.zeros(length_N, dtype=int) for nt in UNAMBIG_NTS}
            summary_N.nonspec_nt_covs_dict = nonspec_nt_covs_dict = {nt: np.zeros(length_N, dtype=int) for nt in UNAMBIG_NTS}
            for nt_pos, nt, spec_cov, nonspec_cov in zip(range(length_N), summary_N.string, summary_N.spec_covs, summary_N.nonspec_covs):
                spec_nt_covs_dict[nt][nt_pos] += spec_cov
                nonspec_nt_covs_dict[nt][nt_pos] += nonspec_cov

            length_5prime = info_N.num_extra_fiveprime
            summary_N.feature_dict = feature_dict = OrderedDict()
            for feature_index_col in FEATURE_INDEX_COLS_OF_INTEREST: # `trna_his_position_0_start`, etc.
                db_value = getattr(info_N, feature_index_col)
                if isinstance(db_value, str):
                    # The string contains the start indices of stem strands.
                    if length_5prime:
                        split_db_value = tuple(map(int, db_value.split(',')))
                        feature_dict[feature_index_col] = (split_db_value[0] - length_5prime, split_db_value[1] - length_5prime)
                    else:
                        feature_dict[feature_index_col] = tuple(map(int, db_value.split(',')))
                else:
                    try:
                        # N/A in numerical columns where the feature is not a stem load as `np.nan`.
                        # Represent missing feature indices as an impossibly negative number.
                        if np.isnan(db_value):
                            feature_dict[feature_index_col] = -1000
                        else:
                            feature_dict[feature_index_col] = int(db_value) - length_5prime
                    except TypeError:
                        # N/A in string columns where the feature is a stem load as `None`.
                        feature_dict[feature_index_col] = -1000

            # N that differ only by the 5'-G of tRNA-His join one seed through this string.
            if feature_dict['trna_his_position_0_start'] == 0:
                summary_N.string_without_his_position_0 = summary_N.string[1: ]
            else:
                summary_N.string_without_his_position_0 = summary_N.string

            db_value = getattr(info_N, threshold_feature)
            # Unlike feature indices, the threshold start is not shifted when N joins a longer seed,
            # as it only records whether the profile of N reaches the threshold feature.
            if is_threshold_feature_stem:
                summary_N.feature_threshold_start = int(db_value.split(',')[0]) - length_5prime if isinstance(db_value, str) else -1000
            else:
                # A column without any value loads as None rather than NaN.
                summary_N.feature_threshold_start = -1000 if pd.isna(db_value) else int(db_value) - length_5prime

            dict_N_summary[summary_N.name] = summary_N

        summaries_M = []
        for info_M in pd.DataFrame(
            trnaseq_db.db.get_some_columns_from_table('modified', ', '.join(self.MOD_TABLE_COLS_OF_INTEREST)),
            columns=self.MOD_TABLE_COLS_OF_INTEREST).set_index('name').itertuples():
            summary_M = ModifiedSequenceSummary()
            summary_M.name = info_M.Index
            summary_M.sample_id = sample_id
            # There is a trailing comma in the substitution and indel coverage and position strings.
            summary_M.sub_positions = np.fromiter(map(int, info_M.substitution_positions.split(',')[: -1]), int)
            summary_M.consensus_string = summary_M.db_consensus_string = consensus_string = info_M.consensus_sequence
            summary_M.has_removed_Nb = False

            # Make nt variability arrays covering every position in the seq. Start with arrays of
            # overall specific/nonspecific coverage with nonzero values for the nts found in the
            # consensus seq, and then correct the variable positions.
            seq_length = len(consensus_string)
            summary_M.spec_nt_covs_dict = spec_nt_covs_dict = {nt: np.zeros(seq_length, int) for nt in UNAMBIG_NTS}
            summary_M.nonspec_nt_covs_dict = nonspec_nt_covs_dict = {nt: np.zeros(seq_length, int) for nt in UNAMBIG_NTS}
            pos = 0
            for nt, spec_cov, nonspec_cov in zip(consensus_string,
                                                 info_M.specific_coverages.split(',')[: -1],
                                                 info_M.nonspecific_coverages.split(',')[: -1]):
                spec_nt_covs_dict[nt][pos] = spec_cov
                nonspec_nt_covs_dict[nt][pos] = nonspec_cov
                pos += 1
            for nt in UNAMBIG_NTS:
                sub_positions = summary_M.sub_positions
                for sub_pos, spec_nt_cov, nonspec_nt_cov in zip(
                    sub_positions,
                    map(int, getattr(info_M, 'substitution_' + nt + '_specific_coverage').split(',')[: -1]),
                    map(int, getattr(info_M, 'substitution_' + nt + '_nonspecific_coverage').split(',')[: -1])):
                    spec_nt_covs_dict[nt][sub_pos] = spec_nt_cov
                    nonspec_nt_covs_dict[nt][sub_pos] = nonspec_nt_cov

            if info_M.insertion_starts == ',':
                summary_M.insert_starts = np.zeros(0, dtype=int)
                summary_M.insert_strings = []
                summary_M.spec_insert_covs = np.zeros(0, dtype=int)
                summary_M.nonspec_insert_covs = np.zeros(0, dtype=int)
            else:
                summary_M.insert_starts = np.fromiter(map(int, info_M.insertion_starts.split(',')[: -1]), int)
                summary_M.insert_strings = list(info_M.insertion_seqs.split(',')[: -1])
                summary_M.spec_insert_covs = np.fromiter(map(int, info_M.insertion_specific_coverages.split(',')[: -1]), int)
                summary_M.nonspec_insert_covs = np.fromiter(map(int, info_M.insertion_nonspecific_coverages.split(',')[: -1]), int)

            if info_M.deletion_starts == ',':
                summary_M.del_starts = np.zeros(0, dtype=int)
                summary_M.del_lengths = []
                summary_M.spec_del_covs = np.zeros(0, dtype=int)
                summary_M.nonspec_del_covs = np.zeros(0, dtype=int)
            else:
                summary_M.del_starts = np.fromiter(map(int, info_M.deletion_starts.split(',')[: -1]), int)
                summary_M.del_lengths = list(map(int, info_M.deletion_lengths.split(',')[: -1]))
                summary_M.spec_del_covs = np.fromiter(map(int, info_M.deletion_specific_coverages.split(',')[: -1]), int)
                summary_M.nonspec_del_covs = np.fromiter(map(int, info_M.deletion_nonspecific_coverages.split(',')[: -1]), int)

            summary_M.summaries_Nb = summaries_Nb = []
            for name_Nb in info_M.names_of_normalized_seqs_without_indels.split(','):
                summary_Nb = dict_N_summary[name_Nb]

                # Cross-reference the M summary with summary objects of constituent Nb.
                summary_Nb.summary_M = summary_M
                summaries_Nb.append(summary_Nb)

                # Ensure that all constituent Nb have coverage arrays flush with those of M.
                if summary_Nb.spec_covs.size < seq_length:
                    elongation_5prime = np.zeros(seq_length - summary_Nb.spec_covs.size, int)
                    self.elongate_normalized_sequence_fiveprime(summary_Nb, elongation_5prime)

            summaries_M.append(summary_M)

        summaries_Nu = [summary_N for summary_N in dict_N_summary.values() if not summary_N.summary_M]

        return summaries_Nu, summaries_M


    def elongate_normalized_sequence_fiveprime(self, summary_N, elongation_5prime):
        """Seed sequences can be longer than the normalized sequences from the individual samples,
        requiring addition of empty positions in the normalized sequence coverage arrays at the 5'
        end and reindexing of features, as normalized (and modified) sequences are aligned from the
        3' end."""
        summary_N.spec_covs = np.concatenate([elongation_5prime, summary_N.spec_covs])
        summary_N.nonspec_covs = np.concatenate([elongation_5prime, summary_N.nonspec_covs])
        spec_nt_covs_dict = summary_N.spec_nt_covs_dict
        for nt, spec_covs in spec_nt_covs_dict.items():
            spec_nt_covs_dict[nt] = np.concatenate([elongation_5prime, spec_covs])
        nonspec_nt_covs_dict = summary_N.nonspec_nt_covs_dict
        for nt, nonspec_covs in nonspec_nt_covs_dict.items():
            nonspec_nt_covs_dict[nt] = np.concatenate([elongation_5prime, nonspec_covs])

        elongation_length = elongation_5prime.size
        new_feature_dict = OrderedDict()
        for feature, feature_index in summary_N.feature_dict.items():
            try:
                new_feature_dict[feature] = (feature_index[0] + elongation_length, feature_index[1] + elongation_length)
            except TypeError:
                # Missing features with an index of np.nan result in np.nan after addition.
                try:
                    new_feature_dict[feature] = feature_index + elongation_length
                except TypeError:
                    # `feature_index` is None rather than np.nan for a missing stem start index. For
                    # convenience, replace it with np.nan.
                    new_feature_dict[feature] = np.nan
        summary_N.feature_dict = new_feature_dict


    def form_seeds(self):
        """Form tRNA seeds through comparison of sequences from the input samples.

        Normalized sequences (N) are compared. These include N underlying modified sequences (M),
        called Nm, and N that are not part of M, called Nu.

        Modification-induced mutations (substitutions and indels) complicate seed formation. If N is
        shared identically (not as a subsequence) between samples, then N from the samples and any M
        that N are part of are combined into a single seed. The seed sequence is that of the longest
        N and need not be found in every sample.

        N that differ only by the 5'-G of tRNA-His count as identical, so one seed holds the forms
        of the tRNA with and without the G, and the G starts the seed. Whether the seed keeps the G
        is left to the coverage of the two forms in remove_contradicted_fiveprime_ends.

        It is a heuristic to exactly match N, rather than to check whether one N is a 3' subsequence
        of the other, or to instead compare underlying trimmed sequences making up N. This heuristic
        should not distort sample merging for the more abundant tRNA species, in particular, as
        these are most likely to be represented by reads spanning the full length of the tRNA,
        producing the same N."""
        pid = "Forming seed seqs from input samples"
        self.progress.new(pid)

        string_N_seed_dict = {}
        for trnaseq_db_num, trnaseq_db_path in enumerate(self.trnaseq_db_paths):
            sample_id = self.trnaseq_db_sample_ids[trnaseq_db_num]
            self.progress.update_pid(pid)
            self.progress.update(f"Adding {sample_id}")

            summaries_Nu = self.dict_summaries_Nu[trnaseq_db_path]
            summaries_M = self.dict_summaries_M[trnaseq_db_path]

            for summary_Nu in summaries_Nu:
                # Process Nu.
                string_Nu = summary_Nu.string
                try:
                    # Nu, or Nu with or without the 5'-G of tRNA-His, has already been found in
                    # another dataset.
                    seed = string_N_seed_dict[summary_Nu.string_without_his_position_0]
                except KeyError:
                    # Create a new seed based on Nu.
                    seed = SeedSequence()
                    seed.name = summary_Nu.name + '_' + sample_id
                    seed.string = string_Nu
                    seed.meets_feature_threshold = True if summary_Nu.feature_threshold_start >= 0 else False
                    seed.summaries_Nu = [summary_Nu]
                    seed.summaries_M = []
                    string_N_seed_dict[summary_Nu.string_without_his_position_0] = seed
                    continue

                if len(string_Nu) < len(seed.string):
                    # Nu is shorter than the existing seed. This implies that the seed was formed
                    # from a longer M in another dataset, or from N with the 5'-G of tRNA-His that
                    # Nu lacks. Extend Nu coverage arrays the needed amount at the 5' end.
                    elongation_5prime = np.zeros(len(seed.string) - len(string_Nu), int)
                    self.elongate_normalized_sequence_fiveprime(summary_Nu, elongation_5prime)
                elif len(string_Nu) > len(seed.string):
                    # Nu has the 5'-G of tRNA-His that the seed lacks, so the seed takes the
                    # sequence of Nu, as it would that of a longer M.
                    elongation_5prime = np.zeros(len(string_Nu) - len(seed.string), int)
                    for other_summary_Nu in seed.summaries_Nu:
                        self.elongate_normalized_sequence_fiveprime(other_summary_Nu, elongation_5prime)
                    for summary_M in seed.summaries_M:
                        self.elongate_modified_sequence_fiveprime(summary_M, elongation_5prime)
                    seed.name = summary_Nu.name + '_' + sample_id
                    seed.string = string_Nu
                    seed.meets_feature_threshold = True if summary_Nu.feature_threshold_start >= 0 else False
                seed.summaries_Nu.append(summary_Nu)

            for summary_M in summaries_M:
                # Find seeds from other datasets containing any of Nb forming the M under
                # consideration. If >1 seed is identified, they are merged.
                seed_dict = {}
                for summary_Nb in summary_M.summaries_Nb:
                    try:
                        # Nb is represented in another dataset.
                        seed = string_N_seed_dict[summary_Nb.string_without_his_position_0]
                    except KeyError:
                        continue
                    seed_dict[seed.name] = seed

                if not seed_dict:
                    # Create a new seed based on M.
                    seed = SeedSequence()
                    seed.name = summary_M.name + '_' + sample_id
                    seed.string = summary_M.consensus_string
                    seed.summaries_Nu = []
                    seed.summaries_M = []
                    seed.summaries_M.append(summary_M)
                    for summary_Nb in summary_M.summaries_Nb:
                        if summary_Nb.feature_threshold_start >= 0:
                            seed.meets_feature_threshold = True
                            break
                    else:
                        seed.meets_feature_threshold = False
                    for summary_Nb in summary_M.summaries_Nb:
                        string_N_seed_dict[summary_Nb.string_without_his_position_0] = seed
                    continue

                if len(seed_dict) == 1:
                    # M shares ≥1 Nb with 1 seed.
                    seed_name, seed = seed_dict.popitem()
                    if len(summary_M.consensus_string) < len(seed.string):
                        # M is shorter than the seed, so its coverage arrays must be extended with
                        # zeros at the 5' end.
                        elongation_5prime = np.zeros(len(seed.string) - len(summary_M.consensus_string), int)
                        self.elongate_modified_sequence_fiveprime(summary_M, elongation_5prime)
                    elif len(summary_M.consensus_string) > len(seed.string):
                        # M is longer than the seed, so the coverage arrays of N forming the seed
                        # must be extended with zeros at the 5' end.
                        elongation_5prime = np.zeros(len(summary_M.consensus_string) - len(seed.string), int)
                        for summary_Nu in seed.summaries_Nu:
                            self.elongate_normalized_sequence_fiveprime(summary_Nu, elongation_5prime)
                        for other_summary_M in seed.summaries_M:
                            self.elongate_modified_sequence_fiveprime(other_summary_M, elongation_5prime)
                        seed.name = summary_M.name + '_' + sample_id
                        seed.string = summary_M.consensus_string
                        for summary_Nb in summary_M.summaries_Nb:
                            if summary_Nb.feature_threshold_start >= 0:
                                seed.meets_feature_threshold = True
                                break
                        else:
                            seed.meets_feature_threshold = False
                    seed.summaries_M.append(summary_M)
                    for summary_Nb in summary_M.summaries_Nb:
                        string_N_seed_dict[summary_Nb.string_without_his_position_0] = seed
                    continue

                # To reach this point, M must map to >1 seed.
                sorted_seeds = sorted([seed for seed in seed_dict.values()], key=lambda seed: -len(seed.string))
                max_seed_length = len(sorted_seeds[0].string)
                length_M = len(summary_M.consensus_string)
                if length_M < max_seed_length:
                    # Extend coverage arrays of M.
                    elongation_5prime = np.zeros(max_seed_length - length_M, int)
                    self.elongate_modified_sequence_fiveprime(summary_M, elongation_5prime)

                    # Extend coverage arrays of shorter seeds now grouped with a longer seed.
                    for seed in seed_dict.values():
                        if len(seed.string) < max_seed_length:
                            elongation_5prime = np.zeros(max_seed_length - len(seed.string), int)
                            for summary_Nu in seed.summaries_Nu:
                                self.elongate_normalized_sequence_fiveprime(summary_Nu, elongation_5prime)
                            for other_summary_M in seed.summaries_M:
                                self.elongate_modified_sequence_fiveprime(other_summary_M, elongation_5prime)

                    new_seed = SeedSequence()
                    longest_seed = sorted_seeds[0]
                    new_seed.name = longest_seed.name
                    new_seed.string = longest_seed.string
                    new_seed.meets_feature_threshold = longest_seed.meets_feature_threshold
                elif length_M > max_seed_length:
                    # Extend coverage arrays of seeds.
                    for seed in seed_dict.values():
                        elongation_5prime = np.zeros(length_M - len(seed.string), int)
                        for summary_Nu in seed.summaries_Nu:
                            self.elongate_normalized_sequence_fiveprime(summary_Nu, elongation_5prime)
                        for other_summary_M in seed.summaries_M:
                            self.elongate_modified_sequence_fiveprime(other_summary_M, elongation_5prime)

                    new_seed = SeedSequence()
                    new_seed.name = summary_M.name + '_' + sample_id
                    new_seed.string = summary_M.consensus_string
                    for seed in seed_dict.values():
                        if seed.meets_feature_threshold:
                            new_seed.meets_feature_threshold = True
                            break
                    else:
                        for summary_Nb in summary_M.summaries_Nb:
                            if summary_Nb.feature_threshold_start >= 0:
                                new_seed.meets_feature_threshold = True
                                break
                        else:
                            new_seed.meets_feature_threshold = False
                else:
                    # M is the same length as the longest seed. Extend coverage arrays of shorter
                    # seeds now grouped with a longer seed.
                    for seed in seed_dict.values():
                        if len(seed.string) < max_seed_length:
                            elongation_5prime = np.zeros(max_seed_length - len(seed.string), int)
                            for summary_Nu in seed.summaries_Nu:
                                self.elongate_normalized_sequence_fiveprime(summary_Nu, elongation_5prime)
                            for other_summary_M in seed.summaries_M:
                                self.elongate_modified_sequence_fiveprime(other_summary_M, elongation_5prime)

                    new_seed = SeedSequence()
                    new_seed.name = summary_M.name + '_' + sample_id
                    new_seed.string = summary_M.consensus_string
                    if sorted_seeds[0].meets_feature_threshold:
                        new_seed.meets_feature_threshold = True
                    else:
                        for summary_Nb in summary_M.summaries_Nb:
                            if summary_Nb.feature_threshold_start >= 0:
                                new_seed.meets_feature_threshold = True
                                break
                        else:
                            new_seed.meets_feature_threshold = False

                # Now that all of the coverage arrays are reconciled in length, M and constituent N
                # of the matching seeds can be added to the new seed.
                new_seed.summaries_Nu = []
                new_seed.summaries_M = []
                for seed in seed_dict.values():
                    new_seed.summaries_Nu += seed.summaries_Nu
                    new_seed.summaries_M += seed.summaries_M
                new_seed.summaries_M.append(summary_M)

                for summary_Nu in new_seed.summaries_Nu:
                    string_N_seed_dict[summary_Nu.string_without_his_position_0] = new_seed
                for summary_M in new_seed.summaries_M:
                    for summary_Nb in summary_M.summaries_Nb:
                        string_N_seed_dict[summary_Nb.string_without_his_position_0] = new_seed

        self.progress.update_pid(pid)
        self.progress.update("...")
        # The seed references in the dict need to be dereplicated.
        seeds = list({seed.name: seed for seed in string_N_seed_dict.values()}.values())

        # Disregard seeds that do not reach the 5' feature threshold.
        seeds = [seed for seed in seeds if seed.meets_feature_threshold]

        self.progress.update_pid(pid)
        self.progress.update("Checking feature profiles")
        # The algorithm requires seq summaries sorted in descending order of seq length.
        for seed in seeds:
            seed.summaries_Nu = sorted([summary_Nu for summary_Nu in seed.summaries_Nu],
                                       key=lambda summary_Nu: -len(summary_Nu.string))
            seed.summaries_M = sorted([summary_M for summary_M in seed.summaries_M],
                                      key=lambda summary_M: -len(summary_M.consensus_string))
            for summary_M in seed.summaries_M:
                summary_M.summaries_Nb = sorted([summary_Nb for summary_Nb in summary_M.summaries_Nb],
                                                key=lambda summary_Nb: -len(summary_Nb.string))

        names_trimmed_seeds = set()
        for seed in seeds:
            # The 5' check below can remove Nu and M from the seed. Keep the full list, so that
            # reads of the removed sequences can still be counted for this seed in `assign_reads`.
            seed.original_summaries = seed.summaries_Nu + seed.summaries_M
            if self.remove_contradicted_fiveprime_ends(seed):
                names_trimmed_seeds.add(seed.name)
        seeds = [seed for seed in seeds if seed.meets_feature_threshold]


        self.progress.update_pid(pid)
        self.progress.update("Assigning anticodons")
        # Assign the anticodon by comparing the mean specific coverage of N comprising the seed, a
        # simpler approximation of extracting the anticodon coverage from each N.
        for seed in seeds:
            if not seed.summaries_M:
                # The seed is comprised entirely of Nu without unlike nts.
                seed.anticodon_string = seed.summaries_Nu[0].anticodon_string
                continue

            anticodon_cov_dict = defaultdict(int)
            for summary_Nu in seed.summaries_Nu:
                # Mean specific coverage does not include any 5' padding of zero coverage from the
                # formation of the seed.
                anticodon_cov_dict[summary_Nu.anticodon_string] += summary_Nu.mean_spec_cov
            for summary_M in seed.summaries_M:
                for summary_Nb in summary_M.summaries_Nb:
                    anticodon_cov_dict[summary_Nb.anticodon_string] += summary_Nb.mean_spec_cov

            seed.anticodon_string = sorted(anticodon_cov_dict.items(), key=lambda anticodon_item: -anticodon_item[1])[0][0]
        seeds = [seed for seed in seeds if seed.anticodon_string]
        if not seeds:
            self.progress.end()
            raise ConfigError("No tRNA seeds could be formed: none of the candidate seeds has an "
                              f"anticodon and reaches '{self.feature_threshold}', the feature set "
                              "by `--feature-threshold`.")


        self.progress.update_pid(pid)
        self.progress.update("Counting reads shared by seqs of a seed once")
        unplaced_sample_ids, removed_read_count, specific_read_count = self.count_shared_reads_once(seeds)


        # Reads can only be assigned if the databases of all samples record which seqs contain them.
        if not unplaced_sample_ids:
            self.progress.update_pid(pid)
            self.assign_reads(seeds)


        self.progress.update_pid(pid)
        self.progress.update("Calculating coverages")
        self.sample_total_mean_spec_cov_dict = sample_total_mean_spec_cov_dict = defaultdict(int)
        self.sample_total_discriminator_spec_cov_dict = sample_total_discriminator_spec_cov_dict = defaultdict(int)
        for seed in seeds:
            # Find specific coverages of M by summing specific coverages of nts.
            for summary_M in seed.summaries_M:
                summary_M.spec_covs = np.array([covs for covs in summary_M.spec_nt_covs_dict.values()]).sum(axis=0)

            # Sum specific coverages from each seq comprising a seed. Calculate the mean specific
            # coverage of the seed.
            seed.total_spec_covs = np.zeros(len(seed.string), int)
            for summary_Nu in seed.summaries_Nu:
                seed.total_spec_covs += summary_Nu.spec_covs
                sample_total_mean_spec_cov_dict[summary_Nu.sample_id] += summary_Nu.mean_spec_cov
                sample_total_discriminator_spec_cov_dict[summary_Nu.sample_id] += summary_Nu.spec_covs[-1]
            for summary_M in seed.summaries_M:
                seed.total_spec_covs += summary_M.spec_covs
                sample_total_mean_spec_cov_dict[summary_M.sample_id] += summary_M.spec_covs.mean()
                sample_total_discriminator_spec_cov_dict[summary_M.sample_id] += summary_M.spec_covs[-1]

            seed.total_mean_spec_cov = seed.total_spec_covs.mean()
        # Select the top seeds by specific coverage.
        seeds = sorted(seeds, key=lambda seed: -seed.total_mean_spec_cov)[: self.seed_limit]


        for seed in seeds:
            # Find nonspecific coverages of M by summing nonspecific coverage of nts.
            for summary_M in seed.summaries_M:
                summary_M.nonspec_covs = np.array([covs for covs in summary_M.nonspec_nt_covs_dict.values()]).sum(axis=0)

            # Sum nonspecific coverages from each seq comprising a seed. Calculate the mean
            # nonspecific coverage of the seed.
            seed.total_nonspec_covs = np.zeros(len(seed.string), int)
            for summary_Nu in seed.summaries_Nu:
                seed.total_nonspec_covs += summary_Nu.nonspec_covs
            for summary_M in seed.summaries_M:
                nonspec_nt_covs = np.array([covs for covs in summary_M.nonspec_nt_covs_dict.values()])
                seed.total_nonspec_covs += nonspec_nt_covs.sum(axis=0)

            seed.total_mean_nonspec_cov = seed.total_nonspec_covs.mean()


        # The consensus sequence of a seed consists of the nts with the maximum specific coverage
        # summed across constituent sequences. When certain tRNA-seq treatments are preferred (e.g.,
        # demethylase), the chosen nts at substitution sites are on the basis of seqs from preferred
        # samples.
        for seed in seeds:
            if not seed.summaries_M:
                # The seed is comprised entirely of Nu, which must be subsequences of one another,
                # so there is no variation in nt composition at any position. The sequence string
                # was already assigned and does not need to be altered.
                continue

            total_nt_cov_dict = {nt: np.zeros(len(seed.string), int) for nt in UNAMBIG_NTS}
            for summary_Nu in seed.summaries_Nu:
                for nt in UNAMBIG_NTS:
                    total_nt_cov_dict[nt] += summary_Nu.spec_nt_covs_dict[nt]
            for summary_M in seed.summaries_M:
                for nt in UNAMBIG_NTS:
                    total_nt_cov_dict[nt] += summary_M.spec_nt_covs_dict[nt]

            seed.string = ''.join([INT_NT_DICT[i + 1] for i in np.argmax(np.array([total_nt_cov_dict[nt] for nt in UNAMBIG_NTS]), axis=0)])
        self.seeds = seeds
        self.total_seed_length = sum([len(seed.string) for seed in seeds])

        self.set_sample_covs()
        self.progress.update_pid(pid)
        self.progress.update("Setting mod-induced substitutions")
        self.set_substitutions()
        # Set GC fractions after `set_substitutions`, which can change seed strings.
        for seed in seeds:
            seed.gc_fraction = sum([1 for nt in seed.string if nt == 'C' or nt == 'G']) / len(seed.string)
        self.progress.update_pid(pid)
        self.progress.update("Setting mod-induced indels")
        self.set_sample_indels()

        self.progress.end()
        self.run.info("Candidate seeds trimmed for feature conflicts", len(names_trimmed_seeds), nl_before=1)
        self.run.info("Repeated counts of reads removed from seeds", removed_read_count)
        self.run.info("Shared reads made specific to a seed", specific_read_count, nl_after=1)
        if unplaced_sample_ids:
            self.run.warning("The tRNA-seq dbs of the following samples were migrated from an earlier version, "
                             "so they lack the record of which seqs contain each read. A seed containing more than one "
                             "seq from one of these samples counts shared reads once per seq as nonspecific coverage, "
                             "even if no other seed holds them. Also, reads were not assigned to seeds in any sample, "
                             "so `anvi-tabulate-trnaseq` will leave the columns for assigned and own reads empty. "
                             "Rerun `anvi-trnaseq` on these samples to count each read once: "
                             f"{', '.join(unplaced_sample_ids)}")


    def remove_contradicted_fiveprime_ends(self, seed):
        """Remove the longest normalized sequences (N) of a seed, or trim the 5'-G of tRNA-His from
        them, while shorter N with enough coverage contradict their 5' end, then set the feature
        profile of the seed and whether it meets the feature threshold. Nu, M, and the Nb of each M
        must be sorted in descending order of length.

        Reads with extra 5' nts beyond the acceptor stem sometimes generate false positive tRNA
        feature profiles. These erroneous profiles shoehorn the 5' extra nts into the profile
        through nt accommodation in variable-length sections of the profile, such as the D loop. A
        shorter N with a correct profile then places the 5' end of the tRNA, nt 1 or the 5'-G of
        tRNA-His, after the first nt of the seed, as N are aligned at their 3' ends.

        Shorter N can be artifacts too. A modification-induced deletion, for example, can make a
        read's profile place the 5' end of the tRNA too far 3'. Coverage therefore settles the
        conflict. N are aligned at their 3' ends, so the profile of each shorter N implies where in
        the seed the tRNA starts. If that start is the first nt of the seed, the shorter N agrees
        with the longest N. This includes reads missing nt 1, whose profiles still infer where nt 1
        would be. If that start falls further into the seed, the shorter N implies that the longest
        N carry extra 5' nts, and it contradicts them. The longest N are removed only if the
        coverage of the contradicting N is at least CONTRADICTION_COVERAGE_RATIO times that of the
        longest N and the agreeing N together.

        N lacking only the 5'-G of tRNA-His contradict longest N with it like any other shorter N:
        the tRNA-His of some lineages lack the 5'-G, and reads of other tRNAs with an extra 5' G and
        a misread anticodon, as in tRNA-Gln, can be profiled as tRNA-His. Longest N with the 5'-G
        are not removed when contradicted, but trimmed of the G, which keeps their reads in the seed
        with the G as an extra 5' nt.

        Returns
        =======
        bool
            True if N were removed from the seed or trimmed.
        """
        removed_N = False
        while True:
            seed_length = len(seed.string)
            summaries_N = seed.summaries_Nu + [summary_Nb for summary_M in seed.summaries_M
                                               for summary_Nb in summary_M.summaries_Nb]
            longest_summaries_N = [summary_N for summary_N in summaries_N
                                   if len(summary_N.string) == seed_length]

            supporting_cov = sum([summary_N.mean_spec_cov for summary_N in longest_summaries_N])
            contradicting_cov = 0
            for summary_N in summaries_N:
                if len(summary_N.string) == seed_length:
                    continue
                feature_dict = summary_N.feature_dict
                # Missing features have impossibly negative indices.
                fiveprime_start = feature_dict['trna_his_position_0_start']
                if fiveprime_start < 0:
                    fiveprime_start = feature_dict['fiveprime_acceptor_stem_sequence_start']
                if fiveprime_start == 0:
                    supporting_cov += summary_N.mean_spec_cov
                elif fiveprime_start > 0:
                    contradicting_cov += summary_N.mean_spec_cov

            required_cov = self.CONTRADICTION_COVERAGE_RATIO * supporting_cov
            if not contradicting_cov or contradicting_cov < required_cov:
                break

            removed_N = True
            # N with the 5'-G of tRNA-His stay in the seed with strings lacking it, and the cut
            # below removes the G from their coverage.
            trimmed_summaries_N = [summary_N for summary_N in longest_summaries_N
                                   if summary_N.feature_dict['trna_his_position_0_start'] == 0]
            for summary_N in trimmed_summaries_N:
                summary_N.string = summary_N.string[1: ]
            seed.summaries_Nu = [summary_Nu for summary_Nu in seed.summaries_Nu
                                 if len(summary_Nu.string) < seed_length]
            for summary_M in seed.summaries_M:
                summaries_Nb = []
                for summary_Nb in summary_M.summaries_Nb:
                    if len(summary_Nb.string) < seed_length:
                        summaries_Nb.append(summary_Nb)
                        continue
                    # The coverage of M also includes that of Ni, which are not tracked, so remove
                    # the coverage of the Nb rather than summing that of the remaining Nb. M counts
                    # each read once, and nonspecific reads of the Nb can be in the remaining
                    # members, so only specific coverage is removed.
                    for nt in UNAMBIG_NTS:
                        summary_M.spec_nt_covs_dict[nt] -= summary_Nb.spec_nt_covs_dict[nt]
                    summary_M.has_removed_Nb = True
                summary_M.summaries_Nb = summaries_Nb
            seed.summaries_M = [summary_M for summary_M in seed.summaries_M
                                if summary_M.summaries_Nb]

            # Adjust the attributes of Nu, M, and Nb summary objects that depend upon seed length:
            # coverage array lengths, feature indices, indel information (some indels may now be
            # removed from M).
            max_length_Nu = len(seed.summaries_Nu[0].string) if seed.summaries_Nu else 0
            max_length_M = max([len(summary_M.summaries_Nb[0].string)
                                for summary_M in seed.summaries_M], default=0)
            new_seed_length = max(max_length_Nu, max_length_M)
            cut_length = seed_length - new_seed_length
            for summary_Nu in seed.summaries_Nu:
                self.shorten_normalized_sequence_fiveprime(summary_Nu, cut_length)
            for summary_M in seed.summaries_M:
                self.shorten_modified_sequence_fiveprime(summary_M, cut_length)
            for summary_N in trimmed_summaries_N:
                # The G is now an extra 5' nt of the reads, outside the profile and mean coverage.
                summary_N.feature_dict['trna_his_position_0_start'] = -1000
                summary_N.feature_dict['trna_his_position_0_stop'] = -1000
                summary_N.mean_spec_cov = summary_N.spec_covs.mean()

            if max_length_Nu == new_seed_length:
                seed.string = seed.summaries_Nu[0].string
            else:
                # Consensus sequences of M now span the seed even where their Nb do not, so take one
                # from an M with an Nb spanning the seed.
                for summary_M in seed.summaries_M:
                    if len(summary_M.summaries_Nb[0].string) == new_seed_length:
                        seed.string = summary_M.consensus_string
                        break

        # The seed takes the profile of its first longest N, Nu before Nb.
        first_longest_summary_N = longest_summaries_N[0]
        seed.feature_dict = first_longest_summary_N.feature_dict
        if first_longest_summary_N.feature_threshold_start < 0:
            seed.meets_feature_threshold = False

        return removed_N


    def count_shared_reads_once(self, seeds):
        """Count the reads of each trimmed seq (T) only once in a seed.

        A seed can have several Nu and M from the same sample. If they share a T, each of them
        counts its reads as nonspecific coverage, so the seed has the reads more than once. The
        `trimmed_placements` table of the tRNA-seq database lists the Nu and M that T is in and
        where they count it. The reads are kept in the first M of the seed that counts them, or in
        the first Nu if no M does, and are removed from the other seqs.

        The reads that are kept become specific to the seed if every Nu and M that T is in belongs
        to the seed. They stay nonspecific if one of these seqs is in another seed or in none, as
        when its seed was dropped for lacking an anticodon. They also stay nonspecific if the 5'
        check removed Nb from an M that T is in, because T may also be in one of those Nb. An Nc
        that did not join M can have T, too, but it is not considered, because it does not count as
        tRNA and is not in the database.

        Returns
        =======
        list
            Samples with tRNA-seq databases that were migrated from an earlier version and so do not
            record which seqs share T. Their reads are counted as before.

        int
            Number of reads removed from the nonspecific coverage of seqs, counted once per seq.

        int
            Number of reads moved from nonspecific to specific coverage.
        """
        # Find the seed containing each Nu and M of a sample, and the order of the seq in the seed.
        sample_seq_seed_dict = {sample_id: {} for sample_id in self.trnaseq_db_sample_ids}
        sample_ids_with_shared_seeds = set()
        for seed in seeds:
            sample_seq_count_dict = defaultdict(int)
            for seq_order, summary in enumerate(seed.summaries_M + seed.summaries_Nu):
                sample_seq_seed_dict[summary.sample_id][summary.name] = (seed, seq_order, summary)
                sample_seq_count_dict[summary.sample_id] += 1
            for sample_id, seq_count in sample_seq_count_dict.items():
                if seq_count > 1:
                    sample_ids_with_shared_seeds.add(sample_id)

        unplaced_sample_ids = []
        removed_read_count = 0
        specific_read_count = 0
        for trnaseq_db_path, sample_id in zip(self.trnaseq_db_paths, self.trnaseq_db_sample_ids):
            trnaseq_db_info_dict = self.trnaseq_dbs_info_dict[trnaseq_db_path]
            if not int(trnaseq_db_info_dict['all_trimmed_placements_recorded']):
                unplaced_sample_ids.append(sample_id)
                continue
            if sample_id not in sample_ids_with_shared_seeds:
                continue

            trnaseq_db = dbops.TRNASeqDatabase(trnaseq_db_path)
            placements_dict = defaultdict(list)
            for name_T, *placement in trnaseq_db.db.get_table_as_list_of_tuples('trimmed_placements'):
                placements_dict[name_T].append(placement)
            T_info_dict = {name_T: (read_count, string_T) for name_T, read_count, string_T in
                           trnaseq_db.db.get_some_columns_from_table(
                               'trimmed', 'name, read_count, sequence',
                               where_clause="id_info != 'indel_aligned' AND name IN (SELECT trimmed_name FROM trimmed_placements)")}
            trnaseq_db.disconnect()

            seq_seed_dict = sample_seq_seed_dict[sample_id]
            for name_T, placements in placements_dict.items():
                seed_placements_dict = defaultdict(list)
                for name_seq, start, stop, cigar in placements:
                    try:
                        seed, seq_order, summary = seq_seed_dict[name_seq]
                    except KeyError:
                        # The seq is in no seed.
                        continue
                    seed_placements_dict[seed].append((seq_order, summary, start, stop, cigar))

                for seed_placements in seed_placements_dict.values():
                    if len(seed_placements) == 1:
                        continue

                    # The start is None if M does not count the reads of T.
                    counted_placements = [placement for placement in seed_placements if placement[2] is not None]
                    if not counted_placements:
                        continue

                    read_count, string_T = T_info_dict[name_T]
                    counted_placements.sort(key=lambda placement: placement[0])
                    for _, summary, start, stop, cigar in counted_placements[1: ]:
                        self.remove_placed_reads(summary, start, stop, cigar, string_T, read_count)
                        removed_read_count += read_count

                    if len(seed_placements) < len(placements):
                        continue
                    if any(isinstance(summary, ModifiedSequenceSummary) and summary.has_removed_Nb
                           for _, summary, _, _, _ in seed_placements):
                        continue
                    _, summary, start, stop, cigar = counted_placements[0]
                    self.remove_placed_reads(summary, start, stop, cigar, string_T, read_count, make_specific=True)
                    specific_read_count += read_count

        return unplaced_sample_ids, removed_read_count, specific_read_count


    def remove_placed_reads(self, summary, start, stop, cigar, string_T, read_count, make_specific=False):
        """Remove the reads of a T from the nonspecific coverage of a Nu or M in a seed, and add
        them to its specific coverage if requested.

        The start and stop of T are positions of the seq in the tRNA-seq database. The seq may have
        been extended or cut at its 5' end to fit the seed, which shifts these positions. If there
        is no CIGAR string, T has no indels and its 3' end is at the stop.

        M has the coverage of each nt at substitution positions. At other positions, all coverage is
        assigned to the nt of the consensus seq. M also counts the reads with each indel."""
        is_M = isinstance(summary, ModifiedSequenceSummary)
        if is_M:
            db_string = summary.db_consensus_string
            sub_positions = set(summary.sub_positions)
        else:
            db_string = summary.db_string
            sub_positions = set()
        spec_nt_covs_dict = summary.spec_nt_covs_dict
        nonspec_nt_covs_dict = summary.nonspec_nt_covs_dict
        offset = len(nonspec_nt_covs_dict['A']) - len(db_string)

        if cigar is None:
            cigar = f'{len(string_T) - (stop - start)}S{stop - start}M'
        pos_T = 0
        pos_db = start
        for length, operation in re.findall(r'(\d+)([SMID])', cigar):
            length = int(length)
            # Positions and indels cut from the 5' end of the seq in the seed are skipped.
            seed_pos = pos_db + offset
            if operation == 'M':
                for index in range(max(-seed_pos, 0), length):
                    nt = string_T[pos_T + index] if seed_pos + index in sub_positions else db_string[pos_db + index]
                    nonspec_nt_covs_dict[nt][seed_pos + index] -= read_count
                    if make_specific:
                        spec_nt_covs_dict[nt][seed_pos + index] += read_count
            elif operation == 'I' and seed_pos > 0:
                # M records an insertion at the position of the nt on its 5' side.
                insertions = list(zip(summary.insert_starts, summary.insert_strings))
                insert_index = insertions.index((seed_pos - 1, string_T[pos_T: pos_T + length]))
                summary.nonspec_insert_covs[insert_index] -= read_count
                if make_specific:
                    summary.spec_insert_covs[insert_index] += read_count
            elif operation == 'D' and seed_pos >= 0:
                deletions = list(zip(summary.del_starts, summary.del_lengths))
                del_index = deletions.index((seed_pos, length))
                summary.nonspec_del_covs[del_index] -= read_count
                if make_specific:
                    summary.spec_del_covs[del_index] += read_count

            if operation != 'D':
                pos_T += length
            if operation in 'MD':
                pos_db += length

        if not is_M:
            seed_start = max(start + offset, 0)
            seed_stop = stop + offset
            if seed_stop > seed_start:
                summary.nonspec_covs[seed_start: seed_stop] -= read_count
                if make_specific:
                    summary.spec_covs[seed_start: seed_stop] += read_count
                    # The mean excludes positions added to the 5' end of Nu in the seed.
                    summary.mean_spec_cov = summary.spec_covs[-len(summary.string): ].mean()


    def assign_reads(self, seeds):
        """Assign the reads of each sample to seeds, counting no read more than once.

        Many reads are 3' fragments that are in several seeds. Specific coverage leaves these reads
        out, and nonspecific coverage counts them in each of the seeds. Both therefore depend on how
        long the reads of a sample are, and not only on the amounts of its tRNAs. Assigned reads are
        better suited to compare the amount of a tRNA between samples.

        Reads with the same trimmed seq (T) are assigned together. They could come from any tRNA that
        ends with T, so T is said to fit each seed that has a normalized seq (N) ending with T. The
        N of all samples are considered, not only those of the sample with the reads. Otherwise, the
        same T could fit different seeds in different samples, and the seeds could not be compared
        between samples. N with indels (Ni) are not considered, because an indel can make an N
        identical to part of another tRNA.

        If T fits one seed, all of its reads are assigned to this seed. These are called the own
        reads of the seed.

        If T fits several seeds, its reads are divided among them. The longer reads of the sample
        show how abundant the seeds are, since they fit fewer seeds. T are therefore processed from
        longest to shortest, and the reads of each T are divided in proportion to the longer reads
        ending with T that were already assigned to each seed. For example, if 30 of these longer
        reads were assigned to one seed and 10 to another, the first gets 3/4 of the reads of T.

        If the sample has no longer reads ending with T, the reads are divided in proportion to the
        own reads of the seeds, summed over all samples. If the seeds have no own reads either, the
        reads of T are not counted."""
        string_seed_nums_dict = defaultdict(set)
        sample_seq_seed_num_dict = {sample_id: {} for sample_id in self.trnaseq_db_sample_ids}
        for seed_num, seed in enumerate(seeds):
            for summary in seed.original_summaries:
                sample_seq_seed_num_dict[summary.sample_id][summary.name] = seed_num
            for summary_N in seed.summaries_Nu + [summary_Nb for summary_M in seed.summaries_M
                                                  for summary_Nb in summary_M.summaries_Nb]:
                string_seed_nums_dict[summary_N.db_string[::-1]].add(seed_num)

        # Reads without longer reads are divided by the own reads of all samples. Own reads do not
        # depend on how other reads are divided, so they are counted in a first round.
        sample_own_read_counts_dict = {}
        total_own_read_counts = Counter()
        for trnaseq_db_path, sample_id in zip(self.trnaseq_db_paths, self.trnaseq_db_sample_ids):
            self.progress.update(f"Counting own reads of {sample_id}")
            _, own_read_counts = self.assign_sample_reads(
                trnaseq_db_path, string_seed_nums_dict, sample_seq_seed_num_dict[sample_id],
                Counter())
            sample_own_read_counts_dict[sample_id] = own_read_counts
            total_own_read_counts.update(own_read_counts)

        sample_assigned_read_counts_dict = {}
        for trnaseq_db_path, sample_id in zip(self.trnaseq_db_paths, self.trnaseq_db_sample_ids):
            self.progress.update(f"Assigning reads of {sample_id}")
            assigned_read_counts, _ = self.assign_sample_reads(
                trnaseq_db_path, string_seed_nums_dict, sample_seq_seed_num_dict[sample_id],
                total_own_read_counts)
            sample_assigned_read_counts_dict[sample_id] = assigned_read_counts

        for seed_num, seed in enumerate(seeds):
            seed.sample_assigned_read_count_dict = {
                sample_id: assigned_read_counts[seed_num]
                for sample_id, assigned_read_counts in sample_assigned_read_counts_dict.items()}
            seed.sample_own_read_count_dict = {
                sample_id: own_read_counts[seed_num]
                for sample_id, own_read_counts in sample_own_read_counts_dict.items()}
        self.sample_total_assigned_read_count_dict = {
            sample_id: sum(assigned_read_counts.values())
            for sample_id, assigned_read_counts in sample_assigned_read_counts_dict.items()}


    def assign_sample_reads(self, trnaseq_db_path, string_seed_nums_dict, seq_seed_num_dict, total_own_read_counts):
        """Assign the reads of a sample to seeds.

        Where the reads of a trimmed seq (T) go depends on whether T fits a seed.

        1. The seq of T is usually the same as the 3' end of a Nu or Nb in one or more seeds. Its
           reads are assigned to all of these seeds, as explained in `assign_reads`.
        2. Some T do not match any Nu or Nb in this way, for example because they have an indel or
           do not reach the 3' end of the tRNA. They are still in a seed if `anvi-trnaseq` made them
           part of a Nu or M that is in the seed, and their reads are own reads of this seed. If
           there are several such seeds, the reads are divided as in the first case. If there are
           none, they are not counted.

        Parameters
        ==========
        trnaseq_db_path : str
            Path to the tRNA-seq database of the sample.

        string_seed_nums_dict : dict
            Numbers of the seeds with each Nu and Nb from any sample. The keys are reversed strings.

        seq_seed_num_dict : dict
            Number of the seed with each Nu and M from this sample. The keys are names.

        total_own_read_counts : Counter
            Own reads of each seed in all samples, by which reads without longer reads are divided.
            If it is empty, these reads are not assigned.

        Returns
        =======
        Counter
            Reads assigned to each seed.

        Counter
            Own reads of each seed.
        """
        trnaseq_db = dbops.TRNASeqDatabase(trnaseq_db_path)
        T_names_seqs_dict = defaultdict(list)
        for name_T, name_seq in trnaseq_db.db.get_some_columns_from_table(
            'trimmed_placements', 'trimmed_name, sequence_name'):
            T_names_seqs_dict[name_T].append(name_seq)
        # T with the same string can be in different seqs. The reads of Ti are also in other rows.
        string_T_dict = defaultdict(list)
        for name_T, read_count, string_T in trnaseq_db.db.get_some_columns_from_table(
            'trimmed', 'name, read_count, sequence', where_clause="id_info != 'indel_aligned'"):
            string_T_dict[string_T[::-1]].append((read_count, T_names_seqs_dict[name_T]))
        trnaseq_db.disconnect()

        own_read_counts = Counter()
        # In descending order of the reversed strings, each string comes right after the strings
        # that end with it. The stack has these strings, each with its seeds and the reads of T that
        # end with it. They are combined for the shorter string.
        stack = []
        for reversed_string in sorted({*string_seed_nums_dict, *string_T_dict}, reverse=True):
            fitting_seed_nums = set(string_seed_nums_dict.get(reversed_string, ()))
            longer_read_counts = Counter()
            while stack and stack[-1][0].startswith(reversed_string):
                _, longer_seed_nums, read_counts = stack.pop()
                fitting_seed_nums |= longer_seed_nums
                longer_read_counts.update(read_counts)

            read_counts = longer_read_counts.copy()
            for read_count, names_seqs in string_T_dict.get(reversed_string, ()):
                seed_nums = fitting_seed_nums or {seq_seed_num_dict[name_seq]
                                                  for name_seq in names_seqs
                                                  if name_seq in seq_seed_num_dict}
                if len(seed_nums) == 1:
                    seed_num = next(iter(seed_nums))
                    own_read_counts[seed_num] += read_count
                    read_counts[seed_num] += read_count
                elif not self.divide_reads(read_count, seed_nums, longer_read_counts, read_counts):
                    self.divide_reads(read_count, seed_nums, total_own_read_counts, read_counts)
            stack.append((reversed_string, fitting_seed_nums, read_counts))

        assigned_read_counts = Counter()
        for *_, read_counts in stack:
            assigned_read_counts.update(read_counts)

        return assigned_read_counts, own_read_counts


    def divide_reads(self, read_count, seed_nums, other_read_counts, assigned_read_counts):
        """Divide reads among seeds in proportion to other reads of the seeds, and add them to the
        reads assigned to the seeds. Return False if the seeds have no other reads."""
        total_other_read_count = sum(other_read_counts[seed_num] for seed_num in seed_nums)
        if not total_other_read_count:
            return False

        for seed_num in seed_nums:
            seed_fraction = other_read_counts[seed_num] / total_other_read_count
            assigned_read_counts[seed_num] += read_count * seed_fraction
        return True


    def elongate_modified_sequence_fiveprime(self, summary_M, elongation_5prime):
        """Seed sequences can be longer than the normalized sequences from the individual samples,
        requiring addition of empty positions in the normalized sequence coverage arrays at the 5'
        end, as normalized (and modified) sequences are aligned from the 3' end."""
        for summary_Nb in summary_M.summaries_Nb:
            self.elongate_normalized_sequence_fiveprime(summary_Nb, elongation_5prime)

        elongation_length = elongation_5prime.size
        # The positions of substitutions are recorded in the seed sequence index.
        summary_M.sub_positions += elongation_length
        for nt in UNAMBIG_NTS:
            summary_M.spec_nt_covs_dict[nt] = np.concatenate([elongation_5prime, summary_M.spec_nt_covs_dict[nt]])
            summary_M.nonspec_nt_covs_dict[nt] = np.concatenate([elongation_5prime, summary_M.nonspec_nt_covs_dict[nt]])
        summary_M.insert_starts += elongation_length
        summary_M.del_starts += elongation_length


    def shorten_normalized_sequence_fiveprime(self, summary_N, reduction_5prime):
        """Remove some 5' nucleotides from the normalized sequence and recompute certain
        attributes."""
        new_feature_dict = {}
        for feature, feature_index in summary_N.feature_dict.items():
            try:
                new_feature_dict[feature] = feature_index - reduction_5prime
            except TypeError:
                new_feature_dict[feature] = (feature_index[0] - reduction_5prime, feature_index[1] - reduction_5prime)
        summary_N.feature_dict = new_feature_dict

        summary_N.spec_covs = summary_N.spec_covs[reduction_5prime: ]
        summary_N.nonspec_covs = summary_N.nonspec_covs[reduction_5prime: ]

        spec_nt_covs_dict = summary_N.spec_nt_covs_dict
        for nt, spec_covs in summary_N.spec_nt_covs_dict.items():
            spec_nt_covs_dict[nt] = spec_covs[reduction_5prime: ]
        nonspec_nt_covs_dict = summary_N.nonspec_nt_covs_dict
        for nt, spec_covs in summary_N.nonspec_nt_covs_dict.items():
            nonspec_nt_covs_dict[nt] = spec_covs[reduction_5prime: ]


    def shorten_modified_sequence_fiveprime(self, summary_M, reduction_5prime):
        """Remove some 5' nucleotides from the modified sequence and recompute certain
        attributes."""
        for summary_Nb in summary_M.summaries_Nb:
            self.shorten_normalized_sequence_fiveprime(summary_Nb, reduction_5prime)

        sub_positions = summary_M.sub_positions - reduction_5prime
        summary_M.sub_positions = sub_positions[sub_positions >= 0]

        # The following indel adjustments are very crude because Ni are not currently tracked.
        if summary_M.insert_starts.size:
            insert_starts = summary_M.insert_starts - reduction_5prime
            retained_insert_indices = np.where(insert_starts >= 0)[0]
            summary_M.insert_starts = insert_starts[retained_insert_indices]
            if retained_insert_indices.size:
                first_retained_insert_index = retained_insert_indices[0]
                summary_M.insert_strings = summary_M.insert_strings[first_retained_insert_index: ]
                summary_M.spec_insert_covs = summary_M.spec_insert_covs[first_retained_insert_index: ]
                summary_M.nonspec_insert_covs = summary_M.nonspec_insert_covs[first_retained_insert_index: ]
            else:
                summary_M.insert_strings = []
                summary_M.spec_insert_covs = np.zeros(0, dtype=int)
                summary_M.nonspec_insert_covs = np.zeros(0, dtype=int)

        if summary_M.del_starts.size:
            del_starts = summary_M.del_starts - reduction_5prime
            retained_del_indices = np.where(del_starts >= 0)[0]
            summary_M.del_starts = del_starts[retained_del_indices]
            if retained_del_indices.size:
                first_retained_del_index = retained_del_indices[0]
                summary_M.del_lengths = summary_M.del_lengths[first_retained_del_index: ]
                summary_M.spec_del_covs = summary_M.spec_del_covs[first_retained_del_index: ]
                summary_M.nonspec_del_covs = summary_M.nonspec_del_covs[first_retained_del_index: ]
            else:
                summary_M.del_lengths = []
                summary_M.spec_del_covs = np.zeros(0, dtype=int)
                summary_M.nonspec_del_covs = np.zeros(0, dtype=int)

        # The nt coverages of M include those of Ni, so cut them rather than summing those of the
        # remaining Nb. The coverages of Nb removed from M have already been subtracted.
        spec_nt_covs_dict = summary_M.spec_nt_covs_dict
        nonspec_nt_covs_dict = summary_M.nonspec_nt_covs_dict
        for nt in UNAMBIG_NTS:
            spec_nt_covs_dict[nt] = spec_nt_covs_dict[nt][reduction_5prime: ]
            nonspec_nt_covs_dict[nt] = nonspec_nt_covs_dict[nt][reduction_5prime: ]
        summary_M.spec_covs = sum(spec_nt_covs_dict.values())
        summary_M.nonspec_covs = sum(nonspec_nt_covs_dict.values())

        # Set a consensus seq using the nts with the highest specific cov at each sub position.
        summary_M.consensus_string = ''.join(
            [INT_NT_DICT[nt_int + 1] for nt_int in
             np.argmax(np.stack(tuple(spec_nt_covs_dict.values()), axis=0), axis=0)])


    def set_sample_covs(self):
        """Determine coverages of seeds in each sample. Specific, nonspecific and summed coverages
        are found for each nucleotide, as well as overall and for Q2-Q3."""
        for seed in self.seeds:
            sample_spec_covs_dict = {}
            sample_nonspec_covs_dict = {}
            sample_summed_covs_dict = {}
            sample_spec_nt_covs_dict = {}
            sample_nonspec_nt_covs_dict = {}
            sample_summed_nt_covs_dict = {}
            seed_length = len(seed.string)

            for sample_id in self.trnaseq_db_sample_ids:
                sample_spec_covs_dict[sample_id] = np.zeros(seed_length, int)
                sample_nonspec_covs_dict[sample_id] = np.zeros(seed_length, int)

                sample_spec_nt_covs_dict[sample_id] = [np.zeros(seed_length, int) for _ in UNAMBIG_NTS]
                sample_nonspec_nt_covs_dict[sample_id] = [np.zeros(seed_length, int) for _ in UNAMBIG_NTS]

            for summary_Nu in seed.summaries_Nu:
                sample_id = summary_Nu.sample_id

                sample_spec_covs_dict[sample_id] += summary_Nu.spec_covs
                sample_nonspec_covs_dict[sample_id] += summary_Nu.nonspec_covs

                for nt_num, nt in enumerate(UNAMBIG_NTS):
                    sample_spec_nt_covs_dict[sample_id][nt_num] += summary_Nu.spec_nt_covs_dict[nt]
                    sample_nonspec_nt_covs_dict[sample_id][nt_num] += summary_Nu.nonspec_nt_covs_dict[nt]

            for summary_M in seed.summaries_M:
                sample_id = summary_M.sample_id

                sample_spec_covs_dict[sample_id] += summary_M.spec_covs
                sample_nonspec_covs_dict[sample_id] += summary_M.nonspec_covs

                for nt_num, nt in enumerate(UNAMBIG_NTS):
                    sample_spec_nt_covs_dict[sample_id][nt_num] += summary_M.spec_nt_covs_dict[nt]
                    sample_nonspec_nt_covs_dict[sample_id][nt_num] += summary_M.nonspec_nt_covs_dict[nt]

            for sample_id in self.trnaseq_db_sample_ids:
                sample_summed_covs_dict[sample_id] = sample_spec_covs_dict[sample_id] + sample_nonspec_covs_dict[sample_id]

                sample_spec_nt_covs = sample_spec_nt_covs_dict[sample_id]
                sample_nonspec_nt_covs = sample_nonspec_nt_covs_dict[sample_id]
                sample_summed_nt_covs_dict[sample_id] = [spec_covs + nonspec_covs for spec_covs, nonspec_covs
                                                         in zip(sample_spec_nt_covs, sample_nonspec_nt_covs)]

            seed.sample_spec_covs_dict = sample_spec_covs_dict
            seed.sample_nonspec_covs_dict = sample_nonspec_covs_dict
            seed.sample_summed_covs_dict = sample_summed_covs_dict
            seed.sample_spec_nt_covs_dict = sample_spec_nt_covs_dict
            seed.sample_nonspec_nt_covs_dict = sample_nonspec_nt_covs_dict
            seed.sample_summed_nt_covs_dict = sample_summed_nt_covs_dict

            quartile = int(seed_length * 0.25)
            seed.sample_mean_Q2Q3_spec_cov_dict = {}
            seed.sample_mean_Q2Q3_nonspec_cov_dict = {}
            seed.sample_mean_Q2Q3_summed_cov_dict = {}
            for sample_id in self.trnaseq_db_sample_ids:
                seed.sample_mean_Q2Q3_spec_cov_dict[sample_id] = np.mean(
                    sorted(sample_spec_covs_dict[sample_id])[quartile: -quartile])
                seed.sample_mean_Q2Q3_nonspec_cov_dict[sample_id] = np.mean(
                    sorted(sample_nonspec_covs_dict[sample_id])[quartile: -quartile])
                seed.sample_mean_Q2Q3_summed_cov_dict[sample_id] = np.mean(
                    sorted(sample_summed_covs_dict[sample_id])[quartile: -quartile])


    def set_substitutions(self):
        """Predict positions with modification-induced substitutions in the tRNA seed.

        A sub requires a certain level of third- and/or fourth-most abundant nts at the position in
        ≥1 sample. A sub in any particular sample additionally requires a certain level of second-
        through fourth-most abundant nts at the position.

        There is currently an idiosyncracy in how subs are set that results in the retention, but
        potential masking, of SNVs. If the position of a potential modification does not meet the
        coverage threshold for third- and fourth-most abundant nucleotides, the seed is not split
        into separate seeds around those SNVs, as occurs in `anvi-trnaseq`. Instead, the SNVs are
        simply not reported. This is a downside to imposing the aforementioned coverage
        threshold."""
        # Division by zero issues a numpy warning, but we handle it immediately by converting the
        # nan result to zero so that a warning is not produced. Unfortunately, this is the only way
        # to suppress the warning that is known by the humble developer.
        np.seterr(invalid='ignore')
        min_variation = self.min_variation
        min_third_fourth_nt = self.min_third_fourth_nt
        for seed in self.seeds:
            sample_sub_positions_dict = {}
            sample_variability_dict = {}
            sample_spec_nt_covs_dict = seed.sample_spec_nt_covs_dict
            seed_length = len(seed.string)
            sample_variations = []
            third_fourth_variations = np.zeros(seed_length)
            for sample_id, spec_nt_covs in sample_spec_nt_covs_dict.items():
                spec_nt_covs_array = np.array(spec_nt_covs)
                spec_nt_covs_array.sort(axis=0)
                first_covs = spec_nt_covs_array[-1, :]
                second_covs = spec_nt_covs_array[-2, :]
                summed_covs = spec_nt_covs_array.sum(axis=0)
                sample_variations.append(np.nan_to_num(1 - first_covs / summed_covs))
                third_fourth_variations += np.nan_to_num(1 - (first_covs + second_covs) / summed_covs) >= min_third_fourth_nt
            sample_variations = np.array(sample_variations)
            third_fourth_variations = (third_fourth_variations > 0)
            total_sub_positions = np.nonzero((sample_variations >= min_variation).any(axis=0) & third_fourth_variations)[0]
            sub_sample_variations = sample_variations[:, total_sub_positions]
            for sample_num, sample_id in enumerate(sample_spec_nt_covs_dict.keys()):
                sample_sub_positions = total_sub_positions[np.nonzero(sub_sample_variations[sample_num, :] >= min_variation)[0]]
                sample_sub_positions_dict[sample_id] = sample_sub_positions.tolist()
                sample_variability_dict[sample_id] = sample_sub_positions.size * 1000 / seed_length
            seed.total_sub_positions = total_sub_positions.tolist()
            seed.sample_sub_positions_dict = sample_sub_positions_dict
            seed.sample_variability_dict = sample_variability_dict
        np.seterr(invalid='warn')

        if self.preferred_treatment:
            self.set_consensus_substitution_nucleotides()


    def set_consensus_substitution_nucleotides(self):
        """Change predicted nucleotides in seed consensus sequences to those supported by the
        samples with the preferred treatment (e.g., demethylase splits) with the goal of increasing
        the accuracy of the underlying base call."""
        for seed in self.seeds:
            seed_string = seed.string
            preferred_nt_cov_dict = {nt: np.zeros(len(seed_string), int) for nt in UNAMBIG_NTS}
            for summary_Nu in seed.summaries_Nu:
                if summary_Nu.sample_id in self.preferred_trnaseq_db_sample_ids:
                    for nt in UNAMBIG_NTS:
                        preferred_nt_cov_dict[nt] += summary_Nu.spec_nt_covs_dict[nt]
            for summary_M in seed.summaries_M:
                if summary_M.sample_id in self.preferred_trnaseq_db_sample_ids:
                    for nt in UNAMBIG_NTS:
                        preferred_nt_cov_dict[nt] += summary_M.spec_nt_covs_dict[nt]

            preferred_nt_cov_array = np.array([preferred_nt_cov_dict[nt] for nt in UNAMBIG_NTS])
            for sub_pos in seed.total_sub_positions:
                sub_covs = preferred_nt_cov_array[:, sub_pos]
                if sub_covs.sum() == 0:
                    # The preferred treatments do not have specific coverage of the sub site.
                    continue
                seed_string = seed_string[: sub_pos] + INT_NT_DICT[np.argmax(sub_covs) + 1] + seed_string[sub_pos + 1: ]
            seed.string = seed_string


    def set_sample_indels(self):
        for seed in self.seeds:
            sample_insert_dict = {}
            sample_del_dict = {}

            for sample_id in self.trnaseq_db_sample_ids:
                sample_insert_dict[sample_id] = []
                sample_del_dict[sample_id] = []

            for summary_M in seed.summaries_M:
                sample_id = summary_M.sample_id

                sample_insert_info = sample_insert_dict[sample_id]
                for insert_start, insert_string, spec_insert_cov, nonspec_insert_cov in zip(summary_M.insert_starts,
                                                                                            summary_M.insert_strings,
                                                                                            summary_M.spec_insert_covs,
                                                                                            summary_M.nonspec_insert_covs):
                    sample_insert_info.append((insert_start, insert_string, spec_insert_cov, nonspec_insert_cov))

                sample_del_info = sample_del_dict[sample_id]
                for del_start, del_length, spec_del_cov, nonspec_del_cov in zip(summary_M.del_starts,
                                                                                summary_M.del_lengths,
                                                                                summary_M.spec_del_covs,
                                                                                summary_M.nonspec_del_covs):
                    sample_del_info.append((del_start, del_length, spec_del_cov, nonspec_del_cov))

            seed.sample_insert_dict = sample_insert_dict
            seed.sample_del_dict = sample_del_dict


    def generate_contigs_database(self):
        """Generate a contigs database of tRNA seeds. The create method of `dbops.ContigsDatabase`
        is not used because it tries to call genes, count kmers, and do other things that are
        irrelevant to tRNA-seq reads. There are no tRNA splits, but to satisfy the structure of the
        database, call every contig a split, and maintain tables for both contigs and splits."""
        self.progress.new("Generating a contigs db of tRNA seeds")
        self.progress.update("...")

        contigs_db = dbops.ContigsDatabase(self.contigs_db_path)
        contigs_db.touch('trnaseq')

        set_meta_value = contigs_db.db.set_meta_value
        # Meta-values are set like in `dbops.ContigsDatabase.create`.
        set_meta_value('db_type', 'contigs')
        set_meta_value('db_variant', 'trnaseq')
        set_meta_value('project_name', self.project_name)
        set_meta_value('description', self.descrip if self.descrip else '_No description is provided_')
        set_meta_value('contigs_db_hash', self.contigs_db_hash)
        set_meta_value('split_length', 10000) # sys.maxsize
        set_meta_value('num_contigs', len(self.seeds))
        set_meta_value('num_splits', len(self.seeds))
        set_meta_value('total_length', self.total_seed_length)
        set_meta_value('kmer_size', 0)
        set_meta_value('gene_level_taxonomy_source', None)
        set_meta_value('gene_function_sources', 'Transfer_RNAs')
        set_meta_value('genes_are_called', True)
        set_meta_value('external_gene_calls', True)
        set_meta_value('external_gene_amino_acid_seqs', False)
        set_meta_value('skip_predict_frame', True)
        set_meta_value('splits_consider_gene_calls', False)
        set_meta_value('scg_taxonomy_was_run', False)
        set_meta_value('scg_taxonomy_database_version', None)
        set_meta_value('trna_taxonomy_was_run', False)
        set_meta_value('trna_taxonomy_database_version', None)
        set_meta_value('creation_date', time.time())

        insert_many = contigs_db.db.insert_many
        insert_many('contig_sequences', [(seed.name, seed.string) for seed in self.seeds])
        insert_many('contigs_basic_info', self.get_contigs_basic_info_table_entries())
        insert_many('splits_basic_info', self.get_splits_basic_info_table_entries())
        insert_many('hmm_hits', self.get_hmm_hits_table_entries())
        insert_many('hmm_hits_in_splits', self.get_hmm_hits_in_splits_table_entries())
        # tRNA predictions are treated like HMM or tRNAScan-SE hits. The blank columns of the HMM
        # hits info table are 'ref', 'search_type', 'domain' and 'genes'.
        contigs_db.db.insert('hmm_hits_info', ('Transfer_RNAs', '', 'Transfer_RNAs', None, ''))
        insert_many('genes_in_contigs', self.get_genes_in_contigs_table_entries())
        insert_many('gene_amino_acid_sequences', [(seed_num, '') for seed_num in range(len(self.seeds))])
        insert_many('genes_in_splits', self.get_genes_in_splits_table_entries())
        insert_many('gene_functions', self.get_gene_functions_table_entries())
        insert_many('trna_feature', self.get_trna_feature_table_entries())

        contigs_db.disconnect()

        self.progress.end()


    def get_contigs_basic_info_table_entries(self):
        entries = []
        for seed in self.seeds:
            seed_string = seed.string
            entries.append(
                (seed.name,
                 len(seed_string),
                 seed.gc_fraction,
                 1)
            )
        return entries


    def get_splits_basic_info_table_entries(self):
        entries = []
        for seed in self.seeds:
            entries.append(
                (seed.name + '_split_00001',
                 0, # Order of split in parent contig
                 0, # Start in contig
                 len(seed.string), # Stop in contig
                 len(seed.string), # Split length
                 seed.gc_fraction, # GC content of split
                 seed.gc_fraction, # GC content of parent contig
                 seed.name)
            )
        return entries


    def get_hmm_hits_table_entries(self):
        """tRNA seeds are analogous to tRNA gene predictions from a metagenomic contigs database."""
        entries = []
        for seed_num, seed in enumerate(self.seeds):
            entries.append(
                (seed_num, # Entry ID
                 'Transfer_RNAs', # Source, à la tRNA gene prediction via tRNAScan-SE
                 sha1(seed.string.encode('utf-8'), usedforsecurity=False).hexdigest(), # "Gene unique identifier"
                 seed_num, # "Gene callers ID"
                 ANTICODON_AA_DICT[seed.anticodon_string] + '_' + seed.anticodon_string, # "Gene name", à la tRNA gene prediction via tRNAScan-SE
                 '-', # "Gene HMM ID"
                 0.0) # "HMM E-value"
            )
        return entries


    def get_hmm_hits_in_splits_table_entries(self):
        entries = []
        for seed_num, seed in enumerate(self.seeds):
            entries.append(
                (seed_num, # Entry ID
                 seed.name + '_split_00001', # Split name
                 100, # Percentage of "HMM hit" in split
                 'Transfer_RNAs')
            )
        return entries


    def get_genes_in_contigs_table_entries(self):
        entries = []
        for seed_num, seed in enumerate(self.seeds):
            entries.append(
                (seed_num, # Gene callers ID
                 seed.name, # Contig name
                 0, # Gene start in contig
                 len(seed.string), # Gene stop in contig
                 'f', # Direction of gene call on contig
                 0, # Is partial gene call: for now, say all seeds are "full tRNAs"
                 2, # Call type: 1 = coding, 2 = noncoding, 3 = unknown
                 'anvi-trnaseq', # Gene caller
                 anvio.version.trnaseq_db_version) # Version of caller
            )
        return entries


    def get_genes_in_splits_table_entries(self):
        entries = []
        for seed_num, seed in enumerate(self.seeds):
            entries.append(
                (seed.name + '_split_00001',
                 seed_num,
                 0,
                 len(seed.string),
                 100)
            )
        return entries


    def get_gene_functions_table_entries(self):
        entries = []
        for seed_num, seed in enumerate(self.seeds):
            entries.append(
                (seed_num,
                 'Transfer_RNAs',
                 '%s_%s_%d' % (ANTICODON_AA_DICT[seed.anticodon_string], seed.anticodon_string, seed_num),
                 'tRNA transcript',
                 0.0)
            )
        return entries


    def get_trna_feature_table_entries(self):
        entries = []
        for seed_num, seed in enumerate(self.seeds):
            entry = [seed_num]
            for feature, feature_index in seed.feature_dict.items():
                try:
                    if feature_index >= -10:
                        entry.append(feature_index)
                    else:
                        entry.append(None)
                except TypeError:
                    entry.append(','.join(map(str, feature_index)))
            entries.append(tuple(entry))
        return entries


    def generate_auxiliary_database(self, db_cov_type):
        if db_cov_type == 'specific':
            auxiliary_db = auxiliarydataops.AuxiliaryDataForSplitCoverages(self.spec_auxiliary_db_path, self.contigs_db_hash, db_variant='trnaseq', create_new=True)
            for seed in self.seeds:
                split_name = seed.name + '_split_00001'
                for sample_id in self.trnaseq_db_sample_ids:
                    auxiliary_db.append(split_name, sample_id, seed.sample_spec_covs_dict[sample_id])
        elif db_cov_type == 'nonspecific':
            auxiliary_db = auxiliarydataops.AuxiliaryDataForSplitCoverages(self.nonspec_auxiliary_db_path, self.contigs_db_hash, db_variant='trnaseq', create_new=True)
            for seed in self.seeds:
                split_name = seed.name + '_split_00001'
                for sample_id in self.trnaseq_db_sample_ids:
                    auxiliary_db.append(split_name, sample_id, seed.sample_nonspec_covs_dict[sample_id])
        elif db_cov_type == 'combined':
            auxiliary_db = auxiliarydataops.AuxiliaryDataForSplitCoverages(self.combined_auxiliary_db_path, self.contigs_db_hash, db_variant='trnaseq', create_new=True)
            for seed in self.seeds:
                split_name = seed.name + '_split_00001'
                for sample_id in self.trnaseq_db_sample_ids:
                    auxiliary_db.append(split_name, sample_id + '_specific', seed.sample_spec_covs_dict[sample_id])
                    auxiliary_db.append(split_name, sample_id + '_nonspecific', seed.sample_nonspec_covs_dict[sample_id])
        elif db_cov_type == 'summed':
            auxiliary_db = auxiliarydataops.AuxiliaryDataForSplitCoverages(self.summed_auxiliary_db_path, self.contigs_db_hash, db_variant='trnaseq', create_new=True)
            for seed in self.seeds:
                split_name = seed.name + '_split_00001'
                for sample_id in self.trnaseq_db_sample_ids:
                    auxiliary_db.append(split_name, sample_id, (seed.sample_spec_covs_dict[sample_id] + seed.sample_nonspec_covs_dict[sample_id]))
        else:
            raise ConfigError(f"The type of profile database provided, {db_cov_type}, "
                              "is not among those that are recognized: 'specific', 'nonspecific', 'combined', and 'summed'.")

        auxiliary_db.store()
        auxiliary_db.close()


    def set_sample_total_coverages(self):
        """For each input sample, find the total specific, nonspecific and summed coverage of the
        seeds across all positions (single integers)."""
        sample_total_spec_cov_dict = {sample_id: 0 for sample_id in self.trnaseq_db_sample_ids}
        sample_total_nonspec_cov_dict = {sample_id: 0 for sample_id in self.trnaseq_db_sample_ids}
        for seed in self.seeds:
            for summary_Nu in seed.summaries_Nu:
                sample_id = summary_Nu.sample_id
                spec_cov = summary_Nu.spec_covs.sum()
                nonspec_cov = summary_Nu.nonspec_covs.sum()
                sample_total_spec_cov_dict[sample_id] += spec_cov
                sample_total_nonspec_cov_dict[sample_id] += nonspec_cov
            for summary_M in seed.summaries_M:
                sample_id = summary_M.sample_id
                spec_cov = summary_M.spec_covs.sum()
                nonspec_cov = summary_M.nonspec_covs.sum()
                sample_total_spec_cov_dict[sample_id] += spec_cov
                sample_total_nonspec_cov_dict[sample_id] += nonspec_cov

        sample_total_summed_cov_dict = {}
        for sample_id in self.trnaseq_db_sample_ids:
            sample_total_summed_cov_dict[sample_id] = sample_total_spec_cov_dict[sample_id] + sample_total_nonspec_cov_dict[sample_id]

        self.sample_total_spec_cov_dict = sample_total_spec_cov_dict
        self.sample_total_nonspec_cov_dict = sample_total_nonspec_cov_dict
        self.sample_total_summed_cov_dict = sample_total_summed_cov_dict


    def set_sample_overall_mean_coverages(self):
        """For each input sample, find the mean specific, nonspecific and summed coverage of all
        seeds across all positions (single numbers)."""
        sample_overall_mean_spec_cov_dict = {}
        sample_overall_mean_nonspec_cov_dict = {}
        sample_overall_mean_summed_cov_dict = {}
        for sample_id, total_spec_cov in self.sample_total_spec_cov_dict.items():
            sample_overall_mean_spec_cov_dict[sample_id] = total_spec_cov / self.total_seed_length
        for sample_id, total_nonspec_cov in self.sample_total_nonspec_cov_dict.items():
            sample_overall_mean_nonspec_cov_dict[sample_id] = total_nonspec_cov / self.total_seed_length
        for sample_id, total_summed_cov in self.sample_total_summed_cov_dict.items():
            sample_overall_mean_summed_cov_dict[sample_id] = total_summed_cov / self.total_seed_length

        self.sample_overall_mean_spec_cov_dict = sample_overall_mean_spec_cov_dict
        self.sample_overall_mean_nonspec_cov_dict = sample_overall_mean_nonspec_cov_dict
        self.sample_overall_mean_summed_cov_dict = sample_overall_mean_summed_cov_dict


    def set_sample_mean_coverages(self):
        """Set the mean coverage of each seed in a sample."""
        for seed in self.seeds:
            sample_mean_spec_cov_dict = {}
            sample_mean_nonspec_cov_dict = {}
            sample_mean_summed_cov_dict = {}
            for sample_id in self.trnaseq_db_sample_ids:
                sample_mean_spec_cov_dict[sample_id] = seed.sample_spec_covs_dict[sample_id].mean()
                sample_mean_nonspec_cov_dict[sample_id] = seed.sample_nonspec_covs_dict[sample_id].mean()
                sample_mean_summed_cov_dict[sample_id] = seed.sample_summed_covs_dict[sample_id].mean()
            seed.sample_mean_spec_cov_dict = sample_mean_spec_cov_dict
            seed.sample_mean_nonspec_cov_dict = sample_mean_nonspec_cov_dict
            seed.sample_mean_summed_cov_dict = sample_mean_summed_cov_dict


    def set_sample_coverage_standard_deviations(self):
        """Set the standard deviation of the coverage of each seed in a sample."""
        for seed in self.seeds:
            sample_std_spec_cov_dict = {}
            sample_std_nonspec_cov_dict = {}
            sample_std_summed_cov_dict = {}
            for sample_id in self.trnaseq_db_sample_ids:
                sample_std_spec_cov_dict[sample_id] = seed.sample_spec_covs_dict[sample_id].std()
                sample_std_nonspec_cov_dict[sample_id] = seed.sample_nonspec_covs_dict[sample_id].std()
                sample_std_summed_cov_dict[sample_id] = seed.sample_summed_covs_dict[sample_id].std()
            seed.sample_std_spec_cov_dict = sample_std_spec_cov_dict
            seed.sample_std_nonspec_cov_dict = sample_std_nonspec_cov_dict
            seed.sample_std_summed_cov_dict = sample_std_summed_cov_dict


    def set_sample_abundances(self):
        """For each sample, and for specific and nonspecific coverages, abundance is defined as the
        mean coverage of the seed divided by the mean total coverage of the sample across all
        seeds. It is zero if the sample has no coverage in any of the seeds."""
        for seed in self.seeds:
            sample_spec_abund_dict = {}
            sample_nonspec_abund_dict = {}
            sample_summed_abund_dict = {}
            for sample_id in self.trnaseq_db_sample_ids:
                overall_mean_spec_cov = self.sample_overall_mean_spec_cov_dict[sample_id]
                overall_mean_nonspec_cov = self.sample_overall_mean_nonspec_cov_dict[sample_id]
                overall_mean_summed_cov = self.sample_overall_mean_summed_cov_dict[sample_id]
                sample_spec_abund_dict[sample_id] = (
                    seed.sample_mean_spec_cov_dict[sample_id] / overall_mean_spec_cov
                    if overall_mean_spec_cov else 0)
                sample_nonspec_abund_dict[sample_id] = (
                    seed.sample_mean_nonspec_cov_dict[sample_id] / overall_mean_nonspec_cov
                    if overall_mean_nonspec_cov else 0)
                sample_summed_abund_dict[sample_id] = (
                    seed.sample_mean_summed_cov_dict[sample_id] / overall_mean_summed_cov
                    if overall_mean_summed_cov else 0)
            seed.sample_spec_abund_dict = sample_spec_abund_dict
            seed.sample_nonspec_abund_dict = sample_nonspec_abund_dict
            seed.sample_summed_abund_dict = sample_summed_abund_dict


    def set_sample_detections(self):
        """Find the proportion of each seed sequence covered by reads in a sample."""
        for seed in self.seeds:
            seed_length = len(seed.string)
            sample_spec_detection_dict = {}
            sample_nonspec_detection_dict = {}
            sample_summed_detection_dict = {}
            for sample_id in self.trnaseq_db_sample_ids:
                sample_spec_detection_dict[sample_id] = seed.sample_spec_covs_dict[sample_id].nonzero()[0].size / seed_length
                sample_nonspec_detection_dict[sample_id] = seed.sample_nonspec_covs_dict[sample_id].nonzero()[0].size / seed_length
                sample_summed_detection_dict[sample_id] = seed.sample_summed_covs_dict[sample_id].nonzero()[0].size / seed_length
            seed.sample_spec_detection_dict = sample_spec_detection_dict
            seed.sample_nonspec_detection_dict = sample_nonspec_detection_dict
            seed.sample_summed_detection_dict = sample_summed_detection_dict


    def set_variable_nucleotides_table_entries(self):
        """Variable nucleotides in the profile databases are those with predicted
        modification-induced substitutions, not single nucleotide variants. Subs are determined from
        specific coverage and are currently only reported in the specific coverage profile database.
        (Therefore, `anvi-interactive` does not display subs with "combined" or "summed" coverage
        profile databases.)"""
        entries = []
        for sample_id in self.trnaseq_db_sample_ids:
            for seed_num, seed in enumerate(self.seeds):
                spec_covs = seed.sample_spec_covs_dict[sample_id]
                spec_nt_cov_arrays = seed.sample_spec_nt_covs_dict[sample_id]
                for pos in seed.sample_sub_positions_dict[sample_id]:
                    total_cov = spec_covs[pos]
                    spec_nt_covs = [arr[pos] for arr in spec_nt_cov_arrays]
                    max_nt_cov = max(spec_nt_covs)
                    sorted_nt_covs = sorted(zip(UNAMBIG_NTS, spec_nt_covs), key=lambda nt_item: -nt_item[1])
                    ref_nt = sorted_nt_covs[0][0]
                    secondary_nt = sorted_nt_covs[1][0]
                    entries.append((sample_id,
                                    seed.name + '_split_00001',
                                    pos, # Position in split
                                    pos, # Position in contig
                                    seed_num, # Corresponding gene call
                                    1, # In noncoding gene call
                                    0, # In coding gene call
                                    0, # Base position in codon (0 for noncoding gene call)
                                    -1, # Codon order in gene (-1 for noncoding gene call)
                                    total_cov,
                                    0, # Coverage outlier in split (0 or 1)
                                    0, # Coverage outlier in contig (0 or 1)
                                    1 - max_nt_cov / total_cov, # Departure from reference
                                    ref_nt + secondary_nt, # Competing nts (top 2)
                                    ref_nt,
                                    spec_nt_covs[0], # A coverage
                                    spec_nt_covs[1], # C coverage
                                    spec_nt_covs[2], # G coverage
                                    spec_nt_covs[3], # T coverage
                                    0))
        self.variable_nts_table_entries = entries


    def set_indels_table_entries(self):
        """Indels are determined separately from specific and nonspecific coverages."""
        spec_entries = []
        nonspec_entries = []
        summed_entries = []
        min_indel_fraction = self.min_indel_fraction
        for sample_id in self.trnaseq_db_sample_ids:
            for seed_num, seed in enumerate(self.seeds):
                insert_info = seed.sample_insert_dict[sample_id]
                del_info = seed.sample_del_dict[sample_id]
                spec_covs = seed.sample_spec_covs_dict[sample_id]
                nonspec_covs = seed.sample_nonspec_covs_dict[sample_id]

                for insert_start, insert_string, insert_spec_cov, insert_nonspec_cov in insert_info:
                    spec_cov = (spec_covs[insert_start] + spec_covs[insert_start + 1]) / 2

                    # A frequency of 1 only occurs when there is specific coverage of the insertion
                    # but not the reference nucleotide.
                    insert_freq = 1 if spec_cov == 0 else insert_spec_cov / spec_cov
                    if insert_freq >= min_indel_fraction:
                        spec_entries.append((sample_id,
                                             seed.name + '_split_00001',
                                             insert_start, # Position in split
                                             insert_start, # Position in contig
                                             seed_num, # Corresponding gene call
                                             1, # In noncoding gene call
                                             0, # In coding gene call
                                             0, # Base position in codon (0 for noncoding gene call)
                                             -1, # Codon order in gene (-1 for noncoding gene call)
                                             0, # Coverage outlier in split (0 or 1)
                                             0, # Coverage outlier in contig (0 or 1)
                                             seed.string[insert_start], # Reference nt
                                             'INS', # Type of indel
                                             insert_string, # Indel sequence ('' for deletion)
                                             len(insert_string), # Indel length
                                             insert_spec_cov, # Deletion count (coverage)
                                             spec_cov)) # Reference sequence coverage

                    nonspec_cov = (nonspec_covs[insert_start] + nonspec_covs[insert_start + 1]) / 2
                    insert_freq = 1 if nonspec_cov == 0 else insert_nonspec_cov / nonspec_cov
                    # Leave out insertions found only in specific reads.
                    if insert_nonspec_cov > 0 and insert_freq >= min_indel_fraction:
                        nonspec_entries.append((sample_id,
                                                seed.name + '_split_00001',
                                                insert_start,
                                                insert_start,
                                                seed_num,
                                                1,
                                                0,
                                                0,
                                                -1,
                                                0,
                                                0,
                                                seed.string[insert_start],
                                                'INS',
                                                insert_string,
                                                len(insert_string),
                                                insert_nonspec_cov,
                                                nonspec_cov))

                    sum_cov = spec_cov + nonspec_cov
                    insert_sum_cov = insert_spec_cov + insert_nonspec_cov
                    insert_freq = 1 if sum_cov == 0 else insert_sum_cov / sum_cov
                    if insert_freq >= min_indel_fraction:
                        summed_entries.append((sample_id,
                                               seed.name + '_split_00001',
                                               insert_start,
                                               insert_start,
                                               seed_num,
                                               1,
                                               0,
                                               0,
                                               -1,
                                               0,
                                               0,
                                               seed.string[insert_start],
                                               'INS',
                                               insert_string,
                                               len(insert_string),
                                               insert_sum_cov,
                                               sum_cov))

                for del_start, del_length, del_spec_cov, del_nonspec_cov in del_info:
                    spec_cov = spec_covs[del_start: del_start + del_length].mean()
                    del_freq = 1 if spec_cov == 0 else del_spec_cov / spec_cov
                    if del_freq >= min_indel_fraction:
                        spec_entries.append((sample_id,
                                             seed.name + '_split_00001',
                                             del_start, # Position in split
                                             del_start, # Position in contig
                                             seed_num, # Corresponding gene call
                                             1, # In noncoding gene call
                                             0, # In coding gene call
                                             0, # Base position in codon (0 for noncoding gene call)
                                             -1, # Codon order in gene (-1 for noncoding gene call)
                                             0, # Coverage outlier in split (0 or 1)
                                             0, # Coverage outlier in contig (0 or 1)
                                             seed.string[del_start], # Reference nt
                                             'DEL', # Type of indel
                                             '', # Indel sequence ('' for deletion)
                                             del_length, # Indel length
                                             del_spec_cov, # Deletion count (coverage)
                                             spec_cov)) # Reference sequence coverage

                    nonspec_cov = nonspec_covs[del_start: del_start + del_length].mean()
                    del_freq = 1 if nonspec_cov == 0 else del_nonspec_cov / nonspec_cov
                    # Leave out deletions found only in specific reads.
                    if del_nonspec_cov > 0 and del_freq >= min_indel_fraction:
                        nonspec_entries.append((sample_id,
                                                seed.name + '_split_00001',
                                                del_start,
                                                del_start,
                                                seed_num,
                                                1,
                                                0,
                                                0,
                                                -1,
                                                0,
                                                0,
                                                seed.string[del_start],
                                                'DEL',
                                                '',
                                                del_length,
                                                del_nonspec_cov,
                                                nonspec_cov))

                    sum_cov = spec_cov + nonspec_cov
                    del_sum_cov = del_spec_cov + del_nonspec_cov
                    del_freq = 1 if sum_cov == 0 else del_sum_cov / sum_cov
                    if del_freq >= min_indel_fraction:
                        summed_entries.append((sample_id,
                                               seed.name + '_split_00001',
                                               del_start,
                                               del_start,
                                               seed_num,
                                               1,
                                               0,
                                               0,
                                               -1,
                                               0,
                                               0,
                                               seed.string[del_start],
                                               'DEL',
                                               '',
                                               del_length,
                                               del_sum_cov,
                                               sum_cov))
        self.spec_indels_table_entries = spec_entries
        self.nonspec_indels_table_entries = nonspec_entries
        self.summed_indels_table_entries = summed_entries


    def generate_profile_database(self, db_cov_type):
        self.progress.new(f"Generating {db_cov_type} profile db")
        self.progress.update("...")

        if db_cov_type == 'specific':
            profile_db_path = self.spec_profile_db_path
        elif db_cov_type == 'nonspecific':
            profile_db_path = self.nonspec_profile_db_path
        elif db_cov_type == 'combined':
            profile_db_path = self.combined_profile_db_path
        elif db_cov_type == 'summed':
            profile_db_path = self.summed_profile_db_path
        else:
            raise ConfigError(f"The tRNA-seq coverage type, {db_cov_type}, is not recognized. "
                              "The only valid options are specific, nonspecific, summed, and combined.")

        profile_db = dbops.ProfileDatabase(profile_db_path)
        profile_db.touch()

        set_meta_value = profile_db.db.set_meta_value
        # Profile database meta-values are set in a parallel fashion to `merger.MultipleRuns.merge`.
        set_meta_value('creation_date', time.time())
        set_meta_value('db_type', 'profile')
        set_meta_value('db_variant', 'trnaseq')

        contigs_db = dbops.ContigsDatabase(self.contigs_db_path, quiet=True)
        set_meta_value('contigs_db_hash', contigs_db.meta['contigs_db_hash'])
        set_meta_value('sample_id', contigs_db.meta['project_name'])
        contigs_db.disconnect()

        if db_cov_type == 'combined':
            set_meta_value('samples', ', '.join([sample_id + '_' + cov_type
                                                 for sample_id in self.trnaseq_db_sample_ids
                                                 for cov_type in ('specific', 'nonspecific')]))
        else:
            set_meta_value('samples', ', '.join([sample_id for sample_id in self.trnaseq_db_sample_ids]))
        if db_cov_type == 'specific':
            set_meta_value('sample_total_mean_specific_coverage', ', '.join(map(str, [round(self.sample_total_mean_spec_cov_dict[sample_id], 1)
                                                                                      for sample_id in self.trnaseq_db_sample_ids])))
            set_meta_value('sample_total_discriminator_specific_coverage', ', '.join(map(str, [self.sample_total_discriminator_spec_cov_dict[sample_id]
                                                                                               for sample_id in self.trnaseq_db_sample_ids])))
            if self.sample_total_assigned_read_count_dict:
                # The total is a whole number except for rounding errors, because each read is
                # divided completely among candidate seeds.
                total_assigned_read_counts = [
                    str(round(self.sample_total_assigned_read_count_dict[sample_id]))
                    for sample_id in self.trnaseq_db_sample_ids]
                set_meta_value('sample_total_assigned_read_count',
                               ', '.join(total_assigned_read_counts))
        # The total number of reads "mapped" is not calculated due to various complexities.
        # set_meta_value('total_reads_mapped', -1)
        set_meta_value('merged', True)
        set_meta_value('blank', False)
        set_meta_value('default_view', 'mean_coverage')
        set_meta_value('min_contig_length', 1)
        set_meta_value('max_contig_length', MAXSIZE)
        set_meta_value('SNVs_profiled', False)
        set_meta_value('SCVs_profiled', False)
        set_meta_value('INDELs_profiled', False)
        set_meta_value('num_contigs', len(self.seeds))
        set_meta_value('num_splits', len(self.seeds))
        set_meta_value('total_length', self.total_seed_length)
        set_meta_value('min_coverage_for_variability', 1)
        set_meta_value('min_indel_fraction', 0)
        set_meta_value('report_variability_full', False)
        set_meta_value('description', self.descrip if self.descrip else '_No description is provided_')
        # set_meta_value('min_percent_identity', -1)

        # Whereas variability in metagenomics refers to SNVs, here it refers to inferred
        # modification-induced substitutions. Subs are only identified from specific coverage.
        if db_cov_type == 'specific':
            profile_db.db._exec_many('''INSERT INTO %s VALUES (%s)'''
                                     % ('variable_nucleotides', ','.join('?' * len(tables.variable_nts_table_structure))),
                                     self.variable_nts_table_entries)
            profile_db.db.commit()

            if self.sample_total_assigned_read_count_dict:
                self.create_seed_read_counts_table(profile_db)

        if db_cov_type == 'specific' or db_cov_type == 'nonspecific' or db_cov_type == 'summed':
            tables_to_create = [('sample_mean_' + db_cov_type.replace('specific', 'spec') + '_cov_dict', 'mean_coverage'),
                                ('sample_std_' + db_cov_type.replace('specific', 'spec') + '_cov_dict', 'std_coverage'),
                                ('sample_' + db_cov_type.replace('specific', 'spec') + '_abund_dict', 'abundance'),
                                ('sample_' + db_cov_type.replace('specific', 'spec') + '_detection_dict', 'detection'),
                                ('sample_mean_Q2Q3_' + db_cov_type.replace('specific', 'spec') + '_cov_dict', 'mean_coverage_Q2Q3')]

            # identify zero-coverage (split_name, layer) pairs from the detection data so they
            # are stored in zero_coverage_* tables instead of in the view tables.
            detection_attr = 'sample_' + db_cov_type.replace('specific', 'spec') + '_detection_dict'
            zero_cov_split_pairs = self._identify_zero_cov_pairs(self.get_specific_nonspecific_or_summed_data_dict(detection_attr))
            self._store_zero_cov_pairs(profile_db, zero_cov_split_pairs)

            for attr, table_basename in tables_to_create:
                data_dict = self.get_specific_nonspecific_or_summed_data_dict(attr)
                data_dict = self._filter_zero_cov_entries(data_dict, zero_cov_split_pairs)
                self.create_contigs_and_splits_tables(profile_db_path, table_basename, data_dict)
            # Variability is the measure of the frequency of inferred modification-induced
            # substitutions in seeds. Subs are only calculated from specific coverage -- nonspecific
            # coverage is ignored.
            variability_data_dict = self.get_specific_nonspecific_or_summed_data_dict('sample_variability_dict')
            variability_data_dict = self._filter_zero_cov_entries(variability_data_dict, zero_cov_split_pairs)
            self.create_contigs_and_splits_tables(profile_db_path, 'variability', variability_data_dict)

            profile_db.db._exec_many('''INSERT INTO %s VALUES (%s)'''
                                     % ('indels', ','.join('?' * len(tables.indels_table_structure))),
                                     getattr(self, db_cov_type.replace('specific', 'spec') + '_indels_table_entries'))
        elif db_cov_type == 'combined':
            tables_to_create = [('sample_mean_spec_cov_dict', 'sample_mean_nonspec_cov_dict', 'mean_coverage'),
                                ('sample_std_spec_cov_dict', 'sample_std_nonspec_cov_dict', 'std_coverage'),
                                ('sample_spec_abund_dict', 'sample_nonspec_abund_dict', 'abundance'),
                                ('sample_spec_detection_dict', 'sample_nonspec_detection_dict', 'detection'),
                                ('sample_mean_Q2Q3_spec_cov_dict', 'sample_mean_Q2Q3_nonspec_cov_dict', 'mean_coverage_Q2Q3')]

            # identify zero-coverage (split_name, layer) pairs from the combined detection data
            zero_cov_split_pairs = self._identify_zero_cov_pairs(self.get_combined_data_dict('sample_spec_detection_dict', 'sample_nonspec_detection_dict'))
            self._store_zero_cov_pairs(profile_db, zero_cov_split_pairs)

            for spec_attr, nonspec_attr, table_basename in tables_to_create:
                data_dict = self.get_combined_data_dict(spec_attr, nonspec_attr)
                data_dict = self._filter_zero_cov_entries(data_dict, zero_cov_split_pairs)
                self.create_contigs_and_splits_tables(profile_db_path, table_basename, data_dict)
            # Variability is the measure of the frequency of inferred modification-induced
            # substitutions in seeds. Subs are only calculated from specific coverage -- nonspecific
            # coverage is ignored.
            variability_data_dict = self.get_combined_data_dict('sample_variability_dict', 'sample_variability_dict')
            variability_data_dict = self._filter_zero_cov_entries(variability_data_dict, zero_cov_split_pairs)
            self.create_contigs_and_splits_tables(profile_db_path, 'variability', variability_data_dict)

            combined_indels_table_entries = []
            for entry in self.spec_indels_table_entries:
                combined_indels_table_entries.append((entry[0] + '_specific', ) + entry[1: ])
            for entry in self.nonspec_indels_table_entries:
                combined_indels_table_entries.append((entry[0] + '_nonspecific', ) + entry[1: ])
            profile_db.db._exec_many('''INSERT INTO %s VALUES (%s)'''
                                     % ('indels', ','.join('?' * len(tables.indels_table_structure))),
                                     combined_indels_table_entries)

        profile_db.db.commit()
        self.progress.end()

        # Add layers for anticodon and corresponding amino acid.
        items_additional_data_table = miscdata.MiscDataTableFactory(argparse.Namespace(profile_db=profile_db_path, target_data_table='items'))
        data_dict = {}
        for seed in self.seeds:
            data_dict[seed.name + '_split_00001'] = {'anticodon': seed.anticodon_string,
                                                     'amino_acid': ANTICODON_AA_DICT[seed.anticodon_string]}
        items_additional_data_table.add(data_dict, ['anticodon', 'amino_acid'])

        # Cluster tRNA seeds to form the central dendrogram in anvi-interactive.
        dbops.do_hierarchical_clustering_of_items(profile_db_path,
                                                  constants.clustering_configs['trnaseq'],
                                                  [seed.name + '_split_00001' for seed in self.seeds],
                                                  {'CONTIGS.db': self.contigs_db_path, 'PROFILE.db': profile_db_path},
                                                  input_directory=os.path.dirname(profile_db_path),
                                                  default_clustering_config=constants.trnaseq_default,
                                                  distance=self.distance,
                                                  linkage=self.linkage,
                                                  run=self.run,
                                                  progress=self.progress)
        set_meta_value('items_ordered', True)
        profile_db.db.disconnect()

        # Cluster samples by "view" data to find possible sample layer orderings.
        profile_db_super = dbops.ProfileSuperclass(argparse.Namespace(profile_db=profile_db_path))
        profile_db_super.load_views(omit_parent_column=True)
        layer_orders_data_dict = {}
        failed_attempts = []
        for essential_field in constants.essential_data_fields_for_anvio_profiles:
            try:
                data_value = clustering.get_newick_tree_data_for_dict(profile_db_super.views[essential_field]['dict'],
                                                                      distance=self.distance,
                                                                      linkage=self.linkage,
                                                                      transpose=True)
                layer_orders_data_dict[essential_field] = {'data_value': data_value, 'data_type': 'newick'}
            except:
                failed_attempts.append(essential_field)
        if not len(layer_orders_data_dict):
            self.run.warning("This may or may not be important: "
                             "anvi'o attempted to generate orders for your samples based on the view data. It failed :/")
            return
        if len(failed_attempts):
            self.run.warning(f"While anvi'o was trying to generate clusterings of samples based on view data available in the {db_cov_type} profile, "
                             "clustering of some of the essential data failed. "
                             "It is likely not a very big deal, but you shall be the judge of it. "
                             "Anvi'o now proceeds to store layers order information for those view items the clustering in fact worked. "
                             f"Here is the list of stuff that failed: '{', '.join(failed_attempts)}'")
        # Add the layer orders quietly.
        TableForLayerOrders(argparse.Namespace(profile_db=profile_db_path), r=terminal.Run(verbose=False)).add(layer_orders_data_dict)


    def create_seed_read_counts_table(self, profile_db):
        """Create a table of the reads assigned to each seed in each sample, and how many of them
        are own reads. Seeds without reads in a sample are left out."""
        profile_db.db.create_table(tables.trna_seed_read_counts_table_name,
                                   tables.trna_seed_read_counts_table_structure,
                                   tables.trna_seed_read_counts_table_types)
        entries = [(seed.name, sample_id, read_count, seed.sample_own_read_count_dict[sample_id])
                   for seed in self.seeds
                   for sample_id, read_count in seed.sample_assigned_read_count_dict.items()
                   if read_count]
        profile_db.db.insert_many(tables.trna_seed_read_counts_table_name, entries=entries)


    def get_specific_nonspecific_or_summed_data_dict(self, seed_attr):
        """Get data from seeds to generate a table in a specific, nonspecific, or summed profile
        database."""
        data_dict = {}
        for seed in self.seeds:
            data_dict[seed.name + '_split_00001'] = sample_dict = {}
            for sample_id in self.trnaseq_db_sample_ids:
                sample_dict[sample_id] = getattr(seed, seed_attr)[sample_id]
        return data_dict


    def get_combined_data_dict(self, spec_seed_attr, nonspec_seed_attr):
        """Get data from seeds to generate a table in a combined profile database."""
        data_dict = {}
        for seed in self.seeds:
            data_dict[seed.name + '_split_00001'] = sample_dict = {}
            for sample_id in self.trnaseq_db_sample_ids:
                sample_dict[sample_id + '_specific'] = getattr(seed, spec_seed_attr)[sample_id]
                sample_dict[sample_id + '_nonspecific'] = getattr(seed, nonspec_seed_attr)[sample_id]
        return data_dict


    def _identify_zero_cov_pairs(self, detection_data_dict):
        """Identify (split_name, layer) pairs with zero detection from a data_dict.

        These pairs should be stored in zero_coverage_* tables rather than in the view
        tables, consistent with how the profiler handles zero-coverage items."""
        zero_cov_pairs = set()
        for split_name, layer_values in detection_data_dict.items():
            for layer, value in layer_values.items():
                if value == 0 or value == 0.0:
                    zero_cov_pairs.add((split_name, layer))
        return zero_cov_pairs


    def _store_zero_cov_pairs(self, profile_db, zero_cov_split_pairs):
        """Write zero-coverage pairs to the zero_coverage_splits and zero_coverage_contigs tables.

        Since tRNA seeds are never long enough to be split, each contig has exactly one split
        (seed_name + '_split_00001'), so the contig name is derived by stripping that suffix."""
        if not zero_cov_split_pairs:
            return

        zero_cov_contig_pairs = [(s.removesuffix('_split_00001'), l) for s, l in zero_cov_split_pairs]
        profile_db.db._exec_many('INSERT INTO %s VALUES (?,?)' % tables.zero_coverage_splits_table_name,
                                 list(zero_cov_split_pairs))
        profile_db.db._exec_many('INSERT INTO %s VALUES (?,?)' % tables.zero_coverage_contigs_table_name,
                                 zero_cov_contig_pairs)


    def _filter_zero_cov_entries(self, data_dict, zero_cov_pairs):
        """Remove zero-coverage entries from a data_dict before writing to view tables."""
        if not zero_cov_pairs:
            return data_dict

        filtered = {}
        for item, layer_values in data_dict.items():
            filtered_layers = {layer: value for layer, value in layer_values.items()
                               if (item, layer) not in zero_cov_pairs}
            if filtered_layers:
                filtered[item] = filtered_layers
        return filtered


    def create_contigs_and_splits_tables(self, profile_db_path, table_basename, data_dict):
        """Create a pair of tables in a profile database. Contigs and splits tables contain the same
        information since tRNA, unlike a metagenomic contig, is not long enough to be split.

        The data_dict keys are split names (seed_name + '_split_00001'). For the _contigs table,
        we re-key by contig name (stripping the '_split_00001' suffix)."""
        contigs_data_dict = {k.removesuffix('_split_00001'): v for k, v in data_dict.items()}
        TablesForViews(profile_db_path).create_new_view(
            view_data=contigs_data_dict,
            table_name=table_basename + '_contigs',
            view_name=None,
            from_matrix_form=True)
        TablesForViews(profile_db_path).create_new_view(
            view_data=data_dict,
            table_name=table_basename + '_splits',
            view_name=table_basename,
            from_matrix_form=True)


def correct_fragment_features(feature_table_dict, seed_sequence_dict):
    """
    Correct where features are in tRNA seeds that are fragments.

    Seeds are profiled from the 3' end. The variable loop has 4 to 23 nucleotides and the D loop 7
    to 11, and their lengths in a seed are only certain if its profile is complete, i.e., includes
    the 5' strand of the acceptor stem. In other seeds, which are called fragments here, features
    can be misplaced, e.g., the anticodon arm in a long variable loop. A fragment therefore takes
    its features from the most similar complete seed. All seeds end at the discriminator, so their
    sequences are compared from this end.

    Parameters
    ==========
    feature_table_dict : dict
        Rows of the table of tRNA features in a tRNA-seq contigs database, keyed by seed ID. The
        rows of fragments are changed. A negative position means that the fragment starts after it.
        If all complete seeds have more than 3 mismatches, a fragment with the D loop keeps its own
        features. Without the D loop, the features from the 5' end through the variable loop are
        unknown and set to None.

    seed_sequence_dict : dict
        Sequence of each seed in the table, keyed by seed ID.
    """
    max_mismatches = 3

    complete_seed_ids = []
    fragment_ids = []
    for seed_id, feature_dict in feature_table_dict.items():
        if feature_dict['fiveprime_acceptor_stem_sequence_start'] is None:
            fragment_ids.append(seed_id)
        else:
            complete_seed_ids.append(seed_id)

    if not fragment_ids:
        return

    max_length = max(map(len, seed_sequence_dict.values()))
    complete_seeds_string = ''.join(
        seed_sequence_dict[seed_id].rjust(max_length) for seed_id in complete_seed_ids)
    complete_seeds_array = np.frombuffer(
        complete_seeds_string.encode(), dtype=np.uint8).reshape(-1, max_length)

    uncertain_columns = []
    for feature in TRNA_FEATURE_NAMES[: TRNA_FEATURE_NAMES.index('t_arm')]:
        uncertain_columns += [f'{feature}_start', f'{feature}_stop']

    for fragment_id in fragment_ids:
        feature_dict = feature_table_dict[fragment_id]
        fragment_sequence = seed_sequence_dict[fragment_id]
        fragment_length = len(fragment_sequence)
        fragment_array = np.frombuffer(fragment_sequence.encode(), dtype=np.uint8)
        mismatch_counts = np.count_nonzero(
            complete_seeds_array[:, -fragment_length: ] != fragment_array, axis=1)
        similar_seed_indices = np.flatnonzero(mismatch_counts <= max_mismatches)

        if similar_seed_indices.size:
            # Seeds are in descending order of coverage. If multiple seeds are the most similar,
            # this is the most abundant.
            best_seed_index = min(similar_seed_indices, key=lambda index: mismatch_counts[index])
            best_seed_id = complete_seed_ids[best_seed_index]
            length_difference = len(seed_sequence_dict[best_seed_id]) - fragment_length
            for column, position in feature_table_dict[best_seed_id].items():
                # Leave out the stems, which have two positions in a string. Their strands are also
                # features.
                is_position = isinstance(position, int)
                feature_dict[column] = position - length_difference if is_position else None
        elif feature_dict['d_loop_start'] is None:
            feature_dict.update(dict.fromkeys(uncertain_columns))
        else:
            # The profile can lack features at the 5' end, although the fragment has nucleotides
            # there. The features before the D loop have fixed lengths.
            stop = feature_dict['d_loop_start'] - 1
            for feature, length in (
                ('fiveprime_d_stem_sequence', 4),
                ('position_9', 1),
                ('position_8', 1),
                ('fiveprime_acceptor_stem_sequence', 7)):
                feature_dict[f'{feature}_start'] = stop - length + 1
                feature_dict[f'{feature}_stop'] = stop
                stop -= length


def trnaseq_db_loader(input_queue, output_queue_Nu_summaries, output_queue_M_summaries, db_merger):
    """This client for `DatabaseMerger.load_trnaseq_database_sequence_summaries` is located outside the
    `DatabaseMerger` class to allow multiprocessing."""
    while True:
        trnaseq_db_path = input_queue.get()
        summaries_Nu, summaries_M = db_merger.load_trnaseq_database_sequence_summaries(trnaseq_db_path)
        for summary_Nu in summaries_Nu:
            output_queue_Nu_summaries.put((trnaseq_db_path, summary_Nu))
        for summary_M in summaries_M:
            output_queue_M_summaries.put((trnaseq_db_path, summary_M))
        output_queue_Nu_summaries.put(trnaseq_db_path)
        output_queue_M_summaries.put(trnaseq_db_path)


class ResultTabulator(object):

    def __init__(self, args, run=terminal.Run(), progress=terminal.Progress()):
        self.run = run
        self.progress = progress

        A = lambda x: args.__dict__[x] if x in args.__dict__ else None
        # Group 1: MANDATORY
        self.contigs_db_path = A('contigs_db')
        self.spec_profile_db_path = A('specific_profile_db')
        # Group 2: OPTIONAL
        self.nonspec_profile_db_path = A('nonspecific_profile_db')
        self.out_dir = os.path.abspath(A('output_dir')) if A('output_dir') else os.path.dirname(self.contigs_db_path)
        self.overwrite_out_dest = A('overwrite_output_destinations')

        if not self.contigs_db_path:
            raise ConfigError("Please provide the path to a `trnaseq`-variant contigs database using `--contigs-db` or `-c`.")
        if not self.spec_profile_db_path:
            raise ConfigError("Please provide the path to a profile database containing specific coverage information on tRNA seeds using `--specific-profile-db` or `-s`.")


    def process(self):
        self.sanity_check()
        self.contigs_db = dbops.ContigsDatabase(self.contigs_db_path, quiet=True)
        self.contig_names = self.contigs_db.db.get_single_column_from_table(tables.genes_in_contigs_table_name, 'contig')

        self.set_ordinal_features()
        self.generate_seed_output()
        self.generate_modification_output()

        self.contigs_db.disconnect()


    def sanity_check(self):
        """Check `anvi-tabulate-trnaseq` arguments."""
        self.contigs_db_info = DBInfo(self.contigs_db_path, expecting='contigs')
        if self.contigs_db_info.variant != 'trnaseq':
            raise ConfigError("The input contigs database is not of the `trnaseq` variant...")

        DBInfo(self.spec_profile_db_path, expecting='profile')
        if self.nonspec_profile_db_path:
            DBInfo(self.nonspec_profile_db_path, expecting='profile')
        self.spec_aux_db_path = os.path.join(os.path.dirname(self.spec_profile_db_path), 'AUXILIARY-DATA.db')
        DBInfo(self.spec_aux_db_path, expecting='auxiliary data for coverages')
        self.nonspec_aux_db_path = os.path.join(os.path.dirname(self.nonspec_profile_db_path), 'AUXILIARY-DATA.db') if self.nonspec_profile_db_path else None
        if self.nonspec_aux_db_path:
            DBInfo(self.nonspec_aux_db_path, expecting='auxiliary data for coverages')

        filesnpaths.is_output_dir_writable(self.out_dir)

        self.spec_seed_out_path = os.path.join(self.out_dir, 'SEEDS_SPECIFIC.txt')
        filesnpaths.is_output_file_writable(self.spec_seed_out_path, ok_if_exists=self.overwrite_out_dest)
        if os.path.exists(self.spec_seed_out_path) and self.overwrite_out_dest:
            os.remove(self.spec_seed_out_path)

        self.nonspec_seed_out_path = os.path.join(self.out_dir, 'SEEDS_NONSPECIFIC.txt') if self.nonspec_profile_db_path else None
        if self.nonspec_seed_out_path:
            filesnpaths.is_output_file_writable(self.nonspec_seed_out_path, ok_if_exists=self.overwrite_out_dest)
            if os.path.exists(self.nonspec_seed_out_path) and self.overwrite_out_dest:
                os.remove(self.nonspec_seed_out_path)

        self.mod_out_path = os.path.join(self.out_dir, 'MODIFICATIONS.txt')
        filesnpaths.is_output_file_writable(self.mod_out_path, ok_if_exists=self.overwrite_out_dest)
        if os.path.exists(self.mod_out_path) and self.overwrite_out_dest:
            os.remove(self.mod_out_path)


    def set_ordinal_features(self):
        # The term "feature" is used loosely in the following dict, as it separates out "subfeatures" of the
        # features just listed, e.g., `d_loop` is split into `d_loop_prealpha`, `d_loop_alpha`, etc.
        self.pretty_ordinal_extrema_dict = OrderedDict([('trna_his_position_0_start', 101),
                                                        ('trna_his_position_0_stop', 101),
                                                        ('fiveprime_acceptor_stem_sequence_start', 201),
                                                        ('fiveprime_acceptor_stem_sequence_stop', 207),
                                                        ('position_8_start', 301),
                                                        ('position_8_stop', 301),
                                                        ('position_9_start', 401),
                                                        ('position_9_stop', 401),
                                                        ('fiveprime_d_stem_sequence_start', 501),
                                                        ('fiveprime_d_stem_sequence_stop', 504),
                                                        ('d_loop_prealpha_start', 601),
                                                        ('d_loop_prealpha_stop', 602),
                                                        ('d_loop_alpha_start', 701),
                                                        ('d_loop_alpha_stop', 703), # variable: default α length range 1-3
                                                        ('d_loop_postalpha_start', 801),
                                                        ('d_loop_postalpha_stop', 802),
                                                        ('d_loop_beta_start', 901),
                                                        ('d_loop_beta_stop', 903), # variable: default β length range 1-3
                                                        ('d_loop_postbeta_start', 1001),
                                                        ('d_loop_postbeta_stop', 1001),
                                                        ('threeprime_d_stem_sequence_start', 1101),
                                                        ('threeprime_d_stem_sequence_stop', 1104),
                                                        ('position_26_start', 1201),
                                                        ('position_26_stop', 1201),
                                                        ('fiveprime_anticodon_stem_sequence_start', 1301),
                                                        ('fiveprime_anticodon_stem_sequence_stop', 1305),
                                                        ('anticodon_loop_start', 1401),
                                                        ('anticodon_loop_stop', 1407),
                                                        ('threeprime_anticodon_stem_sequence_start', 1501),
                                                        ('threeprime_anticodon_stem_sequence_stop', 1505),
                                                        ('v_loop_start', 1601),
                                                        ('v_loop_stop', 1623), # variable: default V loop length range 4-5; 9-23
                                                        ('fiveprime_t_stem_sequence_start', 1701),
                                                        ('fiveprime_t_stem_sequence_stop', 1705),
                                                        ('t_loop_start', 1801),
                                                        ('t_loop_stop', 1807),
                                                        ('threeprime_t_stem_sequence_start', 1901),
                                                        ('threeprime_t_stem_sequence_stop', 1905),
                                                        ('threeprime_acceptor_stem_sequence_start', 2001),
                                                        ('threeprime_acceptor_stem_sequence_stop', 2007),
                                                        ('discriminator_start', 2101),
                                                        ('discriminator_stop', 2101)])
        self.ordinal_extrema_dict = ordinal_extrema_dict = OrderedDict()
        self.ordinal_dict = ordinal_dict = OrderedDict()
        rank = 1
        for feature_item in zip(list(self.pretty_ordinal_extrema_dict.items())[::2],
                                list(self.pretty_ordinal_extrema_dict.items())[1::2]):
            ordinal_extrema_dict[feature_item[0][0]] = rank
            ordinal_extrema_dict[feature_item[1][0]] = rank + feature_item[1][1] - feature_item[0][1]
            feature_name = feature_item[0][0].split('_start')[0]
            for feature_index in range(1, feature_item[1][1] - feature_item[0][1] + 2):
                ordinal_dict[feature_name + '_' + str(feature_index)] = rank
                rank += 1
        self.reverse_ordinal_dict = OrderedDict([(rank, ordinal_name) for ordinal_name, rank in ordinal_dict.items()])

        d_loop_alpha_entries = [('d_loop_alpha_' + str(feature_index), str(feature_index + 15)) for feature_index
                                in range(1, ordinal_extrema_dict['d_loop_alpha_stop'] - ordinal_extrema_dict['d_loop_alpha_start'] + 2)]
        if len(d_loop_alpha_entries) > 2:
            d_loop_alpha_entries[2] = ('d_loop_alpha_3', '17a')
        if len(d_loop_alpha_entries) > 3:
            for entry_index, entry in d_loop_alpha_entries[3: ]:
                d_loop_alpha_entries[entry_index] = (entry[0], '')
        d_loop_beta_entries = [('d_loop_beta_' + str(feature_index), str(feature_index + 19)) for feature_index
                                in range(1, ordinal_extrema_dict['d_loop_beta_stop'] - ordinal_extrema_dict['d_loop_beta_start'] + 2)]
        if len(d_loop_beta_entries) > 1:
            d_loop_beta_entries[1] = ('d_loop_beta_2', '20a')
        if len(d_loop_beta_entries) > 2:
            d_loop_beta_entries[2] = ('d_loop_beta_3', '20b')
        if len(d_loop_beta_entries) > 3:
            for entry_index, entry in d_loop_beta_entries[3: ]:
                d_loop_beta_entries[entry_index] = (entry[0], '')
        self.canonical_dict = OrderedDict([('trna_his_position_0_1', '0')] +
                                          [('fiveprime_acceptor_stem_sequence_' + str(feature_index), str(feature_index)) for feature_index
                                           in range(1, ordinal_extrema_dict['fiveprime_acceptor_stem_sequence_stop'] - ordinal_extrema_dict['fiveprime_acceptor_stem_sequence_start'] + 2)] +
                                          [('position_8_1', '8'),
                                           ('position_9_1', '9')] +
                                          [('fiveprime_d_stem_sequence_' + str(feature_index), str(feature_index + 9)) for feature_index
                                           in range(1, ordinal_extrema_dict['fiveprime_d_stem_sequence_stop'] - ordinal_extrema_dict['fiveprime_d_stem_sequence_start'] + 2)] +
                                          [('d_loop_prealpha_' + str(feature_index), str(feature_index + 13)) for feature_index
                                           in range(1, ordinal_extrema_dict['d_loop_prealpha_stop'] - ordinal_extrema_dict['d_loop_prealpha_start'] + 2)] +
                                          d_loop_alpha_entries +
                                          [('d_loop_postalpha_' + str(feature_index), str(feature_index + 17)) for feature_index
                                           in range(1, ordinal_extrema_dict['d_loop_postalpha_stop'] - ordinal_extrema_dict['d_loop_postalpha_start'] + 2)] +
                                          d_loop_beta_entries +
                                          [('d_loop_postbeta_' + str(feature_index), str(feature_index + 20)) for feature_index
                                           in range(1, ordinal_extrema_dict['d_loop_postbeta_stop'] - ordinal_extrema_dict['d_loop_postbeta_start'] + 2)] +
                                          [('threeprime_d_stem_sequence_' + str(feature_index), str(feature_index + 21)) for feature_index
                                           in range(1, ordinal_extrema_dict['threeprime_d_stem_sequence_stop'] - ordinal_extrema_dict['threeprime_d_stem_sequence_start'] + 2)] +
                                          [('position_26_1', '26')] +
                                          [('fiveprime_anticodon_stem_sequence_' + str(feature_index), str(feature_index + 26)) for feature_index
                                           in range(1, ordinal_extrema_dict['fiveprime_anticodon_stem_sequence_stop'] - ordinal_extrema_dict['fiveprime_anticodon_stem_sequence_start'] + 2)] +
                                          [('anticodon_loop_' + str(feature_index), str(feature_index + 31)) for feature_index
                                           in range(1, ordinal_extrema_dict['anticodon_loop_stop'] - ordinal_extrema_dict['anticodon_loop_start'] + 2)] +
                                          [('threeprime_anticodon_stem_sequence_' + str(feature_index), str(feature_index + 38)) for feature_index
                                           in range(1, ordinal_extrema_dict['threeprime_anticodon_stem_sequence_stop'] - ordinal_extrema_dict['threeprime_anticodon_stem_sequence_start'] + 2)] +
                                          [('v_loop_' + str(feature_index), '') for feature_index in range(1, ordinal_extrema_dict['v_loop_stop'] - ordinal_extrema_dict['v_loop_start'] + 2)] +
                                          [('fiveprime_t_stem_sequence_' + str(feature_index), str(feature_index + 48)) for feature_index
                                           in range(1, ordinal_extrema_dict['fiveprime_t_stem_sequence_stop'] - ordinal_extrema_dict['fiveprime_t_stem_sequence_start'] + 2)] +
                                          [('t_loop_' + str(feature_index), str(feature_index + 53)) for feature_index
                                           in range(1, ordinal_extrema_dict['t_loop_stop'] - ordinal_extrema_dict['t_loop_start'] + 2)] +
                                          [('threeprime_t_stem_sequence_' + str(feature_index), str(feature_index + 60)) for feature_index
                                           in range(1, ordinal_extrema_dict['threeprime_t_stem_sequence_stop'] - ordinal_extrema_dict['threeprime_t_stem_sequence_start'] + 2)] +
                                          [('threeprime_acceptor_stem_sequence_' + str(feature_index), str(feature_index + 65)) for feature_index
                                           in range(1, ordinal_extrema_dict['threeprime_acceptor_stem_sequence_stop'] - ordinal_extrema_dict['threeprime_acceptor_stem_sequence_start'] + 2)] +
                                          [('discriminator_1', '73')])


    def generate_seed_output(self):
        contig_name_iter = iter(self.contig_names)
        feature_table_dict = self.contigs_db.db.get_table_as_dict(tables.trna_seed_feature_table_name)
        contig_sequence_dict = self.contigs_db.db.get_table_as_dict(
            tables.contig_sequences_table_name)
        seed_sequence_dict = {
            gene_callers_id: contig_sequence_dict[contig_name]['sequence']
            for gene_callers_id, contig_name in zip(feature_table_dict, self.contig_names)}
        correct_fragment_features(feature_table_dict, seed_sequence_dict)
        self.taxonomy_table_dict = taxonomy_table_dict = {}
        for taxonomy_item in self.contigs_db.db.get_table_as_dataframe(tables.trna_taxonomy_table_name,
                                                                       error_if_no_data=False,
                                                                       columns_of_interest=['gene_callers_id',
                                                                                            't_domain',
                                                                                            't_phylum',
                                                                                            't_class',
                                                                                            't_order',
                                                                                            't_family',
                                                                                            't_genus',
                                                                                            't_species',
                                                                                            'percent_identity']).itertuples():
            taxonomy_table_dict[taxonomy_item.gene_callers_id] = (taxonomy_item.t_domain if taxonomy_item.t_domain else '',
                                                                  taxonomy_item.t_phylum if taxonomy_item.t_phylum else '',
                                                                  taxonomy_item.t_class if taxonomy_item.t_class else '',
                                                                  taxonomy_item.t_order if taxonomy_item.t_order else '',
                                                                  taxonomy_item.t_family if taxonomy_item.t_family else '',
                                                                  taxonomy_item.t_genus if taxonomy_item.t_genus else '',
                                                                  taxonomy_item.t_species if taxonomy_item.t_species else '',
                                                                  str(taxonomy_item.percent_identity) if taxonomy_item.percent_identity else '')

        spec_profile_db = dbops.ProfileDatabase(self.spec_profile_db_path, quiet=True)
        get_meta_value = spec_profile_db.db.get_meta_value
        self.sample_names = sample_names = get_meta_value('samples').split(', ')
        sample_total_mean_spec_covs = tuple(map(float, get_meta_value('sample_total_mean_specific_coverage').split(', ')))
        # With one sample, the value is a single number, which must stay a string to be split.
        sample_total_discriminator_spec_covs = tuple(map(int, get_meta_value(
            'sample_total_discriminator_specific_coverage', try_as_type_int=False).split(', ')))
        mean_spec_cov_df = spec_profile_db.db.get_table_as_dataframe('mean_coverage_contigs', error_if_no_data=False)
        # zero-coverage contigs are stored in a separate table since profile db v42
        if 'zero_coverage_contigs' in spec_profile_db.db.get_table_names():
            zero_cov_contigs_df = spec_profile_db.db.get_table_as_dataframe('zero_coverage_contigs', error_if_no_data=False)
        else:
            zero_cov_contigs_df = pd.DataFrame()

        read_count_columns_dict = {}
        if tables.trna_seed_read_counts_table_name in spec_profile_db.db.get_table_names():
            absent_read_count_columns = ['0.0', '0.0', '0']
            sample_total_assigned_read_count_dict = dict(zip(sample_names, map(int, get_meta_value(
                'sample_total_assigned_read_count', try_as_type_int=False).split(', '))))
            read_count_rows = spec_profile_db.db.get_table_as_list_of_tuples(
                tables.trna_seed_read_counts_table_name)
            for _, contig_name, sample_name, assigned_read_count, own_read_count in read_count_rows:
                total_assigned_read_count = sample_total_assigned_read_count_dict[sample_name]
                read_count_columns_dict[(contig_name, sample_name)] = [
                    str(round(float(assigned_read_count), 1)),
                    str(round(assigned_read_count / total_assigned_read_count, 8)),
                    str(own_read_count)]
        else:
            absent_read_count_columns = ['', '', '']
            self.run.warning(f"The profile database of specific coverage does not have the number "
                             f"of reads assigned to each seed, so the columns for assigned and own "
                             f"reads will be empty in '{self.spec_seed_out_path}'. Rerun "
                             f"`anvi-merge-trnaseq` to get the numbers. If it warns that the "
                             f"tRNA-seq databases of some samples were migrated, rerun "
                             f"`anvi-trnaseq` on these samples first.")
        spec_profile_db.disconnect()
        mean_spec_cov_df = mean_spec_cov_df[['item', 'layer', 'value']]
        if not zero_cov_contigs_df.empty:
            zero_cov_contigs_df = zero_cov_contigs_df[['item', 'layer']].copy()
            zero_cov_contigs_df['value'] = 0.0
            mean_spec_cov_df = pd.concat([mean_spec_cov_df, zero_cov_contigs_df], ignore_index=True)
        mean_spec_cov_dict = {}
        for contig_name, contig_df in mean_spec_cov_df.groupby('item'):
            layer_values = dict(zip(contig_df['layer'], contig_df['value']))
            mean_spec_cov_dict[contig_name] = tuple(layer_values.get(s, 0.0) for s in sample_names)

        do_nonspec = True if self.nonspec_profile_db_path else False
        if do_nonspec:
            nonspec_profile_db = dbops.ProfileDatabase(self.nonspec_profile_db_path, quiet=True)
            get_meta_value = nonspec_profile_db.db.get_meta_value
            self.sample_names = sample_names = get_meta_value('samples').split(', ')
            mean_nonspec_cov_df = nonspec_profile_db.db.get_table_as_dataframe('mean_coverage_contigs', error_if_no_data=False)
            # zero-coverage contigs are stored in a separate table since profile db v42
            if 'zero_coverage_contigs' in nonspec_profile_db.db.get_table_names():
                zero_cov_contigs_df = nonspec_profile_db.db.get_table_as_dataframe('zero_coverage_contigs', error_if_no_data=False)
            else:
                zero_cov_contigs_df = pd.DataFrame()
            nonspec_profile_db.disconnect()
            mean_nonspec_cov_df = mean_nonspec_cov_df[['item', 'layer', 'value']]
            if not zero_cov_contigs_df.empty:
                zero_cov_contigs_df = zero_cov_contigs_df[['item', 'layer']].copy()
                zero_cov_contigs_df['value'] = 0.0
                mean_nonspec_cov_df = pd.concat([mean_nonspec_cov_df, zero_cov_contigs_df], ignore_index=True)
            mean_nonspec_cov_dict = {}
            for contig_name, contig_df in mean_nonspec_cov_df.groupby('item'):
                layer_values = dict(zip(contig_df['layer'], contig_df['value']))
                mean_nonspec_cov_dict[contig_name] = tuple(layer_values.get(s, 0.0) for s in sample_names)

        anticodon_aa_items = [(anticodon, aa) for aa, anticodon in
                              [anticodon_aa_item.split('_') for anticodon_aa_item in
                               self.contigs_db.db.get_single_column_from_table(tables.hmm_hits_table_name, 'gene_name')]]
        self.gene_callers_id_anticodon_aa_dict = gene_callers_id_anticodon_aa_dict = {}
        for gene_callers_id, anticodon_aa_item in enumerate(anticodon_aa_items):
            gene_callers_id_anticodon_aa_dict[gene_callers_id] = anticodon_aa_item
        anticodon_aa_iter = iter(anticodon_aa_items)

        # Coverages are stored as bytes or as a single integer when coverage is zero for the sample.
        # Convert coverage entries back to numpy arrays accordingly.
        convert_binary_blob_to_numpy_array = partial(utils.convert_binary_blob_to_numpy_array, dtype=auxiliarydataops.TRNASEQ_COVERAGE_DTYPE)
        convert_int_to_numpy_array = lambda x: np.zeros(x, dtype=auxiliarydataops.TRNASEQ_COVERAGE_DTYPE)
        def convert_coverage_entry_to_numpy_array(cov_entry):
            try:
                cov_array = convert_binary_blob_to_numpy_array(cov_entry)
            except TypeError:
                cov_array = convert_int_to_numpy_array(cov_entry)
            return cov_array

        spec_aux_db = auxiliarydataops.AuxiliaryDataForSplitCoverages(self.spec_aux_db_path, self.contigs_db_info.hash, db_variant='trnaseq')
        spec_aux_df = spec_aux_db.db.get_table_as_dataframe(tables.split_coverages_table_name)
        spec_aux_db.close()
        spec_aux_df['contig_name'] = spec_aux_df['split_name'].apply(lambda s: s.split('_split_00001')[0])
        spec_aux_df = spec_aux_df.drop('split_name', axis=1)
        spec_aux_df['coverages'] = spec_aux_df['coverages'].apply(convert_coverage_entry_to_numpy_array)

        if do_nonspec:
            nonspec_aux_db = auxiliarydataops.AuxiliaryDataForSplitCoverages(self.nonspec_aux_db_path, self.contigs_db_info.hash, db_variant='trnaseq')
            nonspec_aux_df = nonspec_aux_db.db.get_table_as_dataframe(tables.split_coverages_table_name)
            nonspec_aux_db.close()
            nonspec_aux_df['contig_name'] = spec_aux_df['contig_name'].values
            nonspec_aux_df = nonspec_aux_df.drop('split_name', axis=1)
            nonspec_aux_df['coverages'] = nonspec_aux_df['coverages'].apply(convert_coverage_entry_to_numpy_array)

        spec_covs_dict = {}
        sample_rel_discriminator_spec_cov_dict = {}
        for contig_name, contig_df in spec_aux_df.groupby('contig_name'):
            spec_covs_dict[contig_name] = dict(zip(contig_df['sample_name'], contig_df['coverages']))
            # The total is zero if the sample has no coverage in any of the seeds.
            sample_rel_discriminator_spec_cov_dict[contig_name] = tuple([
                round(covs[-1] / total_discriminator_cov, 8) if total_discriminator_cov else 0.0
                for covs, total_discriminator_cov
                in zip(contig_df['coverages'], sample_total_discriminator_spec_covs)])

        if do_nonspec:
            nonspec_covs_dict = {}
            for contig_name, contig_df in nonspec_aux_df.groupby('contig_name'):
                nonspec_covs_dict[contig_name] = dict(zip(contig_df['sample_name'], contig_df['coverages']))

        canonical_dict = self.canonical_dict
        spec_top_header = ("gene_callers_id",
                           "contig_name",
                           "anticodon",
                           "aa",
                           "domain",
                           "phylum",
                           "class",
                           "order",
                           "family",
                           "genus",
                           "species",
                           "taxon_percent_id",
                           "sample_name",
                           "mean_coverage",
                           "relative_mean_coverage",
                           "relative_discriminator_coverage",
                           "assigned_read_count",
                           "relative_assigned_read_count",
                           "own_read_count") + tuple(self.ordinal_dict.keys())
        spec_middle_header = "\t".join(("", ) * (len(spec_top_header) - len(self.ordinal_dict))
                                       + tuple(map(str, range(1, len(self.ordinal_dict) + 1)))) + "\n"
        spec_bottom_header = "\t".join(("", ) * (len(spec_top_header) - len(self.canonical_dict))
                                       + tuple([canonical_dict[ordinal_name] for ordinal_name in self.ordinal_dict])) + "\n"
        spec_top_header = "\t".join(spec_top_header) + "\n"

        if do_nonspec:
            nonspec_top_header = ("gene_callers_id",
                                  "contig_name",
                                  "anticodon",
                                  "aa",
                                  "domain",
                                  "phylum",
                                  "class",
                                  "order",
                                  "family",
                                  "genus",
                                  "species",
                                  "taxon_percent_id",
                                  "sample_name",
                                  "mean_coverage") + tuple(self.ordinal_dict.keys())
            nonspec_middle_header = "\t".join(("", ) * (len(spec_top_header) - len(self.ordinal_dict))
                                              + tuple(map(str, range(1, len(self.ordinal_dict) + 1)))) + "\n"
            nonspec_bottom_header = "\t".join(("", ) * (len(spec_top_header) - len(self.canonical_dict))
                                              + tuple([canonical_dict[ordinal_name] for ordinal_name in self.ordinal_dict])) + "\n"
            nonspec_top_header = "\t".join(nonspec_top_header) + "\n"


        spec_out_file = open(self.spec_seed_out_path, 'a')
        spec_out_file.write(spec_top_header + spec_middle_header + spec_bottom_header)
        if do_nonspec:
            nonspec_out_file = open(self.nonspec_seed_out_path, 'a')
            nonspec_out_file.write(nonspec_top_header + nonspec_middle_header + nonspec_bottom_header)

        reverse_ordinal_dict = self.reverse_ordinal_dict
        self.contig_name_gene_callers_id_dict = contig_name_gene_callers_id_dict = {}
        self.contig_feature_coord_dict = contig_feature_coord_dict = {}
        for gene_callers_id, feature_dict in feature_table_dict.items():
            contig_name = next(contig_name_iter)
            anticodon, aa = next(anticodon_aa_iter)
            contig_name_gene_callers_id_dict[contig_name] = gene_callers_id

            try:
                t_domain, t_phylum, t_class, t_order, t_family, t_genus, t_species, t_percent_id = taxonomy_table_dict[gene_callers_id]
            except KeyError:
                t_domain, t_phylum, t_class, t_order, t_family, t_genus, t_species, t_percent_id = ('', ) * 8

            sample_mean_spec_covs = mean_spec_cov_dict[contig_name]
            sample_rel_mean_spec_covs = [
                round(mean_spec_cov / total_mean_spec_cov, 8) if total_mean_spec_cov else 0.0
                for mean_spec_cov, total_mean_spec_cov
                in zip(sample_mean_spec_covs, sample_total_mean_spec_covs)]
            sample_rel_discriminator_spec_covs = sample_rel_discriminator_spec_cov_dict[contig_name]

            if do_nonspec:
                sample_mean_nonspec_covs = mean_nonspec_cov_dict[contig_name]

            contig_spec_covs_dict = spec_covs_dict[contig_name]
            if do_nonspec:
                contig_nonspec_covs_dict = nonspec_covs_dict[contig_name]
            sample_range = range(len(contig_spec_covs_dict))
            spec_contig_output_rows = []
            for sample_name, mean_spec_cov, rel_mean_cov, rel_discriminator_cov in zip(sample_names,
                                                                                       sample_mean_spec_covs,
                                                                                       sample_rel_mean_spec_covs,
                                                                                       sample_rel_discriminator_spec_covs):
                read_count_columns = read_count_columns_dict.get((contig_name, sample_name),
                                                                 absent_read_count_columns)
                spec_contig_output_rows.append([str(gene_callers_id),
                                                contig_name,
                                                anticodon,
                                                aa,
                                                t_domain,
                                                t_phylum,
                                                t_class,
                                                t_order,
                                                t_family,
                                                t_genus,
                                                t_species,
                                                t_percent_id,
                                                sample_name,
                                                str(round(mean_spec_cov, 1)),
                                                str(rel_mean_cov),
                                                str(rel_discriminator_cov),
                                                *read_count_columns])

            if do_nonspec:
                nonspec_contig_output_rows = []
                for spec_contig_output_row, mean_nonspec_cov in zip(spec_contig_output_rows, sample_mean_nonspec_covs):
                    # Leave out the columns that are only in the specific table.
                    nonspec_contig_output_rows.append(spec_contig_output_row[: -6] + [str(round(mean_nonspec_cov, 1))])

            feature_start_in_seq = None
            feature_stop_in_seq = None
            feature_ordinal_start = None

            tabulated_contig_spec_covs = [[] for sample_index in sample_range]
            if do_nonspec:
                tabulated_contig_nonspec_covs = [[] for sample_index in sample_range]
            feature_coord_map = {}
            ordinal_extremum_index = 0
            for ordinal_extremum_name, ordinal_extremum in self.ordinal_extrema_dict.items():
                try:
                    extremum_in_seq = feature_dict[ordinal_extremum_name]
                except KeyError:
                    if ordinal_extremum_name == 'd_loop_prealpha_start':
                        extremum_in_seq = feature_dict['d_loop_start']
                    elif ordinal_extremum_name == 'd_loop_prealpha_stop':
                        alpha_start_in_seq = feature_dict['alpha_start']
                        extremum_in_seq = alpha_start_in_seq - 1 if pd.notnull(alpha_start_in_seq) else np.nan
                    elif ordinal_extremum_name == 'd_loop_alpha_start':
                        extremum_in_seq = alpha_start_in_seq = feature_dict['alpha_start']
                    elif ordinal_extremum_name == 'd_loop_alpha_stop':
                        extremum_in_seq = alpha_stop_in_seq = feature_dict['alpha_stop']
                    elif ordinal_extremum_name == 'd_loop_postalpha_start':
                        extremum_in_seq = alpha_stop_in_seq + 1 if pd.notnull(alpha_stop_in_seq) else np.nan
                    elif ordinal_extremum_name == 'd_loop_postalpha_stop':
                        beta_start_in_seq = feature_dict['beta_start']
                        extremum_in_seq = beta_start_in_seq - 1 if pd.notnull(beta_start_in_seq) else np.nan
                    elif ordinal_extremum_name == 'd_loop_beta_start':
                        extremum_in_seq = beta_start_in_seq
                    elif ordinal_extremum_name == 'd_loop_beta_stop':
                        extremum_in_seq = beta_stop_in_seq = feature_dict['beta_stop']
                    elif ordinal_extremum_name == 'd_loop_postbeta_start':
                        extremum_in_seq = beta_stop_in_seq + 1 if pd.notnull(beta_stop_in_seq) else np.nan
                    elif ordinal_extremum_name == 'd_loop_postbeta_stop':
                        extremum_in_seq = feature_dict['d_loop_stop']

                if pd.notnull(feature_start_in_seq):
                    feature_stop_in_seq = extremum_in_seq
                    feature_ordinal_max_stop = ordinal_extremum
                    for ordinal_index, seq_index in enumerate(range(feature_start_in_seq, feature_stop_in_seq + 1)):
                        if seq_index >= 0:
                            for sample_num, spec_covs in enumerate(contig_spec_covs_dict.values()):
                                tabulated_contig_spec_covs[sample_num].append(spec_covs[seq_index])
                            if do_nonspec:
                                for sample_num, nonspec_covs in enumerate(
                                    contig_nonspec_covs_dict.values()):
                                    tabulated_contig_nonspec_covs[sample_num].append(
                                        nonspec_covs[seq_index])
                            rank = feature_ordinal_start + ordinal_index
                            feature_coord_map[seq_index] = (reverse_ordinal_dict[rank], rank)
                        else:
                            for sample_num in sample_range:
                                tabulated_contig_spec_covs[sample_num].append('')
                                if do_nonspec:
                                    tabulated_contig_nonspec_covs[sample_num].append('')
                    uncovered_ordinal_length = feature_ordinal_max_stop - feature_ordinal_start - ordinal_index
                    if uncovered_ordinal_length:
                        cov_extension = [''] * uncovered_ordinal_length
                        for sample_num in sample_range:
                            tabulated_contig_spec_covs[sample_num].extend(cov_extension)
                            if do_nonspec:
                                tabulated_contig_nonspec_covs[sample_num].extend(cov_extension)
                    feature_start_in_seq = None
                    feature_stop_in_seq = None
                    feature_ordinal_start = None
                    feature_ordinal_max_stop = None
                elif ordinal_extremum_index % 2 == 1:
                    cov_extension = [''] * (ordinal_extremum + 1 - feature_ordinal_start)
                    for sample_num in sample_range:
                        tabulated_contig_spec_covs[sample_num].extend(cov_extension)
                        if do_nonspec:
                            tabulated_contig_nonspec_covs[sample_num].extend(cov_extension)
                    feature_start_in_seq = None
                    feature_ordinal_start = None
                else:
                    feature_start_in_seq = extremum_in_seq
                    feature_ordinal_start = ordinal_extremum
                ordinal_extremum_index += 1

            contig_feature_coord_dict[contig_name] = feature_coord_map

            for spec_contig_output_row, contig_spec_covs_row in zip(spec_contig_output_rows, tabulated_contig_spec_covs):
                spec_out_file.write("\t".join(spec_contig_output_row + list(map(str, contig_spec_covs_row))) + "\n")
            if do_nonspec:
                for nonspec_contig_output_row, contig_nonspec_covs_row in zip(nonspec_contig_output_rows, tabulated_contig_nonspec_covs):
                    nonspec_out_file.write("\t".join(nonspec_contig_output_row + list(map(str, contig_nonspec_covs_row))) + "\n")


    def generate_modification_output(self):
        profile_db = dbops.ProfileDatabase(self.spec_profile_db_path)
        var_nts_df = profile_db.db.get_table_as_dataframe('variable_nucleotides')
        profile_db.disconnect()
        var_nts_df['contig_name'] = var_nts_df['split_name'].apply(lambda s: s.split('_split_00001')[0])
        contig_name_gene_callers_id_dict = self.contig_name_gene_callers_id_dict
        var_nts_df['gene_callers_id'] = var_nts_df['contig_name'].apply(lambda c: contig_name_gene_callers_id_dict[c])
        var_nts_df = var_nts_df.drop(['pos_in_contig',
                                      'corresponding_gene_call',
                                      'in_noncoding_gene_call',
                                      'in_coding_gene_call',
                                      'base_pos_in_codon',
                                      'codon_order_in_gene',
                                      'cov_outlier_in_split',
                                      'departure_from_reference',
                                      'competing_nts'],
                                     axis=1)
        var_nts_df = var_nts_df.sort_values('gene_callers_id')

        header = "\t".join(("gene_callers_id",
                            "contig_name",
                            "anticodon",
                            "aa",
                            "domain",
                            "phylum",
                            "class",
                            "order",
                            "family",
                            "genus",
                            "species",
                            "taxon_percent_id",
                            "seed_position",
                            "ordinal_name",
                            "ordinal_position",
                            "canonical_position",
                            "reference",
                            "sample_name")
                           + UNAMBIG_NTS) + "\n"
        out_file = open(self.mod_out_path, 'a')
        out_file.write(header)

        gene_callers_id_anticodon_aa_dict = self.gene_callers_id_anticodon_aa_dict
        taxonomy_table_dict = self.taxonomy_table_dict
        contig_feature_coord_dict = self.contig_feature_coord_dict
        canonical_dict = self.canonical_dict
        sample_names = self.sample_names
        for contig_index, contig_df in var_nts_df.groupby(['gene_callers_id', 'contig_name']):
            gene_callers_id = contig_index[0]
            contig_name = contig_index[1]
            anticodon, aa = gene_callers_id_anticodon_aa_dict[gene_callers_id]
            try:
                t_domain, t_phylum, t_class, t_order, t_family, t_genus, t_species, t_percent_id = taxonomy_table_dict[gene_callers_id]
            except KeyError:
                t_domain, t_phylum, t_class, t_order, t_family, t_genus, t_species, t_percent_id = ('', ) * 8
            gene_callers_id = str(gene_callers_id)
            contig_df = contig_df.sort_values('pos')
            feature_coord_dict = contig_feature_coord_dict[contig_name]
            for seed_pos, sub_df in contig_df.groupby('pos'):
                try:
                    ordinal_name, ordinal_pos = feature_coord_dict[seed_pos]
                except KeyError:
                    # The modification position may be 5' of the 5'-most feature defined in the
                    # seed, or features may be unknown because the seed is a fragment.
                    ordinal_name = 'NA'
                    ordinal_pos = 'NA'
                str_seed_pos = str(seed_pos)
                ordinal_pos = str(ordinal_pos)
                try:
                    canonical_pos = str(canonical_dict[ordinal_name])
                except KeyError:
                    canonical_pos = 'NA'
                sample_row_dict = {}
                for sample_row in sub_df.itertuples():
                    out_row = [gene_callers_id,
                               contig_name,
                               anticodon,
                               aa,
                               t_domain,
                               t_phylum,
                               t_class,
                               t_order,
                               t_family,
                               t_genus,
                               t_species,
                               t_percent_id,
                               str_seed_pos,
                               ordinal_name,
                               ordinal_pos,
                               canonical_pos,
                               sample_row.reference,
                               sample_row.sample_id]
                    sample_row_dict[out_row[-1]] = out_row
                    out_row.extend([str(getattr(sample_row, nt)) for nt in UNAMBIG_NTS])
                for sample_name in sample_names:
                    try:
                        out_row = sample_row_dict[sample_name]
                    except KeyError:
                        out_row = [gene_callers_id,
                                   contig_name,
                                   anticodon,
                                   aa,
                                   t_domain,
                                   t_phylum,
                                   t_class,
                                   t_order,
                                   t_family,
                                   t_genus,
                                   t_species,
                                   t_percent_id,
                                   str_seed_pos,
                                   ordinal_name,
                                   ordinal_pos,
                                   canonical_pos,
                                   sample_row.reference,
                                   sample_name] + [""] * len(UNAMBIG_NTS)
                    out_file.write("\t".join(out_row) + "\n")


class ResultPlotter(object):

    NT_COLORS = ('blue', 'green', 'orange', 'red')
    RANKS = ('domain', 'phylum', 'class', 'order', 'family', 'genus', 'species')
    DEFAULT_FORMAT_PARAM_DICT = {
        'nt_key_y': 1.07,
        'nt_key_font_size': 3,
        'group_id_y': 1.07,
        'group_id_font_size': 6,
        'seed_count_y': 1.07,
        'seed_count_font_size': 6,
        'cov_tick_font_size': 3,
        'mod_frac_tick_font_size': 2,
        'sample_rel_abund_font_size': 3,
        'ordinal_pos_tick_font_size': 4
    }

    def __init__(self, args, run=terminal.Run(width=100)):
        self.run = run

        A = lambda x: args.__dict__[x] if x in args.__dict__ else None
        # Group 1: MANDATORY
        self.contigs_db_path = A('contigs_db')
        self.spec_txt_path = A('seeds_specific_txt')
        self.mod_txt_path = A('modifications_txt')
        self.out_dir = A('output_dir')

        # Group 2: OPTIONAL
        self.overwrite_out_dest = A('overwrite_output_destinations')
        # The following parameter is not currently available to the user.
        self.nonspec_txt_path = None

        if not self.contigs_db_path:
            raise ConfigError("Please provide the path to a `trnaseq`-variant contigs database using `--contigs-db` or `-c`.")
        if not self.spec_txt_path:
            raise ConfigError("Please provide the path to a tRNA seeds table of data including specific coverages using `--seeds-specific-txt` or `-s`.")
        if not self.mod_txt_path:
            raise ConfigError("Please provide the path to a tRNA modifications table using `--modifications-txt` or `-m`.")

        self.format_param_dict = self.DEFAULT_FORMAT_PARAM_DICT.copy()


    def go(self):
        """Load data and get standard input from user to produce plots."""
        self.sanity_check()
        self.load_data()
        self.print_help()

        RANKS = self.RANKS
        DEFAULT_FORMAT_PARAM_DICT = self.DEFAULT_FORMAT_PARAM_DICT
        warning = self.run.warning
        while True:
            entry = input("\033[36;1;3mInput -> \033[0m")

            if entry == 'q':
                return
            elif entry == 'h':
                self.print_help()
                continue
            elif entry == 'f':
                self.print_formatting_options()
                continue

            loop_ranks = []
            format_command = False
            taxon_rank_filter = None
            taxon_filter = None
            single_aa = None
            single_anticodon = None
            out_dir = self.out_dir
            for field_index, field in enumerate([field.strip() for field in entry.split(';')]):
                split_field = field.split(',')

                if len(split_field) == 1:
                    if split_field[0] == '':
                        warning("An empty semicolon-delimited field was given.", "INVALID FIELD")
                        break

                    single_field = split_field[0]
                    if single_field == 'f':
                        if field_index > 0:
                            warning("A format command must start with f; and not include plot commands.", "INVALID FIELD")
                            break
                        format_command = True
                    elif single_field in RANKS:
                        loop_ranks.append(single_field)
                    elif single_field in AMINO_ACIDS:
                        if single_aa:
                            warning("Multiple amino acids were given.", "INVALID FIELD")
                            break
                        single_aa = single_field
                    elif single_field in ANTICODONS:
                        if single_anticodon:
                            warning("Multiple anticodons were given.", "INVALID FIELD")
                            break
                        single_anticodon = single_field
                    elif format_command:
                        if single_field == 'reset':
                            self.format_param_dict = DEFAULT_FORMAT_PARAM_DICT.copy()
                        else:
                            warning("A format option must have a value of 'reset' or be similar to 'nt_key_y, 1.1'", "INVALID FIELD")
                    else:
                        warning(f"{single_field} is not recognized as a taxonomic rank, amino acid, or anticodon.", "INVALID FIELD")
                        break
                elif len(split_field) == 2:
                    if format_command:
                        format_param = split_field[0].strip()
                        if format_param not in DEFAULT_FORMAT_PARAM_DICT:
                            warning(f"{format_param} is not recognized. Type f for format options.", "INVALID FIELD")
                            continue
                        try:
                            self.format_param_dict[format_param] = float(split_field[1].strip())
                        except ValueError:
                            warning(f"The value of {format_param} must be a number.", "INVALID FIELD")
                        continue

                    if split_field[0].strip() == 'outdir':
                        out_dir = split_field[1].strip()
                        if os.path.isdir(out_dir):
                            if not os.access(os.path.abspath(out_dir), os.W_OK):
                                warning(f"Permission denied to create files in {out_dir}", "INVALID DIRECTORY PATH")
                                break
                        else:
                            try:
                                os.makedirs(out_dir)
                            except OSError as e:
                                warning(f"The directory '{out_dir}' cannot be created: {e.strerror}.", "INVALID DIRECTORY PATH")
                                break
                        continue

                    if taxon_filter:
                        warning("Multiple fields with a comma, interpreted as a taxon, were given.", "INVALID FIELD")
                        break
                    taxon_rank_filter = split_field[0].strip()

                    if taxon_rank_filter not in RANKS:
                        warning(f"{taxon_rank_filter} is not recognized as a taxonomic rank.", "INVALID FIELD")
                        break
                    taxon_filter = split_field[1].strip()
                else:
                    warning(f"A field with {len(split_field) - 1} commas was given: '{field}'.", "INVALID FIELD")
                    break
            else:
                if format_command:
                    continue

                if not taxon_rank_filter and not loop_ranks:
                    warning("A taxon or at least one rank must be given.", "PROGRAM REQUIREMENT")
                    continue

                loop_ranks = sorted(loop_ranks, key=lambda rank: RANKS.index(rank))
                if taxon_rank_filter and loop_ranks:
                    if RANKS.index(taxon_rank_filter) >= RANKS.index(loop_ranks[0]):
                        warning(f"A taxon ('{taxon_rank_filter} {taxon_filter}') lower than a rank ('{loop_ranks[0]}') was given.", "INVALID FIELD")
                        continue

                if single_aa and single_anticodon:
                    if ANTICODON_AA_DICT[single_anticodon] == single_aa:
                        warning("An amino acid is not needed with the anticodon.", "UNNECESSARY FIELD")
                        single_aa = None
                    else:
                        warning(f"The anticodon ('{single_anticodon}') does not decode the amino acid ('{single_aa}').", "INVALID FIELD")
                        continue

                spec_df = self.spec_df
                mod_df = self.mod_df
                nonspec_df = self.nonspec_df if self.nonspec_txt_path else None

                if single_anticodon:
                    spec_df = spec_df[(spec_df['anticodon'] == single_anticodon)]
                    mod_df = mod_df[(mod_df['anticodon'] == single_anticodon)]
                    nonspec_df = nonspec_df[(nonspec_df['anticodon'] == single_anticodon)] if self.nonspec_txt_path else None

                if taxon_rank_filter:
                    # Subset the data to the taxon of interest.
                    spec_df = spec_df[(spec_df[taxon_rank_filter] == taxon_filter)]
                    mod_df = mod_df[(mod_df[taxon_rank_filter] == taxon_filter)]
                    nonspec_df = nonspec_df[(nonspec_df[taxon_rank_filter] == taxon_filter)] if self.nonspec_txt_path else None

                if single_anticodon:
                    if taxon_filter:
                        if loop_ranks: # (potentially) multiple taxa at ranks below the taxon filter
                            for rank in loop_ranks:
                                self.plot_rank(rank,
                                               spec_df,
                                               mod_df,
                                               ANTICODON_AA_DICT[single_anticodon],
                                               single_anticodon,
                                               out_dir,
                                               nonspec_df=nonspec_df)
                        else: # single taxon
                            self.plot_items(spec_df,
                                            mod_df,
                                            ANTICODON_AA_DICT[single_anticodon],
                                            single_anticodon,
                                            taxon_rank_filter,
                                            taxon_filter,
                                            out_dir,
                                            nonspec_df=nonspec_df)
                    else: # (potentially) multiple taxa
                        for rank in loop_ranks:
                            self.plot_rank(rank,
                                           spec_df,
                                           mod_df,
                                           ANTICODON_AA_DICT[single_anticodon],
                                           single_anticodon,
                                           out_dir,
                                           nonspec_df=nonspec_df)
                else: # (potentially) multiple anticodons
                    if single_aa:
                        for anticodon in AA_ANTICODON_DICT[single_aa]:
                            anticodon_spec_df = spec_df[(spec_df['anticodon'] == anticodon)]
                            anticodon_mod_df = mod_df[(mod_df['anticodon'] == anticodon)]
                            anticodon_nonspec_df = nonspec_df[(nonspec_df['anticodon'] == anticodon)] if self.nonspec_txt_path else None
                            if taxon_filter:
                                if loop_ranks: # (potentially) multiple taxa at ranks below the taxon filter
                                    for rank in loop_ranks:
                                        self.plot_rank(rank,
                                                       anticodon_spec_df,
                                                       anticodon_mod_df,
                                                       single_aa,
                                                       anticodon,
                                                       out_dir,
                                                       nonspec_df=anticodon_nonspec_df)
                                else: # single taxon
                                    self.plot_items(anticodon_spec_df,
                                                    anticodon_mod_df,
                                                    single_aa,
                                                    anticodon,
                                                    taxon_rank_filter,
                                                    taxon_filter,
                                                    out_dir,
                                                    nonspec_df=anticodon_nonspec_df)
                            else: # (potentially) multiple taxa
                                for rank in loop_ranks:
                                    self.plot_rank(rank,
                                                   anticodon_spec_df,
                                                   anticodon_mod_df,
                                                   single_aa,
                                                   anticodon,
                                                   out_dir,
                                                   nonspec_df=anticodon_nonspec_df)
                    else: # all anticodons
                        for aa, anticodons in AA_ANTICODON_DICT.items():
                            for anticodon in anticodons:
                                anticodon_spec_df = spec_df[(spec_df['anticodon'] == anticodon)]
                                anticodon_mod_df = mod_df[(mod_df['anticodon'] == anticodon)]
                                anticodon_nonspec_df = nonspec_df[(nonspec_df['anticodon'] == anticodon)] if self.nonspec_txt_path else None
                                if taxon_filter:
                                    if loop_ranks: # (potentially) multiple taxa at ranks below the taxon filter
                                        for rank in loop_ranks:
                                            self.plot_rank(rank,
                                                           anticodon_spec_df,
                                                           anticodon_mod_df,
                                                           aa,
                                                           anticodon,
                                                           out_dir,
                                                           nonspec_df=anticodon_nonspec_df)
                                    else: # single taxon
                                        self.plot_items(anticodon_spec_df,
                                                        anticodon_mod_df,
                                                        aa,
                                                        anticodon,
                                                        taxon_rank_filter,
                                                        taxon_filter,
                                                        out_dir,
                                                        nonspec_df=anticodon_nonspec_df)
                                else: # (potentially) multiple taxa
                                    for rank in loop_ranks:
                                        self.plot_rank(rank,
                                                       anticodon_spec_df,
                                                       anticodon_mod_df,
                                                       aa,
                                                       anticodon,
                                                       out_dir,
                                                       nonspec_df=anticodon_nonspec_df)
                print("\n")


    def sanity_check(self):
        """Check `anvi-plot-trnaseq` arguments."""
        self.contigs_db_info = DBInfo(self.contigs_db_path, expecting='contigs')
        if self.contigs_db_info.variant != 'trnaseq':
            raise ConfigError("The input contigs database is not of the `trnaseq` variant...")

        filesnpaths.is_file_tab_delimited(self.spec_txt_path)
        if self.nonspec_txt_path:
            filesnpaths.is_file_tab_delimited(self.nonspec_txt_path)
        filesnpaths.is_file_tab_delimited(self.mod_txt_path)

        if self.out_dir:
            filesnpaths.is_output_dir_writable(self.out_dir)


    def load_data(self):
        # Load the tables of seed specific coverages and modifications.
        dtype_dict = {rank: str for rank in self.RANKS}
        self.spec_df = spec_df = pd.read_csv(self.spec_txt_path, sep='\t', header=[0, 1, 2], dtype=dtype_dict)

        # The column multiindex has 3 levels. Some of the labels in the levels should be empty
        # strings, but upon loading the table, these are replaced with default values that need to
        # be changed to empty strings. The column multiindex for the positional coverage columns
        # also needs to be isolated.
        new_header = []
        cov_header = []
        in_cov_cols = False
        self.cov_x_labels = cov_x_labels = []
        for col_names in spec_df.columns:
            new_col_names = []
            for col_name in col_names:
                if 'Unnamed: ' in col_name:
                    new_col_names.append('')
                else:
                    new_col_names.append(col_name)
                if col_name == 'trna_his_position_0_1':
                    in_cov_cols = True
            new_header.append(new_col_names)
            if in_cov_cols:
                cov_header.append(tuple(new_col_names))
                cov_x_labels.append(new_col_names[2])
        spec_df.columns = pd.MultiIndex.from_tuples(new_header)
        self.cov_index = pd.MultiIndex.from_tuples(cov_header)

        self.cov_length = len(self.cov_index.levels[0])
        self.cov_x_values = np.arange(self.cov_length)

        self.mod_y_ticks = np.arange(0, 1.25, 0.25)

        # Each seed in a seeds coverage table has rows for all samples in the same order. Get sample
        # names from the first seed in the table.
        self.num_samples = len(set(spec_df['sample_name']))
        self.sample_names = spec_df['sample_name'].iloc[: self.num_samples].tolist()

        dtype_dict = {rank: str for rank in self.RANKS}
        dtype_dict['ordinal_position'] = pd.Int16Dtype()
        dtype_dict['canonical_position'] = str
        self.mod_df = pd.read_csv(self.mod_txt_path, sep='\t', header=0, dtype=dtype_dict)


    def print_help(self):
        self.run.warning("", header="INPUT HELP", lc='green')
        info_single = self.run.info_single
        info_single("This program generates plots of seed coverage and modification levels across samples.", cut_after=100)
        info_single("Use a semicolon to separate fields and a comma to separate rank and taxon within a field.", cut_after=100, nl_after=1)

        info_single("Write a single plot by specifying a taxon and anticodon.", mc='cyan')
        info_single("This input will plot Clostridia Arg-TCT seeds: class, Clostridia; TCT", mc='magenta', level=2)
        info_single("Redundant but accepted: class, Clostridia; Arg; TCT", mc='magenta', level=2, nl_after=1)

        info_single("Write plots at a single taxonomic rank.", mc='cyan')
        info_single("Every class + every anticodon: class", mc='magenta', level=2)
        info_single("Every class + Arg-TCT: class; TCT", mc='magenta', level=2, nl_after=1)

        info_single("Write plots for every anticodon decoding an amino acid.", mc='cyan')
        info_single("One class + every Arg anticodon: class, Clostridia; Arg", mc='magenta', level=2)
        info_single("Every class + every Arg anticodon: class; Arg", mc='magenta', level=2, nl_after=1)

        info_single("Write plots for multiple taxonomic ranks.", mc='cyan')
        info_single("Every phylum and class + every anticodon: phylum; class", mc='magenta', level=2)
        info_single("Every order in class Clostridia + every anticodon: class, Clostridia; order", mc='magenta', level=2)
        info_single("Every genus in class Clostridia + Arg-TCT: class, Clostridia; genus; TCT", mc='magenta', level=2)
        info_single("Every order and family in class Clostridia + every Arg anticodon: class, Clostridia; order; family; Arg", cut_after=120, mc='magenta', level=2)
        info_single("Invalid: phylum; class, Clostridia", mc='red', level=2, nl_after=1)

        info_single("The output directory can be changed to a new or existing directory.", mc='cyan', cut_after=100)
        info_single("Example: class, Clostridia; Arg; outdir, plots/class/Clostridia/aa/Arg", mc='magenta', level=2, nl_after=1)

        info_single("Only one taxon, amino acid, or anticodon can be given at a time.", mc='cyan')
        info_single("Invalid: phylum, Firmicutes; class, Clostridia", mc='red', level=2)
        info_single("Invalid: class, Clostridia; class, Bacteroidia", mc='red', level=2)
        info_single("Invalid: Arg; Asp", mc='red', level=2, nl_after=1)

        info_single("Alter plot appearance with format options.", mc='cyan')
        info_single("The available parameters, such as tick label size, may need to be tuned to make everything fit.", cut_after=120, mc='magenta', level=2)
        info_single("A format command affects all subsequent plots.", mc='magenta', level=2)
        info_single("A format command starts with f;", mc='magenta', level=2)
        info_single("Example: f; sample_rel_abund_font_size, 2; group_id_y, 1.1; seed_count_y, 1.1", mc='magenta', cut_after=120, level=2)
        info_single("A format command should not include a command to make a plot.", mc='magenta', level=2)
        info_single("Invalid: f; sample_rel_abund_font_size, 2; class", mc='red', level=2)
        info_single("Reset format options to their default values: f; reset", mc='magenta', level=2, nl_after=1)

        info_single("Type f for format options.")
        info_single("Type h for this help message.")
        info_single("Type q to quit.", nl_after=2)


    def print_formatting_options(self):
        self.run.warning("", header="FORMAT OPTIONS", lc='green')
        info_single = self.run.info_single
        info_single("The name and default value of the option is given.", mc='magenta', level=1)
        for param, value in self.DEFAULT_FORMAT_PARAM_DICT.items():
            info_single(f"{param}, {value}", mc='yellow', level=2)
        print("\n")


    def plot_rank(self, rank, spec_df, mod_df, aa, anticodon, out_dir, nonspec_df=None):
        spec_gb = spec_df.groupby(rank)
        mod_gb = mod_df.groupby(rank)
        nonspec_gb = nonspec_df.groupby(rank) if self.nonspec_txt_path else None

        for taxon, taxon_spec_df in spec_gb:
            try:
                taxon_mod_df = mod_gb.get_group(taxon)
            except KeyError:
                taxon_mod_df = pd.DataFrame(columns=self.mod_df.columns)
            taxon_nonspec_df = nonspec_gb.get_group(taxon) if self.nonspec_txt_path else None

            self.plot_items(taxon_spec_df, taxon_mod_df, aa, anticodon, rank, taxon, out_dir, nonspec_df=taxon_nonspec_df)


    def plot_items(self, spec_df, mod_df, aa, anticodon, rank, taxon, out_dir, nonspec_df=None):
        if spec_df.empty:
            if self.nonspec_txt_path:
                if nonspec_df.empty:
                    self.run.info_single(f"No values for {rank} {taxon} {aa}-{anticodon}")
                    return
            else:
                self.run.info_single(f"No values for {rank} {taxon} {aa}-{anticodon}")
                return

        sample_spec_gb = spec_df.groupby(('sample_name', '', ''))
        sample_mod_gb = mod_df.groupby('sample_name')

        plt.figure(1)
        num_samples = self.num_samples
        GridSpec(num_samples, 1)

        bottom_cov_ax = plt.subplot2grid((num_samples, 1), (num_samples - 1, 0))
        cov_axs = []
        for grid_row in range(0, num_samples - 1):
            cov_ax = plt.subplot2grid((num_samples, 1), (grid_row, 0), sharex=bottom_cov_ax)
            cov_ax.tick_params(bottom=False, labelbottom=False)
            cov_axs.append(cov_ax)
        cov_axs.append(bottom_cov_ax)

        plt.subplots_adjust(hspace=0)

        format_param_dict = self.format_param_dict
        cov_index = self.cov_index
        cov_length = self.cov_length
        cov_x_values = self.cov_x_values
        cov_x_labels = self.cov_x_labels
        NT_COLORS = self.NT_COLORS
        mod_y_ticks = self.mod_y_ticks
        ax_count = -1
        for sample_name, cov_ax in zip(self.sample_names, cov_axs):
            ax_count += 1
            try:
                sample_spec_df = sample_spec_gb.get_group(sample_name)
            except KeyError:
                raise ConfigError("The input seeds specific coverage table appears not to have been generated correctly -- "
                                  "not every seed has a row for every sample. "
                                  "If you (wisely) generated the table with `anvi-tabulate-trnaseq` please contact the developer.")

            sum_rel_mean_spec_cov = sample_spec_df['relative_mean_coverage'].sum(axis=0)
            if sum_rel_mean_spec_cov == 0:
                cov_ax.tick_params(left=False, right=False, bottom=False, labelleft=False, labelright=False)
                cov_ax.annotate(f"{sample_name}",
                                xy=(1.04, 1),
                                xycoords=('axes fraction', 'axes fraction'),
                                va='top',
                                fontsize=format_param_dict['sample_rel_abund_font_size'])
                continue

            # Display seed coverages from bottom to top in descending order of mean specific coverage.
            sample_spec_df = sample_spec_df.sort_values('mean_coverage', ascending=False)

            # Seeds that are fragments lack the first positions of the tRNA, or their positions are
            # unknown. Set these blanks in the table to zero if other seeds have the positions, or
            # else the sums would be missing.
            spec_cov_df = sample_spec_df[cov_index]
            is_missing_df = spec_cov_df.ffill(axis=1).isna() & spec_cov_df.notna().any()
            spec_cov_array = spec_cov_df.mask(is_missing_df, 0).values
            cov_y_values = np.zeros(self.cov_length)
            for spec_covs, mean_spec_cov in zip(spec_cov_array, sample_spec_df['mean_coverage']):
                cov_y_values += spec_covs
                cov_ax.plot(cov_x_values, cov_y_values, linewidth=0.15, color='gray')

            # Plot a line showing the total specific coverage of all seeds under consideration.
            cov_ax.plot(cov_x_values, spec_cov_array.sum(axis=0), linewidth=0.15, color='purple')

            # Leave space above the highest coverage, or else a line that is nearly flat looks like
            # the upper edge of the subplot.
            cov_ax.set_ylim(0, 1.05 * cov_ax.dataLim.ymax)
            cov_ax.yaxis.set_tick_params(labelsize=format_param_dict['cov_tick_font_size'], length=2, pad=0)
            if ax_count == 0 and ax_count == len(cov_axs) - 1:
                cov_ax.yaxis.set_major_locator(MaxNLocator(nbins=3, steps=[5], integer=True, min_n_ticks=2))
            elif ax_count == 0:
                cov_ax.yaxis.set_major_locator(MaxNLocator(nbins=3, steps=[5], integer=True, prune='lower', min_n_ticks=2))
            elif ax_count == len(cov_axs) - 1:
                cov_ax.yaxis.set_major_locator(MaxNLocator(nbins=3, steps=[5], integer=True, prune='upper', min_n_ticks=2))
            else:
                cov_ax.yaxis.set_major_locator(MaxNLocator(nbins=3, steps=[5], integer=True, prune='both', min_n_ticks=2))

            sum_rel_discriminator_spec_cov = sample_spec_df['relative_discriminator_coverage'].sum(axis=0)

            # Fragments with unknown positions before the T arm are only part of the total coverage
            # from there on. Show their share of the coverage, as the total is lower without them.
            t_arm_index = cov_index.get_level_values(0).get_loc('fiveprime_t_stem_sequence_1')
            t_arm_covs = spec_cov_df.iloc[:, t_arm_index]
            unknown_covs = t_arm_covs[spec_cov_df.iloc[:, : t_arm_index].isna().all(axis=1)]
            unknown_fraction = unknown_covs.sum() / max(t_arm_covs.sum(), 1)
            unknown_text = f"1-48 unknown: {unknown_fraction:.0%}" if unknown_fraction >= 0.01 else ""

            cov_ax.annotate(f"{sample_name}\n{unknown_text}\nRel abunds\nmean: {sum_rel_mean_spec_cov:.1e}\n3': {sum_rel_discriminator_spec_cov:.1e}",
                            xy=(1.04, 0.98),
                            xycoords=('axes fraction', 'axes fraction'),
                            va='top',
                            fontsize=format_param_dict['sample_rel_abund_font_size'])

            mod_ax = cov_ax.twinx()
            try:
                sample_mod_df = sample_mod_gb.get_group(sample_name)
            except KeyError:
                # The seeds under consideration have no modifications.
                mod_ax.tick_params(right=False, labelright=False)
                continue

            for ordinal_pos, pos_df in sample_mod_df.groupby('ordinal_position'):
                try:
                    total_pos_cov = np.nansum(spec_cov_array[:, ordinal_pos - 1])
                except IndexError:
                    # The ordinal position is NaN when the modification position is 5' of the
                    # 5'-most feature defined in the seed.
                    continue
                if not total_pos_cov:
                    # No seed has coverage here.
                    continue
                mod_nt_covs = pos_df[UNAMBIG_NTS_LIST].sum(axis=0)
                nt_order = np.argsort(mod_nt_covs)[::-1]
                nt_colors = [NT_COLORS[nt_int] for nt_int in nt_order]
                prev_mod_nt_freq = 0
                for mod_nt_cov, nt_color in zip(mod_nt_covs[nt_order], nt_colors):
                    mod_nt_freq = mod_nt_cov / total_pos_cov
                    mod_ax.bar([ordinal_pos - 1], mod_nt_freq, width=0.5, bottom=prev_mod_nt_freq, color=nt_color)
                    prev_mod_nt_freq += mod_nt_freq

            mod_ax.set_ylim(0, 1)
            if ax_count == 0 and ax_count == len(cov_axs) - 1:
                mod_ax.set_yticks(mod_y_ticks)
            elif ax_count == 0:
                mod_ax.set_yticks(mod_y_ticks[1: ])
            elif ax_count == len(cov_axs) - 1:
                mod_ax.set_yticks(mod_y_ticks[: -1])
            else:
                mod_ax.set_yticks(mod_y_ticks[1: -1])
            mod_ax.yaxis.set_tick_params(labelsize=format_param_dict['mod_frac_tick_font_size'], length=2, pad=0)

        bottom_cov_ax.set_xlim(-1, cov_length)
        bottom_cov_ax.set_xticks(cov_x_values)
        bottom_cov_ax.set_xticklabels(cov_x_labels, fontsize=format_param_dict['ordinal_pos_tick_font_size'], rotation='vertical')
        bottom_cov_ax.xaxis.set_tick_params(length=2, pad=0)

        top_cov_ax = cov_axs[0]
        # Place a color key in the upper left corner for modification nt coverages.
        NT_COLORS = self.NT_COLORS
        nt_num = 0
        for nt, nt_color in zip(UNAMBIG_NTS, NT_COLORS):
            top_cov_ax.annotate(f"{nt}",
                                xy=(0.01 + 0.007 * nt_num, format_param_dict['nt_key_y']),
                                xycoords=('axes fraction', 'axes fraction'),
                                fontsize=format_param_dict['nt_key_font_size'],
                                ha='center',
                                color=nt_color)
            nt_num += 1

        top_cov_ax.annotate(f"{aa}-{anticodon}\n{rank.capitalize()} {taxon}",
                            xy=(0.05, format_param_dict['group_id_y']),
                            xycoords=('axes fraction', 'axes fraction'),
                            fontsize=format_param_dict['group_id_font_size'])

        top_cov_ax.annotate(f"Seeds: {pp(len(sample_spec_df))}",
                            xy=(1, format_param_dict['seed_count_y']),
                            xycoords=('axes fraction', 'axes fraction'),
                            ha='right',
                            fontsize=format_param_dict['seed_count_font_size'])

        filename = f"{aa}_{anticodon}_{rank}_{taxon}.png"
        out_path = os.path.join(out_dir, filename)
        overwritten = True if os.path.exists(out_path) else False
        try:
            plt.savefig(out_path, dpi=600, bbox_inches='tight')
        except ValueError as e:
            # Labels far from the subplots can make the image too large to be drawn.
            self.run.warning(f"{out_path} was not written. {e} Check the format options of labels, or type "
                             "f; reset to restore the default format.", "INVALID FORMAT")
            return
        self.run.info_single(f"{out_path}{' overwritten' if overwritten else ''}", mc='green')
