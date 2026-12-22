#!/usr/bin/env python
"""Pairwise global identity matrix for the sequences in a FASTA file.

Identity is the number of identical aligned positions divided by the length of
the shorter sequence, so unaligned positions of the shorter sequence count as
differences. Terminal gaps are free for proteins and penalised like internal
gaps for DNA.

usage: pairwise_identity.py input.fa {nt,aa} output.tsv
"""

import sys
import itertools

from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices


def make_aligner(seq_type):
    aligner = PairwiseAligner()
    aligner.mode = 'global'
    if seq_type == 'aa':
        aligner.substitution_matrix = substitution_matrices.load('BLOSUM62')
        aligner.open_gap_score = -11
        aligner.extend_gap_score = -1
        aligner.end_gap_score = 0
    else:
        aligner.match_score = 2
        aligner.mismatch_score = -3
        aligner.open_gap_score = -5
        aligner.extend_gap_score = -2
        # free DNA end gaps let unrelated sequences slide off each other entirely
    return aligner


def identity(aligner, a, b):
    aln = aligner.align(a, b)[0]
    matches = sum(1 for x, y in zip(aln[0], aln[1]) if x == y and x != '-')
    return matches / min(len(a), len(b))


def main():
    fasta, seq_type, output = sys.argv[1:4]
    records = [(r.id, str(r.seq).upper().rstrip('*')) for r in SeqIO.parse(fasta, 'fasta')]
    aligner = make_aligner(seq_type)
    names = [n for n, _ in records]
    matrix = {(n, n): 1.0 for n in names}
    for (n1, s1), (n2, s2) in itertools.combinations(records, 2):
        matrix[(n1, n2)] = matrix[(n2, n1)] = identity(aligner, s1, s2)

    with open(output, 'w') as out:
        out.write('\t'.join(['name'] + names) + '\n')
        for n1 in names:
            out.write('\t'.join([n1] + [f'{matrix[(n1, n2)] * 100:.1f}' for n2 in names]) + '\n')


if __name__ == '__main__':
    main()
