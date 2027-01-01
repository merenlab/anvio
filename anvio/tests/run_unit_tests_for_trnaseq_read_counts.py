#!/usr/bin/env python
# Tests for the reads that `anvi-merge-trnaseq` assigns to tRNA seeds and `anvi-tabulate-trnaseq`
# reports, and for the positions of nucleotides in a seed that is a fragment. Five samples with
# made-up reads of five tRNAs go through the programs, starting with `anvi-trnaseq`.

import os
import csv
import sys
import tempfile
import subprocess

from concurrent.futures import ThreadPoolExecutor

import anvio.terminal as terminal

run = terminal.Run(width=50)

# A, B, and C have the same 42 nucleotides at the 3' end, and A and B have the same 50
A = 'GGGTGATTAGCTCAGCTGGGAGAGCACCTCCCTTACAAGGAGGGGGTCGGCGGTTCGATCCCGTCATCACCCACCA'
B = 'GGGTGATTGGCTCAGTTGGTAGAGCGCCTCCCTTACAAGGAGGGGGTCGGCGGTTCGATCCCGTCATCACCCACCA'
C = 'GGGTGATTAGCTCAGTTGGTAGAGCACCTCCTTGACAAGGAGGGGGTCGGCGGTTCGATCCCGTCATCACCCACCA'

# L has a long variable loop. F is a fragment that starts after the anticodon and differs from L by
# one nucleotide
L = 'GCGGATGTGGTGGAATTGGTAGACACACACGTTTGAGGGGCGTGTGGCTTCGGCCTTGCGAGTTCAAGTCTCGCCATCCGCACCA'
F_start = 38
F = L[F_start:67] + 'A' + L[68:]

# different kinds of reads of A
A_reads = [
    # a modified nucleotide at position 26 is read as two other nucleotides, or left out
    A, A[:25] + 'G' + A[26:], A[:25] + 'T' + A[26:], A[:25] + A[26:],
    # without the nucleotide at position 24, the read is only recognized as tRNA by its alignment
    A[:23] + A[24:],
    # two extra nucleotides at the 5' end, and no CCA at the 3' end
    'TT' + A[:73]]

# names of the tRNAs that reads can come from, sequences, and numbers of reads
sample_reads_dict = {
    # the example in the documentation of the artifact `trnaseq-profile-db`
    'one': [*[('A', sequence, 10) for sequence in A_reads], ('B', B, 20), ('C', C[-65:], 40),
            ('AB', A[-50:], 40), ('ABC', A[-36:], 80)],
    # the 3' fragments fit A, B, and C, but only A has longer reads in this sample. the 5' fragments
    # fit no seed, but they are in a sequence of A, so they are own reads of A
    'two': [('A', A, 30), ('A', A[:40], 10), ('ABC', A[-36:], 10)],
    # the fragments of A and B lack longer reads, so they are divided by the own reads of the seeds
    # in all samples, 125 to 25. the shorter fragments are then divided 100 to 20 to 40
    'three': [('C', C[-65:], 40), ('AB', A[-43:], 120), ('ABC', A[-36:], 160)],
    # the fragments from the middle of A and B fit no seed, but they are in sequences of both. the
    # sample has no longer reads that end with them, so they are divided by the own reads of the
    # seeds in all samples, 125 to 25. the 3' fragments fit B, and also A, because reads of A with G
    # at position 26 in sample 'one' end with them. in sample 'four', only B has longer reads that
    # end with them, so all of them are assigned to B
    'four': [('A', A, 25), ('B', B, 5), ('AB', A[30:60], 12), ('AB', B[-56:], 14)],
    # all reads fit one seed
    'five': [('L', L, 30), ('F', F, 20)]}

# assigned and own reads of the seeds. seeds that are not listed have none
expected_read_counts_dict = {
    'one': {'A': (135, 60), 'B': (45, 20), 'C': (60, 40)},
    'two': {'A': (50, 40), 'B': (0, 0), 'C': (0, 0)},
    'three': {'A': (200, 0), 'B': (40, 0), 'C': (80, 40)},
    'four': {'A': (35, 25), 'B': (21, 5), 'C': (0, 0)},
    'five': {'L': (30, 30), 'F': (20, 20)}}


def run_program(name, *arguments):
    command = [sys.executable, '-m', f'anvio.cli.{name}', *arguments, '--quiet', '--no-progress']
    subprocess.run(command, check=True)


def make_trnaseq_db(directory, sample_name):
    """Runs `anvi-trnaseq` on the reads of the sample, and returns the path of the database"""

    fasta_path = os.path.join(directory, f'{sample_name}.fa')
    with open(fasta_path, 'w') as fasta_file:
        num_reads = 0
        for tRNA_names, sequence, read_count in sample_reads_dict[sample_name]:
            for _ in range(read_count):
                num_reads += 1
                # a seed is named after its first read, which tells the seeds apart in the output
                fasta_file.write(f'>{tRNA_names}_{num_reads}\n{sequence}\n')

    sample_directory = os.path.join(directory, sample_name)
    run_program('trnaseq', '-f', fasta_path, '-S', sample_name, '-o', sample_directory)

    return os.path.join(sample_directory, f'{sample_name}-TRNASEQ.db')


with tempfile.TemporaryDirectory() as directory:
    with ThreadPoolExecutor() as executor:
        directories = [directory] * len(sample_reads_dict)
        trnaseq_db_paths = list(executor.map(make_trnaseq_db, directories, sample_reads_dict))

    merged_directory = os.path.join(directory, 'MERGED')
    run_program('merge_trnaseq', *trnaseq_db_paths, '-o', merged_directory, '-n', 'MADE_UP')

    contigs_db_path = os.path.join(merged_directory, 'CONTIGS.db')
    profile_db_path = os.path.join(merged_directory, 'SPECIFIC_COVERAGE', 'PROFILE.db')
    run_program('tabulate_trnaseq', '-c', contigs_db_path, '-s', profile_db_path, '-o', directory)

    with open(os.path.join(directory, 'SEEDS_SPECIFIC.txt')) as seeds_file:
        header, _, _, *rows = csv.reader(seeds_file, delimiter='\t')

num_tests = 0
first_position_index = header.index('trna_his_position_0_1')
seed_positions_dict = {}
for row in rows:
    row_dict = dict(zip(header, row))
    sample_name = row_dict['sample_name']
    tRNA_name = row_dict['contig_name'].split('_')[0]

    # cells are empty at the positions that a seed lacks
    seed_positions_dict[tRNA_name] = [
        position for position in header[first_position_index:] if row_dict[position]]

    seed_read_counts_dict = expected_read_counts_dict[sample_name]
    assigned_read_count, own_read_count = seed_read_counts_dict.get(tRNA_name, (0, 0))
    total_read_count = sum(read_counts[0] for read_counts in seed_read_counts_dict.values())

    expected = (assigned_read_count, assigned_read_count / total_read_count, own_read_count)
    observed = (float(row_dict['assigned_read_count']),
                float(row_dict['relative_assigned_read_count']),
                float(row_dict['own_read_count']))
    run.info(f"Reads of tRNA {tRNA_name} in sample '{sample_name}'",
             f"{observed} (expected {expected})",
             mc='green' if observed == expected else 'red')
    assert observed == expected, (
        f"tRNA {tRNA_name} in sample '{sample_name}': observed {observed}, expected {expected}")
    num_tests += 1

assert num_tests == 25, f"observed {num_tests} rows, expected 25 for five seeds in five samples"

# nucleotides have the same positions in F as in L
observed = seed_positions_dict['F']
expected = seed_positions_dict['L'][F_start:]
run.info("First position of tRNA F",
         f"{observed[0]} (expected {expected[0]})",
         mc='green' if observed == expected else 'red')
assert observed == expected, f"Positions of tRNA F: observed {observed}, expected {expected}"

run.info_single(f"All {num_tests} read count tests and the test of positions passed.",
                mc='green', nl_before=1, nl_after=1)
