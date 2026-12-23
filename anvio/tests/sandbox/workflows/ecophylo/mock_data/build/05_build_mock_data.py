#!/usr/bin/env python
"""Builds the EcoPhylo mock genomes and mock metagenomes from mock_design.tsv.

Each design row becomes one mock contig: the source gene(s) plus FLANK nt of real
flanking sequence on each side (rows listing several gene caller ids, i.e. tandem
copies, become a single contig). Transformations:

    none                  the source region as is
    mutate:IDENTITY:SEED  synonymous single-nucleotide changes in the gene(s) until
                          the gene is at IDENTITY to its source (the protein stays
                          identical), and random substitutions at the same rate
                          in the flanks
    truncate3:N           the contig ends N codons before the end of the gene, so
                          the gene loses its 3' end (and its stop codon) and is a
                          partial gene call

Outputs, in 08_MOCK_DATA/:
    fasta/<mock>.fa                       mock contigs
    external_gene_calls/<mock>.tsv        for mocks with external gene calls
    per_organism/<mock>-<organism>.fa     contigs of one organism in one mock (for reads)
    provenance.tsv                        where every mock gene comes from
    reads/no_target_background.fa         a stretch of a source genome without any
                                          target gene, for a sample whose reads map
                                          to no target at all

usage: 05_build_mock_data.py
"""

import os
import csv
import random
import sqlite3
from collections import defaultdict, OrderedDict

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Data import CodonTable

FLANK = 400
DESIGN = 'mock_design.tsv'
ACCESSIONS = 'accessions.tsv'
OUT = '08_MOCK_DATA'
GENE_CALLER = 'mock_gene_calls'

# (source genome, contig, start, stop): 17 genes, none of them L16 or Amt
NO_TARGET_BACKGROUND = ('SAR86E', 'SAR86E_000000000001', 120000, 140000)

CODONS = CodonTable.unambiguous_dna_by_id[11]
AA_OF = dict(CODONS.forward_table)
for stop in CODONS.stop_codons:
    AA_OF[stop] = '*'


def synonymous_neighbours(codon):
    """Codons one substitution away from `codon` that encode the same amino acid."""
    out = []
    for i in range(3):
        for nt in 'ACGT':
            if nt != codon[i]:
                alt = codon[:i] + nt + codon[i + 1:]
                if AA_OF.get(alt) == AA_OF.get(codon):
                    out.append(alt)
    return out


def mutate_gene(coding_seq, identity, rng):
    """Synonymous changes in a coding sequence (5'->3') until it is at `identity`.
    The first and last codons are left alone."""
    codons = [coding_seq[i:i + 3] for i in range(0, len(coding_seq), 3)]
    num_changes = round(len(coding_seq) * (1 - identity))
    candidates = [i for i in range(1, len(codons) - 1) if synonymous_neighbours(codons[i])]
    if num_changes > len(candidates):
        raise ValueError(f'cannot reach {identity} with synonymous changes alone')
    for i in rng.sample(candidates, num_changes):
        codons[i] = rng.choice(synonymous_neighbours(codons[i]))
    return ''.join(codons)


def mutate_flank(seq, identity, rng):
    seq = list(seq)
    for i in rng.sample(range(len(seq)), round(len(seq) * (1 - identity))):
        seq[i] = rng.choice([nt for nt in 'ACGT' if nt != seq[i]])
    return ''.join(seq)


def main():
    accession_of = {r['name']: r['accession'] for r in csv.DictReader(open(ACCESSIONS), delimiter='\t')}
    design = list(csv.DictReader(open(DESIGN), delimiter='\t'))

    for d in ['fasta', 'external_gene_calls', 'per_organism', 'reads']:
        os.makedirs(os.path.join(OUT, d), exist_ok=True)

    sequences = {}
    def contig_sequence(genome, contig):
        if genome not in sequences:
            sequences[genome] = {r.id: str(r.seq).upper() for r in SeqIO.parse(f'01_FASTA/{genome}.fa', 'fasta')}
        return sequences[genome][contig]

    mock_contigs = defaultdict(OrderedDict)    # mock -> contig name -> sequence
    mock_genes = defaultdict(list)             # mock -> gene call rows
    per_organism = defaultdict(OrderedDict)    # (mock, organism) -> contig name -> sequence
    provenance = []
    gene_calls_of_mock = {}
    contig_counter = defaultdict(int)

    for row in design:
        mock, organism, genome, role, transform = row['mock'], row['organism'], row['source_genome'], row['role'], row['transform']
        gene_calls_of_mock.setdefault(mock, row['gene_calls'])
        if gene_calls_of_mock[mock] != row['gene_calls']:
            raise ValueError(f'{mock}: all rows of a mock must use the same gene calls')

        gene_ids = [int(g) for g in row['gene_callers_ids'].split(',')]
        db = sqlite3.connect(f'02_CONTIGS/{genome}.db')
        genes = [db.execute('SELECT gene_callers_id, contig, start, stop, direction, partial FROM genes_in_contigs '
                            'WHERE gene_callers_id = ?', (g,)).fetchone() for g in gene_ids]
        db.close()
        source_contig = {g[1] for g in genes}
        if len(source_contig) != 1:
            raise ValueError(f'{row}: genes of one mock contig must be on one source contig')
        source_contig = source_contig.pop()
        full = contig_sequence(genome, source_contig)

        region_start = max(0, min(g[2] for g in genes) - FLANK)
        region_stop = min(len(full), max(g[3] for g in genes) + FLANK)
        seq = full[region_start:region_stop]
        local = [dict(source_id=g[0], start=g[2] - region_start, stop=g[3] - region_start, direction=g[4], partial=g[5]) for g in genes]

        if transform.startswith('mutate:'):
            _, identity, seed = transform.split(':')
            identity, rng = float(identity), random.Random(int(seed))
            pieces, last = [], 0
            for g in sorted(local, key=lambda x: x['start']):
                pieces.append(mutate_flank(seq[last:g['start']], identity, rng))
                gene = seq[g['start']:g['stop']]
                if g['direction'] == 'f':
                    pieces.append(mutate_gene(gene, identity, rng))
                else:
                    coding = str(Seq(gene).reverse_complement())
                    pieces.append(str(Seq(mutate_gene(coding, identity, rng)).reverse_complement()))
                last = g['stop']
            pieces.append(mutate_flank(seq[last:], identity, rng))
            mutated = ''.join(pieces)
            assert len(mutated) == len(seq)
            seq = mutated
        elif transform.startswith('truncate3:'):
            if len(local) != 1:
                raise ValueError(f'{row}: truncate3 works on a single gene')
            g, cut = local[0], int(transform.split(':')[1]) * 3
            if g['direction'] == 'f':
                g['stop'] -= cut
                seq = seq[:g['stop']]
            else:
                seq = seq[g['start'] + cut:]
                g['stop'] -= g['start'] + cut
                g['start'] = 0
            g['partial'] = 1
        elif transform != 'none':
            raise ValueError(f'unknown transform: {transform}')

        contig_counter[(mock, organism, role)] += 1
        contig = f'{mock}_{organism}_{role}_{contig_counter[(mock, organism, role)]}'
        mock_contigs[mock][contig] = seq
        per_organism[(mock, organism)][contig] = seq

        for g in local:
            new_id = len(mock_genes[mock])
            mock_genes[mock].append([new_id, contig, g['start'], g['stop'], g['direction'], g['partial'], 1, GENE_CALLER, 'v1'])
            provenance.append([mock, row['mock_type'], organism, contig, role, transform, row['gene_calls'],
                               new_id if row['gene_calls'] == 'external' else '', g['start'], g['stop'], g['direction'], g['partial'],
                               genome, accession_of[genome], source_contig, g['source_id'], region_start, region_stop])

    for mock, contigs in mock_contigs.items():
        with open(os.path.join(OUT, 'fasta', f'{mock}.fa'), 'w') as out:
            for name, seq in contigs.items():
                out.write(f'>{name}\n{seq}\n')
        if gene_calls_of_mock[mock] == 'external':
            with open(os.path.join(OUT, 'external_gene_calls', f'{mock}.tsv'), 'w') as out:
                w = csv.writer(out, delimiter='\t', lineterminator='\n')
                w.writerow(['gene_callers_id', 'contig', 'start', 'stop', 'direction', 'partial', 'call_type', 'source', 'version'])
                w.writerows(mock_genes[mock])

    for (mock, organism), contigs in per_organism.items():
        with open(os.path.join(OUT, 'per_organism', f'{mock}-{organism}.fa'), 'w') as out:
            for name, seq in contigs.items():
                out.write(f'>{name}\n{seq}\n')

    genome, contig, start, stop = NO_TARGET_BACKGROUND
    with open(os.path.join(OUT, 'reads', 'no_target_background.fa'), 'w') as out:
        out.write(f'>no_target_background_{genome}\n{contig_sequence(genome, contig)[start:stop]}\n')
    provenance.append(['reads_only', 'background', genome, f'no_target_background_{genome}', 'background', 'none', '', '',
                       0, stop - start, '', '', genome, accession_of[genome], contig, '', start, stop])

    with open(os.path.join(OUT, 'provenance.tsv'), 'w') as out:
        w = csv.writer(out, delimiter='\t', lineterminator='\n')
        w.writerow(['mock', 'mock_type', 'organism', 'contig', 'role', 'transform', 'gene_calls', 'gene_callers_id',
                    'start', 'stop', 'direction', 'partial', 'source_genome', 'source_accession', 'source_contig',
                    'source_gene_callers_id', 'source_region_start', 'source_region_stop'])
        w.writerows(provenance)


if __name__ == '__main__':
    main()
