#!/usr/bin/env python
"""Summarises Pfam annotations across the source contigs databases to help pick
EcoPhylo target families.

For each Pfam accession it reports the number of genomes it occurs in, copies per
genome, the median gene length, and how often the gene carries other Pfam domains
(a sign that the family sits inside a multi-domain protein).

usage: pfam_distribution.py accessions.tsv contigs_dir output.tsv
"""

import sys
import csv
import sqlite3
import statistics
from collections import defaultdict


def main():
    accessions_tsv, contigs_dir, output = sys.argv[1:4]
    genomes = [r['name'] for r in csv.DictReader(open(accessions_tsv), delimiter='\t')]

    copies = defaultdict(lambda: defaultdict(int))  # pfam -> genome -> number of genes
    lengths = defaultdict(list)                     # pfam -> gene lengths (nt)
    multi_domain = defaultdict(int)                 # pfam -> genes that also carry another Pfam
    partial = defaultdict(int)                      # pfam -> partial gene calls
    names = {}

    for genome in genomes:
        db = sqlite3.connect(f'{contigs_dir}/{genome}.db')
        genes = {gid: (stop - start, p) for gid, start, stop, p in
                 db.execute('SELECT gene_callers_id, start, stop, partial FROM genes_in_contigs')}
        pfams_per_gene = defaultdict(set)
        for gid, accession, function in db.execute("SELECT gene_callers_id, accession, function FROM gene_functions WHERE source = 'Pfam'"):
            accession = accession.split('.')[0]
            pfams_per_gene[gid].add(accession)
            names[accession] = function
        db.close()

        for gid, accessions in pfams_per_gene.items():
            length, is_partial = genes[gid]
            for accession in accessions:
                copies[accession][genome] += 1
                lengths[accession].append(length)
                partial[accession] += int(is_partial)
                if len(accessions) > 1:
                    multi_domain[accession] += 1

    with open(output, 'w') as out:
        writer = csv.writer(out, delimiter='\t')
        writer.writerow(['accession', 'function', 'num_genomes', 'total_genes', 'max_copies', 'genomes_multicopy',
                         'pct_genes_multi_domain', 'median_gene_length', 'min_gene_length', 'max_gene_length',
                         'partial_genes'] + genomes)
        for accession in sorted(copies, key=lambda a: (-len(copies[a]), -sum(copies[a].values()))):
            c = copies[accession]
            total = sum(c.values())
            writer.writerow([accession, names[accession], len(c), total, max(c.values()),
                             sum(1 for v in c.values() if v > 1),
                             f'{multi_domain[accession] / total * 100:.0f}',
                             int(statistics.median(lengths[accession])), min(lengths[accession]), max(lengths[accession]),
                             partial[accession]] + [c.get(g, 0) for g in genomes])


if __name__ == '__main__':
    main()
