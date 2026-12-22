#!/usr/bin/env python
"""Per-gene summary of an hmmsearch --domtblout against several models.

For each gene hit by any model it reports, per model, the best domain bitscore and
the fraction of the model that domain covers, and which model scores best. Genes
listed in the expected clade table are compared against their expected clade.

usage: summarise_hmm_search.py domtblout amt_genes.fa amt_clades.tsv
"""
import sys, csv, collections
from Bio import SeqIO

domtblout, amt_fasta, clades_tsv = sys.argv[1:4]
amt = {'|'.join([r.id.split('|')[0], r.id.split('|')[2]]) for r in SeqIO.parse(amt_fasta, 'fasta')}
clade_of = {r['genome']: r['clade'] for r in csv.DictReader(open(clades_tsv), delimiter='\t')}

best = collections.defaultdict(dict)  # gene -> model -> (score, model coverage, evalue)
models = []
for line in open(domtblout):
    if line.startswith('#'):
        continue
    f = line.split()
    gene, model, qlen = f[0], f[3], int(f[5])
    if model not in models:
        models.append(model)
    score, i_evalue, hmm_from, hmm_to = float(f[13]), float(f[12]), int(f[15]), int(f[16])
    if score > best[gene].get(model, (0,))[0]:
        best[gene][model] = (score, (hmm_to - hmm_from + 1) / qlen, i_evalue)

clade_models = [m for m in models if m.startswith('Amt_')]
print('gene\tis_PF00909\texpected\tbest_clade_model\t' + '\t'.join(f'{m} (score/cov)' for m in models))
for gene in sorted(best, key=lambda g: (g not in amt, g)):
    expected = clade_of.get(gene.split('|')[0], '-')
    hits = best[gene]
    top = max(clade_models, key=lambda m: hits.get(m, (0,))[0])
    top = top if hits.get(top) else '-'
    cells = [f'{hits[m][0]:.0f}/{hits[m][1]:.2f}' if m in hits else '.' for m in models]
    flag = '' if expected in ('-', top) else '  <-- MISMATCH'
    print(f"{gene}\t{'yes' if gene in amt else 'NO'}\t{expected}\t{top}\t" + '\t'.join(cells) + flag)
