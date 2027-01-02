This program identifies the tRNA genes in a %(contigs-db)s and stores them in an %(hmm-hits)s.

To run, just provide a %(contigs-db)s that you want to look through.

{{ codestart }}
anvi-scan-trnas -c %(contigs-db)s
{{ codestop }}

### Customizing the cut off score

What counts as a tRNA gene? That could be up to you.

The default minimum score for a gene to be counted is 20.  However, you can set this cutoff to anywhere between 0-100. This value is actually used by the module tRNAScan-SE, so view [their documentation](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6768409/) for details. For example, to find more non-cononical tRNA genes, a user could lower the cutoff score to 10 as follows:

{{ codestart }}
anvi-scan-trnas -c %(contigs-db)s \
                --trna-cutoff-score 10
{{ codestop }}

Hits that score below 20 are mostly pseudogenes. Anvi'o stores them like any other tRNA gene and does not mark them as pseudogenes, so only lower the cutoff if you are interested in such hits.

### Choosing the tRNA model

tRNAScan-SE searches for tRNA genes with a model of tRNA sequence and structure. By default, this program uses the general model, which includes cytosolic tRNAs from all three domains of life. If all of your contigs come from one domain, you can use `--trna-model` to choose the bacterial (`B`), archaeal (`A`), or eukaryotic (`E`) model instead of the general one (`G`). For example, you could scan a bacterial genome as follows:

{{ codestart }}
anvi-scan-trnas -c %(contigs-db)s \
                --trna-model B
{{ codestop }}

The model also affects how tRNA genes with the anticodon `CAT` are named. The general model calls all of them `Met`. The other models can tell initiator tRNAs from elongator tRNAs: the bacterial model calls initiators `fMet`, and the archaeal and eukaryotic models call them `iMet`. The bacterial and archaeal models can also recognize `Ile2`, a tRNA with this anticodon that decodes isoleucine rather than methionine. %(anvi-compute-trnaseq-functional-affinity)s relies on these names to leave out initiator tRNAs and to tell `Ile2` from `Met`, so scan genomes for this program with the model of their domain.

The anticodons `TCA`, `CTA`, and `TTA` pair with stop codons. Genes with these anticodons belong to tRNA-Sec, which decodes selenocysteine, or to suppressor tRNAs, which read a stop codon as an amino acid. The general model cannot tell them apart and calls all of them `Sup`. The other models call genes of tRNA-Sec `SeC`.

### Other options

- It is easy to modify where the outputs will go:

    - Use the parameter `--log-file` to provide a path for the output messages to go.

    - Use the parameter `--trna-hits-file` to provide a path for the raw tRNA scan data to go.

- Like many anvi'o programs, you can use the tag `--just-do-it` to not have to look at questions or warnings. If the %(contigs-db)s was scanned before, the new tRNA genes then replace the old ones. The taxonomy of the old genes is removed with them, so run %(anvi-run-trna-taxonomy)s again afterwards.

- You can also try to multithread whenever possible by setting the `--num-threads` parameter (it is 1 by default). This can be used to speed up runtime, but please be aware of your system and its limitations before trying this.

### Understanding the output

Essentially, the output of this program states the probability that each gene is a tRNA gene. See %(hmm-hits)s for more information.
