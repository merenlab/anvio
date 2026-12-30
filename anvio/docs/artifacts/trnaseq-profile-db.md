A tRNA-seq profile database is a **%(profile-db)s variant containing tRNA seed coverage information from one or more samples**.

This database is created by the program, %(anvi-merge-trnaseq)s, which is part of the [trnaseq-workflow](../../workflows/trnaseq/). This program also creates a %(trnaseq-contigs-db)s.

## Specific and nonspecific coverage

The coverage of tRNA seeds by tRNA-seq reads is determined differently than the coverage of contigs by metagenomic reads. Metagenomic contigs are constructed by an assembly tool and reads are assigned to contigs by a mapping tool. Reads that map to multiple contigs are randomly assigned to one contig. tRNA-seq seeds and coverages are found simultaneously by %(anvi-trnaseq)s and %(anvi-merge-trnaseq)s. Two types of coverage are tracked: **specific** coverage of reads unique to seeds and **nonspecific** coverage of reads in multiple seeds. A seed can contain more than one sequence from a sample, and a read in several of them counts once. tRNA-seq reads are often short fragments found in numerous tRNAs; random assignment of these reads would distort tRNA abundances and coverage patterns.

Separate tRNA-seq profile databases are produced for specific and nonspecific coverages. A "combined" database containing both sets of data is produced by default for convenience, allowing specific and nonspecific coverages to be compared side-by-side in the %(anvi-interactive)s interface. A "summed" database of specific + nonspecific coverage can optionally be produced. The `--nonspecific-output` option of %(anvi-merge-trnaseq)s controls the production of nonspecific, combined, and summed databases.

## Assigned reads

Coverages depend on the lengths of the reads in a sample. If a sample has more short fragments, more of its reads are in multiple seeds, and its specific coverage is lower even if the amounts of the tRNAs are the same. Nonspecific coverage counts such a read once for every seed that it is in.

Given these shortcomings of specific and nonspecific coverage, the specific database therefore also stores the number of **assigned reads** of each seed in each sample, in which no read counts more than once. To compare the abundance of a tRNA between samples, use the fraction of the assigned reads of each sample that belong to the tRNA's seed, which is reported in %(seeds-specific-txt)s. A tRNA can also have rare seeds that failed to merge into the main seed; if they are known, adding their fractions too is more exact.

Only compare samples from the same merge, because the seeds that a read fits depend on the sequences of all merged samples. The samples should also have the same treatment, because a treatment such as demethylase changes how many reads of a tRNA are long enough to be recognized.

A read fits a seed if one of the sequences forming the seed, from any of the samples, ends with this read. Sequences with insertions or deletions are left out, because they can be the same as the sequence of another tRNA. Reads that fit one seed are its **own reads**. They are not the same as the reads of specific coverage, because a read that is unique to a seed within its sample and contributes to the specific coverage of the seed can also fit another seed with a sequence from another sample. In read assignment, reads that fit multiple seeds are divided among the seeds in proportion to the longer reads of the sample that end with the read sequence and that are already assigned to each seed. The longest reads are assigned first.

In this example, a sample has 240 reads from three tRNAs, A, B, and C, that have the same 3' end.

| Reads | Length | Seeds that they fit | Assigned to A | Assigned to B | Assigned to C |
| --- | --- | --- | --- | --- | --- |
| 60 | 76 | A | 60 | | |
| 20 | 76 | B | | 20 | |
| 40 | 65 | C | | | 40 |
| 40 | 50 | A, B | 30 | 10 | |
| 80 | 36 | A, B, C | 45 | 15 | 20 |
| **240** | | | **135** | **45** | **60** |

The 40 reads with a length of 50 are divided 60:20, in proportion to the longer reads of A and B that contain the length 50 reads at their 3' end. The 80 shortest reads of length 36 that lie at the 3' end of A, B, and C are divided 90:30:40, in proportion to all of the longer reads assigned to A, B, and C to that point.

If a sample lacks longer reads to divide a read by, the own reads of the seeds in all samples are used instead.

The division assumes that similar tRNAs have short fragments in the same proportion to their longer reads. A tRNA with more short fragments than a similar one is assigned too few reads — for example, if reverse transcription of the tRNA stops more frequently at a site enriched in a nucleotide modification. A fragment also counts as much as a read of a whole tRNA. If more of a tRNA is cut into fragments in one sample, its assigned reads do not show this, while its specific coverage usually drops.

Some reads do not fit any seed, for example because they have an insertion or deletion, or because they end before the 3' end of the tRNA. Such a read is an own read of the seed with the sequence that it was aligned to, or is divided if there are several such seeds. If there is none, the read is not counted. Most of the reads that are not counted are fragments without the complete anticodon loop, from which %(anvi-merge-trnaseq)s does not make seeds by default (`--feature-threshold`).

## Modifications versus SNVs

The other significant difference between a tRNA-seq profile database and a normal %(profile-db)s is that variable nucleotides are restricted to tRNA modification positions predicted from mutation signatures. Single nucleotide variants are purposefully excluded, though they can be mistaken for modifications, especially with permissive parameterization of %(anvi-merge-trnaseq)s (see that artifact for more information).

## Uses

Tabulation of tRNA-seq data by %(anvi-tabulate-trnaseq)s takes a specific and optionally nonspecific profile database in addition to a %(trnaseq-contigs-db)s.

Interactive visualization of tRNA-seq data in %(anvi-interactive)s requires a specific, nonspecific, combined, or summed profile database in addition to a %(trnaseq-contigs-db)s.
