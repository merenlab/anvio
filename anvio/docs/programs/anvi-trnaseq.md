This program **analyzes a tRNA-seq library, generating de novo predictions of tRNA sequences, structures, and modification positions**.

A FASTA file of merged paired-end tRNA-seq reads is required as input. This file is produced by the initial steps of the [trnaseq-workflow](../../workflows/trnaseq/), in which [Illumina-utils](https://github.com/merenlab/illumina-utils), merges paired-end reads and %(anvi-script-reformat-fasta)s creates anvi'o-compliant deflines in the FASTA file. Reads with letters other than A, C, G, and T, such as N, are left out of the analysis, and their number is reported.

The primary output of anvi-trnaseq is a %(trnaseq-db)s. Supplemental outputs are also produced -- an analysis summary, a tabular file of unique sequences not identified as tRNA, an a tabular file of 5' and 3' extensions trimmed off mature tRNA.

The `anvi-trnaseq --help` menu provides detailed explanations of the parameters controlling the multifacted analyses performed by the program.

## Examples

*Generate a %(trnaseq-db)s from a sample using 16 cores.*

{{ codestart }}
anvi-trnaseq -f %(trnaseq-fasta)s \
             -S SAMPLE_NAME \
             -o OUTPUT_DIRECTORY \
             -T 16
{{ codestop }}

*Generate a %(trnaseq-db)s from a sample flagged as being treated with demethylase. The output directory is overwritten if it already exists.*

{{ codestart }}
anvi-trnaseq -f %(trnaseq-fasta)s \
             -S SAMPLE_NAME \
             -o OUTPUT_DIRECTORY \
             -T 16 \
             --treatment demethylase \
             --overwrite-output-destinations
{{ codestop }}

## How modified sequences are formed

Many modified nucleotides are misread in reverse transcription, so reads of the same tRNA can have different nucleotides at a modified position. `anvi-trnaseq` predicts such a position where similar normalized sequences (see %(trnaseq-db)s) have 3 or 4 different nucleotides, and groups these sequences into a **modified sequence**. How similar they must be is set by `--agglomeration-max-mismatch-freq`. Positions with only 2 different nucleotides are treated as differences between tRNAs, which are kept apart.

A normalized sequence that fits more than one modified sequence is kept in only one of them. The modified sequence that gets it is the one whose longest normalized sequence ranks first by the following criteria, in order:

* a complete tRNA feature profile,
* greater length, not counting the 5'-G of tRNA-His, and
* more reads that are found in no other normalized sequence.

Modified nucleotides can also cause insertions and deletions. A normalized sequence that matches a member of a modified sequence, except for insertions or deletions, is added to that modified sequence afterward. If it fits more than one modified sequence, it is added to the modified sequence with the most reads, and modified sequences with a complete tRNA feature profile come before those without. If substitutions alone explain the differences from the member equally well, they are recorded instead of insertions and deletions, even at positions with only 2 different nucleotides. By default, %(anvi-merge-trnaseq)s only reports positions with a third nucleotide.

If many reads of a tRNA have the same insertion or deletion, their normalized sequences can form a modified sequence of their own. To keep the reads of the tRNA together, %(anvi-trnaseq)s joins this variant with the tRNA's main modified sequence.

However, an insertion or deletion can also be a real difference between two tRNAs, which must not be joined. The tRNA feature profile is used to tell the two cases apart. An insertion or deletion caused by a modified nucleotide usually damages the profile, resulting in unpaired nucleotides, unconserved nucleotides, or the wrong anticodon, whereas the profiles of two real tRNAs are usually equally good. A modified sequence is therefore only treated as a variant of another one if its profile is worse and there are no other differences between the two, except at modified positions. Variants with an equally good profile stay separate, as they look like different tRNAs.

## Parameterize tRNA feature profiling

Feature profiling parameters can be modified by the user by in an optional `.ini` file. For example, the user may want a more permissive definition of a tRNA (more false positive identifications of sequences as tRNA, fewer false negative failures to identify sequences as tRNA), increasing the number of unpaired nucleotides allowed in the T stem or increasing the number of unconserved canonical nucleotides allowed in the anticodon loop. Numerous structural parameters like these can be altered.

*Write the `.ini` file to `param.ini`.*

{{ codestart }}
anvi-trnaseq --default-feature-param-file PARAM.ini
{{ codestop }}

*Nicely display the `.ini` defaults that can be written to the file in standard output.*

{{ codestart }}
anvi-trnaseq --print-default-feature-params
{{ codestop }}
