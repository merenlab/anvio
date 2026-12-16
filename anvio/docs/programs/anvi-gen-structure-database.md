
This program creates a %(structure-db)s by predicting the 3D structures of proteins encoded by genes in your %(contigs-db)s. You can choose between two prediction engines with the `--engine` flag: (a) `modeller` (the default), which uses template-based homology modelling with DIAMOND and MODELLER, or (b) `colabfold`, which uses AlphaFold2 via [ColabFold](https://github.com/sokrypton/ColabFold). Alternatively, you can (c) import pre-existing structures you already have using an %(external-structures)s file.

### The basics of the MODELLER pipeline

This section covers the default `modeller` engine, where structures are predicted with homology modelling.

DIAMOND first searches your sequence(s) against a database of proteins with a known structure.  This database is downloaded from the [Sali lab](https://salilab.org/modeller/supplemental.html), who created and maintain MODELLER, and contains all of the PDB sequences clustered at 95%% identity.

If any good hits are found, they are selected as templates, and their structures are nabbed either from [the RCSB directly](https://www.rcsb.org/), or from a local %(pdb-db)s database which you can create yourself with %(anvi-setup-pdb-database)s. Then, anvi'o passes control over to MODELLER, which creates a 3D alignment for your sequence to the template structures, and makes final adjustments to it based off of empirical distributions of bond angles. For more information, check [this blogpost](http://merenlab.org/2018/09/04/getting-started-with-anvio-structure/#how-modeller-works).

The output of this program is a %(structure-db)s, which contains all of the modelled structures. Currently, the primary use of the %(structure-db)s is for interactive exploration with %(anvi-display-structure)s. You can also export your structures into external .pdb files with %(anvi-export-structures)s, or incorporate structural information in the %(variability-profile-txt)s with %(anvi-gen-variability-profile)s.

Instead of a %(contigs-db)s, you can predict structures for the genes of a pangenome by providing a %(pan-db)s (`--pan-db`) and its %(genomes-storage-db)s (`-g`). With the flag `--select-representative`, anvi'o predicts a single structure per gene cluster, for its representative gene. Such a %(structure-db)s is the input of %(anvi-pan-genome-structure)s, which merges gene clusters with similar structures into protein structure-informed gene clusters.

### Basic standard run

Here is a simple run:

{{ codestart }}
anvi-gen-structure-database -c %(contigs-db)s \
                            --gene-caller-ids 1,2,3 \
                            -o STRUCTURE.db
{{ codestop }}

Following this, you will have the structures for genes 1, 2, and 3 stored in `STRUCTURE.db`, assuming reasonable templates were found. Alternatively, you can provide a file name with the gene caller IDs (one ID per line) with the flag `--genes-of-interest`.

If you have already run %(anvi-setup-pdb-database)s and therefore have a local copy of representative PDB structures, make sure you use it by providing the `--offline` flag. If you put it in a non-default location, provide the path to your %(pdb-db)s:

{{ codestart }}
anvi-gen-structure-database -c %(contigs-db)s \
                            --gene-caller-ids 1,2,3 \
                            --pdb-database %(pdb-db)s \
                            -o STRUCTURE.db
{{ codestop }}

To quickly get a very rough estimate for your structures, you can run with the flag `--very-fast`.

### Predicting structures with ColabFold (AlphaFold2)

Instead of homology modelling, you can predict structures with AlphaFold2 via [ColabFold](https://github.com/sokrypton/ColabFold) by setting `--engine colabfold`. This does not require good templates to exist for your proteins.

Anvi'o does not assume ColabFold is on your `$PATH`. If you installed it in a conda environment (for example, one named `colabfold`), tell anvi'o its name and every ColabFold command will be run via `conda run -n <name>`:

ColabFold generates a multiple sequence alignment (MSA) and then predicts the structure. You must explicitly choose how the MSA step is done. The simplest option is to use the public MMseqs2 MSA server hosted by the ColabFold team with `--colabfold-msa-server` (this requires an internet connection and is appropriate for a handful of sequences):

{{ codestart }}
anvi-gen-structure-database -c %(contigs-db)s \
                            --engine colabfold \
                            --colabfold-conda-env colabfold \
                            --colabfold-msa-server \
                            --gene-caller-ids 1,2,3 \
                            -o STRUCTURE.db
{{ codestop }}

{:.notice}
The public MSA server is a limited shared resource. If you have many sequences, please set up a local ColabFold database instead (see below).

If you have set up a local ColabFold database (with ColabFold's `setup_databases.sh`), generate the MSA locally by pointing anvi'o to that directory with `--colabfold-db` instead of `--colabfold-msa-server`:

{{ codestart }}
anvi-gen-structure-database -c %(contigs-db)s \
                            --engine colabfold \
                            --colabfold-conda-env colabfold \
                            --colabfold-db /path/to/colabfold_db \
                            --gene-caller-ids 1,2,3 \
                            -o STRUCTURE.db
{{ codestop }}

All genes of interest are predicted together in a single ColabFold run, which is far more efficient on a GPU than predicting one gene at a time. ColabFold reports its own confidence metrics (per-residue pLDDT and model-level pTM), which anvi'o stores in the resulting %(structure-db)s.

You can tune the prediction with `--num-models` (how many AlphaFold2 models to run per gene), `--num-recycle` (more recycles can improve quality at the cost of runtime), and `--amber` (relax the best model with OpenMM/Amber for better side-chains). Anything not exposed as a dedicated flag can be passed straight through to `colabfold_batch` with `--colabfold-additional-parameters` (because its value starts with dashes, attach it with an equals sign, e.g. `--colabfold-additional-parameters="--num-seeds 2"`). As with the MODELLER engine, you can provide a `--dump-dir` to keep all of the raw ColabFold output.

### Splitting the MSA and prediction steps (--only-msa / --only-predict)

A ColabFold run has two very differently-shaped halves: generating the multiple sequence alignments (MSA) is CPU-heavy, while predicting the structures is GPU-heavy. When you scale up to many genes or genomes, you often want to run these on different machines — for example, the MSA step on CPU nodes and the prediction step on GPU nodes of a cluster, wired together by a workflow manager like Snakemake. The `--only-msa` and `--only-predict` flags let you split the run at that seam, using a `--dump-dir` as an on-disk checkpoint that connects the two steps.

`--only-msa` runs only the MSA step and stops, writing the alignments and a small checkpoint manifest into `--dump-dir`. This only works with a local ColabFold database (`--colabfold-db`): the public MSA server (`--colabfold-msa-server`) generates the MSA and predicts the structure in a single step that cannot be split. No structure database is produced yet.

{{ codestart }}
anvi-gen-structure-database -c %(contigs-db)s \
                            --engine colabfold \
                            --colabfold-conda-env colabfold \
                            --colabfold-db /path/to/colabfold_db \
                            --gene-caller-ids 1,2,3 \
                            --only-msa \
                            --dump-dir MY_CHECKPOINT
{{ codestop }}

`--only-predict` then resumes from that checkpoint, predicting the structures and building the %(structure-db)s. You must give it the **same** %(contigs-db)s and genes of interest as the `--only-msa` run: anvi'o verifies that the sequences match the checkpoint before predicting and refuses to continue if they do not, so you cannot accidentally predict structures against MSAs that were built for different genes.

{{ codestart }}
anvi-gen-structure-database -c %(contigs-db)s \
                            --engine colabfold \
                            --colabfold-conda-env colabfold \
                            --gene-caller-ids 1,2,3 \
                            --only-predict \
                            --dump-dir MY_CHECKPOINT \
                            -o STRUCTURE.db
{{ codestop }}

Before predicting anything, anvi'o also checks that there is exactly one MSA per gene, and that each MSA was built for the sequence of the gene it is named after. It does this right after the MSA step when the MSAs are made with a local ColabFold database (`--colabfold-db`), and again when `--only-predict` resumes from a checkpoint.

### When ColabFold does not predict every gene

ColabFold may not predict every gene. Most often a protein is too long for the memory available: the memory a prediction needs grows with the square of the protein's length, and ColabFold falls back on the main memory of the machine once the GPU memory is full, where the system may kill it. Anvi'o never throws away the structures ColabFold did predict. It stores them in the %(structure-db)s and reads ColabFold's log to tell you which genes are missing and why. It writes the missing genes to a `*-COLABFOLD-RETRY.txt` file next to the %(structure-db)s (for a pangenome, their gene clusters, since a pangenome is updated by gene cluster) and prints the %(anvi-update-structure-database)s command that predicts them. Genes that ran out of memory would fail again on the same machine, so they are written to a separate `*-COLABFOLD-OUT-OF-MEMORY.txt` file, with a command of their own to run on a machine with more memory. These files never replace those of an earlier run: if one already exists, anvi'o adds a number to the new one's name (`*-COLABFOLD-RETRY-2.txt`, and so on), and the command it prints names the new file. If ColabFold stopped before it was done (for instance because it was killed), %(anvi-gen-structure-database)s exits with an error after storing what was predicted. If ColabFold ended with an error only after predicting every gene, anvi'o warns you instead, since your %(structure-db)s is complete.

### Basic import run

If you already possess structures and would like to create a %(structure-db)s for downstream anvi'o uses such as %(anvi-display-structure)s, you should create a %(external-structures)s file. Then, create the database as follows:

{{ codestart }}
anvi-gen-structure-database -c %(contigs-db)s \
                            --external-structures %(external-structures)s \
                            -o STRUCTURE.db
{{ codestop }}

You can also import structures for a pangenome, by pointing at a %(pan-db)s and its %(genomes-storage-db)s instead of a %(contigs-db)s:

{{ codestart }}
anvi-gen-structure-database --pan-db %(pan-db)s \
                            -g %(genomes-storage-db)s \
                            --external-structures %(external-structures)s \
                            -o STRUCTURE.db
{{ codestop }}

The %(external-structures)s file format differs slightly between the two (a pangenome file names the genome each gene comes from); see %(external-structures)s for both layouts.

{:.notice}
Please avoid using any MODELLER-specific parameters when using this mode, as they will be silently ignored.


### Advanced Parameters

Here, we will go through a brief overview of the MODELLER parameters that you are able to change. See [this page](http://merenlab.org/2018/09/04/getting-started-with-anvio-structure/#description-of-all-modeller-parameters) for more information.

- The number of models to be simulated. The default is 1.
- The standard deviation of atomic perturbation of the initial structure (i.e. how much you change the position of the atoms before fine tuning with other analysis). The default is 4 angstroms.
- The MODELLER database used. The default is `pdb_95`, which can be found [here](https://salilab.org/modeller/supplemental.html). This is the same database that is downloaded by %(anvi-setup-pdb-database)s.
- The scoring function used to compare potential models. The default is `DOPE_score`.
- The minimum percent identity cutoff for a template to be further considered.
- The minimum alignment fraction that the sequence is covered by the template in order to be further considered.
- The maximum number of templates that the program will consider. The default is 5.
- The MODELLER program to use. The default is `mod9.19`, but anvi'o is somewhat intelligent and will
  look for the most recent version it can find.

For a case study on how some of these parameters matter, see [here](http://merenlab.org/2018/09/04/getting-started-with-anvio-structure/#a-quick-case-study-on-the-importance-of-key-parameters).

You also have the option to

- Skip the use of DSSP, which predicts beta sheets, alpha helices, certain bond angles, and relative
  solvent acessibility of residues.
- Output **all** the raw data, just provide a path to the desired directory with the flag `--dump-dir`.
