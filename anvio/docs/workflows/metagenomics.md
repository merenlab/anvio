**The default entering point** to the metagenomics workflow is the raw sequencing reads for one or more shotgun metagenomes. **The default end point** of the workflow is an anvi'o merged profile database ready for refinement of bins (or whatever it is that you want to do with it), along with an annotated anvi'o contigs database. While these are the default entry and end points, there are many more ways to use the metagenomics workflow that we will demonstrate later.

The workflow includes the following steps (though many are optional and can be skipped by modifying their rules in the workflow configuration file):

1. Quality control of metagenomic short reads using [illumina-utils](https://github.com/merenlab/illumina-utils/), and generating a comprehensive final report for the results of this step (so you have your Supplementary Table 1 ready).

2. Taxonomic profiling of short reads using [krakenuniq](https://github.com/fbreitwieser/krakenuniq). These profiles are also imported into individual profile databases, and are available in the merged profile database (for more details about this, refer to the [release notes of anvi'o version 5.1](https://github.com/merenlab/anvio/releases/tag/v5.1)).

2. Individual or combined assembly of quality filtered metagenomic reads using either [megahit](https://github.com/voutcn/megahit), [metaspades](http://cab.spbu.ru/software/spades/), [idba_ud](https://github.com/loneknightpy/idba) or [(meta)Flye](https://github.com/mikolmogorov/Flye) for long-reads.

3. Generating an anvi'o contigs database from assembled contigs using %(anvi-gen-contigs-database)s. This part of the metagenomics workflow is inherited from the contigs workflow, so you know this step also includes the annotation of your contigs database(s) with functions, HMMs, and taxonomy.

4. Mapping short reads from each metagenome to the contigs using [bowtie2](http://bowtie-bio.sourceforge.net/bowtie2/index.shtml), or long-reads with [minimap2](https://github.com/lh3/minimap2), and generating sorted and indexed BAM files.

5. Profiling individual BAM files using %(anvi-profile)s to generate single anvi'o profiles.

6. Merging resulting single anvi'o profiles using %(anvi-merge)s.


The metagenomics workflow is quite talented and can be run in multiple 'modes'. The following sections will detail different use cases.

{:.warning}
This documentation page is partially based off of [this old tutorial](https://merenlab.org/2018/07/09/anvio-snakemake-workflows/#metagenomics-workflow). We hope to update it at some point, but this is what we have for now. You will notice that several sections below reference example files and data. If you want to run those examples yourself, you should [click here](https://merenlab.org/2018/07/09/anvio-snakemake-workflows/#mock-data) and follow the instructions to download the mock dataset used in that tutorial.


### Default mode

As mentioned above, the standard usage of this workflow is meant to go through all the steps from raw reads to having a merged profile database (or databases) ready for binning.

All you need is a bunch of FASTQ files, and a %(samples-txt)s file. Here, we will go through a mock example with three small metagenomes. These metagenomes were made by choosing a small number of reads from three [HMP](https://www.hmpdacc.org/) metagenomes (these reads were not chosen randomly, for more details, [ask Alon](mailto:alon.shaiber@gmail.com)). In your working directory you have the following `samples.txt` file:

```bash
$ column -t samples.txt
sample     group  r1                                           r2
sample_01  G01    three_samples_example/sample-01-R1.fastq.gz  three_samples_example/sample-01-R2.fastq.gz
sample_02  G02    three_samples_example/sample-02-R1.fastq.gz  three_samples_example/sample-02-R2.fastq.gz
sample_03  G02    three_samples_example/sample-03-R1.fastq.gz  three_samples_example/sample-03-R2.fastq.gz
```

This is the file that describes our 'groups' and locations of raw paired-end reads for each sample. The default name for your %(samples-txt)s file is `samples.txt`, but you can use a different name by specifying it in the config file (see below).

In your working directory there is a config file called `config-idba_ud.json`; let's take a look at it.

```json
{
    "workflow_name": "metagenomics",
    "config_version": "2",
    "samples_txt": "samples.txt",
    "anvi_script_reformat_fasta": {
        "run": true,
        "--prefix": "{group}",
        "--simplify-names": true,
        "--keep-ids": "",
        "--exclude-ids": "",
        "--min-len": "",
        "--seq-type": "",
        "threads": ""
    },
    "idba_ud": {
        "--min_contig": 1000,
        "threads": 11,
        "run": true
    }
}
```

Relatively short. Every configurable parameter (and there are many many of them) that is not mentioned here will be assigned a default value.

{:.notice}
We usually like to start with a default config file, and edit parameters that are important to us. Usually these edits are related to making `true` values `false` if we don't want to run a particular step, or change number of threads assigned to a single step, etc.

So what do we have in the example config file above?

* **samples_txt**: Path for our `samples.txt` (since we used the default name `samples.txt`, we didn't really have to include this in the config file, but it is always better to be explicit).

* **idba_ud**: A few parameters for `idba_ud`.

  - **run**: Currently two assembly software packages are available in the workflow: megahit and idba_ud. We didn't set either of these as the default program, and hence if you wish to assemble things then you must set the `run` parameter to `true` for one (and only one) of these.

  - **--min-contig**: From the help menu of `idba_ud` [we learn](../../images/workflows/metagenomics/idba_ud_min_contig.png) that `idab_ud` has the default as `200`, and we want it as `1,000`, and hence we include this in the config.

  - **threads**: When you wish to use multi-threads you can specify how many threads to use for each step of the workflow using this parameter. Here we chose 11 threads for `idba_ud`.

<div class="extra-info" markdown="1">

<span class="extra-info-header">A note on rule-specific parameters</span>
We suggest that you take a minute to look at the default config file. To do so, run:

```bash
anvi-run-workflow -w metagenomics \
                  --get-default-config default-metagenomics-config.json
```

It is very long, and that's why we didn't paste it here. We keep things flexible for you, and that means having many parameters.

But there are some general things you can notice:

 - **threads** - every rule has the parameter "threads" available to it. This is meant for the case in which you are using multi-threads to run things. To learn more about how snakemake utilizes threads you can refer to the snakemake documentation. We decided to allow the user to set the number of threads for all rules, including ones for which we ourselves never use more than 1 (why? because, why not? maybe someone would one day need it for some reason. Don't judge). When **threads** is the only parameter that is available for a rule, it means that there is nothing else that you can configure for this rule. Specifically, it means you don't even get to choose whether this rule is run or not. But don't worry, snakemake will make sure that steps that are not necessary will not run.

 - **run** - some rules have this parameter. The rules that have this parameter are optional rules. To make sure that an optional rule is run you need to set the `run` parameter to `true`. If you wish not to run an optional rule, then you must set `run` to `false` or simply an empty string (`""`). Some of the optional rules run by default and others don't. You can find out what the default behavior is by looking at the default config file. As mentioned above, if a rule doesn't have the **run** parameter it means that snakemake will infer whether it needs to run or not (just have some trust please!).

 - **parameters with an empty value (`""`)** - Many of the parameters in the default config file get an empty value. This means that the default parameter that is provided by the underlying program will be used. For example, the rule `anvi_gen_contigs_database` is responsible for running %(anvi-gen-contigs-database)s (we tried giving intuitive names for rules :-)). Below you can see all the available configurations for `anvi_gen_contigs_database`. Let's take the parameter `--split-length` as an example. By refering to the help menu of %(anvi-gen-contigs-database)s you will find that the default for `--split-length` is 20,000, and this default value will be used by %(anvi-gen-contigs-database)s if nothing was supplied in the config file.
You may notice another interesting thing, which is that the value for `--project-name` is `"{group}"`. This is a little magic trick to make it so that the project name in your contigs database would be indentical to the group name that you supplied in the config file. If you wish to understand this syntax, you may read about [the snakemake wildcards](http://snakemake.readthedocs.io/en/stable/snakefiles/rules.html#wildcards).

``` json
    (...)
    "anvi_gen_contigs_database": {
        "--project-name": "{group}",
        "threads": 5,
        "--description": "",
        "--skip-gene-calling": "",
        "--ignore-internal-stop-codons": "",
        "--skip-mindful-splitting": "",
        "--contigs-fasta": "",
        "--split-length": "",
        "--kmer-size": ""
    },
    (...)
```

</div>


Ok, so now we have everything we need to start. Let's first run a sanity check and create a workflow graph for our workflow:

```
anvi-run-workflow -w metagenomics \
                  -c config-idba_ud.json \
                  --save-workflow-graph
```

A file named `workflow.png` was created and should look like this:

[![idba_ud_workflow1](../../images/workflows/metagenomics/idba_ud_workflow1.png)]( ../../images/workflows/metagenomics/idba_ud_workflow1.png){:.center-img .width-50}

Take a minute to take a look at this image to understand what is going on. From a first look it might seem complicated, but it is fairly straightforward (and also, shouldn't you know what is going on with your data?!?).

Ok, let's run this.

<div class="extra-info" markdown="1">

<span class="extra-info-header">Using "screen" to run stuff</span>

We always start our work by initiating a [screen](https://www.gnu.org/software/screen/manual/screen.html) session. If you are not familiar with what this is, basically, we use it here because we are running something that requires no user interaction for a long time on a remote machine (e.g. a cluster head node).

```
screen -S mysnakemakeworkflow
```

After the workflow is running you simply click **ctrl-A** followd by **D** to detach from the screen. If you want to check the status of your workflow, then to reconnect to your screen use:

```
screen -r mysnakemakeworkflow
```

And when you want to kill it use **CTRL-D** (while connected to the screen).

At any given time you can see a list of all your screens this way:

```
screen -ls
```

Simple, but extremely efficient.

</div>

Now we can run the workflow:

```
anvi-run-workflow -w metagenomics \
                  -c config-idba_ud.json
```

Once everything finishes running (on our cluster it only takes 6 minutes as these are very small mock metagenomes), we can take a look at one of the merged profile databases:

```
anvi-interactive -p 06_MERGED/G02/PROFILE.db \
                 -c 03_CONTIGS/G02.db
```

And it should look like this:

[![merged_profile_idba_ud1](../../images/workflows/metagenomics/merged_profile_idba_ud1.png)]( ../../images/workflows/metagenomics/merged_profile_idba_ud1.png){:.center-img .width-50}

Ok, so this looks like a standard merged profile database with two samples. As a bonus, we also added a step to import the number of reads in each sample ("Total num reads"), and we also used it to calculate the percentage of reads from the sample that have been mapped to the contigs ("Percent Mapped").

This is a bit of an expert knowledge, but if you remember, we had two "groups" in the samples.txt file. Hence, we have two contigs databases for G01 and G02. But one of our groups had only a single sample, there was nothing to merge. Thus, there is no merged profile for G01 at the location you would expect to find it, but instead, there is a README file there:

```
$ cat 06_MERGED/G01/README.txt
Only one file was profiled with G01 so there is nothing to
merge. But don't worry, you can still use anvi-interactive with
the single profile database that is here: 05_ANVIO_PROFILE/G01/sample_01/PROFILE.db
```

Which means, while you can use the program %(anvi-interactive)s to interactively visualize merged profile databases that are affiliated with groups that have more than one sample, you will find profiles to visualize under single profiles directories for groups associated with a single sample (such as G01 in our example):

```bash
anvi-interactive -p 05_ANVIO_PROFILE/G01/sample_01/PROFILE.db \
                 -c 03_CONTIGS/G01.db
```

[![single_profile_idba_ud](../../images/workflows/metagenomics/single_profile_idba_ud.png)]( ../../images/workflows/metagenomics/single_profile_idba_ud.png){:.center-img .width-50}

<div class="extra-info" markdown="1">

<span class="extra-info-header">A note on directory structure</span>

The default directory structure that will appear in the working directory includes these directories:

```
00_LOGS
01_QC
02_FASTA
03_CONTIGS
04_MAPPING
05_ANVIO_PROFILE
06_MERGED
```

The `00_LOGS` directory contains a subdirectory for the workflow run, such as `00_LOGS/metagenomics` or `00_LOGS/idba_ud` if the config names the run through `LOGS_DIR`. Within that directory, logs are organized by workflow rule, such as `00_LOGS/metagenomics/anvi_profile/` or `00_LOGS/metagenomics/anvi_merge/`. Each rule-specific directory contains the log files for individual jobs. The workflow also writes `00_LOGS/metagenomics/metagenomics-workflow-manifest.tsv`, a tab-delimited file that records whether each job succeeded or failed and points to the relevant rule log.

Don't like these names? You can specify the name of the folder by providing the following information in the config file:

``` json
    (...)
    "output_dirs": {
        "LOGS_DIR"    : "00_MY_beAuTiFul_LOGS",
        "QC_DIR"      : "BEST_QC_DIR_EVER",
        "ASSEMBLY_DIR": "assemblies",
        "CONTIGS_DIR" : "/absolute/path/to/my/contigs/dir",
        "MAPPING_DIR" : "relative/path/to/my/mapping/dir",
        "PROFILE_DIR" : "/I/already/did/my/profiling/and/this/is/where/you/can/find/it/",
        "MERGE_DIR".  : "06_Keep_Calm_and_Merge_On"
    }
    (...)
```

You can change all, or just some of the names of these output folders. And you can provide an absolute or a relative path for them.
</div>

In addition to the merged profile databases and the contigs databases (and all intermediate files), the workflow has another output, the QC report, which you can find here: `01_QC/qc-report.txt`. Let's look at it:

| sample    | number of pairs analyzed | total pairs passed | total pairs passed (percent of all pairs) | total pair_1 trimmed | total pair_1 trimmed (percent of all passed pairs) | total pair_2 trimmed | total pair_2 trimmed (percent of all passed pairs) | total pairs failed | total pairs failed (percent of all pairs) | pairs failed due to pair_1 | pairs failed due to pair_1 (percent of all failed pairs) | pairs failed due to pair_2 | pairs failed due to pair_2 (percent of all failed pairs) | pairs failed due to both | pairs failed due to both (percent of all failed pairs) | FAILED_REASON_P | FAILED_REASON_P (percent of all failed pairs) | FAILED_REASON_N | FAILED_REASON_N (percent of all failed pairs) | FAILED_REASON_C33 | FAILED_REASON_C33 (percent of all failed pairs) |
|-----------|--------------------------|--------------------|-------------------------------------------|----------------------|----------------------------------------------------|----------------------|----------------------------------------------------|--------------------|-------------------------------------------|----------------------------|----------------------------------------------------------|----------------------------|----------------------------------------------------------|--------------------------|--------------------------------------------------------|-----------------|-----------------------------------------------|-----------------|-----------------------------------------------|-------------------|-------------------------------------------------|
| sample_01 | 10450                    | 8423               | 80.6                                      | 0                    | 0                                                  | 0                    | 0                                                  | 2027               | 19.4                                      | 982                        | 48.45                                                    | 913                        | 45.04                                                    | 132                      | 6.51                                                   | 0               | 0                                             | 2027            | 100                                           | 0                 | 0                                               |
| sample_02 | 31350                    | 25550              | 81.5                                      | 0                    | 0                                                  | 0                    | 0                                                  | 5800               | 18.5                                      | 2777                       | 47.88                                                    | 2709                       | 46.71                                                    | 314                      | 5.41                                                   | 0               | 0                                             | 5800            | 100                                           | 0                 | 0                                               |
| sample_03 | 60420                    | 49190              | 81.41                                     | 0                    | 0                                                  | 0                    | 0                                                  | 11230              | 18.59                                     | 5300                       | 47.2                                                     | 5134                       | 45.72                                                    | 796                      | 7.09                                                   | 0               | 0                                             | 11230           | 100                                           | 0                 | 0                                               |

### All against all mode

The default behavior for this workflow is to create a contigs database for each _group_ and map (and profile, and merge) the samples that belong to that _group_. If you wish to map all samples to all contigs, use the `all_against_all` option in the config file:

```
    "all_against_all": true
```

In your working directory you can find an updated config file `config-idba_ud-all-against-all.json`, which looks like this:

```json
{
    "workflow_name": "metagenomics",
    "config_version": 1,
    "samples_txt": "samples.txt",
    "idba_ud": {
        "--min_contig": 1000,
        "threads": 11,
        "run": true
    },
    "all_against_all": true
}
```

And we can generate a new workflow graph:

```bash
anvi-run-workflow -w metagenomics \
                  -c config-idba_ud-all-against-all.json \
                  --save-workflow-graph
```

An updated DAG for the workflow for our mock data is available below:

[![idba_ud-all-against-all](../../images/workflows/metagenomics/idba_ud-all-against-all.png)]( ../../images/workflows/metagenomics/idba_ud-all-against-all.png){:.center-img .width-50}

A little more of a mess! But also has a beauty to it :-).

<div class="extra-info" markdown="1">

<span class="extra-info-header">A short advertisement for snakemake</span>
If you are new to **snakemake**, you might be surprised to see how easy it is to switch between modes. All we need to do is tell the **anvi_merge** rule that we want all samples merged for each _group_, and snakemake immediately infers that it needs to also run the extra mapping, and profiling steps. *Thank you snakemake!* (says everyone).
</div>

### References Mode

{:.warning}
This mode is used when you have one or more genomes, and one or more metagenomes from which you wish to recruit reads using your genomes.

Along with assembly-based metagenomics, we often use anvi'o to explore the occurrence of population genomes across metagenomes. A good example of how useful this approach could be is described in this blogpost: [DWH O. desum v2: Most abundant Oceanospirillaceae population in the Deepwater Horizon Oil Plume](http://merenlab.org/2017/11/25/DWH-O-desum-v2/).
For this mode, what you have is a bunch of FASTQ files (metagenomes) and FASTA files (reference genomes), and all you need to do is to let the workflow know where to find these files, using two `.txt` files: `samples_txt`, and `fasta_txt`.

`fasta_txt` should be a 2 column tab-separated file, where the first column specifies a reference name and the second column specifies the file path of the FASTA file for that reference.

After properly formatting your `samples_txt` and `fasta_txt`, reference mode is initiated by adding these to your config file:

```
(...)
"references_mode": true
(...)
```

The `samples_txt` stays as before, but this time the `group` column will specify for each sample, which reference should be used (aka the name of the reference as defined in the first column of `fasta_txt`). If the `samples_txt` file doesn't have a `group` column, then an ["all against all"](#all-against-all-mode) mode would be provoked.

In your directory you can find the following `fasta.txt`, and `config-references-mode.json`:

```bash
$ cat fasta.txt
name       path
G01     three_samples_example/G01-contigs.fa
G02     three_samples_example/G02-contigs.fa

$ cat config-references-mode.json
{
    "workflow_name": "metagenomics",
    "config_version": "2",
    "fasta_txt": "fasta.txt",
    "samples_txt": "samples.txt",
    "references_mode": true,
    "output_dirs": {
        "FASTA_DIR": "02_FASTA_references_mode",
        "CONTIGS_DIR": "03_CONTIGS_references_mode",
        "QC_DIR": "01_QC_references_mode",
        "MAPPING_DIR": "04_MAPPING_references_mode",
        "PROFILE_DIR": "05_ANVIO_PROFILE_references_mode",
        "MERGE_DIR": "06_MERGED_references_mode",
        "LOGS_DIR": "00_LOGS_references_mode"
    }
}
```

Let's create a workflow graph:

[![dag-references-mode](../../images/workflows/metagenomics/dag-references-mode.png)]( ../../images/workflows/metagenomics/dag-references-mode.png){:.center-img .width-50}


<div class="extra-info" markdown="1">

<span class="extra-info-header">A note from Alon on why we need the references_mode flag</span>
This is a note that is mainly directed at anvi'o developers, so feel free to skip this note.

We could have just invoked "references_mode" if the user supplied a `fasta_txt`, but I decided to have a specific flag for it, to make things more verbose for the user.
</div>

Now we can run this workflow:

```bash
anvi-run-workflow -w metagenomics \
                  -c config-references-mode.json
```

### Long-read and mixed read-type support

The metagenomics workflow handles long reads (Oxford Nanopore, PacBio) alongside — or instead of — short reads. To include long reads, add an `lr` column to your %(samples-txt)s pointing to the long-read FASTQ files (long reads must be FASTQ, not FASTA — the long-read QC and mapping steps rely on per-base quality scores). A single sample can carry both short reads (`r1`/`r2`) and long reads (`lr`); the workflow tracks the two read sets separately and never mixes incompatible read types in assembly or mapping.

Long reads are assembled with [(meta)Flye](https://github.com/mikolmogorov/Flye) and mapped with [minimap2](https://github.com/lh3/minimap2), while short reads continue to use your chosen short-read assembler and bowtie2.

#### Choosing long-read presets: the `lr_technology` column vs. the config

Each long-read tool needs a technology-appropriate preset: a read-type flag for Flye (e.g. `--nano-raw`) and a mapping preset for minimap2 (e.g. `map-ont`). There are two ways to provide these, and **anvi'o will never run these tools on their built-in defaults**: if it cannot determine a preset, it stops before building the workflow with a message telling you exactly what to set.

1. **Recommended — the `lr_technology` column in your %(samples-txt)s.** If you declare the sequencing technology per sample (e.g. `ont`, `pb-hifi`; see the %(samples-txt)s documentation for the full list), anvi'o automatically selects the correct preset for every long-read tool. When the column is present it is all-or-nothing: every long-read sample must have a value, and short-read-only samples leave it blank. Samples in the same co-assembly `group` must use technologies that map to the same Flye read type, otherwise anvi'o asks you to split them into separate groups.

2. **The config file.** If you omit the `lr_technology` column, you must set the presets explicitly in your %(workflow-config)s: `minimap2`'s `preset`, and exactly one of Flye's read-type flags (`--nano-raw`, `--pacbio-hifi`, …).

The technology → preset mapping is maintained in `anvio/workflows/lr_technology_presets.yaml`, which also records the tool versions each preset was validated against; if you have an untested version installed, anvi'o prints a non-fatal heads-up but proceeds.

#### Long-read quality control

Beyond the default short-read QC (illumina-utils), the workflow offers several optional QC steps, all disabled by default and enabled per rule in your %(workflow-config)s with `"run": true`:

* `filtlong` — length/quality filtering of long reads with [Filtlong](https://github.com/rrwick/Filtlong) (`--min-length`, `--max-length`, `--target-bases`, `--keep-percent`, `--min-mean-q`). `--min-length`/`--max-length` are hard length thresholds, while `--target-bases`, `--keep-percent`, and `--min-mean-q` filter against the read set's own length/quality distribution. When enabled, downstream mapping and assembly use the filtered reads. Because Filtlong is a filter, anvi'o requires at least one filtering criterion when it is enabled — set one of the parameters above, or pass another Filtlong option via `additional_params`; otherwise anvi'o stops with an error.
* `nanoplot` — long-read quality assessment with [NanoPlot](https://github.com/wdecoster/NanoPlot) (one report per long-read readset per stage). It needs no sequencing-technology preset. Two independent flags control which reads it assesses: `run_on_raw` (the original reads) and `run_on_filtered` (the `filtlong` output). Both default to `false`, so when you enable `nanoplot` you must set at least one of them to `true`; set both to get a before/after comparison of your filtering.
* `fastqc` — [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) on short reads (one report per short-read readset per stage). Like `nanoplot`, it takes `run_on_raw` (the original reads) and `run_on_filtered` (the illumina-utils `QUALITY_PASSED` reads), both defaulting to `false`.
* `multiqc` — aggregates the FastQC and NanoPlot (NanoStats) outputs into a single [MultiQC](https://multiqc.info) report. Samples are labelled `<readset> | <stage>` (e.g. `S1 | raw`, `S1 | filtered`) so that when both stages are produced, a sample's raw and filtered rows sort next to each other rather than being split into separate `raw`/`filtered` blocks.

For `nanoplot` and `fastqc`, anvi'o validates the stage flags before running: if the tool is enabled you must select at least one stage, and `run_on_filtered` is only allowed when the matching filter (`filtlong` for `nanoplot`, `iu_filter_quality_minoche` for `fastqc`) is enabled — otherwise there would be no filtered reads to look at. In practice, if you enable one of these tools without any filtering, set `run_on_raw: true`.

`filtlong`, `nanoplot`, `fastqc`, and `multiqc` are not shipped inside the anvi'o environment. See [Providing third-party tools via conda](#providing-third-party-tools-via-conda) below for how the workflow gets hold of them (this applies to the assemblers and mappers too).

### Providing third-party tools via conda

Several rules in the metagenomics workflow call programs that anvi'o does **not** bundle in its own environment — the assemblers, mappers, and QC tools:

`bowtie` (Bowtie2) · `minimap2` · `megahit` · `metaspades` · `idba_ud` · `flye` · `filtlong` · `nanoplot` · `fastqc` (FastQC) · `multiqc`

**By default, anvi'o expects each enabled tool on your `$PATH`**: it checks that the program exists before starting and stops with a clear error if it does not. Alternatively, so you do not have to install every one of these into a single environment, you can have any rule run inside its own conda environment that anvi'o (through Snakemake) sets up just for that rule. You control this **per rule** in your %(workflow-config)s with three mutually exclusive options, all off by default:

1. **`use_anvio_conda_yaml`** (boolean; default `false`). Set it to `true` to use the environment file anvi'o ships for this rule (one curated, version-pinned `.yaml` per tool, living in `anvio/workflows/conda_envs/`). The file is resolved at run time from your installed anvi'o, so your config stays reproducible on any machine — there is no hard-coded path to a repository. This is the easiest way to get a pinned, tested version of a tool without installing anything yourself.

2. **`conda_yaml`** — a path to *your own* environment `.yaml` file (for example, a copy of one of anvi'o's that you have customized, or an entirely different recipe). Snakemake builds the environment from it.

3. **`conda_env`** — the name of an environment you have **already created yourself** (e.g. `conda create -n my-flye -c bioconda -c conda-forge flye`). The rule runs the tool via `conda run -n <name> ...`.

When a rule resolves to a conda `.yaml` (the anvi'o-shipped one via `use_anvio_conda_yaml: true`, or your own `conda_yaml`), anvi'o automatically adds `--use-conda` to the underlying Snakemake command, so Snakemake builds and activates that environment. The first run builds the environment (which takes a little while); later runs reuse the cached environment. Because `conda_env` points at an environment that already exists, it does not need `--use-conda`.

#### These three options are mutually exclusive

Set at most one of `use_anvio_conda_yaml: true`, `conda_yaml`, or `conda_env` per rule; if more than one is in effect anvi'o stops with a clear error rather than guessing which one you meant. For example, to run Flye from your own named environment:

``` json
"flye": {
    "run": true,
    "conda_env": "my-flye"
}
```

#### Running these tools from your `$PATH`

This is the default. With all three conda options off for a rule (`use_anvio_conda_yaml: false` and both `conda_yaml` and `conda_env` empty), anvi'o expects the program on your `$PATH` and checks for it up front.

Note that whenever a rule *is* set to be provided by conda (any of the three options above), anvi'o will **not** pre-check that the program exists on your `$PATH` — Snakemake will provide it. In that case, if the environment cannot be built or the tool is otherwise unavailable, you will see the failure when that rule runs rather than up front.

### Running binning algorithms

If you wish to utilize automatic binning algorithms, you can use %(anvi-cluster-contigs)s as part of your metagenomics workflow. You can run one or more binning algorithms, and resulting %(collection)ss would be automatically imported into your merged profile database/s.

The configuration parameters for the `anvi_cluster_contigs` rule look like this by default:

```json
    (...)
    "anvi_cluster_contigs": {
        "run": "",
        "--driver": "",
        "--collection-name": "{driver}",
        "--just-do-it": "",
        "--additional-params-concoct": "",
        "--additional-params-metabat2": "",
        "--additional-params-maxbin2": "",
        "--additional-params-dastool": "",
        "--additional-params-binsanity": "",
        "threads": ""
    },
    (...)
```

Let's go over how to work with these:
1. **run** - you must set this to `true` (no quotation marks) if you wish to run this rule.
2. **--driver** - you can choose one or more from the list of binning algorithms that are available with %(anvi-cluster-contigs)s. To see what is available run `anvi-cluster-contigs -h`. If you wish to use multiple algorithms you must provide a list with the proper format. For example: `[ "concoct", "metabat2" ]` (notice that each algorithm name is inside quotation, but the brackets are not).
3. **--collection-name** - You can see that by default, this is set to `"{driver}"`. We recommend just leaving it as-is. Using the curly brackets like this is a special way to let Snakemake know that this is a "wildcard" (basically a keyword). If you are not familiar with Snakemake, no worries. What happens here is that the keyword "driver" is swaped for the algorithm name. So if we chose to run CONCOCT and MetaBAT2, then the names for the collections, by default, would be "concoct" and "metabat2", respectively. if you wish to change it, you have to include `"{driver}"` inside your new name (so for example, `"{driver}_collection2"` is Ok), otherwise, all the algorithms you run will have the same collection name, which means they will try to override each other. If you are using only a single binning algorithm, then feel free to change to collection name to whatever you want (since you don't need to worry about multiple algorithms overriding each other).
4. **--just-do-it** - instructs %(anvi-cluster-contigs)s to just run and not bother you with questions and complaints (as much as possible). For example, this would allow %(anvi-cluster-contigs)s to override a collection if there was a collection with identical name already in your profile database.
5. **--additional-params-concoct** - this parameter (as well as all the other `--additional-params-` parameters) are here so that you can set parameters that are specific to each clustering algorithm. To see which parameters are available refer to the help menu: `anvi-cluster-contigs -h`. For example, for concoct, we can provide something like this: `"--additional-params-concoct": "--clusters 100 --iterations 200"`.

### Generating summary and split profiles

As of anvi'o v5.3, you can also configure the workflow to import collections and generate a summary and/or split your profile database (using %(anvi-split)s). If you are running the workflow and plan to do binning, then you would usually not have a collection yet. But often we already have a collection ready (e.g. if you are re-profiling things for some reason, or if you are performing mapping and profiling on a FASTA file that was generated by merging a bunch of genomes into one fasta).

In order for the workflow to import a collection into a merged profile database you need to provide a %(collection-txt)s file in the following manner:

```
    "collections_txt": "path/to/YOUR_COLLECTIONS_TXT_FILE"
```

This is the format for the `collections.txt` file:

name | collection_name | collection_file | bins_info | contigs_mode | default_collection
-- | -- | -- | -- | -- | --
G01 | MOCK | MOCK-collection.txt | MOCK-collection-info.txt
G02 |  |  |  |  | 1

Where:
 - name: is the name of the group to which the collection corresponds (this should match the names of groups in your `samples_txt` (if you supplied these), or the names of references in your `fasta_txt` (in references mode). In default mode (AKA assembly mode), if you didn't supply group names, then the group names are identical to the sample names in your `samples_txt`
 - The four following columns (`collection_name`, `collection_file`, `bins_info`, `contigs_mode`) correspond to parameters of %(anvi-import-collection)s. Only `collection_name`, and `collection_file` are mandatory, and the rest of the columns are optional.
 - `collection_name`: the name for the collection - you must provide a value.
 - `collection_file`: a path to your collection file (i.e. the file that specifies the bin for each split/contig).
 - `bins_info`: (optional) a path to your bins-info txt file
 - `contigs_mode`: (optional) if your collection file include contigs names (instead of splits) set this column to `1`.
 - The last column (`default_collection`) is an optional column to specify if you want a default collection to be imported using %(anvi-script-add-default-collection)s. If you want the default collection, then set the value in this column to `1`. The default collection will be called `DEFAULT` and the bin name would be the name in the `name` column of the `collections.txt` file (i.e. the "group" name).

{:.notice}
If you specify you want a default_collection for a group then you can't specify a collection file for this group (these options are mutually exclusive). In addition, `anvi_split` will not run for a group with a default collection (a default collection includes a single bin with all the contigs, so there is nothing to split).

Your `collections_txt` could include only some of your groups, and then collections would be imported only to the merged profile databases that correspond to these group names.

`anvi_summarize` and/or `anvi_split` (whichever you configured to run) will run for each group that is specified in your `collections.txt`.

Let's run a mock example. We can update the config file for [references mode](#references-mode) in the following manner to run these steps:

```json
{
    "workflow_name": "metagenomics",
    "config_version": 1,
    "fasta_txt": "fasta.txt",
    "references_mode": true,
    "collections_txt": "collections.txt",
    "anvi_summarize": {
        "run": true
    },
    "anvi_split": {
        "run": true
    },
    "output_dirs": {
        "FASTA_DIR": "02_FASTA_references_mode",
        "CONTIGS_DIR": "03_CONTIGS_references_mode",
        "QC_DIR": "01_QC_references_mode",
        "MAPPING_DIR": "04_MAPPING_references_mode",
        "PROFILE_DIR": "05_ANVIO_PROFILE_references_mode",
        "MERGE_DIR": "06_MERGED_references_mode",
        "SUMMARY_DIR": "07_SUMMARY_references_mode",
        "SPLIT_PROFILES_DIR": "08_SPLIT_PROFILES_references_mode",

        "LOGS_DIR": "00_LOGS_references_mode"
    }
}
```

And we have the following `collections.txt`:

```
name	collection_name	collection_file	bins_info	contigs_mode
G02	MOCK	MOCK-collection.txt	MOCK-collection-info.txt
```

Once we run this, we can find the summary in the following directory: `08_SUMMARY/G02-SUMMARY/`.

And for each bin in `MOCK-collection.txt` we have a directory under: `09_SPLIT_PROFILES/G02/`.

### Reference-based short read removal

As of anvi'o v5.3, we added a feature for removing short reads based on mapping to reference FASTA files.
The purpose of this feature is to allow you to filter reads that match certain reference genomes. As you will see below, you can also use this feature to just quantify the reads that match these reference FASTA, without removing these reads from the FASTQ files (see `dont_remove_just_map`).

This step is performed by the rule `remove_short_reads_based_on_references`. By default, this rule will not run.

Here are the default parameters for this rule:

```
    (...)
    "remove_short_reads_based_on_references": {
        "delimiter-for-iu-remove-ids-from-fastq": " ",
        "dont_remove_just_map": "",
        "references_for_removal_txt": "",
        "threads": ""
    },
    (...)
```

Let's go over the parameters of this rule:

`references_for_removal_txt` - This is a table similar to the `fasta.txt` file, with two columns: `reference` and `path`. This rule is performed if and only if a table text file was supplied using this parameter.

`dont_remove_just_map` - If you set this parameter to `true`, then the mapping will be performed in order to count the number of reads in each sample that matched the references in your `references_for_removal_txt`, but that's it (i.e. these reads will not be removed from your FASTQ files). The reason we decided to add this feature is to let you assess the number of reads that probably match these references, without risking losing reads that actually matter to you. More specifically, this way the assembly step has access to all the reads that were in the FASTQ file. You can see the note by Brian Bushnell [here](http://seqanswers.com/forums/showthread.php?t=42552) for an example as to why you wouldn't want to remove short reads (in the method we use for removing them) before your assembly.

`delimiter-for-iu-remove-ids-from-fastq` - this allows you to set the `--delimiter` for `iu-remove-ids-from-fastq`, which is the program we use for the removal of short reads. Refer to the manual (by running `iu-remove-ids-from-fastq -h`) to better understand this feature. By default we set the `--delimiter` to a single space `" "` (we found it to be useful sometimes and harmless in other cases).

The `bam` files that are created during mapping are saved in `MAPPING_DIR/REF_NAME`, where `REF_NAME` is the name you gave to the particular reference in the `references_for_removal_txt` file.

In your working directory you can find the file `mock_ref_for_removal.txt`, which looks like this:

```
reference	path
R1	mock_ref_for_removal1.fa
R2	mock_ref_for_removal2.fa
```

We can modify the config from the [References Mode](#references-mode) section above (but notice that this mode could be used in the default mode as well).

```json
{
    "workflow_name": "metagenomics",
    "config_version": 2,
    "fasta_txt": "fasta.txt",
    "references_mode": true,
    "remove_short_reads_based_on_references": {
        "delimiter-for-iu-remove-ids-from-fastq": " ",
        "dont_remove_just_map": "",
        "references_for_removal_txt": "mock_ref_for_removal.txt"
    },
    "output_dirs": {
        "FASTA_DIR": "02_FASTA_references_mode",
        "CONTIGS_DIR": "03_CONTIGS_references_mode",
        "QC_DIR": "01_QC_references_mode",
        "MAPPING_DIR": "04_MAPPING_references_mode",
        "PROFILE_DIR": "05_ANVIO_PROFILE_references_mode",
        "MERGE_DIR": "06_MERGED_references_mode",
        "LOGS_DIR": "00_LOGS_references_mode"
    }
}
```

Now you can run this:

```
anvi-run-workflow -w metagenomics \
                  -c config-references-mode-with-short-read-removal.json
```

<div class="extra-info" markdown="1">

<span class="extra-info-header"> Removing Human DNA from a metagenome</span>
A common use-case for the reference based short read removal is to filter human DNA from a metagenome.

You can download the human genome from here:

```bash
wget ftp://ftp.ncbi.nlm.nih.gov/refseq/H_sapiens/annotation/GRCh38_latest/refseq_identifiers/GRCh38_latest_genomic.fna.gz
```

And then use the following `references_for_removal_txt`:

```
reference	path
HUMAN		GRCh38_latest_genomic.fna.gz
```

</div>

### Downloading metagenomes from the SRA (and not keeping them)

Sometimes the metagenomes you want to work with are not on your computer, and you have no particular wish to keep them there. You want to know whether a set of organisms shows up in a thousand public metagenomes, you have a server with a few hundred gigabytes of free space, and the thousand metagenomes will not fit on it no matter how you arrange them.

The metagenomics workflow can download reads from the SRA itself, use them, and delete them as it goes. Instead of file paths, your %(samples-txt)s names SRA run accessions:

```
sample	sra_accession
S01	ERR6450080
S02	ERR6450081
```

and your %(workflow-config)s says how much disk space anvi'o may use for reads while it works:

```json
    (...)
    "download_reads": {
        "max_disk_gb": 500,
        "keep_reads": "none",
        "safety_factor": 1.3,
        "metadata_cache": "SRA-METADATA.txt"
    },
    (...)
```

That is the whole setup. Everything else — quality filtering, assembly, mapping, profiling — works exactly as it does for reads that were already on your disk.

#### How the disk budget works

`max_disk_gb` is a promise about a moment in time, not a total: it is the most disk space that downloaded reads will occupy *at once*. The thousand metagenomes still all get processed; there are just never more than `max_disk_gb` worth of them sitting around while it happens.

Anvi'o keeps that promise by making a sample's download wait for an earlier sample's reads to have been used up and deleted. It works out how much space each sample needs from what NCBI reports about it (the number of bases it holds, the size of its archive) plus room for the intermediate files that exist while it is being unpacked and quality filtered, and multiplies the result by `safety_factor` to leave itself some slack.

{:.notice}
Setting `max_disk_gb` is optional, and anvi'o will warn you if you leave it out. Without a budget it downloads as fast as it can, which is exactly what you want if you have the room — reads are still deleted the moment nothing needs them anymore.

If your budget is too small to hold even one sample, anvi'o says so before downloading anything, and tells you how many GB that sample actually needs. The same is true of a co-assembly group: everything that goes into one assembly has to be on disk at the same time, so a group's samples count against the budget together.

#### Keeping the reads after all

`keep_reads` decides what survives:

|keep_reads|What stays on disk|
|:--|:--|
|`none`|Nothing. The default.|
|`raw`|The reads as they were downloaded|
|`qc`|The quality-filtered reads|
|`both`|Both of the above|

{:.warning}
Anything you keep is, by definition, not deleted, so `max_disk_gb` no longer describes your total disk use — only the transient files. Anvi'o will remind you of this when you set `keep_reads` to anything other than `none`, and tell you roughly how much the reads you are keeping will come to.

One thing to know if your %(samples-txt)s mixes downloaded reads with reads that were already on your disk: `keep_reads` is not decided per sample. Snakemake works out whether a step's output is temporary when it reads the workflow, not when it runs a job, so with `keep_reads: none` the quality-filtered reads of *every* sample are deleted once nothing needs them anymore — including the samples you supplied yourself. The files you pointed anvi'o at are never touched, and quality filtering can always be done again from them, but if you want the filtered copies of your own samples kept, set `keep_reads` to `qc` or `both`. Anvi'o warns you when this applies to your run.

#### What anvi'o needs to know about your accessions, and how it finds out

An accession by itself does not say whether a run is paired-end, whether it came off a long-read instrument, or how big it is, and the workflow needs all three before it can start. So the first time anvi'o sees a new accession it asks NCBI, and writes what it learns into a %(sra-metadata-txt)s (`SRA-METADATA.txt` by default). After that it reads the file and leaves NCBI alone.

The file is meant to be looked at and, where necessary, corrected — NCBI's description of a run is written by whoever submitted it, and is sometimes wrong. Anvi'o only ever looks up accessions that are missing from the file, so anything you edit stays edited.

Two things anvi'o will tell you about after that lookup:

* **Single-end short reads.** The metagenomics workflow does not handle these, so anvi'o stops and names the accessions before downloading anything, rather than after.
* **PacBio runs of unclear chemistry.** Nanopore runs are unambiguous, and so are several PacBio instruments, but a Sequel II was used for both CLR and HiFi sequencing and NCBI's metadata does not say which. Anvi'o warns rather than stops, because if all your long-read samples came off the same kind of machine you can simply set the presets in your config file as usual. If they did not, add an `lr_technology` column to your %(samples-txt)s or fill it in in the metadata file.

#### Samples made of several runs

A sample sequenced across several runs is described by several accessions, separated by commas. Anvi'o downloads each of them and puts them together into one set of reads for that sample. Since it knows what each accession holds, a sample can name a short-read run and a long-read run at once and become a hybrid sample:

```
sample	sra_accession
S01	ERR6450080,ERR6450082
S02	ERR6450081,SRR11951439
```

#### When samples cannot be taken a few at a time

There is one arrangement where anvi'o cannot spread downloads out at all: assembling your samples *and* mapping every sample against every assembly (`all_against_all`). A sample cannot be mapped until the last assembly exists, and that assembly cannot exist until its own reads have been downloaded, so by the time the final assembly is built every metagenome is necessarily still on disk. There is no order that avoids it.

This is still allowed, because it is a perfectly reasonable thing to want, and reads are still deleted once nothing needs them anymore. What changes is what the budget means: anvi'o treats all of your samples as a single unit, so `max_disk_gb` can only tell you whether you have room for the whole set — it cannot make do with less. If you do not, anvi'o says so before downloading anything, and tells you how many GB the run actually needs.

In references mode the same setting is harmless, since the references come from a %(fasta-txt)s rather than from the reads, and `all_against_all` costs nothing.

#### One combination anvi'o will refuse

* **Reference-based read removal with quality filtering turned off.** In that combination the read removal step consumes the downloaded files themselves rather than a filtered copy, leaving nothing for the steps that come after it.

#### Where things end up

Downloads live under `01_SRA` while they are being worked on: each run in `01_SRA/runs/`, and the finished per-sample reads in `01_SRA/reads/`. You will also find `01_SRA/samples-txt-with-downloaded-reads.txt`, which is your samples-txt with the accessions replaced by the paths anvi'o gave them — handy for seeing what it decided each sample was made of.

If you watch that directory while a workflow runs, you will see files appear and disappear as the workflow moves through your samples. At the end of a run with `keep_reads: none` it is empty, and everything you actually wanted — profiles, contigs databases, merged profiles — is where it always is.

## Frequently Asked Questions

If you need something, send your question to us and we will do our best to add the solution down below.

### Is it possible to just do QC and then stop?

If you only want to QC your files and then compress them (and not do anything else), simply invoke the workflow with the following command:

```
anvi-run-workflow -w metagenomics \
                  -c config.json \
                  --additional-params \
                      --until gzip_fastqs
```

### Can I skip anvi-script-reformat-fasta?

Yes! In "reference mode", you may choose to skip this step, and keep your original contigs names by changing the `anvi_script_reformat_fasta` rule the following way:

```
    "anvi_script_reformat_fasta": {
        "run": false
    }
```

In assembly mode, this rule is always executed.

### How can I use an existing contigs-db in references mode?

This is relevant if you already have a %(contigs-db)s, and all you want to do is to recruit reads from a bunch of metagenomes.

This is done through 'references mode', but as you see in the relevant section, this mode asks yo to provide a %(fasta-txt)s, from which it generates %(contigs-db)s files for your references. What if you have your own contigs database, and you do not want to generate a new one? You can achieve that and make snakemake skip the creation of a new contigs database by putting the existing one at the place it is expected to be created. This is an example directory structure you should aim for before starting the workflow:

```
├── 03_CONTIGS
│   ├── anvi_run_hmms-EXAMPLE.done
│   ├── anvi_run_ncbi_cogs-EXAMPLE.done
│   ├── anvi_run_scg_taxonomy-EXAMPLE.done
│   ├── EXAMPLE-annotate_contigs_database.done
│   └── EXAMPLE.db
├── config.json
├── contigs.fa
├── fasta.txt
└── samples.txt
```

where,

* `03_CONTIGS` is the directory name defined in your config.json file to store contigs databases (`03_CONTIGS` is already the default directory name, so name it as such if you didn't change anything in the config.json).
* The `.done` files in `03_CONTIGS` instrcuts anvi'o to not re-run those jobs on the existing contigs databse. Add them with `touch` or remove as necessary.
* `config.json` is yor configuration where you have at least the following entries:

```
    (...)
    "fasta_txt": "fasta.txt",
    "samples_txt": "samples.txt",
    "references_mode": true,
    (...)
```

* `contigs.fa` is the output of %(anvi-export-contigs)s run on your %(contigs-db)s in `03_CONTIGS`.

* `fasta.txt` is your %(fasta-txt)s that contains a single entry with name `EXAMPLE` and should look exactly like this:

  |**name**|**path**|
  |:--|:--|
  |EXAMPLE|contigs.fa|

  Please note: when you change `EXAMPLE` to something more meaningful, you will have to replace `EXAMPLE` with the same name in every other file in the list above.

* `samples.txt` is your good old %(samples-txt)s that contains your metagenomes with which the read recruitment will be conducted.

EASY PEASY.

### What's going on behind the scenes before we run IDBA-UD?

A note regarding `idba_ud` is that it requires a single FASTA as an input. Because of that, what we do is use `fq2fa` to merge the pair of reads of each sample to one FASTA, and then we use `cat` to concatenate multiple samples for a co-assembly. The FASTA file is created as a temporary file, and is deleted once `idba_ud` finishes running. If this is annoying to you, then feel free to contact us or just hack it yourself. We tried to minimize memory usage by deleting each individual FASTA file after it was concatenated to the merged FASTA file ([see this issue for details](https://github.com/merenlab/anvio/issues/954)).

### Can I change the parameters of samtools view?

The samtools command executed is:

```
samtools view additional_params -bS INPUT -o OUTPUT
```

Where `additional_params` refers to any parameters of samtools view that you choose to use (excluding `-bS` or `-o`, which are always set by the workflow). For example, you could set it to be `-f 2`, or `-f 2 -q 1` (for a full list see the samtools [documentation](http://www.htslib.org/doc/samtools.html)). The default value for `additional_params` is `-F 4`.

### Can I change the parameters for Bowtie2?

Similar to [samtools](#can-i-change-the-parameters-of-samtools-view) we use the `additional_params` to configure Bowtie2. The bowtie rule executes the following command:

```
bowtie2 --threads NUM_THREADS \
        -x PREFIX_OF_BOWTIE_BUILD_OUTPUT \
        -1 R1.FASTQ \
        -2 R2.FASTQ \
        additional_params \
        -S OUTPUT.sam
```

Hence, you can use `additional_params` to specify all parameters except `--threads`, `-x`, `-1`, `-2`, or `-S`.

For example, if you don't want gapped alignment (aka the reference does not recruit any reads that contain indels with respect to it), and you don't want to store unmapped reads in the SAM output file, set `additional_params` to be `--rfg 10000,10000 --no-unal` (for a full list of options see the bowtie2 [documentation](http://bowtie-bio.sourceforge.net/bowtie2/manual.shtml#options)).

### How can I restart a failed job?
If your job fails for some reason you can use  `additional_params` with the original command to restart the workflow where it stopped. For example:

```
anvi-run-workflow -w metagenomics \
                  -c config-idba_ud.json \
                  --additional-params \
                        --keep-going \
                        --rerun-incomplete
```

Here using `additional_params` with the `--keep-going` and `--rerun-incomplete` flags will resume the job even if it failed in the middle of a rule, like `anvi_profile`. Of course, it is always a good idea to figure out why a workflow failed in the first place.

{:.notice}
When a workflow fails, then you would need to unlock the working directory before rerunning. This means you would have to run the full command with the `--unlock` flag once, and then run the command again without the `--unlock` flag. Please refer to the snakemake documentation for [more details regarding how snakemake locks the working directory](https://snakemake.readthedocs.io/en/stable/project_info/faq.html#how-does-snakemake-lock-the-working-directory).

### Can I use results from previous runs of krakenuniq?

If you already ran krakenuniq on your metagenomes, then you can use the `kraken_txt` option in the config file to provide a path to a TAB-delimited file with the paths to the `tax` file for each of your metagenomic samples. Notice that the `kraken_txt` file must have the following format (i.e. two columns with the headers "sample" and "path"):

```bash
sample	path
s01	/path/to/s01-kraken.tax
s02	/path/to/s02-kraken.tax
```

The sample names must be identical to the sample names that are provided in the `samples.txt` file, and it should include all the samples in `samples.txt`.

Once you have such a file, and let's say you named it `kraken.txt`, simply add this to your config file:

```
    "kraken_txt": "kraken.txt"
```

### How do I skip the QC of the FASTQ files?

If you already ran quality filtering for your FASTQ files, then just make sure that this is included in your config file:

```
"iu_filter_quality_minoche": {
        "run": false
    }
```

### Can I use BAM files as input for the metagenomics workflow?

In short, yes. If you already did mapping, and you have a bunch of bam files, and now you want to run additional steps from the workflow (e.g. generate contigs databases, annotate them, profile the bam files, etc.), then it might not be entirely straightforward, but it is possible (and I wish to extend my thanks to [Even Sannes Riiser](https://twitter.com/evensriiser?lang=en) for troubleshooting this process).

This is what you need to do:
1. Make sure you have a [samples.txt](#samplestxt) file. The first column is, as usual, the name of your sample. As for the other two columns `r1`, and `r2`, in your case you should no longer need the FASTQ files, and hence this two column could have any arbitrary word, but you still have to have *something* there (if you still have access to your FASTQ files, and you want to run something like krakenHLL, then in that case, you should put the path to the FASTQ files, just as in the normal case of a `samples.txt` file)
2. You should tell the workflow to [skip QC](#how-do-i-skip-the-qc-of-the-fastq-files). If you don't do this, then the workflow by default would look for your FASTQ files, and QC them, and run everything else, including mapping.
3. You should use [references mode](#references-mode).
4. You need to make sure your bam files have names compatible with what the snakemake workflow expects. The way we expect to find the bam file is this:
```
MAPPING_DIR/group_name/sample_name.bam
```
    Where `MAPPING_DIR` is `04_MAPPING` by default but you can set it in the config file. `group_name` is the name you gave the reference in your `fasta.txt` file. And `sample_name` is the name you gave the sample in the `samples.txt` file.
5. You must skip `import_percent_of_reads_mapped`. Currently, we use the log files of bowtie2 to find out how many reads were in the (Qc-ied) FASTQ files, but since you already did your mapping elsewhere, we don't know how to get that information, and hence you must skip this step. This is pretty easy to do manually later on, so no big deal. In order to skip `import_percent_of_reads_mapped`, include this in your config file:

```
"import_percent_of_reads_mapped": {
        "run": false
    }
```

### What to do when submitting jobs with a SLURM system

If you want to work with any cluster managing software (such as SLURM) you just need to use the `--cluster` argument of `snakemake`. Here is what the snakemake help menu tells us:

```
  --cluster CMD, -c CMD
                        Execute snakemake rules with the given submit command,
                        e.g. qsub. Snakemake compiles jobs into scripts that
                        are submitted to the cluster with the given command,
                        once all input files for a particular job are present.
                        The submit command can be decorated to make it aware
                        of certain job properties (input, output, params,
                        wildcards, log, threads and dependencies (see the
                        argument below)), e.g.: $ snakemake --cluster 'qsub
                        -pe threaded {threads}'.
```

But, just in case, here is an example of how to use SLURM with `anvi-run-workflow`:

```bash
anvi-run-workflow -w metagenomics \
                  -c config.json \
                  --additional-params \
                      --jobs 10 \
                      --cluster \
                          'sbatch --job-name=CHOOSE_A_NICE_JOB_NAME \
                                  --account=YOUR_ACCOUNT \
                                  --output={log} \
                                  --error={log} \
                                  --nodes={threads}'
```

When you use `--cluster`, snakemake also requires you to tell it how many jobs may be in the queue at the same time, via `--jobs` (a.k.a. `--cores`). From the `snakemake` help menu:

```
--cores [N], --jobs [N], -j [N]
                        Use at most N cores in parallel (default: 1). If N is
                        omitted, the limit is set to the number of available
                        cores.
```

In the example above, `--jobs 10` means that at most 10 jobs are submitted to the queue in parallel. Note that this is a count of *jobs*, not CPUs: if those 10 jobs each request 20 threads, that is 200 CPUs. To cap the *total* number of threads (CPUs) used across all running jobs, snakemake uses a resource called `nodes` — every anvi'o workflow rule declares a `nodes` value equal to its number of threads. **anvi'o sets this `nodes` budget for you automatically**, using the `max_threads` value from your config file, so you normally do not need to pass `--resources` at all.

{:.notice}
If you want to set the total-CPU ceiling explicitly — for example, to a value different from your config's `max_threads` — you can pass it yourself with `--resources nodes=MAX_THREAD`. For instance, adding `--resources nodes=48` to `--additional-params` guarantees that the combined number of threads requested by all simultaneously running jobs never exceeds 48 (so if you have 3 jobs each requiring 20 threads, only two would run in parallel). An explicit `--resources` value always takes precedence over the one anvi'o would otherwise derive from `max_threads`. One caveat: for the automatic behavior to kick in, let anvi'o manage `--cores` for you (i.e. use `--jobs` as in the example above rather than passing your own `--cores`); if you pass `--cores` yourself, anvi'o assumes you are managing resources manually and will not auto-set `nodes`. anvi'o does not set `nodes` with `--immediate-submit` either, since snakemake never frees resources when it submits all jobs at once.

### How to use metaSPAdes for assembly

As of anvi'o `v5.3` [metaSPAdes](http://cab.spbu.ru/software/spades/) has been added to the metagenomics workflow. By default, these are the parameters for metaspades:

```
    (...)
    "metaspades": {
        "additional_params": "--only-assembler",
        "threads": 11,
        "run": "",
        "use_scaffolds": ""
    },
    (...)
```

`additional_params` works in the same way as is explained [above for samtools](#can-i-change-the-parameters-of-samtools-view), and allows you to specify anything that metaSPAdes accepts. By default it is set to `--only-assembler`, since QC is done using `iu-filter-quality-minoche`, and we see no reason to have metaSPAdes do another step of QC. If you want to specify more parameters then you probably want it to still include `--only-assembler`.

metaSPAdes has two outputs, `contigs.fasta`, and `scaffolds.fasta`. By default anvi'o will use `contigs.fasta` for the rest of the workflow, but if you want to use `scaffolds.fasta`, then set `use_scaffolds: true` in your config file. In any case, anvi'o will save the one you don't use as well (i.e. by default you will find in your `02_FASTA` directory the `scaffold.fasta` file, and if you choose to use the scaffolds, then you will still find `contigs.fasta`).
