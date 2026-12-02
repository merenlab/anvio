"""
    Classes to define and work with anvi'o contigs workflows.
"""


import os
import anvio
import shutil
import anvio.terminal as terminal
import anvio.filesnpaths as filesnpaths

from anvio import utils as u
from anvio.drivers import driver_modules
from anvio.workflows import WorkflowSuperClass, get_lr_preset, get_valid_lr_technologies, warn_if_tool_version_untested, FLYE_READ_TYPE_FLAGS
from anvio.workflows.contigs import ContigsDBWorkflow
from anvio.workflows.qc import QCModule
from anvio.workflows.read_recruitment import ReadRecruitmentModule
from anvio.workflows.sra_reads import SRAReadsModule
from anvio.errors import ConfigError
from anvio.artifacts.samples_txt import SamplesTxt


__copyright__ = "Copyleft 2015-2024, The Anvi'o Project (http://anvio.org/)"
__credits__ = []
__license__ = "GPL 3.0"
__version__ = anvio.__version__
__maintainer__ = "Alon Shaiber"
__email__ = "alon.shaiber@gmail.com"


run = terminal.Run()
progress = terminal.Progress()


class MetagenomicsWorkflow(SRAReadsModule, QCModule, ReadRecruitmentModule, ContigsDBWorkflow, WorkflowSuperClass):
    def __init__(self, args=None, run=terminal.Run(), progress=terminal.Progress()):
        self.init_workflow_super_class(args, workflow_name='metagenomics')

        self.samples_information = {}
        self.kraken_annotation_dict = {}
        self.run_krakenuniq = None
        self.use_scaffold_from_metaspades = None
        self.use_scaffold_from_idba_ud = None
        self.remove_short_reads_based_on_references = None
        self.references_for_removal_txt = None
        self.references_for_removal = {}
        self.references_mode = None
        self.fasta_txt_file = None
        self.samples_txt_file = None
        self.sample_names = None
        self.group_sizes = None
        self.collections_txt = None
        self.collections = None

        # initialize the base classes
        ContigsDBWorkflow.__init__(self)
        ReadRecruitmentModule.__init__(self)
        QCModule.__init__(self)
        SRAReadsModule.__init__(self)

        self.rules.extend(['merge_fastqs_for_co_assembly', 'megahit', 'merge_fastas_for_co_assembly',
                     'idba_ud', 'metaspades', 'flye',
                     'anvi_cluster_contigs',
                     'krakenuniq', 'krakenuniq_mpa_report', 'import_krakenuniq_taxonomy',
                     'remove_short_reads_based_on_references', 'anvi_summarize', 'anvi_split'])

        forbidden_params = {}
        forbidden_params['krakenuniq'] = ['--fastq-input', '--paired', '--output']

        self.forbidden_params.update(forbidden_params)

        self.dirs_dict.update({"QC_DIR": "01_QC",
                               "FASTA_DIR": "02_FASTA",
                               "CONTIGS_DIR": "03_CONTIGS",
                               "TAXONOMY_DIR": "07_TAXONOMY",
                               "SUMMARY_DIR": "08_SUMMARY",
                               "SPLIT_PROFILES_DIR": "09_SPLIT_PROFILES",
                               "STRUCTURE_DIR": "10_STRUCTURE"})



    def init(self):
        super().init()

        # loading the samples.txt file
        samples_txt_file = self.get_param_value_from_config(['samples_txt'])
        self.samples_txt = SamplesTxt(samples_txt_file, expected_format="free")

        # samples that name SRA accessions rather than files describe reads that do not exist
        # yet. This replaces those accessions with the paths of the FASTQ files this workflow is
        # going to download, so everything below here works as if they had been there all along.
        self.samples_txt = self.init_sra_reads(self.samples_txt)

        self.samples_information = self.samples_txt.as_df()
        # get a list of the sample names
        self.sample_names = self.samples_txt.samples()

        # read type suffix policy for readsets: 'auto' (default) or 'force'
        read_type_suffix = self.get_param_value_from_config('read_type_suffix') or 'auto'

        # get the readsets, a.k.a. the fundamental unit that will be assembled and/or mapped.
        self.readsets = self.samples_txt.get_readsets(read_type_suffix=read_type_suffix)
        self.readset_ids = [rs['id'] for rs in self.readsets]

        # quick flags about data composition
        self.has_sr = self.samples_txt.has_any_sr()
        self.has_lr = self.samples_txt.has_any_lr()
        # whether the (optional) lr_technology column is present; drives preset resolution
        self.has_lr_technology_column = self.samples_txt.has_lr_technology_column

        # for now, single-end short-reads are not compatible with the workflow
        if self.samples_txt.has_any_single_end_sr():
            raise ConfigError("It looks like you have single-end short-reads in your samples-txt file and "
                              "unfortunately the metagenomics workflow only handles paired-end read for now.")

        # sanity checks: assemblers required when assembling (not in references mode)
        if not self.references_mode:
            # SR present → require exactly one SR assembler enabled
            sr_choices = [bool(self.get_param_value_from_config(['megahit', 'run'])),
                          bool(self.get_param_value_from_config(['metaspades', 'run'])),
                          bool(self.get_param_value_from_config(['idba_ud', 'run'])),]
            if self.has_sr and sum(sr_choices) == 0:
                raise ConfigError("Short-reads detected in samples.txt, but no short-read assembler is enabled "
                                  "(expected one of: megahit, metaspades, idba_ud).")
            if sum(sr_choices) > 1:
                raise ConfigError("Multiple short-read assemblers are enabled; please enable only one of "
                                  "megahit, metaspades, idba_ud.")

            # LR present → require exactly one LR assembler enabled
            lr_choices = [bool(self.get_param_value_from_config(['flye', 'run']))]
            if self.has_lr and sum(lr_choices) == 0:
                raise ConfigError("Long-reads detected in samples.txt, but no long-read assembler is enabled "
                                  "(expected Flye).")
            if sum(lr_choices) > 1:
                raise ConfigError("Multiple long-read assemblers are enabled; please enable Flye")

        # sanity check for conda env: use AT MOST ONE of conda_yaml / conda_env / use_anvio_conda_yaml
        import anvio.workflows as w
        for tool in ['flye','minimap2','bowtie','megahit','metaspades','idba_ud','filtlong','nanoplot','fastqc','multiqc']:
            set_opts = self._conda_options_set(tool)
            a = 'use_anvio_conda_yaml' in set_opts
            if len(set_opts) > 1:
                hint = ""
                if 'use_anvio_conda_yaml' in set_opts and ('conda_yaml' in set_opts or 'conda_env' in set_opts):
                    other = 'conda_yaml' if 'conda_yaml' in set_opts else 'conda_env'
                    hint = (f" To use your own '{other}' for '{tool}', drop 'use_anvio_conda_yaml' (or set it "
                            f"back to false, which is the default) so only '{other}' remains in effect.")
                raise ConfigError(f"For '{tool}', please set only one of 'conda_yaml' (a YAML path), "
                                  f"'conda_env' (an existing env name), or 'use_anvio_conda_yaml' (use the "
                                  f"env file anvi'o ships for this rule). You currently have {len(set_opts)} "
                                  f"in effect: {', '.join(set_opts)}.{hint}")
            if a and not w.get_anvio_conda_yaml_path(tool):
                raise ConfigError(f"For '{tool}', you set 'use_anvio_conda_yaml: true', but anvi'o does "
                                  f"not ship a conda env file for this rule. Please use 'conda_yaml' with "
                                  f"a path to your own env file, or 'conda_env' with an existing env name.")

        # Ensure selected assemblers and mapper are available (PATH or conda)
        self.ensure_tool_in_path_or_conda('megahit', 'megahit')
        self.ensure_tool_in_path_or_conda('metaspades', 'metaspades.py')
        self.ensure_tool_in_path_or_conda('idba_ud', 'idba_ud')
        self.ensure_tool_in_path_or_conda('flye', 'flye')
        self.ensure_tool_in_path_or_conda('bowtie', 'bowtie2')
        self.ensure_tool_in_path_or_conda('minimap2', 'minimap2')
        self.ensure_tool_in_path_or_conda('filtlong', 'filtlong')
        self.ensure_tool_in_path_or_conda('nanoplot', 'NanoPlot')

        self.use_scaffold_from_metaspades = self.get_param_value_from_config(['metaspades', 'use_scaffolds'])
        self.use_scaffold_from_idba_ud = self.get_param_value_from_config(['idba_ud', 'use_scaffolds'])
        self.run_qc = self.get_param_value_from_config(['iu_filter_quality_minoche', 'run']) == True
        self.run_filtlong = self.get_param_value_from_config(['filtlong', 'run']) == True
        self.run_nanoplot = self.get_param_value_from_config(['nanoplot', 'run']) == True
        self.run_multiqc = self.get_param_value_from_config(['multiqc', 'run']) == True
        self.run_summary = self.get_param_value_from_config(['anvi_summarize', 'run']) == True
        self.run_split = self.get_param_value_from_config(['anvi_split', 'run']) == True
        self.references_mode = self.get_param_value_from_config('references_mode')
        self.fasta_txt_file = self.get_param_value_from_config('fasta_txt')
        self.profile_databases = {}

        # validate long-read technology tokens / ensure long-read presets are resolvable
        self.sanity_check_lr_technology_and_presets()

        # just some extra checks. TO BE UTLRA-SAFE
        if len(self.sample_names) < 1:
            raise ConfigError("No samples found in samples.txt")

        self.references_for_removal_txt = self.get_param_value_from_config(['remove_short_reads_based_on_references',
                                                                            'references_for_removal_txt'])
        if self.references_for_removal_txt:
            self.load_references_for_removal()

        self.collections_txt = self.get_param_value_from_config('collections_txt')
        if self.collections_txt:
            self.load_collections()
        elif self.run_summary:
            raise ConfigError('If you want to run anvi-summarize you must provide a collections_txt file')
        elif self.run_split:
            raise ConfigError('If you want to run anvi-split you must provide a collections_txt file')

        self.init_kraken()
        self.init_references_txt()

        # now that assembly groups exist (init_references_txt -> expand_groups_by_read_type), make
        # sure every long-read co-assembly group resolves to a single Flye read type. Doing this
        # here surfaces the error before the DAG is built (see the method for why).
        self.sanity_check_lr_group_read_types()

        # now that the assembly groups are known, we can work out which samples have to be on
        # disk at the same time, and therefore how far ahead of itself the workflow may download
        self.init_sra_download_units()

        # QC runs the same way for every sample, so downloading some of them has consequences for
        # the ones that were already here. This is where that can first be worked out.
        self.warn_about_qc_output_of_local_samples()

        # Set the PROFILE databases paths variable:
        for group in self.group_names:
            if self.group_sizes[group] > 1:
                self.profile_databases[group] = os.path.join(self.dirs_dict["MERGE_DIR"], group, "PROFILE.db")
            else:
                if not self.references_mode:
                    # Use the concrete readset id of the single member (e.g., S1 or S3_SR)
                    member_ids = self.assembly_members.get(group, [])
                    if not member_ids:
                        raise ConfigError(f"Internal error: no members recorded for single-member group '{group}'.")
                    single_member = member_ids[0]
                else:
                    # References mode: either we have one or more group with a single sample:
                    if self.samples_txt.has_groups():
                        single_member = self.samples_txt.groups()[group][0]
                    # or we have a single sample
                    elif len(self.samples_txt.samples()) == 1:
                        single_member = self.samples_txt.samples()[0]
                    else:
                        raise ConfigError("Anvi'o (and Florian) has no idea how you got there. We were expecting "
                                          "a single sample in your samples-txt. Please reach out to a developer.")

                self.profile_databases[group] = os.path.join(self.dirs_dict["PROFILE_DIR"], group, single_member, "PROFILE.db")


    def get_metagenomics_target_files(self):

        target_files = []

        target_files.extend(list(self.profile_databases.values()))

        # for groups of size 1 we create a message file
        message_file_for_groups_of_size_1 = [os.path.join(self.dirs_dict["MERGE_DIR"], g, "README.txt")
                            for g in self.group_names if self.group_sizes[g] == 1]
        target_files.extend(message_file_for_groups_of_size_1)


        contigs_annotated = [os.path.join(self.dirs_dict["CONTIGS_DIR"],
                             g + "-steps", "annotate_contigs_database.done") for g in self.group_names]
        target_files.extend(contigs_annotated)

        target_files.extend(self.get_qc_target_files())

        # the release markers are what pull the download machinery into the workflow, and what
        # guarantee that anvi'o notices if reads were downloaded but never used by anything
        target_files.extend(self.get_sra_target_files())

        if self.references_for_removal_txt:
            filter_report = os.path.join(self.dirs_dict["QC_DIR"], "short-read-removal-report.txt")
            target_files.append(filter_report)

        if self.collections:
            for group in self.collections.keys():
                target_files.append(self.get_collection_import_flag(group))

        if self.run_summary:
            summary = [os.path.join(self.dirs_dict["SUMMARY_DIR"], g + "-SUMMARY") for g in self.collections.keys()]
            target_files.extend(summary)

        if self.run_split:
            split = [os.path.join(self.dirs_dict["SPLIT_PROFILES_DIR"],
                                  g + "-split.done")
                                  for g in self.collections.keys() if not 'default_collection' in self.collections[g]]
            target_files.extend(split)

        targets_files_for_binning = self.get_target_files_for_anvi_cluster_contigs()
        if targets_files_for_binning:
            target_files.extend(targets_files_for_binning)

        return target_files


    def get_collection_import_flag(self, group):
        ''' Return the flag for collection import (either default collection or from file).'''
        if not self.collections[group].get('default_collection'):
            flag = os.path.join(self.dirs_dict["MERGE_DIR"], group, 'collection-import.done')
        else:
            flag = os.path.join(self.dirs_dict["MERGE_DIR"], group, 'default-collection-import.done')

        return flag


    def init_references_txt(self):
        """
        Initialize grouping and references/assembly identifiers.

        Behavior:
          - References mode:
              * Requires fasta_txt to be set and exist.
              * Group names come from samples.txt groups (if any) and must match fasta names.
              * If no groups in samples.txt, 'all_against_all' is set True (as before).
              * Reference IDs remain UNSUFFIXED.
          - Assembly mode:
              * If groups present: co-assembly per group.
              * If no groups: per-sample assembly (group == sample).
              * Groups are then expanded by read type:
                  - SR-only  -> G
                  - LR-only  -> G
                  - SR+LR    -> G_SR and G_LR
              * self.assembly_members and self.assembly_types are populated.
              * Requires anvi_script_reformat_fasta to run.
          - In both modes:
              * If all_against_all=True, group_sizes are overridden to len(samples).
        """
        # 1) Validate config combo (references_mode vs fasta_txt)
        if self.references_mode:
            if not self.fasta_txt_file:
                raise ConfigError("In references mode, you must set 'fasta_txt' in your config.")
            if not filesnpaths.is_file_exists(self.fasta_txt_file, dont_raise=True):
                raise ConfigError("The 'fasta_txt' file you provided does not exist.")
        else:
            if self.fasta_txt_file:
                raise ConfigError("To use reference fasta files you must set "
                                  "'references_mode': true in your config, but you also provided "
                                  f"fasta_txt: {self.fasta_txt_file}. This is ambiguous.")

        # 2) Establish base groups from samples.txt (group -> members)
        # If user provided groups, we use them; otherwise, group == sample (per-sample assembly).
        if self.samples_txt.has_groups():
            base_group_names = self.samples_txt.group_names() # list of unsuffixed group names
            base_group_sizes = self.samples_txt.group_sizes() # {group: size}
        else:
            if self.references_mode:
                # No groups in samples.txt -> references define the group universe
                run.warning("No groups were provided in your samples_txt; "
                            "'all_against_all' mode has been automatically set to True.")
                self.set_config_param('all_against_all', True)
                # Use fasta IDs (unsuffixed) as group names
                base_group_names = list(self.contigs_information.keys())
                base_group_sizes = dict.fromkeys(base_group_names, 1)
            else:
                # Assembly mode, no groups -> per-sample assembly
                run.warning("No groups were specified in your samples_txt. This is fine. "
                            "Assemblies will be performed on individual samples (no co-assembly).")
                # Keep legacy behavior of mirroring a group column from sample
                self.samples_information['group'] = self.samples_information['sample']
                base_group_names = list(self.sample_names)
                base_group_sizes = dict.fromkeys(base_group_names, 1)

        # Record the base (unsuffixed) groups first; these may be used by references-mode checks.
        self.group_names = base_group_names
        self.group_sizes = base_group_sizes

        # 3) References mode: sanity check that groups match fasta names (unsuffixed)
        if self.references_mode and self.samples_txt.has_groups():
            # self.contigs_information is expected to be populated from the ContigsDBWorkflow earlier:
            # keys(self.contigs_information) are the reference IDs.
            mismatch = set(self.group_names) - set(self.contigs_information.keys())
            if mismatch:
                raise ConfigError("Group names specified in samples.txt must match the names "
                                  f"of fasta in fasta.txt. Mismatches: {mismatch}")
            extra_refs = set(self.contigs_information.keys()) - set(self.group_names)
            if extra_refs:
                run.warning("The following reference IDs appear in fasta_txt but not in samples_txt; "
                            "they will be ignored by the metagenomics workflow: "
                            f"{sorted(extra_refs)}")

        # 4) Assembly mode: expand groups by read type (produces type-aware IDs)
        # (references mode keeps reference IDs UNSUFFIXED)
        if not self.references_mode:
            self.expand_groups_by_read_type()  # sets group_names, group_sizes, assembly_members, assembly_types

        # 5) all_against_all: override sizes so downstream uses merged PROFILEs
        if self.get_param_value_from_config('all_against_all'):
            self.group_sizes = dict.fromkeys(self.group_names, len(self.sample_names))

        # 6) Assembly mode requires reformat_fasta (saves assembler output out of tmp)
        if (not self.references_mode) and not (self.get_param_value_from_config(['anvi_script_reformat_fasta', 'run']) is True):
            raise ConfigError("You are running the metagenomics workflow in assembly mode. In this mode you can't skip "
                              "`anvi_script_reformat_fasta`. Please add this rule to your config with `'run': true`.")


    def expand_groups_by_read_type(self):
        """
        Expand self.group_names/group_sizes into type-aware assemblies for assembly-mode.

        Rules:
          - If a base group (or sample) has only SR → one assembly (unsuffixed).
          - If only LR → one assembly (unsuffixed).
          - If it has both SR and LR members → two assemblies: <group>_SR and <group>_LR.
        Also computes:
          - self.assembly_members: {assembly_id: [readset_ids contributing to this assembly]}
          - self.assembly_types: {assembly_id: 'SR'|'LR'}
        """
        if self.references_mode:
            return

        # Base groups: either user groups or one group per sample
        if self.samples_txt.has_groups():
            base_groups = self.samples_txt.groups()   # {group: [base_sample, ...]}
        else:
            base_groups = {s: [s] for s in self.sample_names}

        # Fast lookups
        types_by_sample = self.samples_txt.sample_types()  # {sample:{has_sr:bool,has_lr:bool}}
        # Map (base_sample, type) -> readset id (respects read_type_suffix setting)
        rs_map = {(rs['base_sample'], rs['type']): rs['id'] for rs in self.readsets}

        new_group_names = []
        new_group_sizes = {}
        assembly_members = {}
        assembly_types   = {}
        assembly_base_groups = {}

        for g, members in base_groups.items():
            sr_members = [s for s in members if types_by_sample.get(s, {}).get('has_sr')]
            lr_members = [s for s in members if types_by_sample.get(s, {}).get('has_lr')]

            if sr_members and lr_members:
                g_sr = f"{g}_SR"
                g_lr = f"{g}_LR"
                new_group_names.extend([g_sr, g_lr])

                sr_rs = [rs_map[(s, 'SR')] for s in sr_members]
                lr_rs = [rs_map[(s, 'LR')] for s in lr_members]

                new_group_sizes[g_sr] = len(sr_members)
                new_group_sizes[g_lr] = len(lr_members)
                assembly_members[g_sr] = sr_rs
                assembly_members[g_lr] = lr_rs
                assembly_types[g_sr] = 'SR'
                assembly_types[g_lr] = 'LR'
                assembly_base_groups[g_sr] = g
                assembly_base_groups[g_lr] = g

            elif sr_members:
                new_group_names.append(g)
                sr_rs = [rs_map[(s, 'SR')] for s in sr_members]
                new_group_sizes[g] = len(sr_members)
                assembly_members[g] = sr_rs
                assembly_types[g] = 'SR'
                assembly_base_groups[g] = g

            elif lr_members:
                new_group_names.append(g)
                lr_rs = [rs_map[(s, 'LR')] for s in lr_members]
                new_group_sizes[g] = len(lr_members)
                assembly_members[g] = lr_rs
                assembly_types[g] = 'LR'
                assembly_base_groups[g] = g

            else:
                run.warning(f"Group '{g}' has no SR or LR reads; skipping.")

        self.group_names = new_group_names
        self.group_sizes = new_group_sizes
        self.assembly_members = assembly_members
        self.assembly_types = assembly_types
        self.assembly_base_groups = assembly_base_groups


    def init_kraken(self):
        '''Making sure the sample names and file paths the provided kraken.txt file are valid'''
        kraken_txt = self.get_param_value_from_config('kraken_txt')
        self.run_krakenuniq = self.get_param_value_from_config(['krakenuniq', 'run']) == True

        if kraken_txt:
            if self.get_param_value_from_config(['krakenuniq', 'run']) == True:
                raise ConfigError("You supplied a kraken_txt file (\"%s\") but you set krakenuniq "
                                  "to run in the config file. anvi'o is confused and "
                                  "is officially going on a strike. Ok, let's clarify, "
                                  "having a kraken_txt file means you already ran krakenuniq "
                                  "and want us to use those results, and yet you set krakenuniq "
                                  "to run again? why? Ok, time to strike. Bye!" % kraken_txt)

            # if a kraken_txt was supplied then let's run kraken by default
            self.run_krakenuniq = True

            kraken_annotation_dict = u.get_TAB_delimited_file_as_dictionary(kraken_txt)
            if next(iter(next(iter(kraken_annotation_dict.values())).keys())) != "path":
                raise ConfigError("Your kraken annotation file, '%s', is not formatted properly "
                                  "anvi'o expected it to have two columns only and the second column "
                                  "should have a header 'path'." % kraken_txt)
            samples_in_kraken_txt = set(kraken_annotation_dict.keys())
            # get a list of the sample names
            sample_names = set(self.samples_information['sample'])

            wrong_samples_in_kraken_txt = samples_in_kraken_txt - sample_names
            if wrong_samples_in_kraken_txt:
                raise ConfigError("Your kraken annotation file, '%s', contains samples that "
                                  "are not in your samples_txt file, '%s'. Here is an example "
                                  "of such a sample: %s." % (kraken_txt, self.get_param_value_from_config('samples_txt'), next(iter(wrong_samples_in_kraken_txt))))

            missing_samples_in_kraken_txt = sample_names - samples_in_kraken_txt
            if missing_samples_in_kraken_txt:
                raise ConfigError("Your kraken annotation file, '%s', is missing samples that "
                                  "are in your samples_txt file, '%s'. This is not allowed. "
                                  "Here is an example of such a sample: %s." % (kraken_txt, self.get_param_value_from_config('samples_txt'), next(iter(missing_samples_in_kraken_txt))))
            self.kraken_annotation_dict = kraken_annotation_dict

        if self.get_param_value_from_config(['krakenuniq', 'run']):
            if not self.get_param_value_from_config(['krakenuniq', '--db']):
                raise ConfigError('In order to run krakenuniq, you must provide a path to '
                                  'a database using the --db parameter in the config file.')


    def load_collections(self):
        ''' Load the collections_txt file, run some sanity checks, and figure out params for anvi_import_collection'''
        collections = u.get_TAB_delimited_file_as_dictionary(self.collections_txt)
        bad_groups = [g for g in collections if g not in self.group_names]
        if bad_groups:
                raise ConfigError('Some of the names in your collection_txt '
                                  'file ("%s") don\'t match the names of the '
                                  'groups in your samples_txt/fasta_txt. '
                                  'Here are the names that don\'t match: %s. '
                                  'And here are the group names we expect to find: '
                                  '%s' % (self.collections_txt, ', '.join(bad_groups), ', '.join(self.group_names)))
        for group in collections:
            default_collection = collections[group].get('default_collection')

            if default_collection:
                # User can specify either a default collection OR collection from file
                not_allowed_params = {'collection_name', 'collection_file', 'bins_info', 'contigs_mode'}
                if any([collections[group][key] for key in not_allowed_params if key in collections[group].keys()]):
                    raise ConfigError('We encountered the following problem with your '
                                      'collections_txt file ("%s"): you can choose '
                                      'either using a default collection OR importing '
                                      'a collection from a file. Yet, for "%s", you specificy '
                                      'a default collection AND also specify some of the following '
                                      'parameters: %s.' % (self.collections_txt, group, ", ".join(not_allowed_params)))

                collections[group]['collection_name'] = 'DEFAULT'
                collections[group]['contigs_mode'] = ''

            else:
                if not filesnpaths.is_file_exists(collections[group]['collection_file'], dont_raise=True):
                    raise ConfigError('We encountered the following problem with your '
                                      'collections_txt file ("%s"): you did not specify '
                                      'a valid collection file for "%s".' % (self.collections_txt, group))

                if not collections[group]['collection_name']:
                    raise ConfigError('You must specify a name for each collection in your collections_txt')
                u.check_collection_name(collections[group]['collection_name'])
                if collections[group].get('bins_info'):
                    filesnpaths.is_file_exists(collections[group]['bins_info'])
                    collections[group]['bins_info'] = '--bins-info %s' % collections[group]['bins_info']
                else:
                    collections[group]['bins_info'] = ''
                if collections[group].get('contigs_mode'):
                    collections[group]['contigs_mode'] = '--contigs-mode'
                else:
                    collections[group]['contigs_mode'] = ''
        self.collections = collections


    def load_references_for_removal(self):
        """Load and perform some sanity checks on the references for removal"""
        self.references_for_removal = u.get_TAB_delimited_file_as_dictionary(self.references_for_removal_txt)
        # adding the references_for_removal to the fasta_information dict
        self.fasta_information.update(self.references_for_removal)

        for sample in self.references_for_removal.keys():
            try:
                u.check_sample_id(sample)
            except ConfigError as e:
                raise ConfigError("While processing the references for removal txt file ('%s'), anvi'o ran into the following error: "
                                  "%s" % (self.samples_txt_file, e))

        files_that_end_with_gz = []
        for ref_dict in self.references_for_removal.values():
            if 'path' not in ref_dict:
                raise ConfigError('Yor references for removal txt file is not formatted properly. It must have only two columns '
                                  'with the headers "reference" and "path".')
            if ref_dict['path'].endswith('.gz'):
                filesnpaths.is_file_exists(ref_dict['path'])
                files_that_end_with_gz.append(ref_dict['path'])
            else:
                # if the file is not compressed then we can verify that it is a fasta file
                filesnpaths.is_file_fasta_formatted(ref_dict['path'])

        if files_that_end_with_gz:
            run.warning('The following reference for removal files are compressed: %s. '
                        'That\'s fine, but it means that we will skip the '
                        'sanity check to verify that this is actually '
                        'a properly formatted fasta file. Things are '
                        'probably Ok, this is just one of these occasions '
                        'in which anvi\'o is oversharing.' % ', '.join(files_that_end_with_gz))

        if self.references_mode:
            # Make sure that the user didn't give the same name to references and references_for_removal
            ref_name_in_both = [r for r in self.references_for_removal if r in self.contigs_information]
            if ref_name_in_both:
                raise ConfigError('You must have unique names for your fasta files in your fasta txt file '
                                  'and your references for removal txt file. These are the names that appear '
                                  'in both: %s' % ', '.join(ref_name_in_both))
        dont_remove = self.get_param_value_from_config(['remove_short_reads_based_on_references', 'dont_remove_just_map'])
        if not dont_remove:
            self.remove_short_reads_based_on_references = True


    def get_assembly_software_list(self):
        """Return two lists of assembler rule names, by read type: (sr_list, lr_list)."""
        sr = ['megahit', 'idba_ud', 'metaspades']
        lr = ['flye']
        return sr, lr


    def get_assembly_ids(self):
        # In assembly mode: these are type-aware group IDs (e.g., G, G_SR, G_LR, S1_SR, ...)
        # In references mode: whatever self.group_names was set to by the existing logic.
        return list(self.group_names)


    def get_lr_files_for_readset(self, readset_id):
        """Return the list of long-read files for a given readset id (type must be LR)."""
        rs = self.readsets_by_id.get(readset_id)
        if not rs:
            raise ConfigError(f"Unknown readset id: {readset_id}")
        if rs['type'] != 'LR':
            raise ConfigError(f"Readset '{readset_id}' is not LR (type={rs['type']})")
        return list(rs['reads'].get('lr', []))


    def get_lr_files_for_group(self, group_id):
        """
        Return the concatenated list of long-read files for all LR member readsets
        contributing to the LR assembly of this group. For single-member groups,
        this is just that member's LR list.
        """
        if self.references_mode:
            raise ConfigError("get_lr_files_for_group called in references mode.")
        if self.assembly_types.get(group_id) != 'LR':
            raise ConfigError(f"Group '{group_id}' is not LR (type={self.assembly_types.get(group_id)})")

        member_readsets = self.assembly_members.get(group_id, [])
        files = []
        for rs_id in member_readsets:
            # Route through get_fastq (like get_sr_fastqs_for_group does for short reads) so assembly
            # uses the same reads as mapping: the filtlong-filtered reads when filtlong is enabled,
            # otherwise the raw long reads.
            files.extend(self.get_fastq(rs_id)['lr'])
        return files


    def sanity_check_lr_technology_and_presets(self):
        """Validate long-read technology tokens and ensure a preset is resolvable for every LR tool.

        Enforces the design contract for long reads:
          - If the samples-txt provides the 'lr_technology' column, every token must be one anvi'o
            knows about (the vocabulary lives in the LR technology preset file). Presets are then
            derived from that column automatically.
          - If the column is absent, the relevant presets MUST be set explicitly in the config
            (minimap2 preset for mapping; exactly one Flye read-type flag for assembly). Anvi'o
            never lets a long-read tool run on its own built-in default, so it fails here — before
            building a DAG — with an actionable message.
        """
        if not self.has_lr:
            return

        if self.has_lr_technology_column:
            # vocabulary check: every long-read readset's token must be one anvi'o recognizes
            valid = get_valid_lr_technologies()
            bad = [(rs_id, tech) for rs_id in self.get_lr_readset_ids()
                   if (tech := self.readsets_by_id.get(rs_id, {}).get('lr_technology')) and tech not in valid]
            if bad:
                details = '; '.join(f"'{t}' (readset '{r}')" for r, t in bad)
                raise ConfigError(
                    f"Your samples-txt file uses one or more 'lr_technology' values that anvi'o does not "
                    f"recognize: {details}. Valid values are: {', '.join(sorted(valid))}. If you are unsure "
                    f"which to use, 'ont' covers Oxford Nanopore libraries, 'pb-hifi' is for PacBio "
                    f"HiFi (CCS) reads, and 'pb-clr' is for older PacBio CLR chemistries (RS II / Sequel)."
                )
            # NOTE: the soft "untested tool version" heads-up is NOT done here. This method runs from
            # init(), which the Snakefile re-runs on every snakemake invocation (internal dry run, real
            # run, and every DAG rebuild), and the version probe shells out to '<tool> --version'. We
            # instead emit it once, only on a real run, from warn_untested_lr_tool_versions() (invoked
            # via the pre_execution_checks() hook in WorkflowSuperClass.go()).
            return

        # Column absent: presets must be set explicitly in the config (no silent tool defaults).
        missing = []
        if not self.get_param_value_from_config(['minimap2', 'preset']):
            missing.append("'minimap2: preset' (e.g. map-ont / map-pb / map-hifi) for long-read mapping")
        if not self.references_mode:
            if not any(self.get_param_value_from_config(['flye', f]) for f in FLYE_READ_TYPE_FLAGS):
                missing.append("exactly one Flye read-type flag (e.g. --nano-raw / --pacbio-hifi) "
                               "for long-read assembly")

        if missing:
            details = '\n  - '.join(missing)
            raise ConfigError(
                f"Your samples-txt file has long-read samples but no 'lr_technology' column, so anvi'o "
                f"cannot pick long-read presets automatically. In that case you must set them explicitly "
                f"in your workflow config — anvi'o refuses to fall back to each tool's built-in default. "
                f"The following are missing:\n  - {details}\n\nThe simplest alternative is to add an "
                f"'lr_technology' column to your samples-txt (with one of: "
                f"{', '.join(sorted(get_valid_lr_technologies()))}) and anvi'o will handle all of these "
                f"for you."
            )

    def pre_execution_checks(self):
        """Checks/notices that should run once, only on a real run (not dry runs / DAG rebuilds).

        Invoked from WorkflowSuperClass.go() after the dry-run early return, so it runs a single
        time in the driver process right before anvi'o kicks off the actual workflow.
        """
        self.warn_untested_lr_tool_versions()
        self.warn_if_config_presets_superseded()

    def warn_if_config_presets_superseded(self):
        """Soft heads-up (never fatal) when the 'lr_technology' column overrides config presets.

        When the samples-txt carries the 'lr_technology' column, anvi'o derives the minimap2
        preset and the Flye read-type flag from the technology token and IGNORES whatever is set
        under 'minimap2: preset' / the Flye read-type flags in the config. That override is silent,
        so a user who set those in the config could be surprised. Warn once (only on a real run,
        via pre_execution_checks) listing which config values will be superseded. Nothing is fatal.
        """
        if not (self.has_lr and self.has_lr_technology_column):
            return

        superseded = []
        if self.get_param_value_from_config(['minimap2', 'preset']):
            superseded.append("the 'minimap2: preset' value (long-read mapping)")
        if not self.references_mode:
            enabled_flye_flags = [f for f in FLYE_READ_TYPE_FLAGS
                                  if self.get_param_value_from_config(['flye', f])]
            if enabled_flye_flags:
                superseded.append(f"the Flye read-type flag(s) {', '.join(enabled_flye_flags)} "
                                  f"(long-read assembly)")

        if superseded:
            self.run.warning(
                f"Your samples-txt has an 'lr_technology' column, so anvi'o is choosing long-read "
                f"presets from each sample's technology and will IGNORE the following value(s) you set "
                f"in your config: {'; '.join(superseded)}. If that is what you want, you can ignore this "
                f"message. If you meant for the config value(s) to take effect, remove the "
                f"'lr_technology' column from your samples-txt (so the config drives the presets) — or, "
                f"if the two simply disagree, fix whichever one is wrong.",
                header="LR_TECHNOLOGY SUPERSEDES YOUR CONFIG PRESETS", lc="yellow",
            )

    def warn_untested_lr_tool_versions(self):
        """Soft heads-up (never fatal) if installed long-read tool versions are outside anvi'o's
        tested set. Only relevant when the 'lr_technology' column drives preset selection; the
        probe shells out to '<tool> --version', so it is deliberately kept off the init() path
        (which re-runs on every dry run / DAG rebuild) and out of any DAG-building code.

        A tool provided via conda is skipped: the probe only sees the $PATH binary, which is not
        the one the rule will run, so warning about it would be misleading (and for the
        anvi'o-shipped env it is the tested version by construction).
        """
        if not (self.has_lr and self.has_lr_technology_column):
            return

        if not self._tool_provided_by_conda('minimap2'):
            warn_if_tool_version_untested('minimap2', run=self.run)
        if not self.references_mode and self.get_param_value_from_config(['flye', 'run']):
            if not self._tool_provided_by_conda('flye'):
                warn_if_tool_version_untested('flye', run=self.run)

    def sanity_check_lr_group_read_types(self):
        """Fail at init (before the DAG is built) if a long-read co-assembly group is unresolvable.

        get_flye_flag_for_group() already raises the right ConfigError when a group mixes
        incompatible Flye read types (or has no resolvable read-type flag), but it is normally
        called from a Snakemake `params` lambda — so without this the error would only surface
        mid-DAG-build as an opaque InputFunctionException. We call it once per long-read assembly
        group here so the clean, actionable error fires up front. Only relevant when Flye will
        actually assemble long reads (assembly mode, LR present, flye enabled).
        """
        if self.references_mode or not self.has_lr:
            return
        if not self.get_param_value_from_config(['flye', 'run']):
            return

        for group_id, assembly_type in self.assembly_types.items():
            if assembly_type == 'LR':
                # raises a pre-flight ConfigError if this group's read type is unresolvable
                self.get_flye_flag_for_group(group_id)

    def get_flye_flag_for_group(self, group_id):
        """Return the single flye read-type flag (e.g. '--nano-raw') for a group's LR reads.

        Resolution order, mirroring the other long-read tools:
          1. If the group's readsets carry 'lr_technology' tokens (samples-txt column present),
             derive the flye flag from the LR technology preset file. All members of one
             assembly must map to the same flag (Flye assembles one read type per run), else
             ConfigError asking the user to split them into separate groups.
          2. Otherwise, fall back to exactly one of Flye's read-type flags enabled in the
             config (--pacbio-raw / --pacbio-corr / --pacbio-hifi / --nano-raw / --nano-corr /
             --nano-hq). Zero or more-than-one is a ConfigError.
        """
        member_readsets = self.assembly_members.get(group_id, [])
        techs = {rs.get('lr_technology') for rs_id in member_readsets
                 if (rs := self.readsets_by_id.get(rs_id)) and rs.get('lr_technology')}

        if techs:
            # lr_technology provided: derive the flag from the preset map (tokens already
            # validated during init()). All members of one assembly must agree on read type.
            flags = {get_lr_preset(t, 'flye') for t in techs}
            flags.discard(None)
            if len(flags) > 1:
                raise ConfigError(
                    f"Anvi'o is trying to assemble group '{group_id}' with Flye, but its "
                    f"samples use incompatible sequencing technologies: {', '.join(sorted(techs))}. "
                    f"Flye requires a single read type per assembly run. Please split these "
                    f"samples into separate groups in your samples.txt."
                )
            if flags:
                return flags.pop()

        # No lr_technology tokens for this group: fall back to the config read-type flag.
        enabled = [f for f in FLYE_READ_TYPE_FLAGS if self.get_param_value_from_config(['flye', f])]
        if len(enabled) == 0:
            raise ConfigError(
                f"Anvi'o needs a Flye read-type flag to assemble the long reads in group "
                f"'{group_id}', but none is available. Either add an 'lr_technology' column to your "
                f"samples-txt file (anvi'o will pick the right flag automatically), or enable exactly "
                f"one of Flye's read-type flags in your config: --pacbio-raw, --pacbio-corr, "
                f"--pacbio-hifi, --nano-raw, --nano-corr, or --nano-hq."
            )
        if len(enabled) > 1:
            raise ConfigError(
                f"Flye's read-type flags are mutually exclusive, but your config for group "
                f"'{group_id}' enables more than one: {', '.join(enabled)}. Please enable exactly one."
            )
        return enabled[0]


    def get_sr_fastqs_for_group(self, group_id: str, use_filtered: bool = False, zipped: bool | None = None):
        """
        Return {'r1': [...], 'r2': [...]} collecting all SR member readsets
        that contribute to the SR assembly of this group.

        - Fails in references mode (assemblies are off there).
        - Verifies this group is an SR assembly group.
        - Returns QC'd files if QC is enabled, otherwise raw input files.
        - `use_filtered=True` uses reference-filtered outputs if available.
        - `zipped=None` → auto-detect from your run_gzip_fastqs flag.
        """
        if self.references_mode:
            raise ConfigError("get_sr_fastqs_for_group called in references mode.")
        if self.assembly_types.get(group_id) != 'SR':
            raise ConfigError(f"Group '{group_id}' is not SR (type={self.assembly_types.get(group_id)})")

        r1, r2 = [], []
        member_readsets = self.assembly_members.get(group_id, [])
        for rs_id in member_readsets:
            # Use get_fastq which respects run_qc setting:
            # - pre_ref_removal=True means we want QC'd files (not reference-filtered)
            # - If QC is disabled, get_fastq falls back to raw input files
            d = self.get_fastq(rs_id, pre_ref_removal=not use_filtered)
            r1.extend(d['r1'])
            r2.extend(d['r2'])

        if not r1 or not r2:
            raise ConfigError(f"No SR reads found for group '{group_id}'.")

        return {'r1': r1, 'r2': r2}


    def get_sr_files_for_readset(self, readset_id):
        """Return dict {'r1': [...], 'r2': [...]} for a short-read readset id."""
        rs = self.readsets_by_id.get(readset_id)
        if not rs:
            raise ConfigError(f"Unknown readset id: {readset_id}")
        if rs['type'] != 'SR':
            raise ConfigError(f"Readset '{readset_id}' is not SR (type={rs['type']})")
        return {
            "r1": list(rs['reads'].get('r1', [])),
            "r2": list(rs['reads'].get('r2', [])),
        }


    def get_merge_optional_inputs(self):
        run_percent = self.get_param_value_from_config(['import_percent_of_reads_mapped', 'run']) == True
        d = {}
        if run_percent:
            d['percent_of_reads_mapped_imported_flag'] = ('layers-additional-data.txt', run_percent)
        if self.run_krakenuniq:
            d['kraken_flag'] = ('import_krakenuniq_taxonomy.done', self.run_krakenuniq)
        return d


    def gen_report_with_references_for_removal_info(self, filtered_id_files, output_file_name):
        ''' If mapping was done to reference for removal then we create a report with the results.'''
        report_dict = {}
        for filename in filtered_id_files:
            sample = os.path.basename(filename).split("-ids-to-remove.txt")[0]
            ids = set(open(filename).read().splitlines())
            report_dict[sample] = {}
            report_dict[sample]['number_of_filtered_reads'] = len(ids)
        u.store_dict_as_TAB_delimited_file(report_dict, output_file_name, headers=["sample", 'number_of_filtered_reads'])


    def get_fasta(self, wildcards):
        if wildcards.group in self.references_for_removal:
            # if it's a reference for removal then we just want to use the
            # raw fasta file, and there is no need to reformat or assemble
            contigs = self.get_input_fasta_path(wildcards, remove_gz_suffix=False)
        elif self.get_param_value_from_config(['anvi_script_reformat_fasta','run']):
            contigs = self.dirs_dict["FASTA_DIR"] + "/{group}/{group}-contigs.fa".format(group=wildcards.group)
        else:
            contigs = self.get_input_fasta_path(wildcards)
        return contigs


    def get_input_fasta_path(self, wildcards, remove_gz_suffix=True):
        '''Returns the input FASTA path for a given group. In references mode or
        when removing references, delegates to the base class. In assembly mode,
        returns the assembler output path.'''
        # References-mode / reference-removal path (uses fasta_information)
        if self.references_mode or wildcards.group in self.references_for_removal:
            return super(MetagenomicsWorkflow, self).get_input_fasta_path(
                wildcards, remove_gz_suffix=False)

        # Assembly-mode : assembler's canonical output location
        return os.path.join(self.dirs_dict["FASTA_DIR"], wildcards.group, "final.contigs.fa")


    def _resolve_sr_path(self, readset, pre_ref_removal=False):
        """Return SR FASTQ paths with optional reference-removal logic.

        When reference removal is enabled and pre_ref_removal=False, returns
        the reference-filtered outputs. Otherwise delegates to QCModule's
        implementation which returns QC'd or raw SR files.
        """
        post_ref_removal = not pre_ref_removal and bool(self.remove_short_reads_based_on_references)

        if post_ref_removal:
            zipped = self.get_param_value_from_config(['gzip_fastqs', 'run']) == True
            ext = ".fastq.gz" if zipped else ".fastq"
            r1 = os.path.join(self.dirs_dict["QC_DIR"], f"{readset}-FILTERED_R1{ext}")
            r2 = os.path.join(self.dirs_dict["QC_DIR"], f"{readset}-FILTERED_R2{ext}")
            return {'r1': [r1], 'r2': [r2]}

        return super()._resolve_sr_path(readset, pre_ref_removal=pre_ref_removal)


    def get_readsets_for_mapping_to_group(self, group_id: str):
        """
        Return the list of readset IDs that should be mapped/profiled for a given assembly/group.

        Rules:
          - If 'all_against_all' is true: everyone maps to everyone → all readsets.
          - Else:
              * Assembly mode with groups: only readsets whose unsuffixed 'group' equals the base group.
              * References mode with groups: only readsets whose 'group' equals the reference id.
              * References mode without groups never reaches here (we auto-set all_against_all=True).
        """
        if self.get_param_value_from_config('all_against_all'):
            return [rs['id'] for rs in self.readsets]

        if self.references_mode:
            base = group_id
        else:
            # Map expanded assembly IDs (e.g. <group>_SR / <group>_LR) back to their base group
            base = getattr(self, 'assembly_base_groups', {}).get(
                group_id,
                group_id[:-3] if group_id.endswith(("_SR", "_LR")) else group_id,
            )

        return [rs['id'] for rs in self.readsets if rs.get('group') == base]


    def get_target_files_for_anvi_cluster_contigs(self):
        import anvio.workflows as w
        w.D(self.get_param_value_from_config(['anvi_cluster_contigs', 'run']))
        if self.get_param_value_from_config(['anvi_cluster_contigs', 'run']) != True:
            # the user doesn't want to run this
            return
        w.D('hi2')
        requested_drivers = self.get_param_value_from_config(['anvi_cluster_contigs', '--driver'])
        if not requested_drivers:
            raise ConfigError('You must specify a driver for anvi_cluster_contigs. '
                              'You specified \'"run": true\' for anvi_cluster_contigs, \
                               but provided no driver.')

        if type(requested_drivers) != list:
            requested_drivers = [requested_drivers]

        incompatible_drivers = [d for d in requested_drivers if d not in list(driver_modules['binning'].keys())]
        if incompatible_drivers:
            raise ConfigError('The following drivers were listed in the config file for rule anvi_cluster_contigs '
                              'but they are not familiar to anvi\'o: %s' % ', '.join(incompatible_drivers))

        # TODO: we should make sure drivers are installed. Maybe Ozcan or Meren are willing to do this?

        for d in driver_modules['binning'].keys():
            # let's make sure no parameters were set for a driver that was not listed
            additional_parameters = self.get_param_value_from_config(['anvi_cluster_contigs', self.get_param_name_for_binning_driver(d)])
            if additional_parameters:
                if d not in requested_drivers:
                    raise ConfigError('You set the following parameters: "%s" for %s, but you did not '
                                     'specify it as one of the drivers that should be used by anvi_cluster_contigs. '
                                     'In order to reduce room for mistakes, we don\'t allow this.' % (additional_parameters, d))

        collection_name = self.get_param_value_from_config(['anvi_cluster_contigs', '--collection-name'])
        if '{driver}' not in collection_name:
            if len(requested_drivers) > 1:
                raise ConfigError('When using multiple binning algorithms, the --collection-name '
                                  'for rule anvi_cluster_contigs must contain '
                                  'the key word "{driver}" (including those curly brackets). '
                                  'It appears you changed the --collection-name, which by '
                                  'default is simply "{driver}" to: "%s". That\'s fine, \
                                   but only as long as you have "{driver}" appear somewhere in \
                                   the name, because otherwise the collections made by different \
                                   binning algorithms would try to override each other, since they \
                                   would all end up having the same name' % collection_name)

            # if the key word '{driver}' is not in the collection name then it is a static collection name
            example_collection_name = collection_name
        else:
            # if the key word '{driver}' IS in the collection name, then let's take one
            # driver as example when we check if the collection name is valid.
            example_collection_name = collection_name.format(driver=requested_drivers[0])
        try:
            u.check_collection_name(example_collection_name)
        except ConfigError as e:
            raise ConfigError('%s is not an acceptable collection name for anvi_cluster_contigs. '
                  'We tried it for one of the drivers you requested and this is the '
                  'error we got: %s' % (collection_name, e))

        groups_of_size_one = []
        target_files = []
        for d in requested_drivers:
            for g in self.group_names:
                if self.group_sizes[g] > 1:
                    # add flag files of binning to the target files
                    # only if the group is larger than 1 (because otherwise, there is no merged profile)
                    target_files.append(self.get_flag_file_for_binning_driver(g, d))
                else:
                    groups_of_size_one.append(g)
        if groups_of_size_one:
            run.warning('You requested to run anvi_cluster_contigs, but it will not run for '
                        '%s, since there is only one sample in this group, and hence there '
                        'will be no merged profile, which is required for anvi-cluster-contigs.' % ', '.join(groups_of_size_one))

        return target_files


    def get_flag_file_for_binning_driver(self, group, driver):
        return os.path.join(self.dirs_dict['MERGE_DIR'], group + '-' + driver + '.done')


    def get_param_name_for_binning_driver(self, driver):
        return '--additional-params' + '-' + driver


    def ensure_tool_in_path_or_conda(self, tool: str, executable: str):
        """If tool is enabled and no conda is set, ensure one of executable is on PATH."""
        if not self.get_param_value_from_config([tool, 'run']):
            return  # tool not requested

        # do we have a conda env/yaml? (explicit yaml, existing env name, or the anvi'o-shipped yaml)
        if self._tool_provided_by_conda(tool):
            return  # conda env/yaml will provide the executable

        if not shutil.which(executable):
            raise ConfigError(
                f"You enabled '{tool}', but '{executable}' was not found in your $PATH. "
                f"You can either install it, or set a conda environment via "
                f"'conda_yaml', 'conda_env', or 'use_anvio_conda_yaml' in your config file."
            )
