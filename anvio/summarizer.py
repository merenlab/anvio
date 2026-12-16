"""Summarizes information for a collection.

It also gives access to bin data that may be useful. For instance, did you know
could totally do this to access to gene coverage and detection dicts for a given
bin in a given collection:

import anvio.summarizer as summarizer

    >>> class Args: None
    >>> args = Args()
    >>> args.profile_db = 'SAMPLES-MERGED/PROFILE.db'
    >>> args.contigs_db = 'CONTIGS.db'
    >>> args.collection_name = "CONCOCT"

    >>> summary = summarizer.ProfileSummarizer(args)
    >>> summary.init()
    >>> _bin = summarizer.Bin(summary, 'Bin_1')

    # now you have these:
    >>> _bin.gene_coverages
    >>> _bin.gene_detection

"""

import os
import sys
import gzip
import html
import numpy
import mistune
import argparse
import textwrap
import pandas as pd

from collections import Counter

import anvio
import anvio.utils as utils
import anvio.bamops as bamops
import anvio.hmmops as hmmops
import anvio.sequence as seqlib
import anvio.terminal as terminal
import anvio.constants as constants
import anvio.filesnpaths as filesnpaths
import anvio.ccollections as ccollections
import anvio.completeness as completeness
import anvio.taxonomyops.scg as scgtaxonomyops

from anvio.errors import ConfigError
from anvio.hmmops import SequencesForHMMHits
from anvio.summaryhtml import SummaryHTMLOutput, humanize_n, pretty
from anvio.tables.miscdata import TableForLayerAdditionalData, TableForLayerOrders, MiscDataTableFactory
from anvio.dbops import DatabasesMetaclass, ContigsDatabase, ContigsSuperclass, PanSuperclass, PanGraphSuperclass


__copyright__ = "Copyleft 2015-2024, The Anvi'o Project (http://anvio.org/)"
__credits__ = []
__license__ = "GPL 3.0"
__version__ = anvio.__version__
__maintainer__ = "A. Murat Eren"
__email__ = "a.murat.eren@gmail.com"
__status__ = "Development"


pp = terminal.pretty_print
run = terminal.Run()
progress = terminal.Progress()
progress_quiet = terminal.Progress(verbose=False)
P = lambda x, y: float(x) * 100 / float(y)


class ArgsTemplateForSummarizerClass:
    """Just a dummy args template for ad hoc use of summary classes.

    You can use it like this:

        >>> args = summarizer.ArgsTemplateForSummarizerClass()
        >>> args.profile_db = profile_db_path
        >>> args.contigs_db = contigs_db_path
        >>> args.collection_name = collection_name
        >>> args.output_dir = output_dir

        >>> summarizer.ProfileSummarizer(args)
    """

    def __init__(self):
        self.profile_db = None
        self.pan_db = None
        self.contigs_db = None
        self.collection_name = None
        self.list_collections = None
        self.list_bins = None
        self.debug = None
        self.quick_summary = False
        self.light_summary = False
        self.init_gene_coverages = False
        self.calculate_Q2Q3_carefully = False
        self.report_discov = False
        self.window_length = None
        self.window_length_as_percentage = None
        self.min_window_length = None
        self.max_window_length = None
        self.alpha = 0.5
        self.discov_formula = 'linear'
        self.skip_check_collection_name = False
        self.skip_init_functions = False
        self.cog_data_dir = None
        self.output_dir = filesnpaths.get_temp_directory_path()
        self.report_aa_seqs_for_gene_calls = False
        self.reformat_contig_names = False
        self.init_pan_mode = False


class SummarizerSuperClass(object):
    def __init__(self, args, r=run, p=progress):
        self.summary = {}
        self.collection_name = None

        self.collections = ccollections.Collections()

        if self.summary_type == 'pan':
            self.collections.populate_collections_dict(self.pan_db_path)
        elif self.summary_type == 'pan-graph':
            self.collections.populate_collections_dict(self.pan_graph_db_path)
        else:
            self.collections.populate_collections_dict(self.profile_db_path)
            self.collections.populate_collections_dict(self.contigs_db_path) if self.contigs_db_path else None

        A = lambda x: args.__dict__[x] if x in args.__dict__ else None

        if A('list_collections'):
            self.collections.list_collections()
            sys.exit()

        self.collection_name = A('collection_name')

        if A('list_bins'):
            if not self.collection_name:
                raise ConfigError("It may come across as a surprise, but you really can't list bins in a collection "
                                  "without providing a collection name. Bioinformatics. Never understands what you "
                                  "need and all :/")
            self.collections.list_bins_in_collection(collection_name=self.collection_name)
            sys.exit()

        self.skip_check_collection_name = A('skip_check_collection_name')
        self.skip_init_functions = A('skip_init_functions')
        self.init_gene_coverages = A('init_gene_coverages')
        self.calculate_Q2Q3_carefully = A('calculate_Q2Q3_carefully')
        self.report_discov = A('report_discov')
        self.discov_window_length = A('window_length')
        self.discov_window_percentage = A('window_length_as_percentage')
        self.discov_min_window_length = A('min_window_length')
        self.discov_max_window_length = A('max_window_length')
        self.discov_alpha = A('alpha')
        self.discov_formula = A('discov_formula')
        self.discov_min_reads = A('discov_min_reads') if A('discov_min_reads') is not None else constants.discov_default_min_reads
        self.discov_threshold = A('discov_threshold') if A('discov_threshold') is not None else constants.discov_default_presence_threshold
        self.output_directory = A('output_dir')
        self.quick = A('quick_summary')
        self.light_summary = A('light_summary')
        self.debug = A('debug')
        self.cog_data_dir = A('cog_data_dir')
        self.report_aa_seqs_for_gene_calls = A('report_aa_seqs_for_gene_calls')
        self.report_DNA_sequences = A('report_DNA_sequences')
        self.delete_output_directory_if_exists = False if A('delete_output_directory_if_exists') == None else A('delete_output_directory_if_exists')
        self.just_do_it = A('just_do_it')
        self.reformat_contig_names = A('reformat_contig_names')

        if not self.lazy_init:
            self.sanity_check()

        if self.lazy_init:
            self.output_directory = self.output_directory or "SUMMARY"
        elif self.output_directory:
            self.output_directory = filesnpaths.check_output_directory(self.output_directory, ok_if_exists=self.delete_output_directory_if_exists or self.just_do_it)
            filesnpaths.gen_output_directory(self.output_directory, delete_if_exists=self.delete_output_directory_if_exists or self.just_do_it)
        else:
            self.output_directory = "SUMMARY"


    def report_misc_data_files(self, target_table='layers'):
        if target_table == 'layer_orders':
            raise ConfigError("Report misc data files do not know how to work with layer orders yet :/")

        run_obj = terminal.Run(verbose=False)

        if self.summary_type == 'pan':
            db_path = self.pan_db_path
        elif self.summary_type == 'pan-graph':
            db_path = self.pan_graph_db_path
        else:
            db_path = self.profile_db_path
        additional_data = MiscDataTableFactory(argparse.Namespace(pan_or_profile_db=db_path, target_data_table=target_table), r=run_obj)

        data_groups, data_dict = additional_data.get_all()
        for data_group in data_groups:
            output_file_obj = self.get_output_file_handle(sub_directory='misc_data_%s' % target_table, prefix='%s.txt' % data_group)
            output_file_path = output_file_obj.name
            output_file_obj.close()
            MiscDataTableFactory(argparse.Namespace(pan_or_profile_db=db_path, target_data_table=target_table, target_data_group=data_group), r=run_obj).export(output_file_path=output_file_path)

        if 'misc_data' not in self.summary:
            self.summary['misc_data'] = {}

        data_groups_reported = list(data_groups.keys())
        self.summary['misc_data'][target_table] = data_groups
        self.run.info('Misc data reported for %s' % target_table, ', '.join(data_groups_reported) if data_groups else 'None', nl_before=1)


    def sanity_check(self):
        if not self.skip_check_collection_name:
            if not self.collection_name:
                raise ConfigError("You must specify a collection id :/")

            if self.collection_name not in self.collections.collections_dict:
                raise ConfigError("%s is not a valid collection ID. See a list of available ones with '--list-collections' flag" % self.collection_name)

        if self.report_discov:
            utils.validate_discov_params(self.discov_window_length, self.discov_window_percentage,
                                         self.discov_min_window_length, self.discov_max_window_length, self.discov_alpha,
                                         self.discov_formula, self.discov_min_reads, require_window_param=False,
                                         presence_threshold=self.discov_threshold)


    def get_output_file_handle(self, sub_directory=None, prefix='output.txt', overwrite=False, within=None, compress_output=False, add_project_name=False):
        if sub_directory:
            output_directory = os.path.join(self.output_directory, sub_directory)
        else:
            output_directory = self.output_directory

        if not os.path.exists(output_directory):
            filesnpaths.gen_output_directory(output_directory)

        key = prefix.split('.')[0].replace('-', '_')

        if add_project_name:
            prefix = '%s_%s' % (self.p_meta['project_name'].replace(' ', '_'), prefix)

        if within:
            file_path = os.path.join(output_directory, '%s_%s' % (within, prefix))
        else:
            file_path = os.path.join(output_directory, '%s' % (prefix))

        if compress_output:
            file_path += '.gz'

        if os.path.exists(file_path) and not overwrite:
            raise ConfigError('get_output_file_handle: well, this file already exists: "%s"' % file_path)

        if within:
            if within not in self.summary['files']:
                self.summary['files'][within] = {}
            self.summary['files'][within][key] = file_path[len(self.output_directory):].strip('/')
        else:
            self.summary['files'][key] = file_path[len(self.output_directory):].strip('/')

        if compress_output:
            return gzip.open(file_path, 'wb')
        else:
            return open(file_path, 'w')


class PanSummarizer(PanSuperclass, SummarizerSuperClass):
    """Creates a dictionary of summary for anvi'o pan profiles"""
    def __init__(self, args=None, lazy_init=False, r=run, p=progress):
        self.summary_type = 'pan'
        self.debug = False
        self.quick = False
        self.pan_db_path = None
        self.lazy_init = lazy_init
        self.output_directory = None
        self.genomes_storage_path = None

        self.run = r
        self.progress = p

        PanSuperclass.__init__(self, args, self.run, self.progress)
        if not self.genomes_storage_is_available:
            raise ConfigError("No genomes storage no summary. Yes. Very simple stuff.")

        if not self.lazy_init and not args.__dict__.get('output_dir'):
            project_name = self.p_meta.get('project_name') or 'PROJECT'
            args.output_dir = f'{project_name}-PAN-SUMMARY'

        SummarizerSuperClass.__init__(self, args, self.run, self.progress)

        # init gene clusters and functions from Pan super.
        self.init_gene_clusters()

        # init items additional data.
        self.init_items_additional_data()

        if not self.skip_init_functions:
            self.init_gene_clusters_functions()

        self.collection_dict, self.bins_info_dict, self.bin_ids = None, None, None
        if self.collection_name:
            self.collection_dict, self.bins_info_dict = self.init_collection_profile(self.collection_name)
            self.bin_ids = sorted(self.collection_dict.keys())
        else:
            self.gene_clusters_in_pan_db_but_not_binned = list(self.gene_clusters.keys())

        # see if COG functions or categories are available
        self.cog_functions_are_called = 'COG_FUNCTION' in self.gene_clusters_function_sources
        self.cog_categories_are_called = 'COG_CATEGORY' in self.gene_clusters_function_sources

        self.STRUCTURE_MODE = False if not hasattr(self.args, 'init_pan_mode') or self.args.init_pan_mode != constants.pangenome_modes_available[1] else True

        self.summary = {}
        self.summary['basics_pretty'] = {}


    def add_structure_data_tables(self):
        """Add additional data tables from the pan database and return the data."""
        from anvio.dbops import PanDatabase
        pan_db = PanDatabase(self.pan_db_path)

        gc_tracker_data = pan_db.db.get_table_as_dict('gc_tracker')

        gc_tracker = []
        for entry in gc_tracker_data.values():
            gene_caller_id = entry['gene_caller_id']
            gene_cluster_id = entry['gene_cluster_id']
            genome_name = entry['genome_name']
            alignment_summary = entry['alignment_summary']

            gc_tracker.append((gene_caller_id, gene_cluster_id, genome_name, alignment_summary))

        return gc_tracker

    def sanity_check(self):
        """Collection is optional for pan summaries; validate only when supplied."""
        if self.collection_name and self.collection_name not in self.collections.collections_dict:
            raise ConfigError("%s is not a valid collection ID. See a list of available ones with '--list-collections' flag" % self.collection_name)


    def get_occurrence_of_functions_in_pangenome(self, gene_clusters_functions_summary_dict):
        """
            For each function we will create a fake merged gc, with an occurrence vector
            which is the "or" product of all gcs that match this function.

            We also keep track of all the GCs annotated with the function.
        """
        occurrence_of_functions_in_pangenome_dict = {}

        self.progress.new('Computing presence absence for functions in genomes')
        self.progress.update('Creating a dictionary')

        for gene_cluster_id in gene_clusters_functions_summary_dict:
            gene_cluster_function = gene_clusters_functions_summary_dict[gene_cluster_id]['gene_cluster_function']
            gene_cluster_function_accession = gene_clusters_functions_summary_dict[gene_cluster_id]['gene_cluster_function_accession']
            if gene_cluster_function:
                if gene_cluster_function not in occurrence_of_functions_in_pangenome_dict:
                    occurrence_of_functions_in_pangenome_dict[gene_cluster_function] = {}
                    occurrence_of_functions_in_pangenome_dict[gene_cluster_function]['gene_clusters_ids'] = []
                    occurrence_of_functions_in_pangenome_dict[gene_cluster_function]['occurrence'] = None
                    occurrence_of_functions_in_pangenome_dict[gene_cluster_function]['accession'] = gene_cluster_function_accession
                occurrence_of_functions_in_pangenome_dict[gene_cluster_function]['gene_clusters_ids'].append(gene_cluster_id)

        from anvio.dbops import PanDatabase
        pan_db = PanDatabase(self.pan_db_path)

        view_data, _ = pan_db.db.get_view_data('gene_cluster_frequencies')
        gene_cluster_frequencies_dataframe = pd.DataFrame.from_dict(view_data, orient='index')

        self.progress.update('Merging presence/absence of gene clusters with the same function')

        D = {}
        for gene_cluster_function in occurrence_of_functions_in_pangenome_dict:
            v = None
            for gene_cluster_id in occurrence_of_functions_in_pangenome_dict[gene_cluster_function]['gene_clusters_ids']:
                if v is None:
                    v = gene_cluster_frequencies_dataframe.loc[gene_cluster_id].astype(int)
                else:
                    v = v.add(gene_cluster_frequencies_dataframe.loc[gene_cluster_id])
            D[gene_cluster_function] = {}
            for genome in v.index:
                D[gene_cluster_function][genome] = v[genome]

        self.progress.end()

        return pd.DataFrame.from_dict(D), occurrence_of_functions_in_pangenome_dict


    def functional_enrichment_stats(self):
        '''
            Compute functional enrichment.

            To learn more refer to the documentation:
                anvi-compute-functional-enrichment-in-pan -h
                anvi-compute-functional-enrichment-across-genomes -h
                anvi-compute-metabolic-enrichment -h
        '''
        A = lambda x: self.args.__dict__[x] if x in self.args.__dict__ else None
        output_file_path = A('output_file')
        qlambda = A('qlambda')

        tmp_functional_occurrence_file = filesnpaths.get_temp_file_path()

        enrichment_file_path = output_file_path
        if not enrichment_file_path:
            # if no output was requested it means a programmer is calling this function
            # in that case, we will use a tmp file for the enrichment output
            enrichment_file_path = filesnpaths.get_temp_file_path()

        # set the tmp output_file for the functional occurrence.
        # this is a little hacky, but allows for the functional occurrence to be used without
        # the functional enrichment (if we will want that at some point)
        self.args.output_file = tmp_functional_occurrence_file

        # Call functional occurrence. Output is saved to the tmp file
        self.functional_occurrence_stats()

        # run enrichment script. this uses the output saved from the previous step.
        enrichment_stats = utils.run_functional_enrichment_stats(tmp_functional_occurrence_file, output_file_path,
                                                                qlambda=qlambda, run=self.run, progress=self.progress)

        return enrichment_stats


    def functional_occurrence_stats(self):
        """
            Compute the functional occurrence stats for a pangenome

            returns the functional_occurrence_summary_dict, which has the form:
                value = functional_occurrence_summary_dict[category_name][function_name][value_name]

            If self.args.output_file_path exists then an output file is created.

            To learn more about how this works refer to the documentation:
                anvi-get-functional-occurrence-summary-per-pan-group -h
        """

        A = lambda x: self.args.__dict__[x] if x in self.args.__dict__ else None
        output_file_path = A('output_file')
        category_variable = A('category_variable')
        functional_annotation_source = A('annotation_source')
        list_functional_annotation_sources = A('list_annotation_sources')
        functional_occurrence_table_output = A('functional_occurrence_table_output')
        include_ungrouped = A('include_ungrouped')

        if output_file_path:
            filesnpaths.is_output_file_writable(output_file_path)

        if functional_occurrence_table_output:
            filesnpaths.is_output_file_writable(functional_occurrence_table_output)

        if not self.functions_initialized:
            raise ConfigError("For some reason funtions are not initialized for this pan class instance. We "
                              "can't summarize functional occurrence stats without that :/")

        if not len(self.gene_clusters_functions_dict):
            raise ConfigError("The gene clusters functions dict seems to be empty. We assume this error makes "
                              "zero sense to you, and it probably will not help you to know that it also makes "
                              "zero sense to anvi'o too :/ Maybe you forgot to provide a genomes storage?")

        if list_functional_annotation_sources:
            self.run.info('Available functional annotation sources', ', '.join(self.gene_clusters_function_sources))
            sys.exit()

        if not category_variable:
            raise ConfigError("For this to work, you must provide a category variable .. and it better be in "
                              "the misc additional layer data table, too. If you don't have any idea what is "
                              "available, try `anvi-show-misc-data`.")

        if not functional_annotation_source:
            raise ConfigError("You haven't provided a functional annotation source to make sense of functional "
                              "occurrence stats as defined by the categorical variable %s. These are the functions "
                              "that are available, so pick one: %s." % (category_variable, ', '.join(self.gene_clusters_function_sources)))

        if functional_annotation_source not in self.gene_clusters_function_sources:
            raise ConfigError("Your favorite functional annotation source '%s' does not seem to be among one of the sources "
                              "that are available to you. Here are the ones you should choose from: %s." % (functional_annotation_source, ', '.join(self.gene_clusters_function_sources)))

        keys, categories_dict = TableForLayerAdditionalData(argparse.Namespace(pan_db=self.pan_db_path)).get(additional_data_keys_requested=[category_variable])

        values_that_are_not_none = [s for s in categories_dict.values() if s[category_variable] is not None]
        if not values_that_are_not_none:
            raise ConfigError("The variable '%s' contains only values of type None,\
                               this is probably a mistake, surely you didn't mean to provide an empty category.\
                               Do you think this is a mistake on our part? Let us know." %
                                                                    category_variable)

        type_category_variable = type(values_that_are_not_none[0][category_variable])
        if type_category_variable != str:
            raise ConfigError("The variable '%s' does not seem to resemble anything that could be a category. "
                              "Anvi'o expects these variables to be of type string, yet yours is type %s :/ "
                              "Do you think this is a mistake on our part? Let us know." %
                                                                    (category_variable, type_category_variable))

        gene_clusters_functions_summary_dict = self.get_gene_clusters_functions_summary_dict(functional_annotation_source)

        self.run.info('Category', category_variable)
        self.run.info('Functional annotation source', functional_annotation_source)
        self.run.info('Include ungrouped', include_ungrouped)

        occurrence_frequency_of_functions_in_pangenome_dataframe, occurrence_of_functions_in_pangenome_dict = self.get_occurrence_of_functions_in_pangenome(gene_clusters_functions_summary_dict)

        if functional_occurrence_table_output:
            occurrence_frequency_of_functions_in_pangenome_dataframe.astype(int).transpose().to_csv(functional_occurrence_table_output, sep='\t')
            self.run.info('Occurrence frequency of functions:', functional_occurrence_table_output)

        # Get the presence/absence info for functions, which we will use for the comparisson between groups
        occurrence_of_functions_in_pangenome_dataframe = occurrence_frequency_of_functions_in_pangenome_dataframe.astype(bool).astype(int)

        self.progress.new('Functional occurrence analysis')
        self.progress.update('Creating a dictionary')

        # get a list of unique function names
        functions_names = set(occurrence_of_functions_in_pangenome_dataframe.columns)

        # add a category column to the dataframe
        occurrence_of_functions_in_pangenome_dataframe['category'] = occurrence_of_functions_in_pangenome_dataframe.index.map(lambda x: str(categories_dict[x][category_variable]))

        # the sum of occurrences of each function in each category
        functions_in_categories = occurrence_of_functions_in_pangenome_dataframe.groupby('category').sum()

        # unique names of categories
        categories = set([str(categories_dict[g][category_variable]) for g in categories_dict.keys() if
                            (categories_dict[g][category_variable] is not None or include_ungrouped)])

        categories_to_genomes_dict = {}
        for c in categories:
            categories_to_genomes_dict[c] = set([genome for genome in categories_dict.keys() if str(categories_dict[genome][category_variable]) == c])

        functional_occurrence_summary_dict = {}
        function_occurrence_table = {}

        # populate the number of genomes per category once
        categories_few_genomes = []
        for c in categories:
            function_occurrence_table[c] = {}
            function_occurrence_table[c]['N'] = len(categories_to_genomes_dict[c])
            if function_occurrence_table[c]['N'] < 8:
                categories_few_genomes.append(c)

        # warn user if they have a low number of genomes per group
        if categories_few_genomes:
            self.progress.reset()
            categories_string = ", ".join(categories_few_genomes)
            self.run.warning("Some of your groups have very few genomes in them, so if you are running functional enrichment, the statistical test may not be very reliable. "
                             "The minimal number of genomes in a group for the test to be reliable depends on a number of factors, "
                             "but we recommend proceeding with great caution because the following groups have fewer than 8 genomes: "
                             f"{categories_string}.")

        self.progress.update("Generating the input table for functional enrichment analysis")
        for f in functions_names:
            for c in categories:
                function_occurrence_table[c]['p'] = functions_in_categories.loc[c, f] / function_occurrence_table[c]['N']
            function_occurrence_table_df = pd.DataFrame.from_dict(function_occurrence_table, orient='index')

            functional_occurrence_summary_dict[f] = {}
            functional_occurrence_summary_dict[f]["gene_clusters_ids"] = occurrence_of_functions_in_pangenome_dict[f]["gene_clusters_ids"]
            functional_occurrence_summary_dict[f]["accession"] = occurrence_of_functions_in_pangenome_dict[f]["accession"]
            for c in categories:
                functional_occurrence_summary_dict[f]['p_' + c] = function_occurrence_table[c]['p']
            for c in categories:
                functional_occurrence_summary_dict[f]['N_' + c] = function_occurrence_table[c]['N']
            enriched_groups_vector = utils.get_enriched_groups(function_occurrence_table_df['p'].values,
                                                               function_occurrence_table_df['N'].values)
            c_dict = dict(zip(function_occurrence_table_df['p'].index, range(len(function_occurrence_table_df['p'].index))))
            associated_groups = [c for c in categories if enriched_groups_vector[c_dict[c]]]
            functional_occurrence_summary_dict[f]['associated_groups'] = associated_groups

        if output_file_path:
            self.progress.update('Generating the output file')
            functional_occurrence_summary_data_frame = self.get_functional_occurrence_summary_dict_as_dataframe(functional_occurrence_summary_dict, functional_annotation_source)

            # Sort the columns the way we want them
            columns = [functional_annotation_source, 'accession', 'gene_clusters_ids', 'associated_groups']
            columns.extend([s + c for s in ['p_', 'N_'] for c in categories])
            functional_occurrence_summary_data_frame.to_csv(output_file_path, sep='\t', index=False, float_format='%.4f', columns=columns)

        self.progress.end()

        if output_file_path:
            self.run.info('Functional occurrence summary', output_file_path)

        return functional_occurrence_summary_dict


    def get_functional_occurrence_summary_dict_as_dataframe(self, functional_occurrence_summary_dict, functional_annotation_source):
        # convert dictionary to pandas
        # we want to deal with sequences (see below) and so this is easier than using pandas from_dict
        # we first convert it to a dict of dicts and then convert to pandas
        # because this is faster than alternatives
        i = 0
        D = {}
        for f in functional_occurrence_summary_dict:
            D[i] = {}
            D[i][functional_annotation_source] = f
            for key, value in functional_occurrence_summary_dict[f].items():
                if type(value)==str:
                    D[i][key] = value
                else:
                    try:
                        # if there is a sequence of values
                        # merge them with commas for nicer printing
                            D[i][key] = ', '.join(iter(value))
                    except:
                        # if it is not a sequnce, it is a single value
                        D[i][key] = value
            i += 1
        functional_occurrence_summary_data_frame = pd.DataFrame.from_dict(D, orient='index')

        return functional_occurrence_summary_data_frame


    def process(self):
        # let bin names known to all
        bin_ids = list(self.collection_profile.keys())

        genome_names = ', '.join(list(self.gene_clusters.values())[0].keys())

        # set up the initial summary dictionary
        self.summary['meta'] = {
                'quick': self.quick,
                'cog_functions_are_called': self.cog_functions_are_called,
                'cog_categories_are_called': self.cog_categories_are_called,
                'output_directory': self.output_directory,
                'summary_type': self.summary_type,
                'collection': bin_ids,
                'num_bins': len(bin_ids),
                'collection_name': self.collection_name,
                'total_num_genes_in_collection': 0,
                'anvio_version': __version__,
                'pan': self.p_meta,
                'genomes': {'num_genomes': self.genomes_storage.num_genomes,
                            'functions_available': True if len(self.gene_clusters_function_sources) else False,
                            'function_sources': self.gene_clusters_function_sources},
                'percent_of_genes_collection': 0.0,
                'genome_names': genome_names
        }

        # I am not sure whether this is the best place to do this,
        self.summary['basics_pretty'] = {
                'pan': [('Created on', self.p_meta['creation_date']),
                        ('Version', anvio.__pan__version__),
                        ('Number of genes', pretty(int(self.p_meta['num_genes_in_gene_clusters']))),
                        ('Number of gene clusters', pretty(int(self.p_meta['num_gene_clusters']))),
                        ('Partial genes excluded', 'Yes' if self.p_meta['exclude_partial_gene_calls'] else 'No'),
                        ('Minbit parameter', self.p_meta['minbit']),
                        ('Gene cluster min occurrence parameter', pretty(int(self.p_meta['gene_cluster_min_occurrence']))),
                        ('MCL inflation parameter', self.p_meta['mcl_inflation']),
                        ('NCBI blastp or DIAMOND?', 'NCBI blastp' if self.p_meta['use_ncbi_blast'] else ('DIAMOND')),
                        ('Additional parameters for sequence search', self.p_meta['additional_params_for_seq_search']),
                        ('Number of genomes used', pretty(int(self.p_meta['num_genomes']))),
                        ('Items aditional data keys', '--' if not self.items_additional_data_keys else ', '.join(self.items_additional_data_keys))],

                'genomes': [('Created on', 'Storage DB knows nothing :('),
                            ('Version', anvio.__genomes_storage_version__),
                            ('Number of genomes described', pretty(self.genomes_storage.num_genomes)),
                            ('Functional annotation', 'Available' if len(self.gene_clusters_function_sources) else 'Not available :/'),
                            ('Functional annotation sources', '--' if not len(self.gene_clusters_function_sources) else ', '.join(self.gene_clusters_function_sources))],
        }

        self.summary['files'] = {}
        self.summary['collection_profile'] = self.collection_profile # reminder; collection_profile comes from the superclass!

        self.generate_gene_clusters_file(self.collection_dict or {})

        self.report_misc_data_files(target_table='layers')
        self.report_misc_data_files(target_table='items')

        if self.debug:
            import json
            print(json.dumps(self.summary, sort_keys=True, indent=4))

        self.index_html = SummaryHTMLOutput(self.summary, r=self.run, p=self.progress).generate(quick=self.quick)


    def generate_gene_clusters_file(self, collection_dict, compress_output=True):
        """Generates the gene summary file"""

        # Add data tables if STRUCTURE_MODE is True
        if self.STRUCTURE_MODE:
            gc_tracker_data = self.add_structure_data_tables()

        # generate a dict of gene cluster ~ bin id relationships
        gene_cluster_name_to_bin_name= dict(list(zip(self.gene_clusters_in_pan_db_but_not_binned, [None] * len(self.gene_clusters_in_pan_db_but_not_binned))))
        for bin_id in collection_dict:
            for gene_cluster_name in collection_dict[bin_id]:
                gene_cluster_name_to_bin_name[gene_cluster_name] = bin_id

        ###############################################
        # generate an output file for gene clusters.
        ###############################################
        output_file_obj = self.get_output_file_handle(prefix='gene_clusters_summary.txt', compress_output=compress_output, add_project_name=True)

        # standard headers
        header = ['unique_id', 'gene_cluster_id', 'bin_name', 'genome_name', 'gene_callers_id']

        if self.STRUCTURE_MODE:
            header.append('gc_tracker')

        # extend the header with items additional data keys
        for items_additional_data_key in self.items_additional_data_keys:
            header.append(items_additional_data_key)

        # extend the header with functions if there are any
        for function_source in self.gene_clusters_function_sources:
            if self.quick:
                header.append(function_source + '_ACC')
            else:
                header.append(function_source + '_ACC')
                header.append(function_source)

        # if this is not a quick summary, have sequences in the output
        sequences = None
        if not self.quick:
            header.append('dna_sequence' if self.report_DNA_sequences else 'aa_sequence')
            sequences = self.get_sequences_for_gene_clusters(gene_cluster_names=self.gene_cluster_names, report_DNA_sequences=self.report_DNA_sequences)

        # write the header
        output_file_obj.write(('\t'.join(header) + '\n').encode('utf-8'))

        self.progress.new('Gene clusters summary file')
        self.progress.update('...')

        # uber loop for the file content
        unique_id = 1
        for gene_cluster_name in self.gene_clusters:
            for genome_name in self.gene_clusters[gene_cluster_name]:
                for gene_caller_id in self.gene_clusters[gene_cluster_name][genome_name]:
                    entry = [unique_id, gene_cluster_name, gene_cluster_name_to_bin_name[gene_cluster_name], genome_name, gene_caller_id]

                    if self.STRUCTURE_MODE:
                        matching_gc = None
                        for tracker_entry in gc_tracker_data:
                            if (int(tracker_entry[0]) == int(gene_caller_id) and
                                str(tracker_entry[2]) == str(genome_name)):
                                matching_gc = tracker_entry[1]
                                break

                        if matching_gc:
                            entry.append(matching_gc)
                        else:
                            entry.append('')

                    # populate the entry with item aditional data
                    for items_additional_data_key in self.items_additional_data_keys:
                        if gene_cluster_name in self.items_additional_data_dict:
                            # avoid KeyError in when only some of the items have a particular key
                            if items_additional_data_key in self.items_additional_data_dict[gene_cluster_name]:
                                entry.append(self.items_additional_data_dict[gene_cluster_name][items_additional_data_key])
                            else:
                                entry.append('')
                        else:
                            entry.append('')

                    # populate the entry with functions.
                    for function_source in self.gene_clusters_function_sources:
                        annotations_dict = self.gene_clusters_functions_dict[gene_cluster_name][genome_name][gene_caller_id]
                        if function_source in annotations_dict:
                            annotation_blob = self.gene_clusters_functions_dict[gene_cluster_name][genome_name][gene_caller_id][function_source]

                            # FIXME: this is an artifact from Py2 to Py3 swtich. DBs generated in Py2 and used from Py3 will have type
                            # bytes for annotation_blob. so we will convert them to str.. If the db is generated with Py3, there is no
                            # such problem, so we can remove this extra step around July 2017.
                            if isinstance(annotation_blob, bytes):
                                annotation_blob = annotation_blob.decode('utf-8')

                            accessions, annotations = [l.split('!!!') for l in annotation_blob.split("|||")]
                            entry.append('|'.join(accessions))
                            entry.append('|'.join(annotations))
                        else:
                            entry.append('')
                            entry.append('')

                    if not self.quick:
                        entry.append(sequences[gene_cluster_name][genome_name][gene_caller_id])

                    output_file_obj.write(('\t'.join([str(e) if e not in [None, 'UNKNOWN'] else '' for e in entry]) + '\n').encode('utf-8'))
                    unique_id += 1

        # we're done here.
        output_file_obj.close()

        self.progress.end()


class PanGraphSummarizer(PanGraphSuperclass, SummarizerSuperClass):
    """Generates a summary directory for an anvi'o pan-graph database.

       Layout written to `self.output_directory`:

         - SYNGCs.txt              one row per node (SynGC) with region/backbone/CVS join
         - GENESxSYNGCs.txt        long format (node_id, genome, gene_caller_id) with functions
         - REGIONS.txt             copy of the pan_graph_regions table
         - GENOMES_DIST_MAT.txt    wide reconstruction from pan_graph_genome_distances
         - GENOMES_DIST.newick     newick read from layer_orders
    """

    def __init__(self, args=None, lazy_init=False, r=run, p=progress):
        self.summary_type = 'pan-graph'
        self.debug = False
        self.quick = False
        self.pan_graph_db_path = None
        self.lazy_init = lazy_init
        self.output_directory = None
        self.genomes_storage_path = None

        self.run = r
        self.progress = p

        PanGraphSuperclass.__init__(self, args, self.run, self.progress)

        if not self.genomes_storage_is_available:
            raise ConfigError("No genomes storage no summary. Yes. Very simple stuff.")

        # quick hack here to update the args object before it goes deeper with a meaningful
        # defeault output directory (unless the user already explicitly set one).
        if not args.__dict__.get('output_dir'):
            project_name = self.p_meta.get('project_name') or 'PROJECT'
            args.output_dir = f'{project_name}-PAN-GRAPH-SUMMARY'

        SummarizerSuperClass.__init__(self, args, self.run, self.progress)

        # populate synteny gene clusters and (optionally) their functions
        self.init_synteny_gene_clusters()

        if not self.skip_init_functions:
            self.init_synteny_gene_clusters_functions()

        self.collection_dict, self.bins_info_dict, self.bin_ids = None, None, None
        if self.collection_name:
            self.collection_dict, self.bins_info_dict = self.init_collection_profile(self.collection_name)
            self.bin_ids = sorted(self.collection_dict.keys())

        # newick layer order is stored in the layer_orders table; surface it here so the
        # summary directory can write it as a stand-alone .newick file
        self.newick = self._get_newick_from_layer_orders()


    def sanity_check(self):
        """Collection is optional for pan-graph summaries; validate only when supplied."""
        if self.collection_name and self.collection_name not in self.collections.collections_dict:
            raise ConfigError("%s is not a valid collection ID. See a list of available ones with '--list-collections' flag" % self.collection_name)


    def _get_newick_from_layer_orders(self):
        """Returns the 'default' newick stored in layer_orders, or '' if none."""

        args = argparse.Namespace(pan_or_profile_db=self.pan_graph_db_path, target_data_table='layer_orders')
        layer_orders = TableForLayerOrders(args, r=terminal.Run(verbose=False)).get()

        if 'default' in layer_orders and layer_orders['default']['newick'] is not None:
            return layer_orders['default']['newick']
        else:
            return ''


    def _function_consensus(self, syn_cluster_id, source):
        """Returns (accession_consensus, annotation_consensus) for a SynGC + source.

           Picks the single most-frequent annotation across genomes/copies. Returns
           ('', '') when no genome carries an annotation for this source on this SynGC."""

        if not getattr(self, 'gene_clusters_functions_dict', None):
            return ('', '')

        accession_counts = Counter()
        annotation_counts = Counter()

        per_genome = self.gene_clusters_functions_dict.get(syn_cluster_id, {})
        for genome_name, gene_calls in per_genome.items():
            for _gene_caller_id, anns in gene_calls.items():
                blob = anns.get(source)
                if not blob:
                    continue
                if isinstance(blob, bytes):
                    blob = blob.decode('utf-8')
                accs, annots = [piece.split('!!!') for piece in blob.split('|||')]
                for a in accs:
                    accession_counts[a] += 1
                for a in annots:
                    annotation_counts[a] += 1

        acc = accession_counts.most_common(1)[0][0] if accession_counts else ''
        ann = annotation_counts.most_common(1)[0][0] if annotation_counts else ''
        return (acc, ann)


    def process(self):
        # we urrently do not generate an HTML output for pan-graph-db summaries,
        # but since this class follows the previously existed PanSummarizer, we
        # can also stash some metadata for any future HTML/index generation here.
        self.summary['meta'] = {
            'summary_type': self.summary_type,
            'output_directory': self.output_directory,
            'project_name': self.p_meta.get('project_name'),
            'num_genomes': self.p_meta.get('num_genomes'),
            'num_nodes': self.p_meta.get('num_nodes'),
            'num_edges': self.p_meta.get('num_edges'),
            'num_regions': len(self.regions),
            'genome_names': self.genome_names,
            'function_sources': sorted(self.gene_function_sources),
            'collection_name': self.collection_name,
            'num_bins': len(self.bin_ids) if self.bin_ids else 0,
        }
        self.summary['files'] = {}

        node_to_bin = self._build_node_to_bin_map()

        self.run.warning(None, header="SUMMARY OUTPUT FILES", lc="cyan")
        self.generate_synteny_gene_clusters_file(node_to_bin)
        self.generate_gene_calls_file(node_to_bin)
        self.generate_regions_file()
        self.generate_genome_distance_matrix_file()
        self.write_newick_file()

        # bin assignments live in the `bin_name` column of SYNGCs.txt and
        # GENESxSYNGCs.txt, so any per-bin view the user wants is one filter away --
        # no need to scatter redundant copies into a bins/ subfolder.

        # dump misc-data (items / layers) the same way PanSummarizer does
        self.report_misc_data_files(target_table='layers')
        self.report_misc_data_files(target_table='items')

        self.run.info('Summary output directory', self.output_directory, nl_before=1, mc='green')


    @staticmethod
    def _short_component_id(component_id):
        """'CP_0001' -> 1: strip the padded prefix so summary tables carry the plain component number.

           Region/component ids are name strings internally (e.g. 'CP_0001'), but users find bare
           numbers less confusing in the output tables. Returns '' for missing values, and leaves
           anything that doesn't parse untouched."""
        if component_id is None or component_id == '':
            return ''
        try:
            return int(str(component_id).split('_')[-1])
        except (ValueError, IndexError):
            return component_id

    @staticmethod
    def _short_region_id(region_id):
        """'CP_0001_5' -> 5: keep just the region number within its component. See _short_component_id."""
        if region_id is None or region_id == '':
            return ''
        try:
            return int(str(region_id).rsplit('_', 1)[-1])
        except (ValueError, IndexError):
            return region_id


    def _build_node_to_bin_map(self):
        node_to_bin = {node_id: '' for node_id in self.synteny_gene_cluster_names}
        if self.collection_dict:
            for bin_id, node_ids in self.collection_dict.items():
                for node_id in node_ids:
                    node_to_bin[node_id] = bin_id
        return node_to_bin


    def generate_synteny_gene_clusters_file(self, node_to_bin):
        """One row per SynGC: identity, region/backbone, CVS, items_additional_data layers,
           per-source function consensus, and (when collection given) bin assignment."""

        path = os.path.join(self.output_directory, 'SYNGCs.txt')

        header = ['node_id', 'bin_name', 'source_gene_cluster_id', 'node_type', 'component_id', 'region_id', 'region_type',
                  'node_x', 'node_y', 'num_genomes_present', 'genomes_present']

        # items_additional_data layers (e.g. backbone), sorted for a stable column order
        # so per-run SYNGCs.txt files can be combined positionally without scrambling.
        layer_keys = sorted(self.items_additional_data_keys) if self.items_additional_data_keys else []
        header += layer_keys

        # function consensus columns: ACC + annotation per source
        function_sources = sorted(self.gene_function_sources)
        for source in function_sources:
            header.append(source + '_ACC')
            header.append(source)

        self.progress.new('Writing SYNGCs.txt')
        self.progress.update('...')

        with open(path, 'w') as out:
            out.write('\t'.join(header) + '\n')

            for node_id in sorted(self.nodes.keys()):
                node = self.nodes[node_id]
                region_id = node.get('region_id')
                component_id = node.get('component_id')
                # region_id is plain per-component since v7 -- look up by
                # the (component_id, region_id) composite key.
                region_row = (self.regions.get((str(component_id), str(region_id)))
                              if region_id is not None and component_id is not None
                              else None)
                region_type = region_row['region_type'] if region_row else ''

                genomes_present = sorted([g for g, gcs in self.synteny_gene_clusters.get(node_id, {}).items() if gcs])

                row = [node_id,
                       node_to_bin.get(node_id, ''),
                       node.get('gene_cluster_id', ''),
                       node.get('node_type', ''),
                       self._short_component_id(component_id),
                       self._short_region_id(region_id),
                       region_type,
                       node.get('node_x', ''),
                       node.get('node_y', ''),
                       len(genomes_present),
                       ','.join(genomes_present)]

                # items_additional_data
                node_layers = self.items_additional_data_dict.get(node_id, {}) if self.items_additional_data_dict else {}
                for key in layer_keys:
                    val = node_layers.get(key, '')
                    row.append('' if val is None else val)

                # function consensus
                for source in function_sources:
                    acc, ann = self._function_consensus(node_id, source)
                    row.append(acc)
                    row.append(ann)

                out.write('\t'.join(['' if e is None else str(e) for e in row]) + '\n')

        self.progress.end()
        self.summary['files']['SYNGCs'] = os.path.basename(path)
        self.run.info('SynGCs file', path)


    def generate_gene_calls_file(self, node_to_bin):
        """Long-format `(node_id, gene_cluster_id, genome, gene_caller_id, region_id,
           region_type, bin_name, <function-source ACC + annotation columns>)`."""

        path = os.path.join(self.output_directory, 'GENESxSYNGCs.txt')

        function_sources = sorted(self.gene_function_sources)

        header = ['node_id', 'bin_name', 'source_gene_cluster_id', 'genome_name', 'gene_caller_id',
                  'component_id', 'region_id', 'region_type']
        for source in function_sources:
            header.append(source + '_ACC')
            header.append(source)

        sequences = None
        if not self.quick:
            header.append('dna_sequence' if self.report_DNA_sequences else 'aa_sequence')
            sequences = self.get_sequences_for_synteny_gene_clusters(gene_cluster_names=set(self.nodes.keys()), report_DNA_sequences=self.report_DNA_sequences)

        self.progress.new('Writing GENESxSYNGCs.txt')
        self.progress.update('...')

        with open(path, 'w') as out:
            out.write('\t'.join(header) + '\n')

            for node_id in sorted(self.nodes.keys()):
                node = self.nodes[node_id]
                gene_cluster_id = node.get('gene_cluster_id', '')
                region_id = node.get('region_id')
                component_id = node.get('component_id')
                region_row = (self.regions.get((str(component_id), str(region_id)))
                              if region_id is not None and component_id is not None
                              else None)
                region_type = region_row['region_type'] if region_row else ''
                bin_name = node_to_bin.get(node_id, '')

                per_genome = self.synteny_gene_clusters.get(node_id, {})
                for genome_name in self.genome_names:
                    for gene_caller_id in per_genome.get(genome_name, []):
                        row = [node_id, bin_name, gene_cluster_id, genome_name, gene_caller_id,
                               self._short_component_id(component_id),
                               self._short_region_id(region_id),
                               region_type]

                        # per-call functions if available
                        gene_anns = ((self.gene_clusters_functions_dict or {})
                                     .get(node_id, {}).get(genome_name, {}).get(gene_caller_id, {}))
                        for source in function_sources:
                            blob = gene_anns.get(source)
                            if blob is None:
                                row.append('')
                                row.append('')
                                continue
                            if isinstance(blob, bytes):
                                blob = blob.decode('utf-8')
                            accs, annots = [p.split('!!!') for p in blob.split('|||')]
                            row.append('|'.join(accs))
                            row.append('|'.join(annots))

                        if sequences is not None:
                            row.append(sequences.get(node_id, {}).get(genome_name, {}).get(gene_caller_id, ''))

                        out.write('\t'.join(['' if e is None else str(e) for e in row]) + '\n')

        self.progress.end()
        self.summary['files']['GENESxSYNGCs'] = os.path.basename(path)
        self.run.info('Genes x SynGCs file', path)


    def generate_regions_file(self):
        """Dumps the pan_graph_regions table 1:1."""

        path = os.path.join(self.output_directory, 'REGIONS.txt')

        if not self.regions:
            self.run.info_single("No regions in the pan-graph-db; skipping REGIONS.txt")
            return

        # self.regions is keyed by (component_id, region_id) since v7. Both
        # are already columns on each row dict, so a straight construction
        # gives us a flat frame -- no need to lift the tuple key.
        df = pd.DataFrame(list(self.regions.values()))
        # match the plain-number component/region ids written into SYNGCs.txt and
        # GENESxSYNGCs.txt so the three tables stay joinable on the same values
        if 'component_id' in df.columns:
            df['component_id'] = df['component_id'].map(self._short_component_id)
        if 'region_id' in df.columns:
            df['region_id'] = df['region_id'].map(self._short_region_id)
        df.to_csv(path, sep='\t', index=False)

        self.summary['files']['REGIONS'] = os.path.basename(path)
        self.run.info('Regions file', path)


    def generate_genome_distance_matrix_file(self):
        """Reconstructs a square genome×genome distance matrix from the long-format table."""

        path = os.path.join(self.output_directory, 'GENOMES_DIST_MAT.txt')

        if not self.genome_distances:
            self.run.info_single("No genome distances in the pan-graph-db; skipping GENOMES_DIST_MAT.txt")
            return

        rows = list(self.genome_distances.values())
        long_df = pd.DataFrame(rows, columns=['genome_a', 'genome_b', 'distance'])
        wide = long_df.pivot(index='genome_a', columns='genome_b', values='distance')

        # diagonal isn't in the table; fill with zero so the matrix is complete
        for g in self.genome_names:
            if g not in wide.index:
                wide.loc[g] = 0
            if g not in wide.columns:
                wide[g] = 0
        wide = wide.reindex(index=self.genome_names, columns=self.genome_names).fillna(0)

        wide.to_csv(path, sep='\t')
        self.summary['files']['GENOMES_DIST_MAT'] = os.path.basename(path)
        self.run.info('Genome distance matrix', path)


    def write_newick_file(self):
        path = os.path.join(self.output_directory, 'GENOMES_DIST.newick')

        if not self.newick:
            self.run.info_single("No newick tree stored in the pan-graph-db; skipping the .newick file.")
            return

        with open(path, 'w') as out:
            out.write(self.newick + '\n')

        self.summary['files']['newick'] = os.path.basename(path)
        self.run.info('Newick tree', path)


class ProfileSummarizer(DatabasesMetaclass, SummarizerSuperClass):
    """Creates an über dictionary of 'summary' for anvi'o profiles."""
    def __init__(self, args=None, lazy_init=False, r=run, p=progress):
        self.args = args

        self.run = r
        self.progress = p
        self.lazy_init = lazy_init

        self.summary = {}
        self.summary_type = 'profile'
        self.debug = False
        A_local = lambda x: self.args.__dict__[x] if x in self.args.__dict__ else None
        self.quick = A_local('quick_summary') or False
        self.light_summary = A_local('light_summary') or False
        self.profile_db_path = None
        self.contigs_db_path = None
        self.output_directory = None
        self.split_names_per_bin = None
        self.completeness_data_available = False
        self.gene_level_coverage_stats_available = False
        self.non_single_copy_gene_hmm_data_available = False
        self.reformat_contig_names = False

        # filled by `compute_discov_stats` if the auxiliary database has read identity histograms, so they
        # can be shown in the HTML output along with the discov interpretation.
        self.identity_histogram_bins = None
        self.bin_identity_histograms = {} # {bin_id: {sample_name: {'histogram': ..., 'num_below_min': ..., 'discov': ..., 'present': ..., 'discov_interpretation': ...}}}

        DatabasesMetaclass.__init__(self, self.args, self.run, self.progress)
        SummarizerSuperClass.__init__(self, self.args, self.run, self.progress)

        # databases initiated, let's make sure we have gene covereges data avaialable.
        if self.gene_level_coverage_stats_dict:
            self.gene_level_coverage_stats_available = True

        self.collection_dict = {}
        self.bins_info_dict = {}
        self.initialized = False


    def init(self):
        # discov requires the number of reads mapped to each split. we check this here, since giving up on discov
        # must happen before the collection profile is initialized (see `calculate_Q2Q3_carefully`)
        if self.report_discov and not self.p_meta['blank'] and not self.p_meta['num_reads_stored']:
            self.run.warning("Discov calculation was requested (--report-discov), but your profile database does not "
                             "contain the number of reads mapped to each split, which is necessary to compute the expected "
                             "spread of reads across windows. This happens when a profile database was generated by an older "
                             "version of anvi'o and then migrated, since this information cannot be recovered from the existing "
                             "data. If you need discov scores, you will have to re-profile your BAM files with `anvi-profile` "
                             "(and merge them again, if applicable). Anvi'o will skip the discov output, but all other summary "
                             "output is unaffected.", header="NUMBER OF READS NOT AVAILABLE")
            self.report_discov = False

        # init profile data for colletion.
        self.collection_dict, self.bins_info_dict = self.init_collection_profile(self.collection_name, calculate_Q2Q3_carefully=self.calculate_Q2Q3_carefully, report_discov=self.report_discov)

        # let bin names known to all
        self.bin_ids = list(self.collection_profile.keys())

        # load completeness information if available
        self.completeness = completeness.Completeness(self.contigs_db_path)
        if len(self.completeness.sources):
            self.completeness_data_available = True

        # load HMM sources for non-single-copy genes if available
        if self.non_singlecopy_gene_hmm_sources and not self.quick:
            self.init_non_singlecopy_gene_hmm_sources()
            self.non_single_copy_gene_hmm_data_available = True

        # load gene functions from contigs db superclass
        self.init_functions()

        # get an instance of SCG taxonomy:
        if self.a_meta['scg_taxonomy_was_run']:
            self.scg_taxonomy = scgtaxonomyops.SCGTaxonomyEstimatorSingle(argparse.Namespace(contigs_db=self.contigs_db_path))
        else:
            self.scg_taxonomy = None

        # set up the initial summary dictionary
        self.summary['meta'] = {'quick': self.quick,
                                'summary_type': self.summary_type,
                                'output_directory': self.output_directory,
                                'collection': self.bin_ids,
                                'num_bins': len(self.bin_ids),
                                'collection_name': self.collection_name,
                                'total_nts_in_collection': 0,
                                'num_contigs_in_collection': 0,
                                'anvio_version': __version__,
                                'profile': self.p_meta,
                                'contigs': self.a_meta,
                                'gene_level_coverage_stats_available': self.gene_level_coverage_stats_available,
                                'completeness_data_available': self.completeness_data_available,
                                'non_single_copy_gene_hmm_data_available': self.non_single_copy_gene_hmm_data_available,
                                'percent_contigs_nts_described_by_collection': 0.0,
                                'percent_profile_nts_described_by_collection': 0.0,
                                'percent_contigs_nts_described_by_profile': P(self.p_meta['total_length'], self.a_meta['total_length']),
                                'percent_contigs_contigs_described_by_profile': P(self.p_meta['num_contigs'], self.a_meta['num_contigs']),
                                'percent_contigs_splits_described_by_profile': P(self.p_meta['num_splits'], self.a_meta['num_splits']),
                                }

        # FIXME: mistune had an API change, and is not behaving correctly
        # this is the part where we try to initialize
        markdown = None
        try:
            # this is for mistune `0.8.4` and earlier
            renderer = mistune.Renderer(escape=False)
            markdown = mistune.Markdown(renderer=renderer)
        except AttributeError:
            # this is for mistune `2.0.0rc1` and later
            try:
                markdown = mistune.create_markdown(escape=False)
            except Exception as e:
                self.run.warning(f"Well :( Anvi'o failed to initialize `mistune`. This is the error "
                                  f"we got from the downstream library: '{e}'. Probably this needs a developer "
                                  f"to take a look. Meanwhile, we are turning off the rendering of markdown "
                                  f"descriptions. Things will look ugly in some places in the interface and "
                                  f"summary, but at least things will work from a functional standpoint :/")

        # I am not sure whether this is the best place to do this,
        T = lambda x: 'True' if x else 'False'

        J = lambda x: x in self.p_meta and self.p_meta[x] != None

        self.summary['basics_pretty'] = {'profile': [
                                                     ('Created on', self.p_meta['creation_date']),
                                                     ('Version', self.p_meta['version']),
                                                     ('Number of contigs', pretty(int(self.p_meta['num_contigs']))),
                                                     ('Number of splits', pretty(int(self.p_meta['num_splits']))),
                                                     ('Contig length cutoff min', pretty(self.p_meta['min_contig_length'])),
                                                     ('Contig length cutoff max', pretty(self.p_meta['max_contig_length'])),
                                                     ('Samples in profile', ', '.join(self.p_meta['samples'])),
                                                     ('Total nucleotides', humanize_n(int(self.p_meta['total_length']))),
                                                     ('SNVs profiled', T(self.p_meta['SNVs_profiled'])),
                                                     ('SCVs profiled', T(self.p_meta['SCVs_profiled'])),
                                                     ('IN/DELs profiled', T(self.p_meta['INDELs_profiled'])),
                                                     ('Report variability full', T(self.p_meta['report_variability_full'])),
                                                     ('Min coverage for variability', humanize_n(int(self.p_meta['min_coverage_for_variability'])) if J('min_coverage_for_variability') else 'NA'),
                                                    ],
                                         'contigs': [
                                                        ('Project name', self.a_meta['project_name']),
                                                        ('Created on', self.a_meta['creation_date']),
                                                        ('Version', self.a_meta['version']),
                                                        ('Total nucleotides', humanize_n(int(self.a_meta['total_length']))),
                                                        ('Number of contigs', pretty(int(self.a_meta['num_contigs']))),
                                                        ('Number of splits', pretty(int(self.a_meta['num_splits']))),
                                                        ('Genes are called', T(self.a_meta['genes_are_called'])),
                                                        ('External gene calls', T(self.a_meta['external_gene_calls'])),
                                                        ('External amino acid sequences', T(self.a_meta['external_gene_amino_acid_seqs'])),
                                                        ('K-mer size', self.a_meta['kmer_size']),
                                                        ('Split length', pretty(int(self.a_meta['split_length']))),
                                                        ('Splits consider gene calls', T(self.a_meta['splits_consider_gene_calls'])),
                                                        ('SCG taxonomy was run', T(self.a_meta['scg_taxonomy_was_run'])),
                                                        ('Gene function sources', ', '.join(self.gene_function_call_sources) if self.gene_function_call_sources else 'None :('),
                                                        ('Summary reformatted contig names', self.reformat_contig_names),
                                                    ],
                                        'description': markdown(self.p_meta['description']) if markdown else self.p_meta['description'],
                                        }

        self.summary['max_shown_header_items'] = 10
        self.summary['slice_header_items_tmpl'] = '0:%d' % self.summary['max_shown_header_items']
        self.summary['num_not_shown_samples'] = len(self.p_meta['samples']) - self.summary['max_shown_header_items']
        self.summary['num_not_shown_hmm_items'] = dict([(hmm_search_source, len(self.hmm_sources_info[hmm_search_source]['genes']) - self.summary['max_shown_header_items']) for hmm_search_type, hmm_search_source in self.hmm_searches_header])

        self.summary['files'] = {}
        self.summary['misc_data'] = {}
        self.summary['collection'] = {}
        self.summary['collection_profile'] = self.collection_profile # reminder; collection_profile comes from ProfileSuperclass!
        self.summary['collection_profile_items'] = [] if not len(list(self.collection_profile.values())) else list(self.collection_profile.values())[0].keys()

        # add hmm items for each seach type:
        if self.non_single_copy_gene_hmm_data_available:
            self.summary['meta']['hmm_items'] = dict([(hmm_search_source, self.hmm_sources_info[hmm_search_source]['genes']) for hmm_search_type, hmm_search_source in self.hmm_searches_header])

        # yay
        self.initialized = True


    def get_discov_interpretation_label(self, discov, present, discov_interpretation):
        """Returns a sentence or two that explain the discov interpretation of a bin in a sample, for the HTML output

        The key values are in bold, so the label is HTML (and the values in it are escaped).

        Parameters
        ==========
        discov : str
            The discov score of the bin in the sample, as it is reported in the discov output.
        present, discov_interpretation : bool, str
            What `utils.get_discov_interpretation` returned for the bin in the sample.
        """

        bold = lambda text: f"<b>{html.escape(str(text))}</b>"

        label = (f"For this bin, the discov score is {bold(discov)}, and with a presence-absence threshold of "
                 f"{bold(self.discov_threshold)}, that suggests that it is {bold('present in' if present else 'absent from')} "
                 f"this sample.")

        if present:
            label += (f" Specifically, based on the percent identity distribution of mapped reads, it appears that "
                      f"{bold(discov_interpretation)}.")
        else:
            label += (" The read percent identity distribution could still have peaks of high similarity, but this is likely "
                      "because the only reads that can map from this sample are those originating from genomic regions that "
                      "are shared between environmental populations and the reference.")

        return label


    def get_monotone_curve_path(self, points):
        """Returns SVG path commands for a smooth curve through points, without the initial 'M'

        This is a port of the 'monotone' interpolation of d3 v3 (`d3_svg_lineMonotone`), which the inspect page
        of the interactive interface uses to draw smoothed read identity histograms (see `drawIdentityHistogram`
        in charts.js), so the curves in the HTML output look the same. The curve is a cubic Hermite spline whose
        tangents are adjusted so that it never overshoots the points (i.e., it does not create peaks or dips
        that are not in the data).

        Parameters
        ==========
        points : list of (x, y) tuples
            The points in SVG coordinates, with strictly increasing x values.

        Returns
        =======
        path : str
            For instance, 'C x1,y1 x2,y2 x,y C ...', to follow an 'M' to the first point (or an 'L' to it
            in an area path).
        """

        def slope(p0, p1):
            return (p1[1] - p0[1]) / (p1[0] - p0[0])

        if len(points) < 3:
            return ' '.join([f"L {px},{py}" for px, py in points[1:]])

        # initial tangents are the average slopes of the segments on either side of each point
        n = len(points) - 1
        m = [0.0] * (n + 1)
        d = m[0] = slope(points[0], points[1])
        for i in range(1, n):
            d_next = slope(points[i], points[i + 1])
            m[i] = (d + d_next) / 2
            d = d_next
        m[n] = d

        # tangents are then flattened on flat segments and scaled down where they would overshoot
        for i in range(n):
            d = slope(points[i], points[i + 1])
            if abs(d) < 1e-6:
                m[i] = m[i + 1] = 0
            else:
                a, b = m[i] / d, m[i + 1] / d
                s = a * a + b * b
                if s > 9:
                    s = d * 3 / (s ** 0.5)
                    m[i], m[i + 1] = s * a, s * b

        # and turned into offsets of the Bezier control points
        tangents = []
        for i in range(n + 1):
            s = (points[min(n, i + 1)][0] - points[max(0, i - 1)][0]) / (6 * (1 + m[i] * m[i]))
            tangents.append((s, m[i] * s))

        segments = []
        for i in range(n):
            (x0, y0), (x1, y1) = points[i], points[i + 1]
            (tx0, ty0), (tx1, ty1) = tangents[i], tangents[i + 1]
            segments.append(f"C {round(x0 + tx0, 2)},{round(y0 + ty0, 2)} {round(x1 - tx1, 2)},{round(y1 - ty1, 2)} {x1},{y1}")

        return ' '.join(segments)


    def get_identity_histogram_plot(self, sample_name, histogram, num_below_min, color):
        """Returns the geometry of an SVG plot of a read identity histogram, for the HTML output

        This draws the histogram the same way the inspect page of the interactive interface does (see
        `Chart.prototype.drawIdentityHistogram` in charts.js), including the curve of the smoothed histogram
        (see `get_monotone_curve_path`). In addition, the peak of the
        histogram (see `bamops.ReadIdentityBins.get_histogram_peak`) is marked with a dashed line. The template
        `profile-index.tmpl` turns the returned dictionary into SVG elements.

        Parameters
        ==========
        sample_name : str
            The sample this histogram is from.
        histogram : 1D numpy array
            The number of reads in each bin of self.identity_histogram_bins.
        num_below_min : int
            The number of reads below the first bin.
        color : str
            The color of the area of the histogram.

        Returns
        =======
        plot : dict
            Coordinates are relative to the top-left corner of the bars area, which starts at
            (plot['margin_left'], plot['margin_top']) within an SVG of size (plot['width'], plot['height']).
        """

        bins = self.identity_histogram_bins
        num_bins = bins.num_bins
        min_identity = bins.min_identity
        bin_width = bins.bin_width
        lower_limits = bins.get_bin_lower_limits()

        num_reads_in_bins = int(histogram.sum())
        num_below_min = int(num_below_min)
        total_reads = num_reads_in_bins + num_below_min

        panel_width, bars_height = 400, 150
        margin_left, margin_top, margin_right, margin_bottom = 20, 8, 46, 26

        # horizontal positions are in 'slots': slot 0 is for reads below the first bin, slot 1 is an empty
        # gap, and bins start at slot 2. the axis is reversed, so slot s spans [x(s + 1), x(s)]
        slot_width = panel_width / (num_bins + 2)
        x = lambda slot: round(panel_width - slot * slot_width, 2)
        slot_of_identity = lambda v: 2 + (v - min_identity) / bin_width
        format_identity = lambda v: ('%.2f' % v).rstrip('0').rstrip('.')
        format_pct = lambda v: '%.*f%%' % (2 if v < 0.01 else 1, v * 100)

        plot = {'sample_name': sample_name,
                'color': color,
                'width': margin_left + panel_width + margin_right,
                'height': margin_top + bars_height + margin_bottom,
                'margin_left': margin_left,
                'margin_top': margin_top,
                'panel_width': panel_width,
                'bars_height': bars_height,
                'center_x': panel_width / 2,
                'center_y': bars_height / 2,
                'num_reads': pretty(total_reads),
                'has_reads': total_reads > 0,
                'species_cutoff': None,
                'min_percent_identity_cutoff': None,
                'peak': None,
                'below_min_bar': None,
                'bin_bars': [],
                'area_path': None,
                'line_path': None,
                'y_ticks': [],
                'x_ticks': []}

        # a faint red background for reads with 95% identity or higher, the conventional species-level cutoff
        species_cutoff = 95
        if species_cutoff >= min_identity:
            plot['species_cutoff'] = {'width': x(slot_of_identity(species_cutoff)),
                                      'label': f"Reads with {species_cutoff}% identity or higher (the conventional species-level cutoff)"}

        # x-axis ticks are at the centers of the bins they refer to, and the first numeric tick is skipped
        # when it would collide with the label of the '<min' bar
        plot['x_ticks'].append({'x': round((x(0) + x(1)) / 2, 2), 'label': f"<{format_identity(min_identity)}"})
        identity_range = 100 - min_identity
        step = next((s for s in [0.5, 1, 2, 2.5, 5, 10, 20, 25, 50] if identity_range / s <= 8), 50)
        v = numpy.ceil(min_identity / step) * step
        while v <= 100:
            tick_x = round((x(slot_of_identity(v)) + x(slot_of_identity(v) + 1)) / 2, 2)
            if abs(tick_x - x(0)) >= 28:
                plot['x_ticks'].append({'x': tick_x, 'label': format_identity(v)})
            v += step

        if not total_reads:
            return plot

        # reads below the min percent identity used during profiling were never counted, so that part of the
        # histogram is shaded to make it clear that its emptiness is not data. merged profiles have one value
        # per sample in their self table, which the interactive interface does not shade either
        min_percent_identity = self.p_meta.get('min_percent_identity')
        if isinstance(min_percent_identity, float) and min_percent_identity > min_identity:
            cutoff_x = x(slot_of_identity(min(min_percent_identity, 100)))
            plot['min_percent_identity_cutoff'] = {'x': cutoff_x,
                                                   'width': round(x(0) - cutoff_x, 2),
                                                   'label': f"Reads below the --min-percent-identity of {min_percent_identity}% were not profiled"}

        smoothed_fractions = bamops.smooth_identity_histogram(histogram) / total_reads
        max_fraction = max(num_below_min / total_reads, float(smoothed_fractions.max()))

        # a 'nice' maximum for the y-axis with about three ticks (like d3's scale.nice() does in the interface)
        raw_step = max_fraction / 3
        magnitude = 10 ** numpy.floor(numpy.log10(raw_step))
        y_step = next(m * magnitude for m in [1, 2, 5, 10] if raw_step <= m * magnitude)
        y_max = numpy.ceil(max_fraction / y_step) * y_step
        y = lambda fraction: round(bars_height - fraction / y_max * bars_height, 2)
        num_decimals = int(max(0, -numpy.floor(numpy.log10(y_step * 100))))
        for i in range(int(round(y_max / y_step)) + 1):
            plot['y_ticks'].append({'y': y(i * y_step), 'label': '%.*f%%' % (num_decimals, i * y_step * 100)})

        # the bar for reads below the first bin
        bar_width = round(max(1, slot_width - (1 if slot_width > 3 else 0)), 2)
        plot['below_min_bar'] = {'x': x(1),
                                 'y': y(num_below_min / total_reads),
                                 'width': bar_width,
                                 'height': round(bars_height - y(num_below_min / total_reads), 2),
                                 'label': f"<{format_identity(min_identity)}%: {pretty(num_below_min)} reads ({format_pct(num_below_min / total_reads)})"}

        # the smoothed area goes through the centers of the bins, plus the outer edges of the first and last bins
        # so that it spans the full range. points are ordered by increasing x (i.e., decreasing identity), and
        # connected with the same monotone curve as on the inspect page
        points = [(x(2), smoothed_fractions[0])] + \
                 [(round((x(2 + i) + x(3 + i)) / 2, 2), smoothed_fractions[i]) for i in range(num_bins)] + \
                 [(x(2 + num_bins), smoothed_fractions[-1])]
        points.reverse()
        points = [(px, y(f)) for px, f in points]
        curve = self.get_monotone_curve_path(points)
        plot['line_path'] = f"M {points[0][0]},{points[0][1]} {curve}"
        plot['area_path'] = f"M {points[0][0]},{bars_height} L {points[0][0]},{points[0][1]} {curve} L {points[-1][0]},{bars_height} Z"

        # bins are also there as invisible bars, so hovering shows the actual counts
        for i in range(num_bins):
            lower = lower_limits[i]
            label = '100%' if (i == num_bins - 1 and lower == 100) else f"[{format_identity(lower)}, {format_identity(lower + bin_width)})%"
            plot['bin_bars'].append({'x': x(3 + i),
                                     'width': round(slot_width, 2),
                                     'label': f"{label}: {pretty(int(histogram[i]))} reads ({format_pct(histogram[i] / total_reads)})"})

        peak_identity, peak_fraction = bins.get_histogram_peak(histogram, num_below_min)
        if peak_identity is not None:
            peak_index = bins.get_bin_midpoints().index(peak_identity)
            plot['peak'] = {'x': round((x(2 + peak_index) + x(3 + peak_index)) / 2, 2),
                            'identity': format_identity(peak_identity),
                            'fraction': f"{peak_fraction:.4}"}

        return plot


    def compute_discov_stats(self):
        """Compute distribution of coverage (discov) stats for each bin and each contig.

        Combines per-nucleotide coverage arrays taken from the auxiliary database and calls
        utils.CoverageStats exactly once per contig and once per bin per sample. Contig arrays
        are reused to assemble the bin array to avoid multiple reads of the auxiliary DB per split.

        The number of reads for each contig and bin is the sum of the number of reads assigned to
        their splits (self.num_reads_per_split, loaded in init_collection_profile).

        If the auxiliary database has read identity histograms, the histograms of the splits in each contig
        and bin are added up, and the peak of the resulting histogram and the fraction of reads near it are
        reported (just like in anvi-profile-blitz; see bamops.ReadIdentityBins.get_histogram_peak). Otherwise,
        these values are NA.

        When calculate_Q2Q3_carefully is also True, the bin-level CoverageStats result
        is additionally used to update self.collection_profile with accurate Q2Q3 mean
        coverage values.

        Writes two tab-delimited files to the bins_across_samples sub-directory:
          discov_bins.txt    – one row per bin x sample
          discov_contigs.txt – one row per contig x sample. If the splits of a contig are in different bins,
                               each of these bins gets a row for the part of the contig that is in it (see the
                               partial_contig_in_bin column)

        Note that the discov parameters are established via self.discov_* attributes in SummarizerSuperClass.
        """

        if self.p_meta['blank']:
            self.run.warning("Discov calculation was requested, but this is a blank profile with "
                             "no coverage data. Skipping discov output.")
            return

        if not self.auxiliary_profile_data_available:
            q2q3_str = " and careful Q2Q3 calculation" if self.calculate_Q2Q3_carefully else ""
            self.run.warning(f"Discov calculation was requested (--report-discov), but the auxiliary "
                             f"data file could not be found at '{self.auxiliary_data_path}'. "
                             f"Skipping discov output{q2q3_str}. All other summary output is unaffected.",
                             header="AUXILIARY DATA NOT FOUND")
            return

        if self.calculate_Q2Q3_carefully:
            self.run.warning("Since both --report-discov and --calculate-Q2Q3-carefully were requested, "
                             "anvi'o will compute careful Q2Q3 mean coverage values and discov scores simultaneously, "
                             "using the same auxiliary coverage data. Depending on the size of your dataset and the number "
                             "of contigs in your bins this step can take much much longer than usual, since anvi'o "
                             "will have to do a lot of sorting of very large arrays. But be reassured that you will get the "
                             "most complete summary possible at the end of this journey.",
                             header="💀 THINGS WILL TAKE LONGER 💀")
        else:
            self.run.warning("Since --report-discov was requested, anvi'o will compute discov scores using the "
                             "coverage data in the auxiliary database. Depending on the size of your dataset and the number "
                             "of contigs in your bins this step can take much much longer than usual, since anvi'o "
                             "will have to do a lot of sorting of very large arrays. But at least you will receive EVEN MOAR "
                             "DATA as part of the summary output.",
                             header="💀 THINGS WILL TAKE LONGER 💀")

        # Determine effective window parameters for bin- or contig-level stats (as in anvi-profile-blitz). When
        # the user has not provided any window length option, use context-sensitive defaults from constants.py:
        # bins get a fixed window (works well for large concatenated sequences), while contigs get a
        # percentage-based window (to accommodate smaller contigs). If the user specifies either --window-length
        # or --window-length-as-percentage, those values are applied uniformly to both levels. Afterwards, any
        # level that uses percentage-based windows gets the default min/max window lengths unless the user
        # provides them
        user_specified_window = self.discov_window_length is not None or self.discov_window_percentage is not None
        if user_specified_window:
            bin_wlen = self.discov_window_length
            bin_wpct = self.discov_window_percentage
            contig_wlen = self.discov_window_length
            contig_wpct = self.discov_window_percentage
        else: # context-specific defaults
            bin_wlen = constants.discov_default_bin_window_length
            bin_wpct = None
            contig_wlen = None
            contig_wpct = constants.discov_default_contig_window_percentage

        if self.discov_min_window_length is None:
            minlen = constants.discov_default_contig_min_window_length
        else:
            minlen = self.discov_min_window_length

        if self.discov_max_window_length is None:
            maxlen = constants.discov_default_contig_max_window_length
        else:
            maxlen = self.discov_max_window_length

        bin_minlen = minlen if bin_wpct else None
        bin_maxlen = maxlen if bin_wpct else None
        contig_minlen = minlen if contig_wpct else None
        contig_maxlen = maxlen if contig_wpct else None

        if user_specified_window:
            self.run.info('Discov window length', bin_wlen if bin_wlen else f"{bin_wpct}% of sequence")
            if bin_wpct:
                self.run.info('Minimum window length', minlen)
                self.run.info('Maximum window length', maxlen if maxlen else 'no limit')
        else:
            self.run.info('Discov window length (bins)', f"{bin_wlen} bp")
            contig_max_info = f"max {contig_maxlen} bp" if contig_maxlen else "no maximum limit"
            self.run.info('Discov window length (contigs)', f"{contig_wpct}% of sequence, min {contig_minlen} bp, {contig_max_info}")
        self.run.info('Discov alpha value', self.discov_alpha)
        self.run.info('Discov formula', self.discov_formula)
        self.run.info('Minimum number of mapped reads for full discov calculation', self.discov_min_reads)
        self.run.info('Discov threshold for presence (for discov interpretation)', self.discov_threshold)

        # the peaks of read identity histograms are reported alongside discov, using the bins the histograms
        # were built with (which are stored in the auxiliary database)
        identity_histogram_bins = self.split_coverage_values.get_identity_histogram_bins()
        self.identity_histogram_bins = identity_histogram_bins
        self.run.info('Read identity peaks reported', identity_histogram_bins is not None)
        if identity_histogram_bins is None:
            self.run.warning("The auxiliary database of this profile does not include read identity histograms, so "
                             "the `read_identity_peak` and `fraction_of_reads_near_peak` columns of the discov output "
                             "will be NA. If you need them, please see the documentation of `anvi-profile` to learn how "
                             "to get these histograms.", header="NO READ IDENTITY HISTOGRAMS")

        bin_level_rows = []
        contig_level_rows = []
        DISCOV_BINS_OUTPUT='discov_bins.txt'
        DISCOV_CONTIGS_OUTPUT='discov_contigs.txt'

        self.progress.new('Computing discov', progress_total_items=len(self.collection_dict))

        for bin_id in self.collection_dict:
            self.progress.update(f"'{bin_id}'")
            self.progress.increment()

            # Group splits by parent contig, preserving within-contig order
            splits_by_contig = {}
            for split_name in self.collection_dict[bin_id]:
                info = self.splits_basic_info[split_name]
                parent = info['parent']
                order = info['order_in_parent']
                splits_by_contig.setdefault(parent, []).append((order, split_name))
            for contig_name in splits_by_contig:
                splits_by_contig[contig_name].sort()
                splits_by_contig[contig_name] = [s for _, s in splits_by_contig[contig_name]]

            sorted_contigs = sorted(splits_by_contig.keys())

            # fetch each split's full coverage dict (all samples) once, outside the sample loop.
            # self.split_coverage_values.get() runs a live SQLite query every call and returns
            # {sample_name: array} for all samples at once
            split_coverages = {}
            split_identity_histograms = {}
            failed_contigs = set()
            # we keep track of contigs for which read identity histograms could not be retrieved. unlike failed_contigs, these
            # still get discov values, but their read identity values (and those of their bin) are NA
            contigs_without_identity_histograms = set()
            for contig_name in sorted_contigs:
                for split_name in splits_by_contig[contig_name]:
                    try:
                        split_coverages[split_name] = self.split_coverage_values.get(split_name)
                    except Exception as e:
                        self.progress.reset()
                        self.run.warning(f"Anvi'o failed to retrieve the coverage arrays for split '{split_name}' "
                                         f"in contig '{contig_name}' (bin '{bin_id}') from the auxiliary DB. Here is the "
                                         f"error, in case it means anything to you: {e}.\n"
                                         f"This contig will be excluded from contig-level discov output, and the bin it "
                                         f"belongs to will be excluded from bin-level discov output (since its coverage "
                                         f"array would be incomplete). Please investigate why this happened as it could "
                                         f"be symptomatic of a more serious issue affecting your data.")
                        failed_contigs.add(contig_name)
                        break  # no need to fetch remaining splits for this contig

                    if identity_histogram_bins and contig_name not in contigs_without_identity_histograms:
                        try:
                            # {sample_name: (num_below_min, histogram)}
                            split_identity_histograms[split_name] = self.split_coverage_values.get_identity_histograms(split_name)
                        except Exception as e:
                            self.progress.reset()
                            self.run.warning(f"Anvi'o failed to retrieve the read identity histograms for split '{split_name}' "
                                             f"in contig '{contig_name}' (bin '{bin_id}') from the auxiliary DB. Here is the "
                                             f"error, in case it means anything to you: {e}.\n"
                                             f"Discov values are not affected, but the `read_identity_peak` and "
                                             f"`fraction_of_reads_near_peak` values of this contig and of the bin it belongs "
                                             f"to will be NA, and the bin will not have read identity histograms in the HTML output.")
                            contigs_without_identity_histograms.add(contig_name)

            for sample_name in self.p_meta['samples']:
                # assemble per-contig arrays from the cached per-split coverage dicts, and per-contig number of reads
                # (and read identity histograms, if there are any)
                contig_arrays = {}
                contig_num_reads = {}
                contig_identity_histograms = {}
                for contig_name in sorted_contigs:
                    if contig_name in failed_contigs:
                        continue
                    arrays = [split_coverages[split_name][sample_name]
                              for split_name in splits_by_contig[contig_name]]
                    contig_arrays[contig_name] = numpy.concatenate(arrays)
                    contig_num_reads[contig_name] = sum([self.num_reads_per_split[split_name][sample_name] for split_name in splits_by_contig[contig_name]])

                    if identity_histogram_bins and contig_name not in contigs_without_identity_histograms:
                        histogram = numpy.zeros(identity_histogram_bins.num_bins, dtype=numpy.int64)
                        num_below_min = 0
                        for split_name in splits_by_contig[contig_name]:
                            split_num_below_min, split_histogram = split_identity_histograms[split_name][sample_name]
                            histogram += split_histogram
                            num_below_min += int(split_num_below_min)
                        contig_identity_histograms[contig_name] = (histogram, num_below_min)

                if not contig_arrays:
                    continue

                # Compute contig-level discov (one CoverageStats call per contig)
                for contig_name, contig_array in contig_arrays.items():
                    c_stats = utils.CoverageStats(contig_array,
                                                  skip_outliers=True, # we don't need the self.is_outlier attribute
                                                  discov_window_length=contig_wlen,
                                                  discov_window_percentage=contig_wpct,
                                                  discov_min_window_len=contig_minlen,
                                                  discov_max_window_len=contig_maxlen,
                                                  discov_alpha=self.discov_alpha,
                                                  discov_formula=self.discov_formula,
                                                  discov_min_reads=self.discov_min_reads,
                                                  num_reads=contig_num_reads[contig_name],
                                                  report_discov=True)

                    if contig_name in contig_identity_histograms:
                        read_identity_peak, fraction_of_reads_near_peak = identity_histogram_bins.get_histogram_peak_for_output(*contig_identity_histograms[contig_name])
                    else:
                        read_identity_peak, fraction_of_reads_near_peak = 'NA', 'NA'

                    contig_level_rows.append({'bin_name': bin_id,
                                              'contig_name': contig_name,
                                              'sample_name': sample_name,
                                              'partial_contig_in_bin': int(len(splits_by_contig[contig_name]) < self.contigs_basic_info[contig_name]['num_splits']),
                                              'length': len(contig_array),
                                              'num_reads': contig_num_reads[contig_name],
                                              'num_windows': c_stats.num_windows,
                                              'actual_prop_windows_covered': f"{c_stats.prop_win_covered:.4}",
                                              'expected_prop_windows_covered': f"{c_stats.spread_expected:.4}",
                                              'normalized_spread': f"{c_stats.spread_norm:.4}",
                                              'window_depth_evenness': f"{c_stats.window_depth_evenness:.4}",
                                              'spread_evenness_score': f"{c_stats.spread_evenness_score:.4}",
                                              'discov': f"{c_stats.discov:.4}",
                                              'read_identity_peak': read_identity_peak,
                                              'fraction_of_reads_near_peak': fraction_of_reads_near_peak})

                # Compute bin-level discov; reuse contig arrays
                if failed_contigs: # unless one of the contig lookups failed; we don't want to compute based on partial bins
                    continue
                bin_array = numpy.concatenate([contig_arrays[c] for c in sorted_contigs if c in contig_arrays])
                b_stats = utils.CoverageStats(bin_array,
                                              skip_outliers=True,
                                              discov_window_length=bin_wlen,
                                              discov_window_percentage=bin_wpct,
                                              discov_min_window_len=bin_minlen,
                                              discov_max_window_len=bin_maxlen,
                                              discov_alpha=self.discov_alpha,
                                              discov_formula=self.discov_formula,
                                              discov_min_reads=self.discov_min_reads,
                                              num_reads=sum(contig_num_reads.values()),
                                              report_discov=True)

                # the bin only gets read identity values if the histograms of all of its contigs are available
                bin_has_identity_histograms = identity_histogram_bins is not None and not contigs_without_identity_histograms
                if bin_has_identity_histograms:
                    bin_histogram = sum(contig_identity_histograms[c][0] for c in contig_identity_histograms)
                    bin_num_below_min = sum(contig_identity_histograms[c][1] for c in contig_identity_histograms)
                    read_identity_peak, fraction_of_reads_near_peak = identity_histogram_bins.get_histogram_peak_for_output(bin_histogram, bin_num_below_min)
                else:
                    read_identity_peak, fraction_of_reads_near_peak = 'NA', 'NA'

                # genome-level interpretation of the discov score and read identity peak (see utils.get_discov_interpretation)
                discov = f"{b_stats.discov:.4}"
                present, discov_interpretation = utils.get_discov_interpretation(discov, self.discov_threshold, read_identity_peak, fraction_of_reads_near_peak)

                # we keep these for the HTML output
                if bin_has_identity_histograms:
                    if bin_id not in self.bin_identity_histograms:
                        self.bin_identity_histograms[bin_id] = {}
                    self.bin_identity_histograms[bin_id][sample_name] = {'histogram': bin_histogram,
                                                                         'num_below_min': bin_num_below_min,
                                                                         'discov': discov,
                                                                         'present': present,
                                                                         'discov_interpretation': discov_interpretation}

                bin_level_rows.append({'bin_name': bin_id,
                                       'sample_name': sample_name,
                                       'length': len(bin_array),
                                       'num_reads': sum(contig_num_reads.values()),
                                       'num_windows': b_stats.num_windows,
                                       'actual_prop_windows_covered': f"{b_stats.prop_win_covered:.4}",
                                       'expected_prop_windows_covered': f"{b_stats.spread_expected:.4}",
                                       'normalized_spread': f"{b_stats.spread_norm:.4}",
                                       'window_depth_evenness': f"{b_stats.window_depth_evenness:.4}",
                                       'spread_evenness_score': f"{b_stats.spread_evenness_score:.4}",
                                       'discov': discov,
                                       'read_identity_peak': read_identity_peak,
                                       'fraction_of_reads_near_peak': fraction_of_reads_near_peak,
                                       'discov_interpretation': discov_interpretation})

                # When careful Q2Q3 was also requested, extract it from the bin-level stats here (it was skipped
                # in init_collection_profile) to avoid redundant array concatenation and computation
                if self.calculate_Q2Q3_carefully:
                    self.collection_profile[bin_id]['mean_coverage_Q2Q3'][sample_name] = b_stats.mean_Q2Q3

        self.progress.end()

        # Write bin-level output. Integer keys provide stable row order; the key column itself
        # is suppressed so the file starts directly with the data columns.
        bin_headers = ['key', 'bin_name', 'sample_name', 'length', 'num_reads', 'num_windows',
                       'actual_prop_windows_covered', 'expected_prop_windows_covered', 'normalized_spread',
                       'window_depth_evenness', 'spread_evenness_score', 'discov', 'read_identity_peak', 'fraction_of_reads_near_peak',
                       'discov_interpretation']
        output_file_obj = self.get_output_file_handle(sub_directory='bins_across_samples', prefix=DISCOV_BINS_OUTPUT)
        utils.store_dict_as_TAB_delimited_file({i: row for i, row in enumerate(bin_level_rows)},
                                               None,
                                               headers=bin_headers,
                                               file_obj=output_file_obj,
                                               do_not_write_key_column=True)

        # Write contig-level output
        contig_headers = ['key', 'bin_name', 'contig_name', 'sample_name', 'partial_contig_in_bin', 'length', 'num_reads', 'num_windows',
                          'actual_prop_windows_covered', 'expected_prop_windows_covered', 'normalized_spread',
                          'window_depth_evenness', 'spread_evenness_score', 'discov', 'read_identity_peak', 'fraction_of_reads_near_peak']
        output_file_obj = self.get_output_file_handle(sub_directory='bins_across_samples', prefix=DISCOV_CONTIGS_OUTPUT)
        utils.store_dict_as_TAB_delimited_file({i: row for i, row in enumerate(contig_level_rows)},
                                               None,
                                               headers=contig_headers,
                                               file_obj=output_file_obj,
                                               do_not_write_key_column=True)

        self.run.info('Discov output (bins)', os.path.join(self.output_directory, 'bins_across_samples', DISCOV_BINS_OUTPUT))
        self.run.info('Discov output (contigs)', os.path.join(self.output_directory, 'bins_across_samples', DISCOV_CONTIGS_OUTPUT))


    def process(self):
        if not self.initialized:
            self.init()

        if not self.output_directory:
            raise ConfigError("It seems the summarizer class have been inherited without an `output_directory` argument :/ Show stopper "
                              "mistake stopped the show. Bye!")

        # if requested, compute discov from the coverage arrays in the aux DB. We do this first because it will also re-do Q2Q3
        # if --calculate-Q2Q3-carefully was used
        if self.report_discov:
            self.compute_discov_stats()

        # summarize bins:
        self.progress.new("Summarizing ...", progress_total_items=len(self.bin_ids))
        for i in range(0, len(self.bin_ids)):
            bin_id = self.bin_ids[i]

            self.progress.increment()
            self.progress.update_pid("Summarizing %d of %d: '%s'" % (i + 1, len(self.bin_ids), bin_id))
            self.progress.update('...')

            bin = Bin(self, bin_id, self.run, self.progress)
            bin.output_directory = os.path.join(self.output_directory, 'bin_by_bin', bin_id)
            bin.bin_profile = self.collection_profile[bin_id]

            self.summary['collection'][bin_id] = bin.create()
            self.summary['collection'][bin_id]['color'] = self.bins_info_dict[bin_id]['html_color'] or '#212121'
            self.summary['collection'][bin_id]['source'] = self.bins_info_dict[bin_id]['source'] or 'unknown_source'
            self.summary['meta']['total_nts_in_collection'] += self.summary['collection'][bin_id]['total_length']
            self.summary['meta']['num_contigs_in_collection'] += self.summary['collection'][bin_id]['num_contigs']

            # plots of the read identity histograms of this bin in each sample (only if discov was computed with them)
            if bin_id in self.bin_identity_histograms:
                self.summary['collection'][bin_id]['identity_histograms'] = []
                for sample_name, d in self.bin_identity_histograms[bin_id].items():
                    plot = self.get_identity_histogram_plot(sample_name, d['histogram'], d['num_below_min'], self.summary['collection'][bin_id]['color'])
                    plot['discov_label'] = self.get_discov_interpretation_label(d['discov'], d['present'], d['discov_interpretation'])
                    self.summary['collection'][bin_id]['identity_histograms'].append(plot)

        self.progress.end()

        # bins are computed, add some relevant meta info:
        self.summary['meta']['identity_histograms_available'] = len(self.bin_identity_histograms) > 0
        self.summary['meta']['percent_contigs_nts_described_by_collection'] = '%.2f' % (self.summary['meta']['total_nts_in_collection'] * 100.0 / int(self.a_meta['total_length']))
        self.summary['meta']['percent_profile_nts_described_by_collection'] = '%.2f' % (self.summary['meta']['total_nts_in_collection'] * 100.0 / int(self.p_meta['total_length']))
        self.summary['meta']['bins'] = self.get_bins_ordered_by_completeness_and_size()

        if not self.quick:
            self.report_misc_data_files(target_table='layers')
            self.report_misc_data_files(target_table='items')

        if self.light_summary or not self.quick:
            # generate a TAB-delimited text output file for bin summaries
            summary_of_bins = {}
            properties = ['total_length', 'num_contigs', 'N50', 'GC_content']

            if self.completeness_data_available:
                properties += ['percent_completion', 'percent_redundancy']

            if self.scg_taxonomy:
                properties += constants.levels_of_taxonomy

            for bin_name in self.summary['collection']:
                summary_of_bins[bin_name] = dict([(prop, self.summary['collection'][bin_name][prop]) for prop in properties])

            output_file_obj = self.get_output_file_handle(prefix='bins_summary.txt')
            utils.store_dict_as_TAB_delimited_file(summary_of_bins, None, headers=['bins'] + properties, file_obj=output_file_obj)

            # save merged matrices for bins x samples
            for table_name in self.summary['collection_profile_items']:
                d = {}
                for bin_id in self.collection_profile:
                    d[bin_id] = self.collection_profile[bin_id][table_name]

                output_file_obj = self.get_output_file_handle(sub_directory='bins_across_samples', prefix='%s.txt' % table_name)
                utils.store_dict_as_TAB_delimited_file(d, None, headers=['bins'] + sorted(self.p_meta['samples']), file_obj=output_file_obj)

            # merge and store matrices for hmm hits
            if self.non_single_copy_gene_hmm_data_available:
                for hmm_search_source in self.summary['meta']['hmm_items']:
                    # this is to keep numbers per hmm item:
                    d = {}

                    for bin_id in self.summary['meta']['bins']:
                        d[bin_id] = self.summary['collection'][bin_id]['hmms'][hmm_search_source]

                    output_file_obj = self.get_output_file_handle(sub_directory='bins_across_samples', prefix='%s.txt' % hmm_search_source, within='hmms')
                    utils.store_dict_as_TAB_delimited_file(d, None, headers=['bins'] + sorted(self.summary['meta']['hmm_items'][hmm_search_source]), file_obj=output_file_obj)

                # this is to keep number of hmm hits per bin:
                n = dict([(bin_id, {}) for bin_id in self.summary['meta']['bins']])
                for hmm_search_source in self.summary['meta']['hmm_items']:
                    for bin_id in self.summary['meta']['bins']:
                        n[bin_id][hmm_search_source] = sum(self.summary['collection'][bin_id]['hmms'][hmm_search_source].values())

                output_file_obj = self.get_output_file_handle(sub_directory='bins_across_samples', prefix='hmm_hit_totals.txt')
                utils.store_dict_as_TAB_delimited_file(n, None, headers=['bins'] + sorted(self.summary['meta']['hmm_items']), file_obj=output_file_obj)

            # store percent abundance of each bin
            if self.p_meta['blank']:
                self.summary['bin_percent_recruitment'] = None
                self.summary['bin_percent_abundance_items'] = None
            else:
                self.summary['bin_percent_recruitment'] = self.bin_percent_recruitment_per_sample
                self.summary['bin_percent_abundance_items'] = sorted(list(self.bin_percent_recruitment_per_sample.values())[0].keys())
                output_file_obj = self.get_output_file_handle(sub_directory='bins_across_samples', prefix='bins_percent_recruitment.txt')
                utils.store_dict_as_TAB_delimited_file(self.bin_percent_recruitment_per_sample,
                                                       None,
                                                       headers=['samples'] + sorted(self.collection_profile.keys()) + ['__splits_not_binned__'],
                                                       file_obj=output_file_obj)

        if self.reformat_contig_names:
            self.run.warning("You have asked anvi'o to reformat contig names for bins in the summary output. Which means, the original names "
                             "found in the contigs database and BAM files are no longer there in FASTA files (and hopefully all other relevant "
                             "files) for your bins. Instead, they are replaced to include the bin name, and they look very neat. Just to make "
                             "sure you have an idea how the name conversion looked like, anvi'o kept a copy of the conversion map for each bin "
                             "you can find under directoris stored under `bin_by_bin/` directory. Please be extra careful for your downstream "
                             "analyses to make sure this change will not break things.")

        if self.debug:
            import json
            print(json.dumps(self.summary, sort_keys=True, indent=4))

        self.index_html = SummaryHTMLOutput(self.summary, r=self.run, p=self.progress).generate(quick=self.quick or self.light_summary)


    def get_bins_ordered_by_completeness_and_size(self):
        if self.completeness_data_available:
            return [t[2] for t in sorted([(self.summary['collection'][bin]['percent_completion'], self.summary['collection'][bin]['total_length'], bin) for bin in self.summary['collection']], reverse=True)]
        else:
            return sorted(self.summary['collection'].keys())


class ContigSummarizer(SummarizerSuperClass):
    def __init__(self, contigs_db_path, run=run, progress=progress):
        self.contigs_db_path = contigs_db_path
        self.run = run
        self.progress = progress


    def get_contigs_db_info_dict(self, run=run, progress=progress, include_AA_counts=False, split_names=None, gene_caller_to_use=None):
        """Returns an info dict for a given contigs db.

           Please note that this function will only return gene calls made by `gene_caller_to_use`,
           but it will report other gene callers found in the contigs database, and how many genes
           were not reported. The client side should check for those to report to the user.
        """

        if not gene_caller_to_use:
            gene_caller_to_use = utils.get_default_gene_caller(self.contigs_db_path)

        args = argparse.Namespace(contigs_db=self.contigs_db_path)

        if split_names:
            args.split_names_of_interest = set(split_names)

        run = terminal.Run()
        progress = terminal.Progress()
        run.verbose = False
        progress.verbose = False

        c = ContigsSuperclass(args, r=run, p=progress)

        info_dict = {'path': self.contigs_db_path,
                     'gene_caller_ids': set([]),
                     'gene_caller': gene_caller_to_use}

        for key in c.a_meta:
            info_dict[key] = c.a_meta[key]

        gene_calls_from_other_gene_callers = Counter()
        impossible_gene_calls_missing_from_contigs_db = set([])

        # Two different strategies here depending on whether we work with a given set if split ids or
        # everything in the contigs database.
        def process_gene_call(g):
            if g not in c.genes_in_contigs_dict:
                impossible_gene_calls_missing_from_contigs_db.add(g)
                return

            gene_caller = c.genes_in_contigs_dict[g]['source']
            if gene_caller == gene_caller_to_use:
                info_dict['gene_caller_ids'].add(g)
            else:
                gene_calls_from_other_gene_callers[gene_caller] += 1

        if split_names:
            split_names = set(split_names)
            c.init_split_sequences()
            seq = ''.join([c.split_sequences[split_name]['sequence'] for split_name in split_names])
            for e in list(c.genes_in_splits.values()):
                if e['split'] in split_names:
                    process_gene_call(e['gene_callers_id'])

            info_dict['num_splits'] = len(split_names)
            info_dict['num_contigs'] = len(set([c.splits_basic_info[split_name]['parent'] for split_name in split_names]))
        else:
            c.init_contig_sequences()
            seq = ''.join([e['sequence'] for e in list(c.contig_sequences.values())])

            for g in c.genes_in_contigs_dict:
                process_gene_call(g)

        if len(gene_calls_from_other_gene_callers):
            run.info_single('PLEASE READ CAREFULLY. Contigs db info summary will not include %d gene calls that were '
                            'not identified by "%s", the default gene caller. Other gene calls found in this contigs '
                            'database include, %s. If you are more interested in gene calls in any of those, you should '
                            'indicate that through the `--gene-caller` parameter in your program.'
                                                                % (sum(gene_calls_from_other_gene_callers.values()),
                                                                   gene_caller_to_use,
                                                                   ', '.join(['%d gene calls by %s' % (tpl[1], tpl[0]) for tpl in gene_calls_from_other_gene_callers.items()])))

        if len(impossible_gene_calls_missing_from_contigs_db):
            self.progress.reset()
            self.run.warning(f"SOMETHING IMPOSSIBLE HAS HAPPENED: splits in your contigs database contains gene calls that "
                             f"are not found in the gene calls table. This really should not happen under any circumstance "
                             f"yet there were {len(impossible_gene_calls_missing_from_contigs_db)} of them in your database."
                             f"Anvi'o ignored those gene calls and is going to continue processing your data, but what you "
                             f"should be doing is to remove this contigs database, and start everything from scratch. There is "
                             f"something quite wrong with it. If you are curious, here are the gene calls in question: "
                             f"{', '.join([str(g) for g in impossible_gene_calls_missing_from_contigs_db])}", overwrite_verbose=True)



        info_dict['gene_calls_from_other_gene_callers'] = gene_calls_from_other_gene_callers
        info_dict['gc_content'] = seqlib.Composition(seq).GC_content
        info_dict['total_length'] = len(seq)

        info_dict['partial_gene_calls'] = set([])
        for gene_caller_id in info_dict['gene_caller_ids']:
            if c.genes_in_contigs_dict[gene_caller_id]['partial']:
                info_dict['partial_gene_calls'].add(gene_caller_id)

        info_dict['num_genes'] = len(info_dict['gene_caller_ids'])
        if info_dict['num_genes']:
            info_dict['avg_gene_length'] = numpy.mean([c.gene_lengths[gene_caller_id] for gene_caller_id in info_dict['gene_caller_ids']])
            info_dict['num_genes_per_kb'] = info_dict['num_genes'] * 1000.0 / info_dict['total_length']
        else:
            info_dict['avg_gene_length'], info_dict['num_genes_per_kb'] = 0.0, 0

        # get completeness / contamination estimates
        p_completion, p_redundancy, domain, domain_probabilities, info_text, results_dict = completeness.Completeness(self.contigs_db_path).get_info_for_splits(split_names if split_names else set(c.splits_basic_info.keys()))
        domain_confidence = domain_probabilities[domain] if domain else 0.0

        info_dict['hmm_sources_info'] = c.hmm_sources_info
        info_dict['percent_completion'] = p_completion
        info_dict['percent_redundancy'] = p_redundancy
        info_dict['scg_domain'] = domain
        info_dict['scg_domain_confidence'] = domain_confidence

        info_dict['hmms_for_scgs_were_run'] = True if len(results_dict) else False

        # lets get all amino acids used in all complete gene calls:
        if include_AA_counts:
            if split_names:
                AA_counts_dict = c.get_AA_counts_dict(split_names=split_names)
            else:
                AA_counts_dict = c.get_AA_counts_dict()

            info_dict['AA_counts'] = AA_counts_dict['AA_counts']
            info_dict['total_AAs'] = AA_counts_dict['total_AAs']


        missing_keys = [key for key in constants.essential_genome_info if key not in info_dict]
        if len(missing_keys):
            raise ConfigError("We have a big problem. I am reporting from get_contigs_db_info_dict. This function must "
                               "produce a dictionary that meets the requirements defined in the constants module of anvi'o "
                               "for 'essential genome info'. But when I look at the resulting dictionary this function is "
                               "about to return, I can see it is missing some stuff :/ This is not a user error, but it needs "
                               "the attention of an anvi'o developer. Here are the keys that should have been in the results "
                               "but missing: '%s'" % (', '.join(missing_keys)))

        return info_dict


    def get_summary_dict_for_assembly(self, gene_caller_to_use=None):
        """Returns a simple summary dict for a given contigs database"""

        self.progress.new('Contigs-db summary in progress')
        if not gene_caller_to_use:
            self.progress.update(f"Figuring out the gene caller to use for '{self.contigs_db_path}'")
            gene_caller_to_use = utils.get_default_gene_caller(self.contigs_db_path)


        run, progress = terminal.Run(), terminal.Progress()
        run.verbose, progress.verbose = False, False

        ######################################################################################################
        # Here we are doing something we generally avoid doing in anvi'o. Please read the next few lines
        # carefully :) The purpose of this section is to learn the gene and contig lenghts wihtout reading
        # the entirety of genes and contigs tables in a given contigs-db file (since they can be huge, and
        # reading them fully just to get counts and lengths can be quite wasteful and slow).
        ######################################################################################################
        # import things that are only relevant for this context where we will
        # use the power of direct access to contigs-db tables to avoid long wait times
        # when we just need simple summaries of the contigs-db contents.
        import anvio.tables as t

        # open contigs-db directly
        contigs_db = ContigsDatabase(self.contigs_db_path, run=run, progress=progress)
        try:
            # learn the project name
            self.progress.update('Learning the project name ...')
            project_name = contigs_db.meta['project_name']

            # get the gene count for the gene caller of interest.
            self.progress.update(f'Getting {project_name} gene counts for {gene_caller_to_use} ...')
            where_clause = f"source = '{gene_caller_to_use}'"
            num_genes = contigs_db.db.get_row_counts_from_table(t.genes_in_contigs_table_name, where_clause=where_clause)

            # get gene lengths for stats
            self.progress.update(f'Getting {project_name} gene lengths ...')
            gene_coords = contigs_db.db.get_some_columns_from_table(t.genes_in_contigs_table_name, 'start,stop', where_clause=where_clause)
            gene_lengths = [row[1] - row[0] for row in gene_coords]

            # get contig lenghts without reading the entire contigs table
            self.progress.update(f'Getting {project_name} contig lengths ...')
            contig_lengths = [row[1] for row in contigs_db.db.get_some_columns_from_table(t.contigs_info_table_name, 'contig,length')]
        except Exception as e:
            raise ConfigError(f"Something went wrong when anvi'o was trying to access {project_name} tables sneakily :/ Here "
                              f"is the error we got from the database engine: '{e}'. If you are seeing this message, please let "
                              f"an anvi'o developer know about it. Sorry & Thanks!")
        finally:
            contigs_db.disconnect()
        ######################################################################################################
        # End of the sneaky contigs-db access
        ######################################################################################################

        contig_lengths = sorted(contig_lengths, reverse=True)
        total_length = sum(contig_lengths)
        num_contigs = len(contig_lengths)
        contig_length_trimmed_mean = self.get_trimmed_mean(contig_lengths, fraction=0.1)

        if gene_lengths:
            avg_gene_length = numpy.mean(gene_lengths)
            min_gene_length = min(gene_lengths)
            max_gene_length = max(gene_lengths)
            trimmed_mean_gene_length = self.get_trimmed_mean(gene_lengths, fraction=0.1)
        else:
            avg_gene_length = min_gene_length = max_gene_length = trimmed_mean_gene_length = 0

        self.progress.update(f'Figuring out {project_name} HMM hits ...')
        # contig stats only need HMM counts, so skip expensive sequence recovery
        hmm = hmmops.SequencesForHMMHits(self.contigs_db_path, run=self.run, load_sequences=False)

        self.progress.update(f'Summarizing everything for {project_name} ...')
        summary = {}
        summary['project_name'] = project_name
        summary['total_length'] = total_length
        summary['num_genes'] = num_genes
        summary['avg_gene_length'] = avg_gene_length
        summary['avg_gene_length_trimmed_10pct'] = trimmed_mean_gene_length
        summary['min_gene_length'] = min_gene_length
        summary['max_gene_length'] = max_gene_length
        summary['gene_caller'] = gene_caller_to_use
        summary['num_contigs'] = num_contigs
        summary['contig_length_trimmed_mean_10pct'] = contig_length_trimmed_mean
        summary['n_values'] = self.calculate_N_values(contig_lengths, total_length, N=100)
        summary['contig_lengths'] = contig_lengths
        summary['gene_hit_counts_per_hmm_source'] = hmm.get_gene_hit_counts_per_hmm_source()
        summary['hmm_sources_for_SCGs'] = sorted([s for s in hmm.hmm_hits_info if hmm.hmm_hits_info[s]['search_type'] == 'singlecopy'])
        summary['num_genomes_per_SCG_source_dict'] = hmm.get_num_genomes_from_SCG_sources_dict()

        self.progress.end()

        return summary


    def calculate_N_values(self, contig_lengths, total_length, N=100):
        results = []

        temp_length = 0
        contigs_index = 0
        n_index = 1

        while n_index <= N:
            if (temp_length >= int(((total_length / N) * n_index))):
                results.append({
                        'num_contigs': contigs_index,
                        'length':      contig_lengths[contigs_index - 1]
                    })
                n_index += 1
            else:
                temp_length += contig_lengths[contigs_index]
                contigs_index += 1

        return results


    def get_trimmed_mean(self, values, fraction=0.1):
        """Return two-sided trimmed mean for a list of numeric values."""
        if not values:
            return 0

        values = sorted(values)
        trim = int(len(values) * fraction)
        if trim == 0:
            core = values
        else:
            core = values[trim:-trim] if trim < len(values) else []

        if not core:
            return 0

        return sum(core) / float(len(core))


class PanBin:
    def __init__(self, summary, bin_id, r=run, p=progress):
        self.summary = summary
        self.progress = p
        self.run = r

        if bin_id not in self.summary.bin_ids:
            raise ConfigError("Bin '%s' does not seem to be in this summary :/ These are the ones in it: %s." % (bin_id, ', '.join(self.summary.bin_ids)))

        self.bin_id = bin_id
        self.split_names = summary.collection_dict[self.bin_id]
        self.views = {}
        self.genomes = []

        self.num_gene_clusters = None
        self.num_genes_in_gene_clusters = None

        self.num_splits = len(self.split_names)

        # here we are subsetting views based on what gene clusters are available
        # in this particular bin.
        for view in self.summary.views:
            self.views[view] = {}
            self.views[view]['table_name'] = self.summary.views[view]['table_name']
            self.views[view]['header'] = self.summary.views[view]['header']
            self.views[view]['dict'] = {}

            for split_name in self.split_names:
                self.views[view]['dict'][split_name] = self.summary.views[view]['dict'][split_name]

            if not self.genomes:
                self.genomes = self.views[view]['header']

        if 'gene_cluster_frequencies' in self.views:
            self.num_gene_clusters = len(self.views['gene_cluster_frequencies']['dict'])
            self.num_genes_in_gene_clusters = sum([sum(x.values()) for x in self.views['gene_cluster_frequencies']['dict'].values()])


class Bin:
    def __init__(self, summary, bin_id, r=run, p=progress):
        self.summary = summary

        if not self.summary.initialized:
            raise ConfigError("The summary object you sent to the `Bin` class to make sense of the bin '%s' does "
                              "not seem to have been initialized. Anvi'o could have taken care of it for you, but "
                              "it will not (not only because anvi'o is implemented by mean people, but also it kinda "
                              "likes to be explicit about this kind of stuff). Please initialize your summary object "
                              "first." % (bin_id))

        if bin_id not in self.summary.bin_ids:
            raise ConfigError("Bin '%s' does not seem to be in this summary :/ These are the ones in it: %s." % (bin_id, ', '.join(self.summary.bin_ids)))

        self.bin_id = bin_id
        self.split_names = summary.collection_dict[self.bin_id]
        self.progress = p
        self.run = r

        self.across_samples = {}
        self.bin_profile = {}
        self.bin_info_dict = {'files': {}}

        # this dictionary will keep new contig names if the user asked contig names in the summary output
        # to be reformatted nicely
        self.contig_name_conversion_dict = {}

        # this will quickly populate self.contig_names, self.total_length, and self.num_contigs variables
        self.process_contigs(quick=True)

        self.output_directory = None
        self.contig_lengths = []

        # make sure all split_names in the collection is actually in the contigs database.
        # in collections stored in the contigs database, split_names that are not in the
        # oritinal contigs used to generate contigs database *may* end up in the
        # collections table. we gotta make sure we deal with them properly:
        missing_ids = [split_id for split_id in self.split_names if split_id not in self.summary.splits_basic_info]
        if len(missing_ids):
            for missing_id in missing_ids:
                self.split_names.remove(missing_id)

            self.run.warning('%d split id(s) in bin "%s" reported by collection "%s" is not found in the '
                             'contigs database and removed from the bin summary. If this does not make '
                             'any sense, you may need make sure everything is in order. The thing is, '
                             'sometimes external clustering results that are added to the contigs via '
                             '`anvi-populate-collections-table` may include split names that are not used '
                             'while the contigs database was generated.'
                                                % (len(missing_ids), bin_id, self.summary.collection_name))


        self.gene_caller_ids = self.get_gene_caller_ids()
        self.num_splits = len(self.split_names)

        # make these dicts avilable:
        self.gene_level_coverage_stats_dict = {}
        self.split_coverage_values_per_nt_dict = {}

        A = lambda x: self.summary.gene_level_coverage_stats_dict[gene_callers_id][sample_name][x]

        # populate gene coverage and detection dictionaries by subsetting them from the parent summary object
        if self.summary.gene_level_coverage_stats_dict:
            for gene_callers_id in self.gene_caller_ids:
                self.gene_level_coverage_stats_dict[gene_callers_id] = {}

                for sample_name in self.summary.p_meta['samples']:
                    self.gene_level_coverage_stats_dict[gene_callers_id][sample_name] = {'mean_coverage': A('mean_coverage'),
                                                                                         'detection': A('detection'),
                                                                                         'non_outlier_mean_coverage': A('non_outlier_mean_coverage'),
                                                                                         'non_outlier_coverage_std': A('non_outlier_coverage_std')}

                    if 'gene_coverage_values_per_nt' in self.summary.gene_level_coverage_stats_dict[gene_callers_id][sample_name]:
                        self.gene_level_coverage_stats_dict[gene_callers_id][sample_name]['gene_coverage_values_per_nt'] = A('gene_coverage_values_per_nt')
                        self.gene_level_coverage_stats_dict[gene_callers_id][sample_name]['non_outlier_positions'] = A('non_outlier_positions')

        # populate coverage values per nucleutide for the bin.
        if self.summary.split_coverage_values_per_nt_dict:
            for split_name in self.split_names:
                self.split_coverage_values_per_nt_dict[split_name] = self.summary.split_coverage_values_per_nt_dict[split_name]


    def create(self):
        self.create_bin_dir()

        self.process_contigs()

        self.store_sequences_for_hmm_hits()

        if self.summary.completeness_data_available:
            self.access_completeness_scores()

        if self.summary.non_single_copy_gene_hmm_data_available:
            self.summarize_hmm_hits()

        self.compute_basic_stats()

        self.recover_scg_taxonomy()

        self.store_genes_basic_info()

        self.store_gene_level_coverage_stats()

        self.store_profile_data()

        self.report_contig_name_conversion_dict()

        return self.bin_info_dict


    def create_bin_dir(self):
        self.progress.update('Creating the output directory ...')

        if not self.output_directory:
            self.progress.end()
            raise ConfigError('You called Bin.create() before setting an output directory. Anvio says "nope, thanks".')

        filesnpaths.gen_output_directory(self.output_directory)


    def access_completeness_scores(self):
        self.progress.update('Accessing completeness scores ...')

        p_completion, p_redundancy, domain, domain_probabilities, info_text, results_dict = self.summary.completeness.get_info_for_splits(set(self.split_names))
        domain_confidence = domain_probabilities[domain] if domain else 0.0

        self.bin_info_dict['completeness'] = results_dict

        self.bin_info_dict['percent_redundancy'] = p_redundancy
        self.bin_info_dict['percent_completion'] = p_completion
        self.bin_info_dict['scg_domain'] = domain
        self.bin_info_dict['scg_domain_confidence'] = domain_confidence

        for k in ['percent_redundancy', 'percent_completion']:
            self.store_data_in_file('%s.txt' % k, '%.4f' % self.bin_info_dict[k])

        self.store_data_in_file('scg_domain.txt', '%s' % self.bin_info_dict['scg_domain'])
        self.store_data_in_file('scg_domain_confidence.txt', '%.2f' % self.bin_info_dict['scg_domain_confidence'])


    def store_profile_data(self):
        if self.summary.quick or self.summary.light_summary:
            return

        self.progress.update('Storing profile data ...')

        for table_name in self.bin_profile:
            output_file_obj = self.get_output_file_handle('%s.txt' % table_name)
            utils.store_dict_as_TAB_delimited_file({table_name: self.bin_profile[table_name]}, None, headers=['bin'] + self.summary.p_meta['samples'], file_obj=output_file_obj)


    def report_contig_name_conversion_dict(self):
        if not self.summary.reformat_contig_names:
            return

        self.progress.update('Storing contig name conversion dict ...')

        output_file_obj = self.get_output_file_handle('contig-name-conversion-map.txt')
        utils.store_dict_as_TAB_delimited_file(self.contig_name_conversion_dict, None, headers=['original_contig_name', 'reformatted_contig_name'], file_obj=output_file_obj)


    def summarize_hmm_hits(self):
        """Make sense of everything there is to make sense of regarding hmm hits.

           Unfortunately this is *VERY* complicated. Here we try to make sense of any
           HMM collection with respect to nubmer of hits that happens to be in splits
           associated with this bin, and split - hit associations. This function fills
           all the information into self.bin_mm_profile_dict, and the process function
           up above later makes sense of all to generate files and matrices, as well as
           dictionaries to diplay part of this information in the interface.
        """

        info_dict = {}

        # lets limit our interest space into splits that are in our bin and have hmm hits from the get go:
        split_names_with_hmm_hits = [split_id for split_id in self.split_names if split_id in self.summary.hmm_searches_dict]

        for hmm_search_type, hmm_search_source in self.summary.hmm_searches_header:
            hmm_items = self.summary.hmm_sources_info[hmm_search_source]['genes']
            info_dict[hmm_search_source] = dict([(hmm_item, 0) for hmm_item in hmm_items])

            hits_in_splits = []
            # keep track of unique identifiers of hmm hits to not count a single hit that spans across multiple splits:
            unique_identifiers_seen = set([])

            for split_id in split_names_with_hmm_hits:
                for hmm_item, unique_identifier in self.summary.hmm_searches_dict[split_id][hmm_search_source]:
                    hits_in_splits.append((split_id, hmm_item, unique_identifier),)

                    if (unique_identifier in unique_identifiers_seen):
                        continue

                    unique_identifiers_seen.add(unique_identifier)
                    info_dict[hmm_search_source][hmm_item] += 1

            output_file_obj = self.get_output_file_handle('%s-hmm-hits.txt' % hmm_search_source)
            output_file_obj.write('contigs\thmm_profile\tunique_identifier\n')
            for item in hits_in_splits:
                output_file_obj.write('%s\n' % '\t'.join(item))
            output_file_obj.close()

        self.bin_info_dict['hmms'] = info_dict


    def get_gene_caller_ids(self):
        """Returns a set of gene caller ids in the bin.

        Because splits can be cut from arbitrary locations, we may have partial hits of genes in a bin.
        we don't want genes to appear in a bin more than once due to this, or end up appearing in
        two different bins just because one bin has a fraction of a gene. here we will build the
        genes_dict, which will contain every gene hit in all splits that are found in this genome
        bin.
        """

        genes_dict = {}

        for split_name in self.split_names:
            if split_name not in self.summary.split_name_to_genes_in_splits_entry_ids:
                continue

            for gene_entry_id in self.summary.split_name_to_genes_in_splits_entry_ids[split_name]:
                gene_call_in_split = self.summary.genes_in_splits[gene_entry_id]
                gene_callers_id = gene_call_in_split['gene_callers_id']

                if gene_callers_id in genes_dict:
                    genes_dict[gene_callers_id].append(gene_call_in_split)
                else:
                    genes_dict[gene_callers_id] = [gene_call_in_split]

        # here we have every gene hit in this bin stored in genes_dict. what we will do is to find gene
        # call ids for genes more than 90% of which apper to be in this bin (so nothing wil be reported for
        # a gene where only like 20% of it ended up in this bin).
        gene_callers_ids_for_complete_genes = set([])
        for gene_caller_id in genes_dict:
            if sum([x['percentage_in_split'] for x in genes_dict[gene_caller_id]]) > 90:
                gene_callers_ids_for_complete_genes.add(gene_caller_id)

        del genes_dict

        return gene_callers_ids_for_complete_genes


    def store_gene_level_coverage_stats(self):
        if self.summary.quick or self.summary.light_summary:
            return

        if not self.summary.gene_level_coverage_stats_dict:
            return

        self.progress.update('Storing gene coverages ...')

        headers = ['gene_callers_id'] + self.summary.p_meta['samples']

        for key, file_name in [('mean_coverage', 'gene_coverages.txt'),
                               ('detection', 'gene_detection.txt'),
                               ('non_outlier_mean_coverage', 'gene_non_outlier_coverages.txt'),
                               ('non_outlier_coverage_std', 'gene_non_outlier_coverage_stds.txt')]:
            # we will create a new dictionary here by subestting values of `key` from self.gene_level_coverage_stats_dict,
            # so we can store that information into `file_name`. magical stuff .. by us .. level 3000 wizards who can summon
            # inefficiency at most random places. SHUT UP.

            d = utils.get_values_of_gene_level_coverage_stats_as_dict(self.gene_level_coverage_stats_dict, key)

            utils.store_dict_as_TAB_delimited_file(d, None, headers=headers, file_obj=self.get_output_file_handle(file_name))


    def store_genes_basic_info(self):
        if self.summary.quick or self.summary.light_summary:
            return

        self.progress.update('Sorting out gene calls ...')

        d = {}

        headers = ['contig', 'start', 'stop', 'direction']
        header_items_for_gene_sequences = ['dna_sequence']
        if self.summary.report_aa_seqs_for_gene_calls:
            header_items_for_gene_sequences.append('aa_sequence')

        for gene_callers_id in self.gene_caller_ids:
            d[gene_callers_id] = {}
            # add sample independent information into `d`;
            for header in headers:
                if gene_callers_id not in self.summary.genes_in_contigs_dict:
                    progress.reset()
                    raise ConfigError("Bad news :( A very very rare error has occurred. A gene caller id found in your splits table "
                                      "is not occurring in the genes in contigs table of your contigs database. This is due to a "
                                      "rare migration error we discovered thanks to the following issue Jon Sanders filed: "
                                      "https://github.com/merenlab/anvio/issues/1596. If you are seeing this error please "
                                      "get in touch with us so we can help you recover from this.")

                d[gene_callers_id][header] = self.summary.genes_in_contigs_dict[gene_callers_id][header]

            # add functions if there are any:
            if len(self.summary.gene_function_call_sources):
                for source in self.summary.gene_function_call_sources:
                    if gene_callers_id not in self.summary.gene_function_calls_dict:
                        # this gene did not get any functional annotation
                        d[gene_callers_id][source] = ''
                        d[gene_callers_id][source + ' (ACCESSION)'] = ''
                        continue

                    if self.summary.gene_function_calls_dict[gene_callers_id][source]:
                        d[gene_callers_id][source + ' (ACCESSION)'] = self.summary.gene_function_calls_dict[gene_callers_id][source][0]
                        d[gene_callers_id][source] = self.summary.gene_function_calls_dict[gene_callers_id][source][1]
                    else:
                        d[gene_callers_id][source + ' (ACCESSION)'] = ''
                        d[gene_callers_id][source] = ''

            # finally add the dna and amino acid sequence for gene calls:
            contig = self.summary.genes_in_contigs_dict[gene_callers_id]['contig']
            start = self.summary.genes_in_contigs_dict[gene_callers_id]['start']
            stop = self.summary.genes_in_contigs_dict[gene_callers_id]['stop']

            dna_sequence = self.summary.contig_sequences[contig]['sequence'][start:stop]
            if self.summary.genes_in_contigs_dict[gene_callers_id]['direction'] == 'r':
                dna_sequence = utils.rev_comp(dna_sequence)

            d[gene_callers_id]['dna_sequence'] = dna_sequence

            # if the user asked for it, report amino acid sequences as well
            if self.summary.report_aa_seqs_for_gene_calls:
                try:
                    d[gene_callers_id]['aa_sequence'] = utils.get_translated_sequence_for_gene_call(dna_sequence, gene_callers_id)
                except:
                    d[gene_callers_id]['aa_sequence'] = ''

        output_file_obj = self.get_output_file_handle('gene_calls.txt')

        if self.summary.gene_function_call_sources:
            sources = [[source, source + ' (ACCESSION)'] for source in self.summary.gene_function_call_sources]
            headers = ['gene_callers_id'] + headers + [item for sublist in sources for item in sublist] + header_items_for_gene_sequences
        else:
            headers = ['gene_callers_id'] + headers + header_items_for_gene_sequences

        if self.summary.reformat_contig_names:
            for gene_callers_id in d:
                reformatted_contig_name = self.contig_name_conversion_dict[d[gene_callers_id]['contig']]['reformatted_contig_name']
                d[gene_callers_id]['contig'] = reformatted_contig_name

        self.progress.update('Storing genes basic info ...')
        utils.store_dict_as_TAB_delimited_file(d, None, headers=headers, file_obj=output_file_obj)

        self.bin_info_dict['genes'] = {'num_genes_found': len(self.gene_caller_ids)}


    def store_sequences_for_hmm_hits(self):
        if self.summary.quick or self.summary.light_summary:
            return

        s = SequencesForHMMHits(self.summary.contigs_db_path, split_names_of_interest=self.split_names, progress=progress_quiet, bin_name=self.bin_id)
        hmm_sequences_dict = s.get_sequences_dict_for_hmm_hits_in_splits({self.bin_id: self.split_names})

        if self.summary.reformat_contig_names:
            for entry_id in hmm_sequences_dict:
                reformatted_contig_name = self.contig_name_conversion_dict[hmm_sequences_dict[entry_id]['contig']]['reformatted_contig_name']
                hmm_sequences_dict[entry_id]['contig'] = reformatted_contig_name

        single_copy_gene_hmm_sources = [hmm_search_source for hmm_search_type, hmm_search_source in self.summary.hmm_searches_header]
        non_single_copy_gene_hmm_sources = self.summary.completeness.sources

        for hmm_search_source in single_copy_gene_hmm_sources + non_single_copy_gene_hmm_sources:
            filtered_hmm_sequences_dict = utils.get_filtered_dict(hmm_sequences_dict, 'source', set([hmm_search_source]))

            output_file_obj = self.get_output_file_handle('%s-hmm-sequences.txt' % hmm_search_source, key=hmm_search_source)

            for gene_unique_id in filtered_hmm_sequences_dict:
                header, sequence = s.get_FASTA_header_and_sequence_for_gene_unique_id(hmm_sequences_dict, gene_unique_id)
                output_file_obj.write('>%s\n%s\n' % (header, sequence))


    def process_contigs(self, quick=False):
        """Storing contig sequences.

           This is not an easy problem. We split contigs into smaller sequences at the beginning. Only
           a part of a given contig may be used during the binning process. On the other hand we can't
           simply store sequences of splits, whenever possible, we must store the entire sequence of
           the contig (only if all splits are selected from a contig in to the same bin). So, this
           function first identifies all splits coming from the same parent, then identifies sequential
           blocks of splits (see `SequentialBlocks` class), then checks whether all splits of a given
           contig is included in the bin. If that is the case, it puts the contig as a single entry,
           witht he identical FASTA id to the original contigs in the assembly file. Otherwise it appends
           `_partial_X_Y` to the FASTA id, X and Y being the start and stop positions.
        """

        self.contig_names = set([self.summary.splits_basic_info[split_name]['parent'] for split_name in self.summary.splits_basic_info if split_name in self.split_names])
        self.total_length = sum([self.summary.splits_basic_info[split_name]['length'] for split_name in self.summary.splits_basic_info if split_name in self.split_names])
        self.num_contigs = len(self.contig_names)

        self.bin_info_dict['total_length'] = self.total_length
        self.bin_info_dict['contig_names'] = self.contig_names
        self.bin_info_dict['num_contigs'] = len(self.contig_names)

        if self.summary.quick or self.summary.light_summary or quick:
            return

        self.progress.update('Creating the FASTA file ...')

        # store original split names:
        self.store_data_in_file('original_split_names.txt', '\n'.join(self.split_names))

        fasta_file = self.get_output_file_handle('contigs.fa')
        fasta_file.write(self.get_bin_sequence())
        fasta_file.close()

        self.store_data_in_file('num_contigs.txt', '%d' % self.bin_info_dict['num_contigs'])
        self.store_data_in_file('total_length.txt', '%d' % self.bin_info_dict['total_length'])


    def get_bin_sequence(self):
        output = ""

        # this dict will keep all the contig ids found in this bin with split names ordered:
        contigs_represented = utils.get_contigs_splits_dict(self.split_names, self.summary.splits_basic_info)

        # now it is time to go through each contig found in contigs_represented to
        # figure out what fraction of the contig is in fact in this bin
        contig_name_counter = 1
        for contig_name in contigs_represented:
            splits_order = list(contigs_represented[contig_name].keys())

            # this is critical: sequential_blocks is a list of one ore more lists, where each item of this list
            # describes a range of splits that follow each other to represent a coherent
            # chunk of the parent sequence (if all splits from a contig is selected into this bin,
            # then there would be one list item that spans across the entire contig):
            sequential_blocks = ccollections.GetSequentialBlocksOfSplits(splits_order).process()

            for sequential_block in sequential_blocks:
                first_split = contigs_represented[contig_name][sequential_block[0]]
                last_split = contigs_represented[contig_name][sequential_block[-1]]

                contig_sequence_start_in_splits = self.summary.splits_basic_info[first_split]['start']
                contig_sequence_end_in_splits = self.summary.splits_basic_info[last_split]['end']

                # so this much of the contig is represented by its splits:
                total_contig_length_in_splits = contig_sequence_end_in_splits - contig_sequence_start_in_splits

                # and this is is actual length:
                contig_sequence_length = self.summary.contigs_basic_info[contig_name]['length']

                if contig_sequence_length == total_contig_length_in_splits:
                    # the entireity of the contig is represented!
                    appendix = ''
                else:
                    appendix = '_partial_%d_%d' % (contig_sequence_start_in_splits, contig_sequence_end_in_splits)

                sequence = ''
                for split_order in sequential_block:
                    sequence += self.summary.split_sequences[contigs_represented[contig_name][split_order]]['sequence']

                if self.summary.reformat_contig_names:
                    reformatted_contig_name = '%s_contig_%06d' % (self.bin_id, contig_name_counter)
                    self.contig_name_conversion_dict[contig_name] = {'reformatted_contig_name': reformatted_contig_name}
                else:
                    reformatted_contig_name = contig_name

                fasta_id = reformatted_contig_name + appendix
                self.contig_lengths.append(len(sequence))

                output += '>%s\n' % fasta_id
                output += '%s\n' % textwrap.fill(sequence, 80, break_on_hyphens=False)

            contig_name_counter += 1

        return output


    def recover_scg_taxonomy(self):
        self.bin_info_dict['scg_taxonomy'] = None
        self.bin_info_dict['scg_taxonomy_simple'] = None

        if self.summary.quick or not self.summary.a_meta['scg_taxonomy_was_run']:
            return

        self.progress.update('Filling in taxonomy info ...')

        scg_taxonomy_dict = self.summary.scg_taxonomy.estimate_for_list_of_splits(self.split_names, bin_name=self.bin_id)
        self.bin_info_dict['scg_taxonomy_dict'] = scg_taxonomy_dict

        self.bin_info_dict['scg_taxonomy_simple'] = 'N/A'
        for level in constants.levels_of_taxonomy[::-1]:
            if scg_taxonomy_dict['consensus_taxonomy'][level]:
                self.bin_info_dict['scg_taxonomy_simple'] = scg_taxonomy_dict['consensus_taxonomy'][level]
                break

        for level in constants.levels_of_taxonomy:
            self.bin_info_dict[level] = scg_taxonomy_dict['consensus_taxonomy'][level]

        scg_taxonomy_output_headers = ['gene_callers_id', 'gene_name', 'percent_identity', 'supporting_consensus'] + constants.levels_of_taxonomy
        scg_taxonomy_output = self.get_output_file_handle('scg_taxonomy_details.txt', just_the_path=True)
        utils.store_dict_as_TAB_delimited_file(scg_taxonomy_dict['scgs'], scg_taxonomy_output, headers=scg_taxonomy_output_headers)


    def compute_basic_stats(self):
        self.progress.update('Computing basic stats ...')

        self.bin_info_dict['N50'] = utils.get_N50(self.contig_lengths)
        self.bin_info_dict['GC_content'] = numpy.mean([self.summary.splits_basic_info[split_id]['gc_content'] for split_id in self.split_names]) * 100

        self.store_data_in_file('N50.txt', '%d' % self.bin_info_dict['N50'] if self.bin_info_dict['N50'] else 'NA')
        self.store_data_in_file('GC_content.txt', '%.4f' % self.bin_info_dict['GC_content'])


    def get_output_file_handle(self, prefix='output.txt', overwrite=False, key=None, just_the_path=False):
        file_path = os.path.join(self.output_directory, '%s-%s' % (self.bin_id, prefix))

        if os.path.exists(file_path) and not overwrite:
            raise ConfigError('get_output_file_handle: well, this file already exists: "%s"' % file_path)

        if not key:
            key = prefix.split('.')[0].replace('-', '_')

        self.bin_info_dict['files'][key] = file_path[len(self.summary.output_directory):].strip('/')

        return file_path if just_the_path else open(file_path, 'w')


    def store_data_in_file(self, output_file_name_posfix, content):
        output_file_obj = self.get_output_file_handle(output_file_name_posfix)
        output_file_obj.write('%s\n' % content)
        output_file_obj.close()
