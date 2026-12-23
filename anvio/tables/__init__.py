""" Table schemas for databases."""

from anvio.constants import codons, nucleotides, essential_genome_info, TRNA_FEATURE_NAMES

import itertools

__copyright__ = "Copyleft 2015-2024, The Anvi'o Project (http://anvio.org/)"
__credits__ = []
__license__ = "GPL 3.0"
__maintainer__ = "A. Murat Eren"
__email__ = "a.murat.eren@gmail.com"

####################################################################################################
# EXTREMELY IMPORTANT NOTE: If you need to change the version number of any anvi'o database
# due to changes in the table structure, you need to visit the file `anvio/versions.py `
####################################################################################################

####################################################################################################
#
#     TABLE DESCRIPTIONS SPECIFIC FOR THE PAN DATABASE (THE REST COMES FROM THE PROFILE DATABASE)
#
####################################################################################################

pan_gene_clusters_table_name           = 'gene_clusters'
pan_gene_clusters_table_structure      = ['gene_caller_id', 'gene_cluster_id', 'genome_name', 'alignment_summary']
pan_gene_clusters_table_types          = [    'numeric'   ,      'str'       ,     'str'    ,        'str'       ]

pan_reaction_network_reactions_table_name        = 'pan_reaction_network_reactions'
pan_reaction_network_reactions_table_structure   = ['modelseed_reaction_id', 'modelseed_reaction_name', 'ko_kegg_reaction_source', 'ko_ec_number_source', 'other_kegg_reaction_ids', 'other_ec_numbers', 'metabolite_modelseed_ids', 'stoichiometry', 'compartments', 'reversibility']
pan_reaction_network_reactions_table_types       = [         'text'        ,            'text'        ,          'text'          ,         'text'       ,         'text'           ,       'text'      ,           'text'          ,      'text'    ,     'text'    ,      'bool'    ]

pan_reaction_network_metabolites_table_name      = 'pan_reaction_network_metabolites'
pan_reaction_network_metabolites_table_structure = ['modelseed_compound_id', 'modelseed_compound_name', 'kegg_aliases', 'formula', 'charge' , 'smiles']
pan_reaction_network_metabolites_table_types     = [         'text'        ,           'text'         ,     'text'    ,   'text' , 'numeric',  'text' ]

pan_reaction_network_kegg_table_name             = 'pan_reaction_network_kegg'
pan_reaction_network_kegg_table_structure        = ['kegg_id', 'name', 'modules', 'pathways', 'brite_categorization']
pan_reaction_network_kegg_table_types            = [ 'text'  , 'text',  'text'  ,   'text'  ,         'text'        ]

####################################################################################################
#
#     TABLE DESCRIPTIONS SPECIFIC FOR THE PAN GRAP DB
#
####################################################################################################

pan_graph_nodes_table_name           = 'pan_graph_nodes'
pan_graph_nodes_table_structure      = ['node_id', 'node_type', 'region_id', 'gene_cluster_id', 'gene_calls_json', 'synteny_position_json', 'node_x' , 'node_y' , 'alignment_summary', 'component_id']
pan_graph_nodes_table_types          = [  'str'  ,    'str'   ,    'str'   ,       'str'      ,       'str'      ,          'str'         , 'numeric', 'numeric',        'str'       ,     'str'     ]

pan_graph_edges_table_name           = 'pan_graph_edges'
pan_graph_edges_table_structure      = ['edge_id', 'source', 'target', 'weight' , 'genomes_json']
pan_graph_edges_table_types          = [  'str'  ,   'str' ,   'str' , 'numeric',     'str'      ]

pan_graph_regions_table_name         = 'pan_graph_regions'
pan_graph_regions_table_structure    = ['component_id', 'region_id', 'region_type', 'x_min'  , 'x_max'  , 'num_synteny_gene_clusters', 'num_gene_clusters', 'num_gene_calls', 'num_genomes', 'max_expansion', 'min_expansion', 'expansion_log', 'num_covering_syngcs', 'complexity', 'diversity', 'num_genomes_present', 'weight' , 'composite_variability_score_geometric', 'composite_variability_score_arithmetic']
pan_graph_regions_table_types        = [    'str'     ,    'str'   ,     'str'    , 'numeric', 'numeric',          'numeric'         ,      'numeric'     ,    'numeric'    ,   'numeric'  ,    'numeric'   ,    'numeric'   ,    'numeric'   ,       'numeric'      ,  'numeric'  ,  'numeric' ,       'numeric'      , 'numeric',               'numeric'                ,                'numeric']

pan_graph_genome_distances_table_name      = 'pan_graph_genome_distances'
pan_graph_genome_distances_table_structure = ['genome_a', 'genome_b', 'distance']
pan_graph_genome_distances_table_types     = [   'str'  ,    'str'  , 'numeric' ]

####################################################################################################
#
#     TABLE DESCRIPTIONS FOR THE CONTIGS DATABASE
#
####################################################################################################


contig_sequences_table_name            = 'contig_sequences'
contig_sequences_table_structure       = ['contig', 'sequence']
contig_sequences_table_types           = [  'str' ,   'str'   ]

contigs_info_table_name                = 'contigs_basic_info'
contigs_info_table_structure           = ['contig', 'length' , 'gc_content', 'num_splits']
contigs_info_table_types               = [  'str' , 'numeric',   'numeric' ,   'numeric' ]

splits_info_table_name                 = 'splits_basic_info'
splits_info_table_structure            = ['split', 'order_in_parent' , 'start' ,  'end'  , 'length' , 'gc_content', 'gc_content_parent', 'parent' ]
splits_info_table_types                = ['text' ,     'numeric     ','numeric','numeric', 'numeric',   'numeric' ,      'numeric'     ,  'text'  ]


# following tables deal with open reading frames found in contigs by a gene caller (such as prodigal), and their functional annotations and stuff.

genes_in_contigs_table_name             = 'genes_in_contigs'
genes_in_contigs_table_structure        = ['gene_callers_id', 'contig', 'start' , 'stop'  , 'direction', 'partial', 'call_type', 'source', 'version']
genes_in_contigs_table_types            = [    'numeric'    ,  'text' ,'numeric','numeric',   'text'   , 'numeric',  'numeric' ,  'text' ,   'text' ]

genes_in_splits_table_name             = 'genes_in_splits'
genes_in_splits_table_structure        = ['split', 'gene_callers_id', 'start_in_split', 'stop_in_split', 'percentage_in_split']
genes_in_splits_table_types            = [ 'text',      'numeric'   ,    'numeric'    ,    'numeric'   ,       'numeric'      ]

gene_amino_acid_sequences_table_name      = 'gene_amino_acid_sequences'
gene_amino_acid_sequences_table_structure = ['gene_callers_id', 'sequence']
gene_amino_acid_sequences_table_types     = [     'numeric'   ,   'text'  ]

gene_function_calls_table_name         = 'gene_functions'
gene_function_calls_table_structure    = ['gene_callers_id', 'source', 'accession', 'function', 'e_value']
gene_function_calls_table_types        = [    'numeric'    ,  'text' ,    'text'  ,   'text'  , 'numeric']

reaction_network_reactions_table_name        = 'reaction_network_reactions'
reaction_network_reactions_table_structure   = ['modelseed_reaction_id', 'modelseed_reaction_name', 'ko_kegg_reaction_source', 'ko_ec_number_source', 'other_kegg_reaction_ids', 'other_ec_numbers', 'metabolite_modelseed_ids', 'stoichiometry', 'compartments', 'reversibility']
reaction_network_reactions_table_types       = [         'text'        ,            'text'        ,           'text'         ,         'text'       ,           'text'         ,       'text'      ,          'text'           ,      'text'    ,     'text'    ,      'bool'    ]

reaction_network_metabolites_table_name      = 'reaction_network_metabolites'
reaction_network_metabolites_table_structure = ['modelseed_compound_id', 'modelseed_compound_name', 'kegg_aliases', 'formula', 'charge' , 'smiles']
reaction_network_metabolites_table_types     = [         'text'        ,           'text'         ,     'text'    ,   'text' , 'numeric',  'text' ]

reaction_network_kegg_table_name             = 'reaction_network_kegg'
reaction_network_kegg_table_structure        = ['kegg_id', 'name', 'modules', 'pathways', 'brite_categorization']
reaction_network_kegg_table_types            = [ 'text'  , 'text',  'text'  ,   'text'  ,         'text'        ]

taxon_names_table_name                 = 'taxon_names'
taxon_names_table_structure            = ['taxon_id', "t_phylum", "t_class", "t_order", "t_family", "t_genus", "t_species"]
taxon_names_table_types                = [ 'numeric',   'text'  ,  'text'  ,  'text'  ,  'text'   ,  'text'  ,   'text'   ]

splits_taxonomy_table_name             = 'splits_taxonomy'
splits_taxonomy_table_structure        = ['split', 'taxon_id',]
splits_taxonomy_table_types            = [ 'text',  'numeric',]

genes_taxonomy_table_name              = 'genes_taxonomy'
genes_taxonomy_table_structure         = ['gene_callers_id', 'taxon_id',]
genes_taxonomy_table_types             = [    'numeric'    ,  'numeric',]

hmm_hits_info_table_name               = 'hmm_hits_info'
hmm_hits_info_table_structure          = ['source', 'ref' , 'search_type', 'domain', 'genes']
hmm_hits_info_table_types              = [ 'text' , 'text',    'text'    ,  'text' , 'text' ]       # This one here is the id that apper as in gene_calls table
                                                                                         #         /
hmm_hits_table_name                    = 'hmm_hits'                                      # _______|_______
hmm_hits_table_structure               = ['entry_id', 'source', 'gene_unique_identifier', 'gene_callers_id', 'gene_name', 'gene_hmm_id', 'e_value']
hmm_hits_table_types                   = [ 'numeric',  'text' ,          'text'         ,      'numeric'   ,   'text'   ,     'text'   , 'numeric']

hmm_hits_splits_table_name             = 'hmm_hits_in_splits'
hmm_hits_splits_table_structure        = ['hmm_hit_entry_id', 'split', 'percentage_in_split', 'source']
hmm_hits_splits_table_types            = [     'numeric'    ,  'text',       'numeric'      ,  'text' ]

scg_taxonomy_table_name                = 'scg_taxonomy'
scg_taxonomy_table_structure           = ['gene_callers_id', 'gene_name', 'accession', 'percent_identity', 't_domain', "t_phylum", "t_class", "t_order", "t_family", "t_genus", "t_species"]
scg_taxonomy_table_types               = [    'numeric'    ,    'text'  ,    'text'  ,       'text'      ,   'text'  ,   'text'  ,   'text' ,  'text'  ,   'text'  ,   'text' ,   'text'   ]

trna_taxonomy_table_name                = 'trna_taxonomy'
trna_taxonomy_table_structure           = ['gene_callers_id', 'amino_acid', 'anticodon', 'accession', 'percent_identity', 't_domain', "t_phylum", "t_class", "t_order", "t_family", "t_genus", "t_species"]
trna_taxonomy_table_types               = [    'numeric'    ,    'text'   ,    'text'  ,    'text'  ,       'text'      ,   'text'  ,   'text'  ,   'text' ,  'text'  ,   'text'  ,   'text' ,   'text'   ]

contig_classification_table_name        = 'contig_classification'
contig_classification_table_structure   = ['contig', 'class', 'source', 'tool_classification', 'confidence']
contig_classification_table_types       = [ 'text' ,'numeric', 'text',        'text'          ,   'text'   ]

nt_position_info_table_name            = 'nt_position_info'
nt_position_info_table_structure       = ['contig_name', 'position_info']
nt_position_info_table_types           = [    'str'    ,      'blob'    ]

nucleotide_additional_data_table_name      = 'nucleotide_additional_data'
nucleotide_additional_data_table_structure = ['item_name', 'data_key', 'data_value', 'data_type', 'data_group']
nucleotide_additional_data_table_types     = [   'text'  ,   'text'  ,    'text'   ,    'text'  ,    'text'   ]

amino_acid_additional_data_table_name      = 'amino_acid_additional_data'
amino_acid_additional_data_table_structure = ['item_name', 'data_key', 'data_value', 'data_type', 'data_group']
amino_acid_additional_data_table_types     = [   'text'  ,   'text'  ,    'text'   ,    'text'  ,    'text'   ]

gene_level_coverage_stats_table_name      = 'gene_level_coverage_stats'
gene_level_coverage_stats_table_structure = ['gene_callers_id', 'sample_name', 'mean_coverage', 'detection', 'non_outlier_mean_coverage', 'non_outlier_coverage_std', 'gene_coverage_values_per_nt', 'non_outlier_positions']
gene_level_coverage_stats_table_types     = [    'numeric'    ,     'text'   ,    'numeric'   ,  'numeric' ,         'numeric'          ,          'numeric'        ,             'blob'           ,          'blob'        ]

gene_level_normalized_coverages_table_name      = 'gene_level_normalized_coverages'
gene_level_normalized_coverages_table_structure = ['gene_callers_id', 'sample_name', 'log1p', 'cov_per_million', 'zscore_raw', 'zscore_log1p', 'zscore_cov_per_million']
gene_level_normalized_coverages_table_types     = [    'numeric'    ,    'text'    , 'numeric',     'numeric'    ,   'numeric' ,    'numeric'  ,          'numeric'      ]

####################################################################################################
#
#     ADDITIONAL TABLE DESCRIPTIONS FOR THE TRNASEQ VARIANT OF THE CONTIGS DATABASE
#
####################################################################################################

trna_seed_feature_table_name            = 'trna_feature'
trna_seed_feature_table_structure       = ['gene_callers_id'] + list(itertools.chain(*zip([f + '_start' for f in TRNA_FEATURE_NAMES[: -1]], [f + '_stop' for f in TRNA_FEATURE_NAMES[: -1]]))) + ['alpha_start', 'alpha_stop', 'beta_start', 'beta_stop']
trna_seed_feature_table_types           = ['gene_callers_id'] + ['str'] * len(TRNA_FEATURE_NAMES[: -1]) * 2                                                                                    + ['numeric'    , 'numeric'   , 'numeric'   , 'numeric']

trna_gene_hits_table_name               = 'trna_gene_hits'
trna_gene_hits_table_structure          = ['entry_id', 'seed_gene_callers_id', 'seed_contig_name', 'gene_contigs_db_project_name', 'gene_contigs_db_hash', 'gene_contig_name', 'profile_db_sample_id', 'collection_name', 'bin_id', 'gene_gene_callers_id', 'decoded_amino_acid', 'anticodon', 'gene_start_in_contig', 'gene_stop_in_contig', 'trnascan_score', 'gene_sequence', 'mismatch', 'bitscore', 'seed_alignment_start', 'gene_alignment_start', 'gene_alignment_stop', 'unmodified_nucleotides']
trna_gene_hits_table_types              = ['numeric' , 'numeric'             , 'text'            , 'text'                        , 'text'                , 'text'            , 'text'                , 'text'           , 'text'  , 'numeric'             , 'text'              , 'text'     , 'numeric'             , 'numeric'            , 'numeric'       , 'text'         , 'numeric' , 'numeric' , 'numeric'             , 'numeric'             , 'numeric'            , 'text']


####################################################################################################
#
#     TABLE DESCRIPTIONS FOR THE PROFILE DATABASE
#
####################################################################################################

item_orders_table_name               = 'item_orders'
item_orders_table_structure          = ['name', 'type', 'data', 'additional']
item_orders_table_types              = ['text', 'text', 'text',    'text'   ]

item_additional_data_table_name      = 'item_additional_data'
item_additional_data_table_structure = ['item_name', 'data_key', 'data_value', 'data_type', 'data_group']
item_additional_data_table_types     = [   'text'  ,   'text'  ,    'text'   ,    'text'  ,    'text'   ]

layer_orders_table_name              = 'layer_orders'
layer_orders_table_structure         = ['data_key', 'data_type', 'data_value']
layer_orders_table_types             = [  'text'  ,    'text'  ,    'text'   ]

layer_additional_data_table_name      = 'layer_additional_data'
layer_additional_data_table_structure = ['item_name', 'data_key', 'data_value', 'data_type', 'data_group']
layer_additional_data_table_types     = [   'text'  ,   'text'  ,    'text'   ,    'text'  ,    'text'   ]

states_table_name                    = 'states'
states_table_structure               = ['name', 'content', 'last_modified']
states_table_types                   = ['text',  'text'  ,      'text'    ]

variable_codons_table_name           = 'variable_codons'
variable_codons_table_structure      = ['sample_id', 'corresponding_gene_call', 'codon_order_in_gene', 'reference', 'departure_from_reference', 'coverage'] + codons
variable_codons_table_types          = [   'text'  ,        'numeric'         ,       'numeric'      ,    'text'  ,          'numeric'        , 'numeric' ] + ['numeric'] * len(codons)

variable_nts_table_name              = 'variable_nucleotides'
variable_nts_table_structure         = ['sample_id', 'split_name',   'pos'  , 'pos_in_contig', 'corresponding_gene_call', 'in_noncoding_gene_call', 'in_coding_gene_call', 'base_pos_in_codon', 'codon_order_in_gene', 'coverage', 'cov_outlier_in_split', 'cov_outlier_in_contig', 'departure_from_reference', 'competing_nts', 'reference'] + nucleotides
variable_nts_table_types             = [   'text'  ,    'text'   , 'numeric',    'numeric'   ,        'numeric'         ,       'numeric'         ,     'numeric'        ,       'numeric'    ,       'numeric'      , 'numeric' ,          'bool'       ,          'bool'        ,          'numeric'        ,      'text'    ,    'text'  ] + ['numeric'] * len(nucleotides)

indels_table_name                    = 'indels'
indels_table_structure               = ['sample_id', 'split_name', 'pos'    , 'pos_in_contig', 'corresponding_gene_call', 'in_noncoding_gene_call', 'in_coding_gene_call' , 'base_pos_in_codon', 'codon_order_in_gene', 'cov_outlier_in_split', 'cov_outlier_in_contig', 'reference', 'type', 'sequence', 'length' , 'count'  , 'coverage']
indels_table_types                   = ['text'     , 'text'      , 'integer', 'integer'      , 'integer'                , 'integer'               , 'integer'             , 'integer'          , 'integer'            , 'integer'             , 'integer'              , 'text'     , 'text', 'text'    , 'integer', 'integer', 'integer']

views_table_name                     = 'views'
views_table_structure                = ['view_id', 'target_table']
views_table_types                    = [  'str'  ,      'str'    ]

# names of view tables are automatically generated as a function of the atomic data
# generated by anvi-profiler. a list of current data items turned into view tables
# can be found in `constants.essential_data_fields_for_anvio_profiles`
view_table_structure = ['item', 'layer',  'value' ]
view_table_types     = ['text', 'text' , 'numeric']

zero_coverage_splits_table_name       = 'zero_coverage_splits'
zero_coverage_splits_table_structure  = ['item', 'layer']
zero_coverage_splits_table_types      = ['text', 'text' ]

zero_coverage_contigs_table_name      = 'zero_coverage_contigs'
zero_coverage_contigs_table_structure = ['item', 'layer']
zero_coverage_contigs_table_types     = ['text', 'text' ]

# the number of reads per split and per contig are stored in tables that follow the same structure as
# view tables, but they are not meant to be displayed. we also need a table to store
# the splits for which all mapped reads are mostly aligning to other splits, meaning that no reads
# get assigned to them (ie, they have a read count of 0) since these are not included in the
# zero_coverage_splits table above
num_reads_splits_table_name  = 'num_reads_splits'
num_reads_contigs_table_name = 'num_reads_contigs'

zero_read_splits_table_name      = 'zero_read_splits'
zero_read_splits_table_structure = ['item', 'layer']
zero_read_splits_table_types     = ['text', 'text' ]

protein_abundances_table_name        = 'protein_abundances'
protein_abundances_table_structure   = ['protein_id', 'reference_source', 'reference_id', 'sample_name', 'abundance_value']
protein_abundances_table_types       = [  'numeric' ,       'text'      ,     'text'    ,     'text'   ,     'numeric'    ]

metabolite_abundances_table_name      = 'metabolite_abundances'
metabolite_abundances_table_structure = ['reference_source', 'reference_id', 'sample_name', 'abundance_value']
metabolite_abundances_table_types     = [      'text'      ,     'text'    ,     'text'   ,     'numeric'    ]

####################################################################################################
#
#     DESCRIPTIONS FOR TABLES THAT ARE BOTH IN CONTIGS and PROFILE DATABASES
#
####################################################################################################

collections_info_table_name           = 'collections_info'
collections_info_table_structure      = ['collection_name', 'num_splits', 'num_bins', 'bin_names']
collections_info_table_types          = [      'text'     ,  'numeric'  ,  'numeric',    'text'  ]

collections_bins_info_table_name      = 'collections_bins_info'
collections_bins_info_table_structure = ['collection_name', 'bin_name', 'source', 'html_color']
collections_bins_info_table_types     = [      'text'     ,   'text'  ,  'text' ,    'text'   ]

collections_contigs_table_name        = 'collections_of_contigs'
collections_contigs_table_structure   = ['collection_name', 'contig', 'bin_name']
collections_contigs_table_types       = [      'text'     ,  'text' ,   'text'  ]

collections_splits_table_name         = 'collections_of_splits'
collections_splits_table_structure    = ['collection_name', 'split', 'bin_name']
collections_splits_table_types        = [      'text'     , 'text' ,   'text'  ]


####################################################################################################
#
#     TABLE DESCRIPTIONS FOR THE PROFILE AUXILIARY COVERAGE DATABASE
#
####################################################################################################

split_coverages_table_name       = 'split_coverages'
split_coverages_table_structure  = ['split_name', 'sample_name', 'coverages']
split_coverages_table_types      = [    'str'   ,     'str'    ,   'blob'   ]

# histograms of the percent identity of reads to the reference (see bamops.ReadIdentityBins), and the
# number of reads below the first bin. bin parameters are stored in the self table of the database
split_identity_histograms_table_name      = 'split_identity_histograms'
split_identity_histograms_table_structure = ['split_name', 'sample_name', 'num_below_min', 'histogram']
split_identity_histograms_table_types     = [    'str'   ,     'str'    ,    'integer'   ,   'blob'   ]


####################################################################################################
#
#     TABLE DESCRIPTIONS FOR THE GENOME STORAGE
#
####################################################################################################

genome_info_table_name       = 'genome_info'
genome_info_table_structure  = ['genome_name', 'genome_hash', 'external_genome'] + essential_genome_info
genome_info_table_types      = [    'str'    ,     'text'   ,     'numeric'    ] + ['numeric'] * len(essential_genome_info)

gene_info_table_name       = 'gene_info'
gene_info_table_structure  = ['genome_name', 'gene_caller_id', 'aa_sequence', 'dna_sequence', 'partial', 'length' ]
gene_info_table_types      = [    'str'    ,     'numeric'   ,    'text'    ,     'text'    , 'numeric', 'numeric']

genome_gene_function_calls_table_name      = 'gene_function_calls'
genome_gene_function_calls_table_structure = ['genome_name', ] + gene_function_calls_table_structure[:]
genome_gene_function_calls_table_types     = [    'str'    , ] + gene_function_calls_table_types[:]

####################################################################################################
#
#     TABLE DESCRIPTIONS FOR THE STRUCTURE DB
#
####################################################################################################

# `protein_id` is the structure DB's within-DB key for a protein. For a contigs-db input it equals the
# gene_callers_id; for other input types (e.g. pangenome) it is an opaque surrogate whose provenance
# (genome, gene cluster, source id) is recorded in the `proteins` table below. NOTE: this rename does
# NOT extend to the variability tables (variable_codons/variable_nucleotides/indels above), which keep
# their own `corresponding_gene_call` column — that is a separate namespace.
pdb_data_table_name       = 'structures'
pdb_data_table_structure  = ['protein_id', 'pdb_content']
pdb_data_table_types      = [  'integer' ,    'blob'    ]

templates_table_name       = 'templates'
templates_table_structure  = ['protein_id' , 'pdb_id' , 'chain_id' , 'proper_percent_similarity', 'percent_similarity', 'align_fraction']
templates_table_types      = ['integer'    , 'text'   , 'text'     , 'real',                      'real',               'real']

# the MODELLER-specific score columns (molpdf, GA341_score, DOPE_score) are left NULL for structures
# predicted with ColabFold, whose native model-level metrics (mean_plddt, ptm) are stored instead
models_table_name       = 'models'
models_table_structure  = ['protein_id' , 'molpdf' , 'GA341_score' , 'DOPE_score' , 'mean_plddt' , 'ptm'  , 'picked_as_best']
models_table_types      = ['integer'    , 'real'   , 'real'        , 'real'       , 'real'       , 'real' , 'integer']

# `plddt` holds the per-residue ColabFold confidence (NULL for MODELLER/external structures)
residue_info_table_name       = 'residue_info'
residue_info_table_structure  = ['protein_id', 'codon_order_in_gene', 'contact_numbers', 'codon', 'amino_acid', 'codon_number', 'sec_struct' , 'rel_solvent_acc' , 'phi'  , 'psi'  , 'plddt' , 'NH_O_1_index' , 'NH_O_1_energy' , 'O_NH_1_index' , 'O_NH_1_energy' , 'NH_O_2_index' , 'NH_O_2_energy' , 'O_NH_2_index' , 'O_NH_2_energy']
residue_info_table_types      = [  'integer' ,        'integer'     ,   'text'          , 'text',  'text',       'integer',      'text'       , 'real'            , 'real' , 'real' , 'real'  , 'integer'      , 'real'          , 'integer'      , 'real'          , 'integer'      , 'real'          , 'integer'      , 'real']

# one row per protein that a structure was attempted for. `protein_id` is the surrogate key shared with
# the four tables above; `input_type` records where the protein came from ('contigs_db', 'pangenome',
# 'fasta'); the remaining columns hold that input type's natural identity (all nullable, only the ones
# relevant to `input_type` are populated), and `has_structure` is 1 if a structure was produced, else 0.
proteins_table_name       = 'proteins'
proteins_table_structure  = ['protein_id', 'input_type', 'genome_name', 'gene_callers_id', 'gene_cluster_id', 'source_key', 'has_structure']
proteins_table_types      = [  'integer' ,    'text'   ,    'text'    ,    'integer'     ,      'text'      ,    'text'   ,    'integer'   ]

####################################################################################################
#
#     TABLE DESCRIPTIONS FOR THE KEGG MODULES DB
#
####################################################################################################

module_table_name       = "modules"
module_table_structure  = ['module', 'data_name', 'data_value', 'data_definition', 'line']
module_table_types      = [ 'str'  ,   'str'    ,     'str'   ,       'str'      ,'numeric' ]

pathway_table_name      = "kegg_pathway_maps"
pathway_table_structure = ['pathway_map', 'data_name', 'data_value', 'data_definition', 'line']
pathway_table_types     = [ 'str'       ,   'str'    ,     'str'   ,       'str'      ,'numeric' ]

brite_table_name        = "brite_hierarchies"
brite_table_structure   = ['hierarchy_accession', 'hierarchy_name', 'ortholog_accession', 'ortholog_name', 'categorization']
brite_table_types       = [        'str'        ,       'str'     ,         'str'       ,      'str'     ,      'str'      ]

####################################################################################################
#
#     TABLE DESCRIPTIONS FOR THE TRNASEQ DB
#
####################################################################################################

trnaseq_sequences_table_name            = 'sequences'
trnaseq_sequences_table_structure       = ['name', 'read_count', 'id_info', 'sequence']
trnaseq_sequences_table_types           = ['str' , 'numeric'   , 'str'    , 'str']

trnaseq_feature_table_name              = 'feature'
trnaseq_feature_table_structure         = ['name', 'has_complete_feature_set', 'anticodon_sequence', 'amino_acid', 'sequence_length', 'features_start', 'num_conserved', 'num_unconserved', 'num_paired', 'num_unpaired', 'num_in_extrapolated_fiveprime_feature', 'num_extra_fiveprime' , 'acceptor_length'] + list(itertools.chain(*zip([f + '_start' for f in TRNA_FEATURE_NAMES], [f + '_stop' for f in TRNA_FEATURE_NAMES]))) + ['alpha_start', 'alpha_stop', 'beta_start', 'beta_stop']
trnaseq_feature_table_types             = ['str' , 'bool'                    , 'str'               , 'str'       , 'numeric'        , 'numeric'       , 'numeric'      , 'numeric'        , 'numeric'   , 'numeric'     , 'numeric'                              , 'numeric'             , 'numeric'        ] + ['str'] * len(TRNA_FEATURE_NAMES) * 2                                                                              + ['numeric'    , 'numeric'   , 'numeric'   , 'numeric']

trnaseq_unconserved_table_name          = 'unconserved'
trnaseq_unconserved_table_structure     = ['name', 'pos'    , 'observed_nucleotide', 'expected_nucleotides']
trnaseq_unconserved_table_types         = ['str' , 'numeric', 'str'                , 'str']

trnaseq_unpaired_table_name             = 'unpaired'
trnaseq_unpaired_table_structure        = ['name', 'fiveprime_pos', 'threeprime_pos', 'observed_fiveprime_nucleotide', 'observed_threeprime_nucleotide']
trnaseq_unpaired_table_types            = ['str' , 'numeric'      , 'numeric'       , 'str'                          , 'str']

trnaseq_trimmed_table_name              = 'trimmed'
trnaseq_trimmed_table_structure         = ['name', 'unique_seq_count', 'read_count', 'id_info', 'sequence', 'normalized_seq_representation', 'fiveprime_unique_seq_count', 'fiveprime_read_count', 'threeprime_termini', 'threeprime_terminus_read_counts']
trnaseq_trimmed_table_types             = ['str' , 'numeric'         , 'numeric'   , 'str'    , 'str'     , 'numeric'                      , 'numeric'                   , 'numeric'             , 'str'               , 'str']

trnaseq_normalized_table_name           = 'normalized'
trnaseq_normalized_table_structure      = ['name', 'trimmed_seq_count', 'id_info', 'mean_specific_coverage', 'mean_nonspecific_coverage', 'specific_coverages', 'nonspecific_coverages', 'specific_read_count', 'nonspecific_read_count', 'count_of_specific_reads_with_extra_fiveprime', 'count_of_nonspecific_reads_with_extra_fiveprime', 'specific_mapped_read_count', 'nonspecific_mapped_read_count', 'specific_long_fiveprime_extensions', 'specific_long_fiveprime_extension_read_counts', 'nonspecific_long_fiveprime_extensions', 'nonspecific_long_fiveprime_extension_read_counts', 'specific_threeprime_termini', 'specific_threeprime_terminus_read_counts', 'nonspecific_threeprime_termini', 'nonspecific_threeprime_terminus_read_counts']
trnaseq_normalized_table_types          = ['str' , 'numeric'          , 'str'    , 'numeric'               , 'numeric'                  , 'str'               , 'str'                  , 'numeric'            , 'numeric'               , 'numeric'                                     , 'numeric'                                        , 'numeric'                   , 'numeric'                      , 'str'                               , 'str'                                          , 'str'                                  , 'str'                                             , 'str'                        , 'str'                                     , 'str'                           , 'str']

trnaseq_modified_table_name             = 'modified'
trnaseq_modified_table_structure        = ['name', 'mean_specific_coverage', 'mean_nonspecific_coverage', 'specific_coverages', 'nonspecific_coverages', 'substitution_positions', 'substitution_A_specific_coverage', 'substitution_C_specific_coverage', 'substitution_G_specific_coverage', 'substitution_T_specific_coverage', 'substitution_A_nonspecific_coverage', 'substitution_C_nonspecific_coverage', 'substitution_G_nonspecific_coverage', 'substitution_T_nonspecific_coverage', 'insertion_starts', 'insertion_seqs', 'insertion_specific_coverages', 'insertion_nonspecific_coverages', 'deletion_starts', 'deletion_lengths', 'deletion_specific_coverages', 'deletion_nonspecific_coverages', 'consensus_sequence', 'count_of_normalized_seqs_without_indels', 'names_of_normalized_seqs_without_indels', 'count_of_normalized_seqs_with_indels', 'names_of_normalized_seqs_with_indels', 'specific_read_count', 'nonspecific_read_count', 'count_of_specific_reads_with_extra_fiveprime', 'count_of_nonspecific_reads_with_extra_fiveprime', 'specific_mapped_read_count', 'nonspecific_mapped_read_count', 'specific_long_fiveprime_extensions', 'specific_long_fiveprime_extension_read_counts', 'nonspecific_long_fiveprime_extensions', 'nonspecific_long_fiveprime_extension_read_counts', 'specific_threeprime_termini', 'specific_threeprime_terminus_read_counts', 'nonspecific_threeprime_termini', 'nonspecific_threeprime_terminus_read_counts']
trnaseq_modified_table_types            = ['str' , 'numeric'               , 'numeric'                  , 'str'               , 'str'                  , 'str'                   , 'str'                             , 'str'                             , 'str'                             , 'str'                             , 'str'                                , 'str'                                , 'str'                                , 'str'                                , 'str'             , 'str'           , 'str'                         , 'str'                            , 'str'            , 'str'             , 'str'                        , 'str'                           , 'str'               , 'numeric'                                , 'str'                                    , 'numeric'                             , 'str'                                 , 'numeric'            , 'numeric'               , 'numeric'                                     , 'numeric'                                        , 'numeric'                   , 'numeric'                      , 'str'                               , 'str'                                          , 'str'                                  , 'str'                                             , 'str'                        , 'str'                                     , 'str'                           , 'str']

trnaseq_trimmed_placements_table_name      = 'trimmed_placements'
trnaseq_trimmed_placements_table_structure = ['trimmed_name', 'sequence_name', 'start'  , 'stop'   , 'cigar']
trnaseq_trimmed_placements_table_types     = ['str'         , 'str'          , 'numeric', 'numeric', 'str'  ]

####################################################################################################
#
#     META META META
#
####################################################################################################

# DO NOT remove any table name here, even if a table is no longer in use. any table that has ever used
# in any anvi'o database must remain here for migration scripts to work properly:
table_requires_unique_entry_id = {'self': False,
                                  'kmer_contigs': False,
                                  'kmer_splits': False,
                                  'std_coverage_splits': True,
                                  'std_coverage_contigs': True,
                                  'mean_coverage_splits': True,
                                  'mean_coverage_contigs': True,
                                  'mean_coverage_Q2Q3_splits': True,
                                  'mean_coverage_Q2Q3_contigs': True,
                                  'detection_splits': True,
                                  'detection_contigs': True,
                                  'abundance_splits': True,
                                  'abundance_contigs': True,
                                  'variability_splits': True,
                                  'variability_contigs': True,
                                  'zero_coverage_splits': False,
                                  'zero_coverage_contigs': False,
                                  'num_reads_splits': True,
                                  'num_reads_contigs': True,
                                  'zero_read_splits': False,
                                  'gene_cluster_frequencies': True,
                                  'gene_cluster_presence_absence': True,
                                  'clusters': False,
                                  'protein_clusters': False,
                                  'clusterings': False,
                                  'PC_frequencies': False,
                                  'PC_presence_absence': False,
                                  'additional_data': False,
                                  'samples_order': False,
                                  'samples_attribute_aliases': False,
                                  'samples_information': False,
                                  'variable_nucleotide_positions': False,
                                  'variable_amino_acid_frequencies': False,
                                  'gene_protein_sequences': False,
                                  'genes_in_splits_summary': False,
                                  'gene_coverages': False,
                                  'mean_coverage_Q1Q3_splits': False,
                                  'mean_coverage_Q1Q3_contigs': False,
                                  'portion_covered_contigs': False,
                                  'portion_covered_splits': False,
                                  'frequency_view': False,           #
                                  'presence_absence_view': False,    # These two tables are for pangeomes
                                  'functions_frequency_view': True,        #
                                  'functions_presence_absence_view': True, # And these two are for anvi-display-functions stuff
                                  'codon_frequencies_view': True, # this table is generated and used by `anvi-display-codon-frequencies`
                                  'atomic_data_splits': False,
                                  'atomic_data_contigs': False,
                                  'max_normalized_ratio_contigs': False,
                                  'relative_abundance_contigs': False,
                                  'max_normalized_ratio_splits': False,
                                  'relative_abundance_splits': False,
                                  pan_gene_clusters_table_name: True,
                                  'pan_graph_nodes': False,
                                  'pan_graph_edges': False,
                                  pan_graph_regions_table_name: False,
                                  pan_graph_genome_distances_table_name: True,
                                  'gene_cluster_function_reactions': False, # renamed to 'pan_reaction_network_reactions'
                                  pan_reaction_network_reactions_table_name: False,
                                  'gene_cluster_function_metabolites': False, # renamed to 'pan_reaction_network_metabolites'
                                  pan_reaction_network_metabolites_table_name: False,
                                  pan_reaction_network_kegg_table_name: False,
                                  genes_in_splits_table_name: True,
                                  gene_function_calls_table_name: True,
                                  'gene_function_reactions': False, # renamed to 'reaction_network_reactions'
                                  reaction_network_reactions_table_name: False,
                                  'gene_function_metabolites': False, # renamed to 'reaction_network_metabolites'
                                  reaction_network_metabolites_table_name: False,
                                  reaction_network_kegg_table_name: False,
                                  hmm_hits_splits_table_name: True,
                                  scg_taxonomy_table_name: True,
                                  trna_taxonomy_table_name: True,
                                  nucleotide_additional_data_table_name: True,
                                  amino_acid_additional_data_table_name: True,
                                  gene_level_coverage_stats_table_name: True,
                                  'gene_level_inseq_stats': True,
                                  gene_level_normalized_coverages_table_name: True,
                                  trna_seed_feature_table_name: False,
                                  trna_gene_hits_table_name: False,
                                  item_additional_data_table_name: True,
                                  layer_additional_data_table_name: True,
                                  variable_codons_table_name: True,
                                  variable_nts_table_name: True,
                                  indels_table_name: True,
                                  collections_bins_info_table_name: True,
                                  collections_contigs_table_name: True,
                                  collections_splits_table_name: True,
                                  templates_table_name: True,
                                  models_table_name: True,
                                  residue_info_table_name: True,
                                  contig_classification_table_name: False,
                                  contig_sequences_table_name: False,
                                  contigs_info_table_name: False,
                                  splits_info_table_name: False,
                                  genes_in_contigs_table_name: False,
                                  gene_amino_acid_sequences_table_name: False,
                                  taxon_names_table_name: False,
                                  splits_taxonomy_table_name: False,
                                  genes_taxonomy_table_name: False,
                                  hmm_hits_info_table_name: False,
                                  hmm_hits_table_name: False,
                                  nt_position_info_table_name: False,
                                  item_orders_table_name: False,
                                  layer_orders_table_name: False,
                                  states_table_name: False,
                                  views_table_name: False,
                                  protein_abundances_table_name: False,
                                  metabolite_abundances_table_name: False,
                                  collections_info_table_name: False,
                                  split_coverages_table_name: False,
                                  split_identity_histograms_table_name: False,
                                  genome_info_table_name: False,
                                  gene_info_table_name: False,
                                  genome_gene_function_calls_table_name: True,
                                  pdb_data_table_name: False,
                                  proteins_table_name: False,   # protein_id is unique (enforced by an index)
                                  'kegg_modules': False,        # no longer in use as of modules db v3
                                  module_table_name: False,
                                  pathway_table_name: False,
                                  brite_table_name: False,
                                  trnaseq_sequences_table_name: False,
                                  trnaseq_feature_table_name: False,
                                  trnaseq_unconserved_table_name: False,
                                  trnaseq_unpaired_table_name: False,
                                  trnaseq_trimmed_table_name: False,
                                  trnaseq_normalized_table_name: False,
                                  trnaseq_modified_table_name: False,
                                  trnaseq_trimmed_placements_table_name: False,
                                  'a_test_table_that_may_or_may_not_be_there': False, # for weird programmers to be able to test weird things..
        }


def is_known_table(table_name):
    # these are transitionary tables programmers often use in migration scripts
    if table_name.endswith('_TEMP'):
        return True

    if table_name in table_requires_unique_entry_id:
        return True
    else:
        return False


def is_table_requires_unique_entry_id(table_name):
    if table_name.endswith('_TEMP'):
        return False

    if table_name not in table_requires_unique_entry_id:
        raise Exception(f"You and your table '{table_name}' are lost :(")

    return table_requires_unique_entry_id[table_name]


# A curated registry of (table, columns) combinations that are worth indexing, keyed by db
# type. Anvi'o does NOT create these indexes by default: most databases are small enough that
# a column index would only add disk and offer no benefit, and a mandatory index would force
# every user through an expensive migration. Instead, the `anvi-index-table` program lets a
# user opt into any of these on demand (and drop them again with `--drop-index`), and consumer
# code that benefits from an index (e.g. SNVAccessor in snvops.py) checks for its presence and
# points the user here. The list is deliberately conservative: only tables that grow to
# millions of rows AND are routinely filtered on a non-key column are included. Tables that
# already ship with an index (split_coverages, genomestorage gene_function_calls) are omitted.
# Adding a new entry here is all that is needed to make a column indexable via the program.
indexable_table_columns = {
    'profile': [
        (variable_nts_table_name,    ['split_name']),               # the motivating case: per-split/region SNV access at 100M-800M rows
        (indels_table_name,          ['split_name']),               # same query shape as variable_nucleotides
        (variable_codons_table_name, ['corresponding_gene_call']),  # per-gene SCV access
    ],
    'contigs': [
        (genes_in_contigs_table_name,          ['contig']),
        (genes_in_splits_table_name,           ['split']),
        (gene_function_calls_table_name,       ['gene_callers_id']),
        (gene_amino_acid_sequences_table_name, ['gene_callers_id']),
        (hmm_hits_table_name,                  ['source']),
        (hmm_hits_splits_table_name,           ['split']),
    ],
    'pan': [
        (pan_gene_clusters_table_name, ['gene_cluster_id']),
    ],
    'genes': [
        (gene_level_coverage_stats_table_name, ['gene_callers_id']),
    ],
}


def index_name_for(table_name, columns):
    """Deterministic name of the index on `table_name(columns)`.

    Shared by `anvi-index-table` (which creates/drops the index) and by any consumer that
    needs to check whether the index exists, so the two never disagree on the name.
    """
    return f"{table_name}__{'_'.join(columns)}__idx"
