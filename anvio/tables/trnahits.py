"""
    The purpose of this module is to help the dealing with tRNA genes
    in contigs.
"""

import os
import shutil

from collections import Counter

import anvio
import anvio.utils as utils
import anvio.hmmops as hmmops
import anvio.terminal as terminal
import anvio.constants as constants
import anvio.filesnpaths as filesnpaths
import anvio.drivers.trnscan_se as trnascan_se

from anvio.errors import ConfigError
from anvio.tables.hmmhits import TablesForHMMHits
from anvio.tables.genefunctions import TableForGeneFunctions


__copyright__ = "Copyleft 2015-2024, The Anvi'o Project (http://anvio.org/)"
__credits__ = []
__license__ = "GPL 3.0"
__version__ = anvio.__version__
__maintainer__ = "A. Murat Eren"
__email__ = "a.murat.eren@gmail.com"



class TablesForTransferRNAs:
    """ This class follows the structure of how Ribosomal RNAs are populated in contigs databases. A
        critical point is that ribosomal RNAs are identified in contigs context (rather than gene
        context), JUST LIKE the transfer RNAs will be, but with a major difference: we identify rRNAs
        through HMMs, and so this logic for ribosomal RNAs has ben neatly implemented in anvio/tables/hmmhits.
        But for tRNAs we don't have HMMs, therefore we can't directly benefit from the comprehensive HMM
        infrastructure of anvi'o for tRNAs. BUT WE MUST be able to use it to not implement a lot of
        redundant code to get tRNAs into contigs databases while still benefiting from what is already
        in place. HENCE This class. Which knits a workflow parallel to how ribosomal RNAs are added to
        contigs databases through the HMMs. But instaed of using models, it uses tRNAScan-SE output by
        default.
    """

    def __init__(self, args, run=terminal.Run(), progress=terminal.Progress()):
        self.args = args
        self.run = run
        self.progress = progress

        # just to make sure we have what it takes to continue later:
        trnascandriver = trnascan_se.tRNAScanSE(self.args, skip_sanity_check=True)
        trnascandriver.check_programs(quiet=True)

        self.tmp_directory_path = filesnpaths.get_temp_directory_path()

        P = lambda p: os.path.abspath(os.path.expanduser(p))
        A = lambda x: args.__dict__[x] if x in args.__dict__ else None
        self.num_threads = A('num_threads') or 1
        self.hits_file_path = P(A('trna_hits_file') or os.path.join(self.tmp_directory_path, 'hits_file.txt'))
        self.log_file_path = P(A('log_file') or os.path.join(self.tmp_directory_path, 'log.txt'))
        self.cutoff_score = A('trna_cutoff_score')
        if self.cutoff_score is None:
            self.cutoff_score = 20
        self.trna_model = A('trna_model') or 'G'
        self.just_do_it = A('just_do_it')

        self.decoded_AA_types = set(constants.decoded_AA_types)
        possible_genes = []
        for acdn, decoded_aa_types in constants.anticodon_to_decoded_AA_types.items():
            for decoded_aa_type in decoded_aa_types:
                possible_genes.append(f'{decoded_aa_type}_{acdn}')
        self.amino_acids = set([aa for aa in constants.AA_to_codons.keys() if aa != 'STP'])
        self.anticodons = set([acdn for acdn in constants.anticodon_to_AA.keys() if constants.anticodon_to_AA[acdn] in self.amino_acids])

        # the following variable is to meet the requirements of TablesForHMMHits to work with a new HMM
        # source.
        self.source = {'ref': 'Chan and Lowe, https://doi.org/10.1007/978-1-4939-9173-0_1',
                       'kind': 'Transfer_RNAs',
                       'domain': None,
                       'genes': possible_genes,
                       'target': 'RNA:CONTIG',
                       'noise_cutoff_terms': None,
                       'model': None}

        self.source_name = 'Transfer_RNAs'
        self.kind_of_search = self.source['kind']
        self.domain = self.source['domain']
        self.all_genes_searched_against = self.source['genes']
        self.hmm_model = self.source['model']
        self.reference = self.source['ref']
        self.noise_cutoff_terms = self.source['noise_cutoff_terms']


    def run_trnascan_on_FASTA(self, fasta_file_path):
        self.run.info("Temporary dir", self.tmp_directory_path)
        self.run.info("FASTA file for contigs", fasta_file_path)
        self.run.info("tRNA hits output", self.hits_file_path)
        self.run.info("Log file", self.log_file_path)
        self.run.info("Cutoff score", self.cutoff_score)
        self.run.info("tRNA model", self.trna_model)

        self.args.fasta_file = fasta_file_path
        self.args.log_file = self.log_file_path
        self.args.trna_hits_file = self.hits_file_path

        trnascandriver = trnascan_se.tRNAScanSE(self.args)
        results_dict = trnascandriver.process()

        return results_dict


    def populate_search_tables(self, contigs_db_path):
        utils.is_contigs_db(contigs_db_path)

        info_table = hmmops.SequencesForHMMHits(contigs_db_path).hmm_hits_info

        if self.source_name in info_table and not self.just_do_it:
            raise ConfigError("There is already information for %s in the database :/ Anvi'o will not overwrite this "
                              "unless you ask for it explicitly. You can either use `anvi-delete-hmms` to remove it first, "
                              "or run `anvi-scan-trnas` with `--just-do-it` flag so anvi'o would remove it for you." % (self.source_name))

        filesnpaths.is_output_file_writable(contigs_db_path, ok_if_exists=True)

        contig_sequences_fasta_path = os.path.join(self.tmp_directory_path, 'contig_sequences.fa')

        utils.export_sequences_from_contigs_db(contigs_db_path,
                                               contig_sequences_fasta_path)

        search_results_dict = self.run_trnascan_on_FASTA(fasta_file_path=contig_sequences_fasta_path)

        # At this point we need to turn this search_results_dict into one that matches how it is used
        # in HMM operations. Here is an entry from tRNA results dict:
        #
        # {1: {'contig': 'Bfragilis_0100_000000000001',
        #      'trna_no': '1',
        #      'start': 135361,
        #      'stop': 135433,
        #      'decoded_amino_acid_type': 'Thr',
        #      'anticodon': 'CGT',
        #      'score': 67.6}}
        #
        # and here is one exmple from the rRNA HMMs results dict:
        #
        # {1: {'entry_id': 0,
        #      'gene_name': 'Bacterial_23S_rRNA',
        #      'gene_hmm_id': '-',
        #      'contig_name': 'Bfragilis_0100_000000000001',
        #      'start': 1110877,
        #      'stop': 1113757,
        #      'e_value': 0.0}}
        #
        # so we will have to make the former look like the latter. I have the feeling that the
        # score / e_value will cause issues later :(

        missing_amino_acids = Counter()
        missing_anticodons = Counter()
        entries_to_remove = set([])
        for entry_id in search_results_dict:
            entry = search_results_dict[entry_id]

            # "Decoded amino acid type" is necessary to distinguish between tRNA genes that decode
            # initiation Met/fMet from elongation Met, and tRNA-Ile2 that decodes Ile despite having
            # an anticodon that would appear to decode Met. Additionally, there is a tRNA that
            # decodes selenocysteine and suppressor tRNAs that decode stop codons due to a mutation
            # in the anticodon. "iMet", "fMet", "Ile2", "SeC", and "Sup" are added to the standard
            # 20 amino acids.
            decoded_aa_type, anticodon = entry['decoded_amino_acid_type'], entry['anticodon']

            if anticodon not in self.anticodons:
                missing_anticodons[anticodon] += 1
                entries_to_remove.add(entry_id)
                continue

            if decoded_aa_type not in self.decoded_AA_types:
                missing_amino_acids[decoded_aa_type] += 1
                entries_to_remove.add(entry_id)
                continue

            aa_codon = '%s_%s' % (decoded_aa_type, anticodon)

            entry['gene_name'] = aa_codon
            entry['e_value'] = entry['score']
            entry['gene_hmm_id'] = '-'
            if entry['stop'] > entry['start']:
                # so we are forward
                entry['start'] = entry['start'] - 1 # setting the pythonic start.
            else:
                # so this one is reverse
                entry['stop'] = entry['stop'] - 1

            # just to double check for surprises (see https://github.com/merenlab/anvio/issues/1367 for details)
            for pos in ['start', 'stop']:
                if entry[pos] < 0:
                    entry[pos] = 0

        for entry_id in entries_to_remove:
            search_results_dict.pop(entry_id)

        self.run.info("Num tRNA genes recovered", len(search_results_dict))

        if len(missing_anticodons):
            info_line = ', '.join(['%s (%d)' % (anticodon, missing_anticodons[anticodon]) for anticodon in missing_anticodons])
            self.run.warning("While anvi'o was trying to parse the output from tRNAScan-SE, it "
                             "became clear that some of the codons the tool identified was not "
                             "known to anvi'o, so we conservatively discarded those entries. "
                             "Here is the list of codons that were discarded and their frequency "
                             "among your contigs: '%s'." % (info_line), header="WEIRD CODONS ALERT")

        if len(missing_amino_acids):
            info_line = ', '.join(['%s (%d)' % (amino_acid, missing_amino_acids[amino_acid]) for amino_acid in missing_amino_acids])
            self.run.warning("While anvi'o was trying to parse the output from tRNAScan-SE, it "
                             "ran into some decoded amino acid types that were not known to anvi'o. "
                             "All those entries are now gone :/ But here is the list of amino "
                             "acids and their frequencies: '%s'." % (info_line), header="WEIRD AMINO ACIDS ALERT")

        search_results_dict = utils.get_pruned_HMM_hits_dict(search_results_dict)

        missing_gene_names = sorted(set([e['gene_name'] for e in search_results_dict.values()]) - set(self.all_genes_searched_against))
        if len(missing_gene_names):
            raise ConfigError(f"TablesForTransferRNAs.populate_search_tables speaking: anvi'o found one or more tRNA "
                              f"gene names that are not among the expected Transfer_RNAs gene names: "
                              f"{', '.join(missing_gene_names)}. This is likely a mismatch between the tRNA hit naming "
                              f"convention and the metadata that will be stored in the HMM hits info table.")

        # the genes of an earlier scan are removed only when the new ones are ready to be stored, so
        # that a scan that fails does not cost the user any genes
        if self.source_name in info_table:
            TablesForHMMHits(contigs_db_path, run=self.run, progress=self.progress).remove_source(self.source_name)

        # this must follow the removal, since the class learns here which genes and ids are in the
        # database
        tables_for_hmm_hits = TablesForHMMHits(contigs_db_path, run=self.run, progress=self.progress)
        search_results_dict = tables_for_hmm_hits.add_new_gene_calls_to_contigs_db_and_update_search_results_dict(self.kind_of_search,
                                                                                                                  search_results_dict,
                                                                                                                  skip_amino_acid_sequences=True)

        tables_for_hmm_hits.append_to_hmm_hits_table(self.source_name, self.reference, self.kind_of_search, self.domain, self.all_genes_searched_against, search_results_dict)


        # when the code comes all the way here, the entries in the search results dict already look like
        # this, so we have a gene callers id for the newly generate genes for tRNAs. we will use it
        # to populate a functions dict and submit it to the contigs database as well:
        #
        #     {'contig_name': 'Bfragilis_0100_000000000001',
        #      'trna_no': '1',
        #      'start': 135361,
        #      'stop': 135433,
        #      'decoded_amino_acid_type': 'Thr',
        #      'anticodon': 'CGT',
        #      'score': 67.6,
        #      'gene_name': 'Thr_ACG',
        #      'e_value': 67.6,
        #      'gene_hmm_id': '-',
        #      'gene_callers_id': 4502}
        #
        functions_dict = {}
        for entry_id in search_results_dict:
            entry = search_results_dict[entry_id]

            intron_starts = ','.join([str(start) for start in entry['intron_starts']])
            intron_ends = ','.join([str(end) for end in entry['intron_ends']])
            function_text = 'tRNA gene for amino acid %s (anticodon:%s; score:%.1f; intron_start:%s; intron_end:%s)' \
                                            % (entry['decoded_amino_acid_type'], entry['anticodon'], entry['score'], intron_starts, intron_ends)

            functions_dict[entry_id] = {'gene_callers_id': entry['gene_callers_id'],
                                        'source': self.source_name,
                                        'accession': '%s_%s_%d' % (entry['decoded_amino_acid_type'], entry['anticodon'], entry['gene_callers_id']),
                                        'function': function_text,
                                        'e_value': 0.0}

        gene_function_calls_table = TableForGeneFunctions(contigs_db_path, run=terminal.Run(verbose=False), progress=terminal.Progress(verbose=False))
        gene_function_calls_table.create(functions_dict)


        if not anvio.DEBUG:
            self.clean_tmp_directory()
            self.run.info_single("Temp directory is now cleaned (if you would like to keep it the "
                                 "next time use the flag `--debug`).", nl_before=1)
        else:
            self.run.info_single("Due to the `--debug` flag, anvi'o did not remove the temoporary files "
                                 "directory (which is still at '%s')." % (self.tmp_directory_path), nl_before=1)


    def clean_tmp_directory(self):
        shutil.rmtree(self.tmp_directory_path)
