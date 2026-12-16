
"""Classes to make sense of genes and variability within the context of protein structure"""

import os
import sys
import json
import time
import shlex
import numpy as np
import shutil
import pandas as pd
import warnings
import datetime

# multiprocess is a fork of multiprocessing that uses the dill serializer instead of pickle
# using the multiprocessing module directly results in a pickling error in Python 3.10 which
# goes like this:
#
#   >>> AttributeError: Can't pickle local object 'SOMEFUNCTION.<locals>.<lambda>' multiprocessing
#
import multiprocess as multiprocessing

from Bio.PDB import DSSP, PDBParser

import anvio
import anvio.db as db
import anvio.utils as utils
import anvio.dbops as dbops
import anvio.tables as t
import anvio.fastalib as u
import anvio.terminal as terminal
import anvio.constants as constants
import anvio.filesnpaths as filesnpaths
import anvio.drivers.MODELLER as MODELLER
import anvio.drivers.colabfold as colabfold

from anvio.errors import ConfigError, FilesNPathsError
from anvio.dbops import ContigsSuperclass, PanSuperclass
from anvio.version import structure_db_version

J = lambda x, y: os.path.join(x, y)
P = terminal.pluralize

from Bio.PDB.PDBExceptions import PDBConstructionWarning
warnings.simplefilter(action='ignore', category=PDBConstructionWarning)


class StructureDatabase(object):
    """Structure database operations"""

    def __init__(self, file_path, db_hash=None, create_new=False, ignore_hash=False, input_type='contigs_db', run=terminal.Run(), progress=terminal.Progress(), quiet=False):
        self.db_type = 'structure'
        self.db_hash = str(db_hash)
        self.version = anvio.__structure__version__
        self.file_path = file_path
        self.quiet = quiet
        self.run = run
        self.progress = progress
        self.create_new = create_new

        # the kind of input the proteins in this db come from ('contigs_db', 'pangenome', 'fasta'). It is
        # supplied by the input source at creation time and stored in the self table; on open it is read
        # back (see below). It governs how the contigs-db linkage is interpreted (see check_hash).
        self.input_type = input_type

        # provenance for each queried protein (protein_id -> spec dict), registered by the run and flushed
        # to the `proteins` table by persist_proteins().
        self.protein_specs = {}

        if not db_hash and create_new:
            raise ConfigError("You cannot create a Structure DB without supplying a DB hash.")

        self.db = db.DB(self.file_path, self.version, new_database = create_new)

        if create_new:
            self.create_tables()
            self.genes_with_structure = set([])
            self.genes_without_structure = set([])
            self.genes_queried = set([])
        else:
            self.db_hash = str(self.db.get_meta_value('contigs_db_hash'))
            self.input_type = self.db.get_meta_value('input_type', try_as_type_int=False, return_none_if_not_in_table=True) or 'contigs_db'
            self.genes_with_structure = self.get_genes_with_structure()
            self.genes_without_structure = self.get_genes_without_structure()
            self.genes_queried = self.get_genes_queried()

            if not len(self.genes_queried):
                raise ConfigError("Interesting... This structure database has no proteins in it. Anvi'o is "
                                  "not sure how you managed that. please send a report to the "
                                  "developers. Thank you.")

        if not ignore_hash:
            self.check_hash()

        self.clear_entries()


    def clear_entries(self):
        """Empty the rows waiting in self.entries to be stored, e.g. those of a gene that failed to store"""

        # entries initialized as empty list are added with insert_many()
        # entries initialized as empty DataFrame are added with insert_rows_from_dataframe()
        self.entries = {
            t.pdb_data_table_name : [],
            t.residue_info_table_name : pd.DataFrame({}),
            t.templates_table_name : pd.DataFrame({}),
            t.models_table_name : pd.DataFrame({}),
        }


    def get_run_params_dict(self):
        """Return dictionary containing all pertinent run parameters that were used during the creation of this DB"""

        run_params_dict = {}

        run_params_dict['modeller_database'] = self.db.get_meta_value('modeller_database', try_as_type_int=False)
        run_params_dict['scoring_method'] = self.db.get_meta_value('scoring_method', try_as_type_int=False)
        run_params_dict['percent_cutoff'] = float(self.db.get_meta_value('percent_cutoff', try_as_type_int=False))
        run_params_dict['alignment_fraction_cutoff'] = float(self.db.get_meta_value('alignment_fraction_cutoff', try_as_type_int=False))
        run_params_dict['very_fast'] = bool(self.db.get_meta_value('very_fast', try_as_type_int=True))
        run_params_dict['deviation'] = float(self.db.get_meta_value('deviation', try_as_type_int=False))
        run_params_dict['max_number_templates'] = self.db.get_meta_value('max_number_templates', try_as_type_int=True)
        run_params_dict['num_models'] = self.db.get_meta_value('num_models', try_as_type_int=True)
        run_params_dict['skip_DSSP'] = bool(self.db.get_meta_value('skip_DSSP', try_as_type_int=True))

        return run_params_dict


    def get_colabfold_run_params_dict(self):
        """Return the ColabFold run parameters that were stored during the creation of this DB.

        These mirror the scientific-provenance parameters written by StructureSuperclass.get_colabfold_params.
        The machine-specific parameters (conda env, local database path, MSA-server flag) are intentionally
        not stored, so they are absent here and must be re-supplied on the command line during an update.
        """

        return {
            'num_models': self.db.get_meta_value('num_models', try_as_type_int=True),
            'num_recycle': self.db.get_meta_value('num_recycle', try_as_type_int=True, return_none_if_not_in_table=True),
            'amber': bool(self.db.get_meta_value('amber', try_as_type_int=True)),
            'colabfold_msa_source': self.db.get_meta_value('colabfold_msa_source', try_as_type_int=False),
            'colabfold_additional_parameters': self.db.get_meta_value('colabfold_additional_parameters', try_as_type_int=False, return_none_if_not_in_table=True),
        }


    def get_genes_with_structure(self):
        """Returns the set of protein ids that have a structure in the DB, queried from the proteins table"""

        return set(self.db.get_single_column_from_table(t.proteins_table_name, 'protein_id', where_clause="has_structure = 1"))


    def get_genes_without_structure(self):
        """Returns the set of protein ids that failed to generate a structure, queried from the proteins table"""

        return set(self.db.get_single_column_from_table(t.proteins_table_name, 'protein_id', where_clause="has_structure = 0"))


    def get_genes_queried(self):
        """Returns the set of all protein ids structures were attempted for, regardless of success or failure

        Every row in the proteins table is a protein that was queried, so this is simply the full set of
        protein ids in that table.
        """

        return set(self.db.get_single_column_from_table(t.proteins_table_name, 'protein_id'))


    def register_protein(self, spec):
        """Record the provenance of a queried protein so it can be flushed to the proteins table

        `spec` is a dict as returned by a StructureInputSource: keys protein_id, input_type, source_key,
        gene_callers_id, genome_name, gene_cluster_id.
        """

        self.protein_specs[spec['protein_id']] = spec


    def persist_proteins(self):
        """Write a row per queried protein into the proteins table (create if new, overwrite if present)

        has_structure is derived from the in-memory genes_with_structure set. Rows are written with INSERT
        OR REPLACE keyed on the unique protein_id, so buffered flushes and --rerun re-writes are idempotent.
        """

        entries = []
        for protein_id, spec in self.protein_specs.items():
            entries.append((protein_id,
                            spec['input_type'],
                            spec.get('genome_name'),
                            spec.get('gene_callers_id'),
                            spec.get('gene_cluster_id'),
                            spec['source_key'],
                            1 if protein_id in self.genes_with_structure else 0))

        if entries:
            self.db._exec_many('''INSERT OR REPLACE INTO %s VALUES (%s)''' %
                               (t.proteins_table_name, ','.join(['?'] * len(t.proteins_table_structure))), entries)


    def get_proteins_dataframe(self):
        """Return the full proteins table as a dataframe (provenance of every queried protein)"""

        return self.db.get_table_as_dataframe(t.proteins_table_name)


    def create_tables(self):
        self.db.set_meta_value('db_type', self.db_type)
        self.db.set_meta_value('contigs_db_hash', self.db_hash)
        self.db.set_meta_value('input_type', self.input_type)
        self.db.set_meta_value('creation_date', time.time())

        self.db.create_table(t.pdb_data_table_name, t.pdb_data_table_structure, t.pdb_data_table_types)
        self.db.create_table(t.templates_table_name, t.templates_table_structure, t.templates_table_types)
        self.db.create_table(t.models_table_name, t.models_table_structure, t.models_table_types)
        self.db.create_table(t.residue_info_table_name, t.residue_info_table_structure, t.residue_info_table_types)
        self.db.create_table(t.proteins_table_name, t.proteins_table_structure, t.proteins_table_types)
        self.db.create_table(t.states_table_name, t.states_table_structure, t.states_table_types)

        # protein_id is the surrogate key shared across the four structure tables and the proteins table.
        # db.create_table cannot declare a primary key, so uniqueness (which INSERT OR REPLACE in
        # persist_proteins relies on) is enforced with an explicit index. The v3->v4 migration creates an
        # identical index so migrated and freshly-made databases behave the same.
        self.db._exec('''CREATE UNIQUE INDEX IF NOT EXISTS proteins_protein_id_idx ON %s(protein_id)''' % t.proteins_table_name)


    def store_modeller_params(self, modeller_params):
        """Store all run parameters in the self table

        Parameters
        ==========
        modeller_params : dict
            For e.g. {
                'modeller_database': 'pdb_95',
                'scoring_method': 'DOPE_score',
                'max_number_templates': 5,
                'percent_cutoff': 30,
                'alignment_fraction_cutoff': 80,
                'num_models': 1,
                'deviation': 4.0,
                'very_fast': True
            }
        """

        for param, value in modeller_params.items():
            self.db.set_meta_value(param, value)


    def check_hash(self):
        # for a contigs-db input the db is linked to its contigs database through contigs_db_hash. Future
        # input types (e.g. pangenome) will link through their own hash; that branch will go here.
        if self.input_type != 'contigs_db':
            return

        actual_db_hash = str(self.db.get_meta_value('contigs_db_hash'))
        if self.db_hash != actual_db_hash:
            raise ConfigError('The hash value inside Structure Database "%s" does not match with Contigs Database hash "%s",\
                               these files probably belong to different projects.' % (actual_db_hash, self.db_hash))


    def store(self, table_name):
        """Stores entries placed in self.entries[table_name], then empties self.entries[table_name]"""

        rows_data = self.entries[table_name]

        if type(rows_data) == list:
            self.db.insert_many(table_name, entries=rows_data)
            self.entries[table_name] = []

        elif type(rows_data) == pd.core.frame.DataFrame:
            self.db.insert_rows_from_dataframe(table_name, rows_data, raise_if_no_columns=False)
            self.entries[table_name] = pd.DataFrame({})

        else:
            raise ConfigError("store :: rows_data must be either a list of tuples or a pandas dataframe.")


    def remove_gene(self, protein_id, remove_from_self=True):
        """Remove a gene from the structure database"""

        # Remove from tables
        self.db.remove_some_rows_from_table(
            t.pdb_data_table_name,
            where_clause="protein_id = %d" % protein_id,
        )
        self.db.remove_some_rows_from_table(
            t.residue_info_table_name,
            where_clause="protein_id = %d" % protein_id,
        )
        self.db.remove_some_rows_from_table(
            t.templates_table_name,
            where_clause="protein_id = %d" % protein_id,
        )
        self.db.remove_some_rows_from_table(
            t.models_table_name,
            where_clause="protein_id = %d" % protein_id,
        )

        if remove_from_self:
            # Remove from the in-memory sets and drop the protein's row from the proteins table
            self.genes_queried.discard(protein_id)
            self.genes_with_structure.discard(protein_id)
            self.genes_without_structure.discard(protein_id)
            self.protein_specs.pop(protein_id, None)
            self.db.remove_some_rows_from_table(t.proteins_table_name, where_clause="protein_id = %d" % protein_id)


    def get_pdb_content(self, protein_id):
        """Returns the file content (as a string) of a pdb for a given gene"""

        if not protein_id in self.genes_with_structure:
            raise ConfigError('The gene caller id {} was not found in the structure database :('.format(protein_id))

        return self.db.get_single_column_from_table(
            t.pdb_data_table_name,
            'pdb_content',
            where_clause="protein_id = %d" % protein_id,
        )[0].decode('utf-8')


    def export_pdb_content(self, protein_id, filepath, ok_if_exists=False):
        """Export the pdb of a gene to a filepath"""

        if filesnpaths.is_output_file_writable(filepath, ok_if_exists=ok_if_exists):
            pdb_content = self.get_pdb_content(protein_id)
            with open(filepath, 'w') as f:
                f.write(pdb_content)

        return filepath


    def export_pdbs(self, genes_of_interest, output_dir, ok_if_exists=False):
        """Exports the pdbs of a collection of genes to an output dir (calls self.export_pdb_content)"""

        filesnpaths.check_output_directory(output_dir, ok_if_exists=ok_if_exists)
        filesnpaths.gen_output_directory(output_dir)

        for i, gene in enumerate(genes_of_interest):
            file_path = os.path.join(output_dir, 'gene_{}.pdb'.format(gene))
            self.export_pdb_content(gene, file_path, ok_if_exists=ok_if_exists)

        self.run.info('PDB file output', output_dir)


    def get_structure(self, protein_id):
        """Return a anvio.structureops.Structure object for a given gene"""

        return Structure(self.export_pdb_content(protein_id, filesnpaths.get_temp_file_path()))


    def get_residue_info_for_gene(self, protein_id, drop_null=True):
        """Get residue info for gene as a dataframe

        Parameters
        ==========
        drop_null : bool, True
            Drop columns that have all null values.
        """

        return self.db.get_table_as_dataframe(
            table_name=t.residue_info_table_name,
            where_clause="protein_id = %d" % protein_id,
            drop_if_null=drop_null,
        )


    def get_residue_info_for_all(self, drop_null=True):
        """Get the full residue info table as a dataframe

        Parameters
        ==========
        drop_null : bool, True
            Drop columns that have all null values.
        """

        return self.db.get_table_as_dataframe(
            table_name=t.residue_info_table_name,
            drop_if_null=drop_null,
        )


    def get_template_info_for_gene(self, protein_id):
        """Get template info for gene as a dataframe"""

        return self.db.get_table_as_dataframe(
            table_name=t.templates_table_name,
            where_clause="protein_id = %d" % protein_id,
        )


    def get_template_info_for_all(self):
        """Get the full template info as a dataframe"""

        return self.db.get_table_as_dataframe(
            table_name=t.templates_table_name,
        )


    def disconnect(self):
        self.db.disconnect()


class StructureInputSource(object):
    """Base class describing a source of proteins to predict (or import) structures for.

    A structure database keys everything on an integer `protein_id`. How that surrogate id maps back to
    a real-world protein is entirely the source's business, recorded per protein in the `proteins` table.
    A source knows how to validate its input, enumerate the proteins of interest, describe each protein's
    provenance (a "protein spec" dict), and hand back the amino-acid / nucleotide sequences anvi'o needs
    to model and annotate a structure.

    Two sources exist: ContigsDBSource (a single contigs database) and PangenomeSource (a pan database
    plus its genomes storage); they are dispatched in StructureSuperclass.__init__. A subclass sets
    `input_type` and implements the abstract methods below; the external-structures hooks
    (accepted_external_formats / load_external_rows) are only needed to support importing pre-computed
    structures for that input type.

    A protein spec is a plain dict with the keys: 'protein_id' (int), 'input_type' (str), 'source_key'
    (str, a stable human-readable handle), and the nullable natural-identity fields 'gene_callers_id'
    (int), 'genome_name' (str) and 'gene_cluster_id' (str). Only the fields relevant to a given input
    type are populated.
    """

    input_type = None

    def __init__(self, args, run=terminal.Run(), progress=terminal.Progress()):
        self.args = args
        self.run = run
        self.progress = progress

        # populated only when structures are imported from an external-structures file (see
        # load_external_rows / enumerate_candidate_proteins). external_rows holds the parsed, validated
        # rows; external_path_map maps a minted protein_id to the PDB path to import for it.
        self.external_rows = None
        self.external_path_map = {}


    @property
    def hash(self):
        """A hash uniquely identifying the input; stored in the structure db to link the two."""
        raise NotImplementedError


    def accepted_external_formats(self):
        """Return the external-structures header layouts this source accepts (see ExternalStructuresFile)."""
        raise NotImplementedError


    def load_external_rows(self, external_format, content_df):
        """Validate an external-structures file's rows against this input and stash them on the source.

        Called once (from ExternalStructuresFile) before protein_ids are minted, so it must validate
        natural-key existence only -- it must NOT call get_amino_acid_sequences, which needs the
        protein_map that enumerate_candidate_proteins fills in later.
        """
        raise NotImplementedError


    def get_external_structure_path(self, protein_id):
        """Return the PDB path to import for a protein_id (external-structures mode only)."""
        return self.external_path_map[protein_id]


    def check_external_integrity(self, protein_ids):
        """Verify each imported PDB's sequence matches this source's amino-acid sequence for that protein.

        Source-agnostic: the reference sequences come from get_amino_acid_sequences, so it works for any
        input type. Must run AFTER enumerate_candidate_proteins has populated the protein_map (that is
        what get_amino_acid_sequences relies on for a pangenome).
        """
        reference_sequences = self.get_amino_acid_sequences(protein_ids)

        self.progress.new('External structures', progress_total_items=len(protein_ids))
        for protein_id in protein_ids:
            self.progress.increment()
            path = self.get_external_structure_path(protein_id)
            structure_sequence = Structure(path).get_sequence()
            if structure_sequence != reference_sequences[protein_id]:
                self.progress.end()
                raise ConfigError("The structure you provided at '%s' does not match the amino acid sequence anvi'o "
                                  "has for this protein. The sequence in the structure file must be identical to the "
                                  "sequence of the gene it is a structure for. This is a show stopper :/" % path)
        self.progress.end()


    def get_self_provenance(self):
        """Return the dict of self-table meta keys (including `input_type`) to stamp into the structure db."""
        raise NotImplementedError


    def enumerate_candidate_proteins(self, existing_proteins=None, raise_if_none=False):
        """Return the set of protein_ids to attempt structures for.

        Each source reads its own selection flags from self.args. On update, `existing_proteins` is the
        proteins-table dataframe of the structure database being updated: a source that mints surrogate
        protein_ids uses it to reuse the ids already assigned to proteins it recognizes (and mint fresh
        ids only for genuinely new ones), which is what keeps update/--rerun idempotent. Sources whose
        protein_id is an identity mapping (e.g. contigs-db) ignore it.
        """
        raise NotImplementedError


    def get_protein_spec(self, protein_id):
        """Return the provenance dict for a protein_id (see the class docstring for its keys)."""
        raise NotImplementedError


    def write_amino_acid_fasta(self, protein_id, output_file_path, simple_headers=True):
        """Write a single protein's amino-acid sequence to a FASTA file (used by the MODELLER path)."""
        raise NotImplementedError


    def get_amino_acid_sequences(self, protein_ids):
        """Return {protein_id: amino_acid_sequence_string} for a collection of protein_ids."""
        raise NotImplementedError


    def get_nucleotide_sequence(self, protein_id):
        """Return the nucleotide sequence string for a single protein (used for residue annotation)."""
        raise NotImplementedError


class ContigsDBSource(StructureInputSource):
    """A structure input source backed by a single contigs database.

    Proteins are the contigs-db gene calls, so the surrogate `protein_id` is simply the gene caller id
    (an identity mapping). This is what keeps everything downstream that joins on the integer key -- most
    notably the variability overlay -- working unchanged.
    """

    input_type = 'contigs_db'

    def __init__(self, args, run=terminal.Run(), progress=terminal.Progress()):
        StructureInputSource.__init__(self, args, run=run, progress=progress)

        A = lambda x: args.__dict__[x] if x in args.__dict__ else None
        self.contigs_db_path = A('contigs_db')

        utils.is_contigs_db(self.contigs_db_path)
        contigs_db = dbops.ContigsDatabase(self.contigs_db_path)
        self.contigs_db_hash = contigs_db.meta['contigs_db_hash']
        contigs_db.disconnect()

        # the contigs superclass is kept quiet; the source's own run/progress are used for user-facing messages
        self.contigs_super = ContigsSuperclass(self.args, r=terminal.Run(verbose=False), p=terminal.Progress(verbose=False))


    @property
    def hash(self):
        return self.contigs_db_hash


    def get_self_provenance(self):
        return {'input_type': self.input_type, 'contigs_db_hash': self.contigs_db_hash}


    def get_protein_spec(self, protein_id):
        # for a contigs-db input the protein_id IS the gene caller id
        return {'protein_id': protein_id,
                'input_type': self.input_type,
                'source_key': str(protein_id),
                'gene_callers_id': protein_id,
                'genome_name': None,
                'gene_cluster_id': None}


    def accepted_external_formats(self):
        return ['contigs']


    def load_external_rows(self, external_format, content_df):
        # a contigs-db external-structures file lists gene caller ids; validate each exists in the contigs
        # database (a non-coding gene with no amino-acid sequence is caught later by check_external_integrity)
        genes_in_contigs_database = set(self.contigs_super.genes_in_contigs_dict.keys())

        rows = []
        for _, row in content_df.iterrows():
            gene_callers_id = int(row['gene_callers_id'])
            if gene_callers_id not in genes_in_contigs_database:
                raise ConfigError("The gene caller id '%d' in your external-structures file is not known to this "
                                  "contigs database." % gene_callers_id)
            rows.append({'gene_callers_id': gene_callers_id, 'path': row['path']})

        self.external_rows = rows


    def enumerate_candidate_proteins(self, existing_proteins=None, raise_if_none=False):
        # external-structures mode: the file itself is the selection, and the protein_id is the gene
        # caller id (identity), so there is nothing to reconcile against an existing structure db.
        if self.external_rows is not None:
            genes_of_interest = set()
            for row in self.external_rows:
                self.external_path_map[row['gene_callers_id']] = row['path']
                genes_of_interest.add(row['gene_callers_id'])
            return genes_of_interest

        # a contigs-db protein_id is the gene caller id itself (identity), so there is nothing to
        # reconcile against an existing structure db: existing_proteins is intentionally ignored.
        A = lambda x: self.args.__dict__[x] if x in self.args.__dict__ else None
        genes_of_interest_path = A('genes_of_interest')
        gene_caller_ids = A('gene_caller_ids')

        genes_of_interest = None

        # identify the gene caller ids of all genes available
        genes_in_contigs_database = set(self.contigs_super.genes_in_contigs_dict.keys())

        if not genes_in_contigs_database:
            raise ConfigError("This contigs database does not contain any identified genes...")

        # settling genes of interest
        if genes_of_interest_path and gene_caller_ids:
            raise ConfigError("You can't provide a gene caller id from the command line, and a list of gene caller ids "
                              "as a file at the same time, obviously.")

        if gene_caller_ids:
            gene_caller_ids = set([x.strip() for x in gene_caller_ids.split(',')])

            genes_of_interest = []
            for gene in gene_caller_ids:
                try:
                    genes_of_interest.append(int(gene))
                except:
                    raise ConfigError("Anvi'o does not like your gene caller id '%s'..." % str(gene))

            genes_of_interest = set(genes_of_interest)

        elif genes_of_interest_path:
            filesnpaths.is_file_tab_delimited(genes_of_interest_path, expected_number_of_fields=1)

            try:
                genes_of_interest = set([int(s.strip()) for s in open(genes_of_interest_path).readlines()])
            except ValueError:
                raise ConfigError("Well. Anvi'o was working on your genes of interest ... and ... those gene IDs did not "
                                  "look like anvi'o gene caller ids :/ Anvi'o is now sad.")

        if not genes_of_interest:
            if raise_if_none:
                raise ConfigError("You gotta supply some genes of interest.")

            # no genes of interest are specified. Assuming all, which could be innumerable--raise warning
            genes_of_interest = genes_in_contigs_database
            self.run.warning("You did not specify any genes of interest, so anvi'o will assume all of them are of interest.")

        # Check for genes that do not appear in the contigs database
        bad_gene_caller_ids = [g for g in genes_of_interest if g not in genes_in_contigs_database]
        if bad_gene_caller_ids:
            raise ConfigError(("This gene caller id you provided is" if len(bad_gene_caller_ids) == 1 else
                               "These gene caller ids you provided are") + " not known to this contigs database: {}.\
                               You have only 2 lives left. 2 more mistakes, and anvi'o will automatically uninstall \
                               itself. Yes, seriously :(".format(", ".join([str(x) for x in bad_gene_caller_ids])))

        return genes_of_interest


    def write_amino_acid_fasta(self, protein_id, output_file_path, simple_headers=True):
        self.contigs_super.get_sequences_for_gene_callers_ids([protein_id],
                                                              output_file_path=output_file_path,
                                                              report_aa_sequences=True,
                                                              simple_headers=simple_headers)


    def get_amino_acid_sequences(self, protein_ids):
        _, aa_sequences = self.contigs_super.get_sequences_for_gene_callers_ids(list(protein_ids), report_aa_sequences=True)
        return {protein_id: aa_sequences[protein_id]['aa_sequence'] for protein_id in protein_ids}


    def get_nucleotide_sequence(self, protein_id):
        _, gene_sequences = self.contigs_super.get_sequences_for_gene_callers_ids([protein_id])
        return gene_sequences[protein_id]['sequence']


class PangenomeSource(StructureInputSource):
    """A structure input source backed by a pangenome (a pan database + its genomes storage).

    A pangenome gene is identified by a (genome_name, gene_callers_id) pair that is only unique *within* a
    genome, so -- unlike the contigs-db source -- the gene caller id cannot double as the structure
    database's protein_id. This source therefore mints a fresh surrogate integer protein_id per selected
    protein and records the real provenance (genome_name, gene_callers_id, gene_cluster_id) in the
    proteins table. Amino-acid and nucleotide sequences are fetched from the genomes storage.

    Two selection modes (set on the command line):
      - all members (default): every gene of every selected gene cluster becomes a protein.
      - representative (--select-representative): a single medoid-like representative gene is picked per
        gene cluster (see utils.get_representative_sequence_from_gene_cluster). The representative is a
        real gene from the cluster, so it still resolves to a concrete (genome_name, gene_callers_id). It
        is a gene with a clean amino acid sequence whenever the cluster has one; if none of its genes is
        clean, the unclean representative is skipped by the clean-gene check before modelling.

    On update, protein_ids are reconciled against the existing proteins table by the natural key
    (genome_name, gene_callers_id) -- which is populated in *both* modes -- so re-running or adding
    clusters never re-mints or reshuffles ids already in the database.
    """

    input_type = 'pangenome'

    def __init__(self, args, run=terminal.Run(), progress=terminal.Progress()):
        StructureInputSource.__init__(self, args, run=run, progress=progress)

        A = lambda x: args.__dict__[x] if x in args.__dict__ else None
        self.pan_db_path = A('pan_db')
        self.genomes_storage_path = A('genomes_storage')
        self.select_representative = A('select_representative')
        self.gene_cluster_ids = A('gene_cluster_ids')
        self.gene_clusters_of_interest_path = A('gene_clusters_of_interest')

        if not self.pan_db_path:
            raise ConfigError("A pangenome input requires a pan database (--pan-db).")
        utils.is_pan_db(self.pan_db_path)

        if not self.genomes_storage_path:
            raise ConfigError("A pangenome input requires the genomes storage (--genomes-storage / -g) that goes with "
                              "your pan database. The pan database only stores gene-cluster membership; the amino acid "
                              "and nucleotide sequences anvi'o needs to model structures live in the genomes storage.")
        utils.is_genome_storage(self.genomes_storage_path)

        # PanSuperclass reads gene-cluster membership from the pan db and sequences from the genomes storage.
        # It is kept quiet; the source's own run/progress carry the user-facing messages.
        self.pan_super = PanSuperclass(self.args, r=terminal.Run(verbose=False), p=terminal.Progress(verbose=False))
        self.pan_super.init_gene_clusters()

        if not self.pan_super.genomes_storage_is_available:
            raise ConfigError("Anvi'o could not access the genomes storage for this pangenome, so it cannot recover the "
                              "sequences it needs. Please double-check your --genomes-storage.")

        if self.select_representative and not self.pan_super.gene_clusters_gene_alignments_available:
            raise ConfigError("You asked for one representative gene per gene cluster (--select-representative), but this "
                              "pangenome was created without gene-cluster alignments (most likely with --skip-alignments). "
                              "The representative is picked from the aligned sequences, so there is nothing anvi'o can do "
                              "without them. Either recompute the pangenome with alignments, or drop --select-representative "
                              "to model every gene in each cluster.")

        # surrogate protein_id -> provenance dict, filled by enumerate_candidate_proteins
        self.protein_map = {}


    @property
    def hash(self):
        # the genomes storage is where the sequences come from, so its hash identifies the input's provenance
        return self.pan_super.p_meta['genomes_storage_hash']


    def get_self_provenance(self):
        return {'input_type': self.input_type, 'contigs_db_hash': self.hash}


    def _selected_gene_cluster_names(self):
        """Resolve the gene clusters of interest from the command line (or fall back to all of them)."""
        all_gene_clusters = set(self.pan_super.gene_clusters.keys())

        if self.gene_cluster_ids and self.gene_clusters_of_interest_path:
            raise ConfigError("You can't provide gene cluster ids on the command line (--gene-cluster-ids) and a file of "
                              "gene cluster ids (--gene-clusters-of-interest) at the same time. Pick one.")

        gene_clusters_of_interest = None
        if self.gene_cluster_ids:
            gene_clusters_of_interest = set([x.strip() for x in self.gene_cluster_ids.split(',') if x.strip()])
        elif self.gene_clusters_of_interest_path:
            filesnpaths.is_file_tab_delimited(self.gene_clusters_of_interest_path, expected_number_of_fields=1)
            gene_clusters_of_interest = set([s.strip() for s in open(self.gene_clusters_of_interest_path).readlines() if s.strip()])

        if not gene_clusters_of_interest:
            gene_clusters_of_interest = all_gene_clusters
            self.run.warning("You did not specify any gene clusters of interest, so anvi'o will assume all %d of them are "
                             "of interest." % len(all_gene_clusters))

        bad = [gc for gc in gene_clusters_of_interest if gc not in all_gene_clusters]
        if bad:
            raise ConfigError("%d of the gene cluster ids you provided are not known to this pangenome. Here are a few: %s."
                              % (len(bad), ", ".join(map(str, bad[:5]))))

        return gene_clusters_of_interest


    def _target_genes(self, gene_cluster_names):
        """Return the list of (genome_name, gene_callers_id, gene_cluster_id) triples to model, per mode."""
        targets = []
        if self.select_representative:
            reps = self.pan_super.get_gene_cluster_representative_sequences(gene_cluster_names=set(gene_cluster_names))
            for gc_id, rep in reps.items():
                targets.append((rep['genome_name'], rep['gene_callers_id'], gc_id))
        else:
            for gc_id in gene_cluster_names:
                for genome_name in self.pan_super.gene_clusters[gc_id]:
                    for gene_callers_id in self.pan_super.gene_clusters[gc_id][genome_name]:
                        targets.append((genome_name, gene_callers_id, gc_id))

        # sort into a deterministic, process-independent order before surrogate protein_ids are minted
        # from this order in enumerate_candidate_proteins. Both branches above iterate a set of gene
        # cluster names, whose order varies run-to-run (str hash randomization); without this, the same
        # gene gets a different protein_id each run, which breaks the ColabFold --only-msa/--only-predict
        # checkpoint (its FASTA-hash guard assumes a byte-identical regenerated FASTA).
        targets.sort(key=lambda t: (t[2], t[0], int(t[1])))
        return targets


    def accepted_external_formats(self):
        return ['pangenome_gene']


    def load_external_rows(self, external_format, content_df):
        # a pangenome external-structures file lists (genome_name, gene_callers_id); validate each gene
        # exists in the genomes storage and DERIVE its gene cluster from the pangenome (the cluster is not
        # in the file). Runs before ids are minted, so it validates by natural key -- never by sequence.
        rows = []
        for _, row in content_df.iterrows():
            genome_name = str(row['genome_name'])
            gene_callers_id = int(row['gene_callers_id'])

            self.pan_super.genomes_storage.is_known_genome(genome_name)
            self.pan_super.genomes_storage.is_known_gene_call(genome_name, gene_callers_id)

            gc_id = self.pan_super.gene_callers_id_to_gene_cluster.get(genome_name, {}).get(gene_callers_id)
            if gc_id is None:
                raise ConfigError("Gene caller id '%d' of genome '%s' (from your external-structures file) is not part "
                                  "of any gene cluster in this pangenome, so anvi'o cannot associate a structure with it "
                                  "here." % (gene_callers_id, genome_name))

            rows.append((genome_name, gene_callers_id, gc_id, row['path']))

        self.external_rows = rows


    def _mint_protein_ids(self, targets, existing_proteins, paths_by_natural_key=None):
        """Assign a surrogate protein_id to each (genome_name, gene_callers_id, gene_cluster_id) target.

        On update, `existing_proteins` (the proteins-table dataframe) seeds the natural-key -> id map so
        proteins already in the db keep their id and only new ones get fresh, non-colliding ids -- this is
        what keeps add/--rerun idempotent. When `paths_by_natural_key` is given (external-structures mode),
        each protein's PDB path is recorded in external_path_map so it can be imported later.
        """
        natural_key_to_id = {}
        next_id = 0
        if existing_proteins is not None and len(existing_proteins):
            for _, row in existing_proteins.iterrows():
                natural_key_to_id[(row['genome_name'], int(row['gene_callers_id']))] = int(row['protein_id'])
            next_id = max(natural_key_to_id.values()) + 1

        self.protein_map = {}
        protein_ids = set()
        seen_natural_keys = set()
        for genome_name, gene_callers_id, gc_id in targets:
            natural_key = (genome_name, int(gene_callers_id))

            # the same gene can appear under more than one selected cluster only in pathological input;
            # keep the first occurrence so a gene maps to exactly one protein_id
            if natural_key in seen_natural_keys:
                continue
            seen_natural_keys.add(natural_key)

            if natural_key in natural_key_to_id:
                protein_id = natural_key_to_id[natural_key]
            else:
                protein_id = next_id
                next_id += 1

            self.protein_map[protein_id] = {
                'genome_name': genome_name,
                'gene_callers_id': int(gene_callers_id),
                'gene_cluster_id': gc_id,
                'source_key': '%s:%s:%d' % (gc_id, genome_name, int(gene_callers_id)),
            }
            if paths_by_natural_key is not None:
                self.external_path_map[protein_id] = paths_by_natural_key[natural_key]

            protein_ids.add(protein_id)

        return protein_ids


    def enumerate_candidate_proteins(self, existing_proteins=None, raise_if_none=False):
        # external-structures mode: the file is the selection. Restrict targets to its rows, remember each
        # row's PDB path, and mint ids by the same natural-key reconciliation as the predict path.
        if self.external_rows is not None:
            targets = [(genome_name, gene_callers_id, gc_id)
                       for genome_name, gene_callers_id, gc_id, _ in self.external_rows]
            paths_by_natural_key = {(genome_name, int(gene_callers_id)): path
                                    for genome_name, gene_callers_id, _, path in self.external_rows}
            return self._mint_protein_ids(targets, existing_proteins, paths_by_natural_key=paths_by_natural_key)

        if raise_if_none and not (self.gene_cluster_ids or self.gene_clusters_of_interest_path):
            raise ConfigError("You gotta supply some gene clusters of interest (--gene-cluster-ids or "
                              "--gene-clusters-of-interest) when updating a pangenome structure database.")

        gene_cluster_names = self._selected_gene_cluster_names()
        targets = self._target_genes(gene_cluster_names)

        if not targets:
            raise ConfigError("Anvi'o could not find any genes to model for the gene clusters you selected. That is "
                              "unexpected -- are these gene clusters empty?")

        return self._mint_protein_ids(targets, existing_proteins)


    def get_protein_spec(self, protein_id):
        info = self.protein_map[protein_id]
        return {'protein_id': protein_id,
                'input_type': self.input_type,
                'source_key': info['source_key'],
                'gene_callers_id': info['gene_callers_id'],
                'genome_name': info['genome_name'],
                'gene_cluster_id': info['gene_cluster_id']}


    def _aa_sequence(self, protein_id):
        info = self.protein_map[protein_id]
        return self.pan_super.genomes_storage.get_gene_sequence(info['genome_name'], info['gene_callers_id'],
                                                                report_DNA_sequences=False)


    def write_amino_acid_fasta(self, protein_id, output_file_path, simple_headers=True):
        sequence = self._aa_sequence(protein_id)
        header = '%d' % protein_id if simple_headers else self.protein_map[protein_id]['source_key']
        with open(output_file_path, 'w') as f:
            f.write('>%s\n%s\n' % (header, sequence))


    def get_amino_acid_sequences(self, protein_ids):
        return {protein_id: self._aa_sequence(protein_id) for protein_id in protein_ids}


    def get_nucleotide_sequence(self, protein_id):
        info = self.protein_map[protein_id]
        return self.pan_super.genomes_storage.get_gene_sequence(info['genome_name'], info['gene_callers_id'],
                                                                report_DNA_sequences=True)


class StructureSuperclass(object):
    """Structure operations

    Parameters
    ==========
    args : argparse.Namespace

    create : bool, False
        Whether or not the structure DB is going to be made or not. If False, it should already
        exist
    """

    # name of the manifest file an --only-msa run writes into --dump-dir, and that an --only-predict
    # run reads back to verify it is resuming from the right MSAs (see run_colabfold_batch)
    COLABFOLD_CHECKPOINT_FILENAME = 'colabfold_checkpoint.json'

    def __init__(self, args, create=False, run=terminal.Run(), progress=terminal.Progress()):
        self.args = args
        self.create = create
        self.run = run
        self.progress = progress

        A = lambda x, t: t(args.__dict__[x]) if x in self.args.__dict__ else None
        null = lambda x: x

        self.contigs_db_path = A('contigs_db', null)
        self.structure_db_path = A('structure_db', null)
        self.external_structures_path = A('external_structures', null)
        self.modeller_executable = A('modeller_executable', null)
        self.list_modeller_params = A('list_modeller_params', null)

        # --dump-dir is the directory where the raw, unabridged output of whichever prediction engine
        # is in use is kept (MODELLER's per-gene output, or ColabFold's raw run). For the ColabFold
        # checkpoint flags it doubles as the on-disk handoff between --only-msa and --only-predict.
        self.dump_dir = A('dump_dir', null)

        # self.run_mode is determined further below, once the structure db is available (for updates,
        # the engine is read back from the db). self.engine records which prediction engine produced
        # (or will produce) the structures in the db: 'modeller', 'colabfold', or 'external'.
        self.run_mode = None
        self.engine = None

        self.num_threads = A('num_threads', int)
        self.queue_size = self.num_threads * 2
        self.write_buffer_size = int(A('write_buffer_size', null) or A('write_buffer_size_per_thread', null) or 5000)

        self.genes_of_interest_path = A('genes_of_interest', null)
        self.gene_caller_ids = A('gene_caller_ids', null)
        self.rerun_genes = A('rerun_genes', null)

        # ColabFold checkpoint flags (see run_colabfold_batch). --only-msa generates the MSAs and stops
        # without producing a structure database; --only-predict resumes from those MSAs to build one.
        self.only_msa = A('only_msa', bool)
        self.only_predict = A('only_predict', bool)

        # the input source owns everything about where the proteins to model come from: validating the
        # input, enumerating proteins, per-protein provenance, and fetching sequences. The source is picked
        # from the arguments: a pangenome (--pan-db) uses PangenomeSource, otherwise it is a contigs db.
        self.pan_db_path = A('pan_db', null)

        if self.pan_db_path:
            self.input_source = PangenomeSource(self.args, run=self.run, progress=self.progress)
        else:
            self.input_source = ContigsDBSource(self.args, run=self.run, progress=self.progress)

        self.contigs_db_hash = self.input_source.hash

        # thin alias so the external-structures path and residue-identity annotation can reach the contigs
        # superclass directly; all other sequence access goes through self.input_source. It is None for
        # input types (e.g. pangenome) that are not backed by a single contigs database.
        self.contigs_super = getattr(self.input_source, 'contigs_super', None)

        # --only-msa stops after the MSA step and never produces a structure database, so it neither
        # requires nor creates one. Every other mode sets up the structure db here.
        if self.create and not self.only_msa:
            # check database output
            if not self.structure_db_path:
                self.structure_db_path = "STRUCTURE.db"
            if not self.structure_db_path.endswith('.db'):
                raise ConfigError("The structure database output file (`-o / --output`) must end with '.db'")
            if filesnpaths.is_file_exists(self.structure_db_path, dont_raise=True):
                raise ConfigError("This structure DB already exists. Anvi'o will not overwrite")

            filesnpaths.is_output_file_writable(self.structure_db_path)

        # init StructureDatabase. In create mode, --only-msa produces no database, so none is opened.
        # In update mode the database already exists and we always open it, even for --only-msa, because
        # we need to read back the engine and run parameters it was created with (--only-msa still writes
        # nothing to it: run_colabfold_batch returns before the storing step).
        self.structure_db = None if (self.create and self.only_msa) else \
            StructureDatabase(self.structure_db_path, self.contigs_db_hash, create_new=create, input_type=self.input_source.input_type)

        # determine the engine and the resulting run mode
        if self.create:
            engine = (A('engine', null) or 'modeller')
            if self.external_structures_path and engine == 'colabfold':
                raise ConfigError("You asked for the ColabFold engine (--engine colabfold) but also provided "
                                  "--external-structures. These are mutually exclusive: either predict structures "
                                  "with ColabFold, or import your own pre-computed structures, not both.")
            if self.external_structures_path:
                self.run_mode = 'external'
            elif engine == 'colabfold':
                self.run_mode = 'colabfold'
            else:
                self.run_mode = 'modeller'
            self.engine = self.run_mode
        else:
            # updating an existing db: honor whatever engine it was created with (unless the user is
            # importing external structures, which bypasses the prediction engine entirely)
            self.engine = self.structure_db.db.get_meta_value('engine', return_none_if_not_in_table=True) or 'modeller'
            self.run_mode = 'external' if self.external_structures_path else self.engine

            # ColabFold parameters only make sense when updating a ColabFold database. Flag them clearly
            # rather than silently ignoring them (e.g. if the user aimed a ColabFold command at a MODELLER db)
            if self.run_mode != 'colabfold' and (A('colabfold_conda_env', null) or A('colabfold_db', null) or A('colabfold_msa_server', bool)):
                if self.external_structures_path:
                    raise ConfigError("You provided ColabFold parameters, but you also passed --external-structures, "
                                      "which imports pre-computed structures and bypasses ColabFold (and any prediction "
                                      "engine) entirely. Please drop the ColabFold parameters.")
                raise ConfigError("You provided ColabFold parameters, but this structure database was created with the "
                                  "'%s' engine, not ColabFold. Anvi'o updates a database with the same engine it was "
                                  "created with, so these parameters do not apply here." % self.engine)

        # the checkpoint flags only make sense for ColabFold, which is the only engine with a splittable
        # MSA / prediction pipeline
        if (self.only_msa or self.only_predict) and self.run_mode != 'colabfold':
            if self.external_structures_path:
                reason = "you also passed --external-structures, which imports pre-computed structures and bypasses ColabFold entirely"
            elif not self.create:
                reason = "this structure database was created with the '%s' engine, not ColabFold" % self.engine
            else:
                reason = "please add '--engine colabfold', or drop these flags"
            raise ConfigError("--only-msa and --only-predict are specific to the ColabFold engine: they split "
                              "ColabFold's MSA and prediction steps into a resumable checkpoint. But %s." % reason)

        if self.list_modeller_params:
            params_dict = self.structure_db.get_colabfold_run_params_dict() if self.engine == 'colabfold' \
                          else self.structure_db.get_run_params_dict()
            for param, value in params_dict.items():
                self.run.info(param, value)
            import sys; sys.exit()

        # Determine the modeller parameters and store in db
        # NOTE self.skip_DSSP is down here because get_modeller_params has the potential to
        # overwrite self.args.skip_DSSP if create=False
        self.modeller_params = self.get_modeller_params()
        self.colabfold_params = self.get_colabfold_params() if self.run_mode == 'colabfold' else None
        self.skip_DSSP = A('skip_DSSP', bool)

        if self.create and not self.only_msa:
            self.structure_db.db.set_meta_value('engine', self.engine)
            self.structure_db.store_modeller_params(self.modeller_params)
            if self.colabfold_params is not None:
                self.structure_db.store_modeller_params(self.colabfold_params)
            self.structure_db.db.set_meta_value('skip_DSSP', self.skip_DSSP)

        # init annotation sources
        self.dssp = DSSPClass(skip_sanity_check=self.skip_DSSP) # If we skip DSSP, skip sanity_check

        self.sanity_check()


    def get_modeller_params(self):
        """Parses self.args to return dictionary of modeller parameters

        Returns
        =======
        output : dict

        Notes
        =====
        - If self.create=False, parameters in self.args accessed by this function are first set via
          self.set_prior_modeller_params
        - If self.run_mode != 'modeller', all values are set to null values
        """

        if not self.create:
            # Populates attributes of self.args based on metavalues in database
            self.set_prior_modeller_params()

        A = lambda x, t: t(self.args.__dict__[x]) if x in self.args.__dict__ else None
        null = lambda x: x

        if self.run_mode == 'modeller':
            return {
                'modeller_database': A('modeller_database', null),
                'scoring_method': A('scoring_method', null),
                'max_number_templates': A('max_number_templates', null),
                'percent_cutoff': A('percent_cutoff', null),
                'alignment_fraction_cutoff': A('alignment_fraction_cutoff', null),
                'num_models': A('num_models', null),
                'deviation': A('deviation', null),
                'very_fast': A('very_fast', bool),
            }
        else:
            return {
                'modeller_database': None,
                'scoring_method': None,
                'max_number_templates': 0,
                'percent_cutoff': 0,
                'alignment_fraction_cutoff': 0,
                'num_models': 0,
                'deviation': 0,
                'very_fast': False,
            }


    def get_colabfold_params(self):
        """Parses self.args to return a dictionary of ColabFold parameters to store in the db

        The conda environment name and local database path are intentionally not stored: they are
        machine-specific and not part of the scientific provenance of the structures.

        Notes
        =====
        - If self.create=False, the scientific parameters accessed by this function are first restored
          from the database into self.args via self.set_prior_colabfold_params (mirroring how
          get_modeller_params relies on self.set_prior_modeller_params).
        """

        if not self.create:
            # updating an existing db: restore the scientific params it was created with, and reconcile
            # the machine-specific MSA source the user supplied on the command line with the stored one
            self.set_prior_colabfold_params()

        A = lambda x, t: t(self.args.__dict__[x]) if x in self.args.__dict__ and self.args.__dict__[x] is not None else None
        null = lambda x: x

        if not self.create:
            # the MSA source was fixed when the db was created; it is authoritative on update
            msa_source = self.structure_db.db.get_meta_value('colabfold_msa_source', try_as_type_int=False)
        else:
            # --only-predict resumes from an --only-msa checkpoint, whose MSAs are always generated
            # locally (the public server cannot be split), so the source is 'local' even though
            # --colabfold-db is not re-supplied at prediction time
            msa_source = 'local' if (A('colabfold_db', null) or self.only_predict) else 'server'

        return {
            'num_models': A('num_models', null),
            'num_recycle': A('num_recycle', null),
            'amber': A('amber', bool),
            'colabfold_msa_source': msa_source,
            'colabfold_additional_parameters': A('colabfold_additional_parameters', null),
        }


    def set_prior_modeller_params(self):
        """Add the previous run parameters used during database creation into self.args

        If the class is initiated with create=False, it means that the user is going to modify the
        currently existing database, probably by running modeller. To ensure consistency between
        parameters used during creation and during modification, the previously used run parameters
        are determined from the structure database here and then set as arguments to self.args.
        """

        run_params_dict = self.structure_db.get_run_params_dict()
        for param, value in run_params_dict.items():
            setattr(self.args, param, value)


    def set_prior_colabfold_params(self):
        """Restore the ColabFold run parameters from the database into self.args, and reconcile the
        machine-specific MSA source the user supplied on the command line with the one stored in the db.

        Like set_prior_modeller_params, this keeps an update consistent with how the database was
        created: the scientific parameters (num_models, num_recycle, amber, additional parameters) come
        from the db. The MSA source location, however, is machine-specific and was not stored, so the
        user must re-supply it on the command line -- and anvi'o refuses to switch the source (local vs.
        server) an existing database was built with, since that would mix provenance within one db.
        """

        run_params_dict = self.structure_db.get_colabfold_run_params_dict()
        stored_source = run_params_dict.pop('colabfold_msa_source')

        for param, value in run_params_dict.items():
            setattr(self.args, param, value)

        A = lambda x, t: t(self.args.__dict__[x]) if x in self.args.__dict__ and self.args.__dict__[x] is not None else None
        null = lambda x: x

        # --only-predict resumes from a local MSA checkpoint on disk regardless of how the db was built,
        # so it needs no MSA source and there is nothing to reconcile here
        if self.only_predict:
            return

        user_local_db = A('colabfold_db', null)
        user_msa_server = A('colabfold_msa_server', bool)

        if stored_source == 'local':
            if user_msa_server:
                raise ConfigError("This structure database was created by generating the MSA step locally (with a "
                                  "local ColabFold database), but you asked to update it with the public MSA server "
                                  "(--colabfold-msa-server). Anvi'o will not mix MSA sources within a single database. "
                                  "Please update it with --colabfold-db pointing to a local ColabFold database instead.")
            if not user_local_db:
                raise ConfigError("This structure database was created by generating the MSA step locally, so updating "
                                  "it also requires a local ColabFold database. The database path is machine-specific "
                                  "and is not stored in the structure database, so you must provide it now with "
                                  "--colabfold-db (the directory you set up with ColabFold's `setup_databases.sh`).")
        else:
            # stored_source == 'server'
            if user_local_db:
                raise ConfigError("This structure database was created using the public MSA server, but you provided a "
                                  "local ColabFold database (--colabfold-db) to update it. Anvi'o will not mix MSA "
                                  "sources within a single database. Please update it with --colabfold-msa-server instead.")
            # the source is fixed by the db, so anvi'o sets the server flag for the user
            self.args.colabfold_msa_server = True


    def sanity_check(self):
        if self.run_mode == 'modeller':
            self.run.warning("Anvi'o will use 'MODELLER' by Webb and Sali (DOI: 10.1002/cpbi.3) to model "
                             "protein structures. If you publish your findings, please do not forget to "
                             "properly credit their work.", lc='green', header="CITATION")

        # if self.percent_cutoff is < 25, you should be careful about accuracy of models
        if self.run_mode == 'modeller' and self.modeller_params['percent_cutoff'] < 25:
            self.run.warning("You selected a percent identical cutoff of {}%. Below 25%, you should pay close attention "
                             "to the quality of the proteins... Keep in mind random sequence are expected to share "
                             "around 10% identity.".format(self.modeller_params['percent_cutoff']))

        if self.skip_DSSP:
            self.run.warning("It was requested that amino acid residue annotation with DSSP be skipped. A bold move only "
                             "an expert could justify... Anvi'o's respect for you increases slightly.")

        if self.run_mode == 'modeller':
            # Perform a rather extensive check on whether the MODELLER executable is going to work. We
            # do this here so we can initiate MODELLER.MODELLER with lazy_init so it does not do this
            # check every time
            self.args.modeller_executable = MODELLER.check_MODELLER(self.modeller_executable)
            self.modeller_executable = self.args.modeller_executable
            self.run.info_single("Anvi'o found the MODELLER executable %s, so will use it" % self.modeller_executable, nl_after=1, nl_before=1, mc='green')

            # Check and populate modeller databases if required. This builds the databases once, in
            # the main thread, so that the parallel workers spawned later find them ready and never
            # race to build them concurrently.
            MODELLER.MODELLER(self.args, filesnpaths.get_temp_file_path(), check_db_only=True)

            # Verify the pre-build above actually left a complete database in place. If a build step
            # (binarization or DIAMOND makedb) failed silently, surface it here as a clear error
            # instead of letting the parallel workers re-enter the build and fail obscurely.
            modeller_database = self.modeller_params['modeller_database']
            for db_file in [J(constants.default_modeller_database_dir, modeller_database + ext) for ext in ['.bin', '.dmnd']]:
                if not os.path.exists(db_file):
                    raise ConfigError("Anvi'o tried to set up the MODELLER database before modelling structures, but "
                                      "the expected file '%s' is not there afterwards. This usually means the database "
                                      "build (binarization or DIAMOND makedb) did not complete. Please take a look at "
                                      "the binarize_database / diamond makedb output above for clues." % db_file)
        elif self.run_mode == 'colabfold':
            # for the checkpoint flags, --dump-dir is the on-disk handoff between the two steps, so it
            # is required: --only-msa writes the MSAs there, --only-predict reads them back from there
            if (self.only_msa or self.only_predict) and not self.dump_dir:
                raise ConfigError("--only-msa and --only-predict use --dump-dir as the on-disk checkpoint that "
                                  "connects the MSA and prediction steps, so you must provide one. For --only-msa "
                                  "it is where anvi'o writes the MSAs; for --only-predict it is where anvi'o reads "
                                  "them back from.")

            if self.only_predict:
                # --only-predict must resume from an existing checkpoint directory
                if not filesnpaths.is_file_exists(self.dump_dir, dont_raise=True):
                    raise ConfigError("The --dump-dir you provided ('%s') does not exist. --only-predict resumes from "
                                      "the MSA checkpoint that an earlier --only-msa run wrote there, so the directory "
                                      "must already exist." % self.dump_dir)
            else:
                # a full run or --only-msa writes fresh ColabFold output; refuse to overwrite an existing dir
                if self.dump_dir and filesnpaths.is_file_exists(self.dump_dir, dont_raise=True):
                    raise ConfigError("The --dump-dir you provided ('%s') already exists. Anvi'o will not overwrite it. "
                                      "Please provide a path that does not exist yet." % self.dump_dir)

            # instantiating the driver validates the conda env / ColabFold programs and the MSA source
            # choice, so we do it up front (once) and reuse it during the batched run. We pass our own
            # run/progress (not quiet ones) so the user sees the driver's messages -- notably the GPU
            # check and the ColabFold prediction progress.
            self.colabfold = colabfold.ColabFold(self.args, run=self.run, progress=self.progress)

            self.run.warning("Anvi'o will use ColabFold to predict protein structures. If you publish your findings, "
                             "please do not forget to properly credit the work behind it -- %s" % self.colabfold.citation,
                             lc='green', header="CITATION")
            self.run.info_single("Anvi'o is set up to predict structures with ColabFold using the %s MSA source"
                                 % self.colabfold.msa_source, nl_after=1, nl_before=1, mc='green')
        elif self.run_mode == 'external':
            self.run.info_single("Anvi'o will attempt to generate a database using external structures", nl_after=1, nl_before=1, mc='green')

            if self.dump_dir:
                raise ConfigError("No sense providing a --dump-dir when --external-structures are provided.")

            # constructed purely for its side effects: it parses and validates the file against whatever
            # input source is active (contigs-db or pangenome) and hands its rows to that source, which
            # mints protein_ids from them at enumerate time. The object itself is not needed afterwards.
            ExternalStructuresFile(path=self.external_structures_path, input_source=self.input_source)


    def get_genes_of_interest(self, genes_of_interest_path=None, gene_caller_ids=None, raise_if_none=False):
        """Nab the proteins of interest for this run.

        In external-structures mode the file (already parsed in sanity_check) is the selection. Otherwise
        the input source enumerates them from its own selection flags; if none are given, all are assumed.

        Parameters
        ==========
        raise_if_none : bool, False
            If True, an error will be raised if genes_of_interest_path and gene_caller_ids are both None
        """

        genes_of_interest = None

        if self.run_mode == 'external':
            # the external-structures file is itself the selection; it must not be combined with any
            # gene/gene-cluster selection flag (of either input type)
            A = lambda x: self.args.__dict__.get(x)
            if genes_of_interest_path or gene_caller_ids or A('gene_cluster_ids') or \
               A('gene_clusters_of_interest') or A('select_representative'):
                raise ConfigError("You can't combine --external-structures with a gene or gene-cluster selection "
                                  "(--gene-caller-ids / --genes-of-interest / --gene-cluster-ids / "
                                  "--gene-clusters-of-interest / --select-representative). The external-structures file "
                                  "is itself the selection: put exactly the structures you want into it.")

            # the source already parsed the file (in sanity_check) and stashed its rows; enumerate mints
            # the protein_ids (reconciling against the existing db on update) and records each PDB path
            existing_proteins = None if self.create else self.structure_db.get_proteins_dataframe()
            genes_of_interest = self.input_source.enumerate_candidate_proteins(existing_proteins=existing_proteins,
                                                                               raise_if_none=raise_if_none)
            # every imported PDB's sequence must match the sequence anvi'o has for that protein
            self.input_source.check_external_integrity(genes_of_interest)
            return genes_of_interest

        # every other mode enumerates the proteins of interest through the input source. On update, the
        # existing proteins table lets a source with surrogate protein_ids (e.g. pangenome) reuse the ids
        # it already assigned rather than minting fresh, colliding ones.
        existing_proteins = None if self.create else self.structure_db.get_proteins_dataframe()
        genes_of_interest = self.input_source.enumerate_candidate_proteins(existing_proteins=existing_proteins, raise_if_none=raise_if_none)

        # Finally, raise warning if number of genes is greater than 20 FIXME determine average time
        # per gene and describe here
        if len(genes_of_interest) > 20:
            self.run.warning("Modelling protein structures is no joke. The number of genes you want protein structures for is "
                             "{}, which is a lot (of time!). If its taking too long, consider using the --very-fast flag. "
                             "CTRL + C to cancel.".format(len(genes_of_interest)))

        return genes_of_interest


    @staticmethod
    def worker(self, available_index_queue, output_queue):
        while True:
            try:
                protein_id = available_index_queue.get(True)
                structure_info = self.process_gene(protein_id)
                output_queue.put(structure_info)
            except Exception as e:
                # This thread encountered an error. We send the error back to the main thread which
                # will terminate the job.
                output_queue.put(e)

        # Code never reaches here because worker is terminated by main thread
        return


    def _run(self):
        """Calls either run_multi_thread or run_single_thread"""

        self.run.warning('', header='General info', nl_after=0, lc='green')
        self.run.info('input_type', self.input_source.input_type)
        if self.input_source.input_type == 'pangenome':
            self.run.info('pan_db', self.pan_db_path)
            self.run.info('genomes_storage', self.input_source.genomes_storage_path)
            self.run.info('genomes_storage_hash', self.contigs_db_hash)
            self.run.info('gene_cluster_ids', self.input_source.gene_cluster_ids)
            self.run.info('gene_clusters_of_interest', self.input_source.gene_clusters_of_interest_path)
            self.run.info('select_representative', self.input_source.select_representative)
        else:
            self.run.info('contigs_db', self.contigs_db_path)
            self.run.info('contigs_db_hash', self.contigs_db_hash)
            self.run.info('genes_of_interest', self.genes_of_interest_path)
            self.run.info('gene_caller_ids', self.gene_caller_ids)
        self.run.info('structure_db_path', self.structure_db_path)
        self.run.info('num_threads', self.num_threads)
        self.run.info('write_buffer_size', self.write_buffer_size)
        self.run.info('skip_DSSP', self.skip_DSSP)
        self.run.info('run_mode', self.run_mode)

        if self.run_mode == 'modeller':
            self.run.warning('', header='Modeller parameters', nl_after=0, lc='green')
            self.run.info('modeller_executable', self.modeller_executable)
            for param, value in self.modeller_params.items():
                self.run.info(param, value)
            self.run.info('dump_dir', self.dump_dir, nl_after=1)

        if self.run_mode == 'colabfold':
            self.run.warning('', header='ColabFold parameters', nl_after=0, lc='green')
            for param, value in self.colabfold_params.items():
                self.run.info(param, value)
            self.run.info('dump_dir', self.dump_dir, nl_after=1)

        if not anvio.DEBUG:
            self.run.warning("Do you want live info about how the modelling procedure is going for "
                             "each gene? Then restart this process with the --debug flag", lc='yellow')

        if self.run_mode == 'modeller' and not self.dump_dir:
            self.run.warning("When this finishes, do you want a potentially massive folder that "
                             "contains a murder of unorganized data in volumes that far exceed what "
                             "you could possibly want? Perfect, then restart this process and "
                             "provide a --dump-dir", lc='yellow')

        # Are we creating a new database, or updating an old one?
        update_db = True if not self.create else False

        if not update_db:
            # If creating new db, its simple. Just define the genes of interest
            genes_of_interest = self.get_genes_of_interest(self.genes_of_interest_path, self.gene_caller_ids)
        else:
            # If updating a db, we a bit more to do
            genes_of_interest = self.get_genes_of_interest(self.genes_of_interest_path, self.gene_caller_ids, raise_if_none=True)

            if self.rerun_genes:
                self.run.warning("You've requested to re-run structural modelling if your genes of interest are already "
                                 "present in the database. Just so you know.")
            else:
                genes_already_in_db = []
                for gene in genes_of_interest:
                    if gene in self.structure_db.genes_with_structure:
                        genes_already_in_db.append(gene)

                if len(genes_already_in_db):
                    raise ConfigError("Of your %d genes of interest, %d already exist in the DB. If you want to rerun "
                                      "modelling for these genes, use the flag --rerun. Here are the first 5 such gene "
                                      "IDs that are in your DB already: %s." % (len(genes_of_interest),
                                                                                len(genes_already_in_db),
                                                                                genes_already_in_db[:5]))

        if self.run_mode == 'colabfold':
            # ColabFold predicts all genes in a single batched run (best GPU utilization), so it does
            # not use the per-gene threading path that MODELLER/external structures use
            self.run_colabfold_batch(genes_of_interest)
        else:
            self.run_multi_thread(genes_of_interest) if self.num_threads > 1 else self.run_single_thread(genes_of_interest)


    def run_colabfold_batch(self, genes_of_interest):
        """Predict structures for all genes of interest in a single ColabFold run, then store them.

        Unlike MODELLER (one process per gene), ColabFold is run once over a multi-sequence FASTA. The
        predictor batches internally and reuses the compiled model across sequences, which is far more
        efficient on a GPU. Per-gene output files are then located, parsed, and stored.

        If ColabFold does not predict every gene (e.g. a protein too long for the memory available, or
        colabfold_batch being killed partway), the structures it did predict are still stored, and anvi'o
        reports which genes are missing, why when it can tell, and the anvi-update-structure-database
        command that predicts them (see report_colabfold_missing_genes).

        The optional checkpoint flags split this into two resumable steps: --only-msa runs only the
        (CPU-heavy, local) MSA step and stops, and --only-predict resumes from those MSAs to run the
        (GPU-heavy) prediction step and build the database. Genes are sorted so the query FASTA is
        byte-identical across the two runs, which is how --only-predict confirms it is resuming from the
        right MSAs (see load_and_validate_colabfold_checkpoint).
        """

        # sort so the FASTA is deterministic: its content hash is the checkpoint's integrity guard
        genes_of_interest = sorted(genes_of_interest)

        # ColabFold writes its output files here. For --only-msa / --only-predict this is the (required,
        # already-validated) --dump-dir checkpoint; for a full run it is --dump-dir if given, else a
        # temporary directory.
        out_dir = self.dump_dir or filesnpaths.get_temp_directory_path()
        filesnpaths.gen_output_directory(out_dir, delete_if_exists=False, dont_warn=True)

        if self.only_predict:
            # regenerate the query FASTA into a throwaway temp file used *only* to validate against the
            # checkpoint: prediction itself reads the .a3m directory, not this FASTA, and a mismatch must
            # leave the existing checkpoint (its own FASTA + MSAs) untouched
            fasta_path = os.path.join(filesnpaths.get_temp_directory_path(), 'genes_of_interest.fa')
        else:
            # the query FASTA is part of the checkpoint (so --only-predict can regenerate and compare it),
            # so for --only-msa / full runs it lives inside out_dir
            fasta_path = os.path.join(out_dir, 'genes_of_interest.fa')

        clean_sequences = self.export_clean_genes_to_fasta(genes_of_interest, fasta_path)
        clean_genes = list(clean_sequences.keys())

        if self.only_predict:
            # make sure this checkpoint was built from exactly these sequences before predicting
            self.load_and_validate_colabfold_checkpoint(out_dir, fasta_path)

        if self.only_msa:
            # generate the MSAs locally, record the checkpoint, and stop. No database is produced.
            self.colabfold.process(fasta_path, out_dir)
            self.write_colabfold_checkpoint_manifest(out_dir, clean_genes, fasta_path)
            self.run.info_single("The MSA step is done. Anvi'o wrote the multiple sequence alignments and a checkpoint "
                                 "manifest to '%s'. To predict structures from them, re-run this exact command with "
                                 "--only-predict instead of --only-msa (optionally with -o to name the output structure "
                                 "database; it defaults to STRUCTURE.db)." % out_dir, nl_before=1, nl_after=1, mc='green')
            return

        # run ColabFold (a full run does MSA + prediction; --only-predict skips straight to prediction,
        # so its fasta_path is ignored by the driver -- run_batch reads the checkpoint's .a3m directory)
        self.colabfold.process(fasta_path, out_dir)

        # parse and store each gene's output. Whatever ColabFold predicted is stored even if it did not
        # finish, so a failed run loses none of the structures it already paid for.
        genes_predicted = set([])
        genes_with_wrong_sequence = set([])
        genes_not_stored = {}
        self.progress.new('Storing ColabFold results', progress_total_items=len(clean_genes))
        try:
            for i, gene in enumerate(clean_genes):
                self.progress.increment(i + 1)
                self.progress.update('Processing gene %d ...' % gene)

                self.structure_db.genes_queried.add(gene)
                self.structure_db.register_protein(self.input_source.get_protein_spec(gene))

                # output that anvi'o cannot read or store (e.g., a PDB file cut short when colabfold_batch was
                # killed) costs only its own gene. A gene that fails while being stored has its rows removed,
                # since store_gene may have written some of them, or removed its earlier structure already
                storing = False
                try:
                    structure_info = self.process_colabfold_gene(gene, out_dir, clean_sequences[gene])
                    storing = True
                    self.store_gene(structure_info)
                except Exception as e:
                    genes_not_stored[gene] = getattr(e, 'e', None) or str(e) or type(e).__name__
                    self.structure_db.clear_entries()
                    if storing:
                        self.structure_db.remove_gene(gene, remove_from_self=False)
                        self.structure_db.genes_with_structure.discard(gene)
                        self.structure_db.genes_without_structure.add(gene)
                    continue

                if structure_info['has_structure']:
                    genes_predicted.add(gene)
                    self.structure_db.genes_with_structure.add(gene)
                else:
                    if structure_info.get('wrong_sequence'):
                        genes_with_wrong_sequence.add(gene)
                    self.structure_db.genes_without_structure.add(gene)

            # genes that were skipped for not being 'clean' were still attempted, so record them as queried
            # but without a structure
            for gene in genes_of_interest:
                if gene not in clean_sequences:
                    self.structure_db.genes_queried.add(gene)
                    self.structure_db.genes_without_structure.add(gene)
                    self.structure_db.register_protein(self.input_source.get_protein_spec(gene))
        finally:
            # the structures stored so far are kept whatever happens, so the proteins table must list them
            self.structure_db.persist_proteins()
            self.progress.end()

        self.run.info('Genes sent to ColabFold', len(clean_genes))
        self.run.info('Genes with a new structure', len(genes_predicted), mc='green' if len(genes_predicted) == len(clean_genes) else 'red')

        # the query FASTA --only-predict regenerated in a temporary directory of its own is no longer needed,
        # whether or not anvi'o raises below
        if self.only_predict and not anvio.DEBUG and filesnpaths.is_file_exists(os.path.dirname(fasta_path), dont_raise=True):
            shutil.rmtree(os.path.dirname(fasta_path), ignore_errors=True)

        genes_missing = [gene for gene in clean_genes if gene not in genes_predicted]
        if genes_missing:
            self.report_colabfold_missing_genes(genes_missing, genes_with_wrong_sequence, genes_not_stored, clean_sequences, out_dir)

        colabfold_failed = self.colabfold.batch_exit_code not in [None, 0]

        if colabfold_failed and not genes_missing:
            # every gene has its structure, so the database is complete whatever happened after the last one
            self.run.warning("ColabFold's '%s' ended with %s, but only after it predicted every gene, so anvi'o "
                             "stored them all and your structure database is complete. ColabFold's own log is "
                             "in '%s' if you want to know what happened." %
                             (self.colabfold.batch_program, self.colabfold.describe_batch_exit(), os.path.join(out_dir, 'log.txt')))

        if colabfold_failed and genes_missing:
            self.structure_db.disconnect()
            raise ConfigError("ColabFold's '%s' stopped before predicting all your genes (%s). Anvi'o stored "
                              "the %s it did predict in '%s', and the messages above say which genes are "
                              "missing and how to predict them. ColabFold's own log is in '%s'." %
                              (self.colabfold.batch_program, self.colabfold.describe_batch_exit(), P('structure', len(genes_predicted)),
                               self.structure_db_path, os.path.join(out_dir, 'log.txt')))

        if not genes_predicted:
            self.structure_db.disconnect()
            raise ConfigError("Well this is really sad. ColabFold did not produce a structure for any of your genes. "
                              "Please check the ColabFold log file in '%s' to find out what happened. Bye :'(" % out_dir)

        # clean up, unless the user is debugging. When no --dump-dir was given, out_dir is a temporary
        # directory we own, so we remove it, unless genes are missing or ColabFold failed, since its logs
        # explain why. When --dump-dir was given we leave it in place (the user asked to keep the raw output).
        if not anvio.DEBUG and not self.dump_dir and not genes_missing and not colabfold_failed \
                and filesnpaths.is_file_exists(out_dir, dont_raise=True):
            shutil.rmtree(out_dir, ignore_errors=True)

        self.structure_db.disconnect()
        self.run.info("Structure database", self.structure_db_path)

        # we never delete a --dump-dir ourselves (the user asked to keep the raw output, and for the
        # checkpoint flow they may still want the MSAs), but once the database is built its contents are
        # no longer needed, so let the user know they can remove it if they like (unless genes are
        # missing or ColabFold failed, as its logs explain why)
        if self.dump_dir and not genes_missing and not colabfold_failed:
            self.run.info_single("Anvi'o kept the raw ColabFold output%s in '%s'. It is not needed now that the "
                                 "structure database is built, so feel free to delete it if you want the space back "
                                 "(anvi'o will not remove it for you)."
                                 % (" (including the MSA checkpoint)" if self.only_predict else "", self.dump_dir),
                                 nl_before=1, mc='yellow')


    def export_clean_genes_to_fasta(self, genes_of_interest, fasta_path):
        """Write the amino-acid FASTA of 'clean' genes of interest for ColabFold and return
        {protein_id: amino_acid_sequence} for the genes actually written, in FASTA order.

        Each FASTA header is the protein's ColabFold jobname (see colabfold.ColabFold.get_jobname), which
        becomes the prefix of that protein's output files. This is shared by the full run, --only-msa,
        and --only-predict, so all three produce an identical FASTA for the same inputs.
        """

        self.progress.new('ColabFold')
        self.progress.update('Preparing amino acid sequences ...')
        aa_sequences = self.input_source.get_amino_acid_sequences(genes_of_interest)
        self.progress.end()

        clean_sequences = {}
        with open(fasta_path, 'w') as fasta:
            for gene in genes_of_interest:
                sequence = aa_sequences[gene]
                if not sequence:
                    self.run.warning("Anvi'o could not find an amino acid sequence for gene ID %d, so it will be "
                                     "skipped." % gene)
                    continue
                if self.skip_gene_if_not_clean(gene, sequence=sequence):
                    continue
                fasta.write('>%s\n%s\n' % (self.colabfold.get_jobname(gene), sequence))
                clean_sequences[gene] = sequence

        if not clean_sequences:
            raise ConfigError("None of your genes of interest passed anvi'o's 'clean gene' checks, so there is nothing "
                              "for ColabFold to predict. Bye :'(")

        return clean_sequences


    def write_colabfold_checkpoint_manifest(self, out_dir, clean_genes, fasta_path):
        """Write the --only-msa checkpoint manifest into out_dir.

        The manifest lets a later --only-predict run confirm it is resuming from the right MSAs. Its
        integrity guard is query_fasta_hash: --only-predict regenerates the FASTA from its own inputs and
        refuses to continue unless the hash matches. The rest of the fields are diagnostics.
        """

        manifest = {
            'anvio_version': anvio.__version__,
            'structure_db_version': structure_db_version,
            'contigs_db_hash': self.contigs_db_hash,
            'clean_genes': sorted(clean_genes),
            'query_fasta_hash': utils.get_file_md5(fasta_path),
            'msa_source': 'local',
            'colabfold_db': self.args.__dict__.get('colabfold_db'),
            'num_threads': self.num_threads,
            'created_at': datetime.datetime.now().isoformat(),
            'command_line': ' '.join(sys.argv),
        }

        manifest_path = os.path.join(out_dir, self.COLABFOLD_CHECKPOINT_FILENAME)
        with open(manifest_path, 'w') as manifest_file:
            json.dump(manifest, manifest_file, indent=2)


    def load_and_validate_colabfold_checkpoint(self, out_dir, fasta_path):
        """Verify that an --only-predict run is resuming from a checkpoint built from exactly its inputs.

        fasta_path is the FASTA just regenerated from the current --contigs-db and genes of interest.
        Raises ConfigError (with no override) on any mismatch, since predicting against MSAs that belong
        to different sequences would silently produce structures glued to the wrong genes.
        """

        manifest_path = os.path.join(out_dir, self.COLABFOLD_CHECKPOINT_FILENAME)
        if not filesnpaths.is_file_exists(manifest_path, dont_raise=True):
            raise ConfigError("Anvi'o could not find a ColabFold MSA checkpoint (a '%s' file) in the --dump-dir you "
                              "provided ('%s'). --only-predict resumes from the MSAs that an earlier --only-msa run "
                              "wrote there, so you need to run that step first." %
                              (self.COLABFOLD_CHECKPOINT_FILENAME, out_dir))

        with open(manifest_path) as manifest_file:
            manifest = json.load(manifest_file)

        # friendly, specific check first: is this even the same contigs database?
        if manifest.get('contigs_db_hash') != self.contigs_db_hash:
            raise ConfigError("The contigs database you gave --only-predict does not match the one the MSA checkpoint "
                              "in '%s' was built from (checkpoint hash '%s', yours '%s'). --only-predict must be run "
                              "with the same --contigs-db as the --only-msa step." %
                              (out_dir, manifest.get('contigs_db_hash'), self.contigs_db_hash))

        # the authoritative guard: the sequences to predict must be byte-identical to those the MSAs were
        # generated from. This rests on export_clean_genes_to_fasta being fully deterministic for a given
        # contigs-db -- i.e. get_sequences_for_gene_callers_ids and skip_gene_if_not_clean must always
        # produce the same clean-gene set and byte order. If a future change makes either of those
        # non-deterministic or dependent on args not captured by the checkpoint, resume will break here.
        if manifest.get('query_fasta_hash') != utils.get_file_md5(fasta_path):
            raise ConfigError("The genes and sequences --only-predict is about to work on do not match the ones the MSA "
                              "checkpoint in '%s' was built from. This usually means the genes of interest changed, the "
                              "genes were re-called, or the contigs database was edited between the --only-msa and "
                              "--only-predict steps, or that the checkpoint was written by a different version of anvi'o. "
                              "Because ColabFold's MSAs are tied to the exact sequences they were generated from, anvi'o "
                              "will not predict structures against a mismatched checkpoint. Please re-run --only-msa "
                              "(with a new --dump-dir) to regenerate the MSAs." % out_dir)

        # finally, make sure there is exactly one MSA per gene, each built for that gene's sequence
        self.colabfold.check_msas(os.path.join(out_dir, 'msas'), fasta_path)


    def report_colabfold_missing_genes(self, genes_missing, genes_with_wrong_sequence, genes_not_stored, clean_sequences, out_dir):
        """Tell the user which genes ColabFold did not predict, why when anvi'o can tell, and how to get them.

        The missing genes are split in two. Those that ran out of memory (ColabFold reported its GPU
        memory was not enough, or colabfold_batch was killed while working on them) would fail the same
        way on the same machine, so they are set aside, and so are the genes colabfold_batch never got to
        before it was killed that are at least as long as the gene it was killed on. All the others (shorter
        genes it never got to, genes it never got to because it stopped for another reason, or genes that
        failed for another reason) can simply be predicted again. Each
        group's selection is written to a file next to the structure database, and the
        anvi-update-structure-database command that predicts it is printed.
        genes_not_stored is {gene: error} for the genes whose output anvi'o could not read or store.
        """

        diagnosis = self.colabfold.diagnose_batch_run(out_dir)

        out_of_memory, in_progress, not_reached, msa_failed, features_failed, wrong_sequence, not_stored, unexplained = [], [], [], [], [], [], [], []
        for gene in genes_missing:
            jobname = self.colabfold.get_jobname(gene)
            if gene in genes_not_stored:
                not_stored.append(gene)
            elif gene in genes_with_wrong_sequence:
                wrong_sequence.append(gene)
            elif jobname in diagnosis['gpu_memory']:
                out_of_memory.append(gene)
            elif jobname == diagnosis['in_progress']:
                in_progress.append(gene)
            elif jobname in diagnosis['msa_failed']:
                msa_failed.append(gene)
            elif jobname in diagnosis['features_failed']:
                features_failed.append(gene)
            elif diagnosis['crashed']:
                not_reached.append(gene)
            else:
                unexplained.append(gene)

        # with --rerun-genes, a gene ColabFold did not predict again keeps the structure it had
        def no_structure(genes):
            kept = len([gene for gene in genes if gene in self.structure_db.genes_with_structure])
            verb = 'has' if len(genes) == 1 else 'have'
            if not kept:
                return '%s no structure' % verb
            elif kept == len(genes):
                return '%s no new structure (%s the structure %s had)' % (verb, 'it kept' if kept == 1 else 'they all kept', 'it' if kept == 1 else 'they')
            else:
                return '%s no new structure (%d of them kept the structure they had)' % (verb, kept)

        if diagnosis['crashed']:
            self.run.warning("ColabFold's '%s' %s before it was done, so %d of the %d genes anvi'o sent to ColabFold "
                             "%s. Here is what anvi'o could learn about them from ColabFold's log (%s)." %
                             (self.colabfold.batch_program,
                              'was killed (most often by the system, for using more memory than it was allowed)' if diagnosis['killed'] else 'stopped with an error',
                              len(genes_missing), len(clean_sequences), no_structure(genes_missing), os.path.join(out_dir, 'log.txt')),
                             header="COLABFOLD DID NOT FINISH")
        else:
            self.run.warning("%d of the %d genes anvi'o sent to ColabFold %s. Here is what anvi'o could learn about "
                             "them, from ColabFold's log (%s) and from its output." %
                             (len(genes_missing), len(clean_sequences), no_structure(genes_missing), os.path.join(out_dir, 'log.txt')),
                             header="SOME GENES HAVE NO STRUCTURE")

        longest = lambda genes: max([len(clean_sequences[gene]) for gene in genes])
        if out_of_memory:
            self.run.info('Not enough GPU memory', '%s (the longest is %d aa)' % (P('gene', len(out_of_memory)), longest(out_of_memory)))
        if in_progress:
            self.run.info('Being predicted when ColabFold %s' % ('was killed' if diagnosis['killed'] else 'stopped'),
                          '%s (%d aa)' % (P('gene', len(in_progress)), longest(in_progress)))
        if not_reached:
            self.run.info('Never reached', '%s (the longest is %d aa)' % (P('gene', len(not_reached)), longest(not_reached)))
        if msa_failed:
            self.run.info('MSA failed', P('gene', len(msa_failed)))
        if features_failed:
            self.run.info('Input features failed', P('gene', len(features_failed)))
        if wrong_sequence:
            self.run.info('Structure of another sequence', P('gene', len(wrong_sequence)), mc='red')
        if not_stored:
            self.run.info('Output anvi\'o could not store', P('gene', len(not_stored)), mc='red')
        if unexplained:
            self.run.info('No reason given by ColabFold', P('gene', len(unexplained)))

        if wrong_sequence:
            self.run.warning("ColabFold produced structures for %s that do not match their amino acid sequence "
                             "(e.g., gene %s), so anvi'o did not store them. This should never happen, and the anvi'o "
                             "developers would love to hear about it." %
                             (P('gene', len(wrong_sequence)), ', '.join([str(g) for g in wrong_sequence[:5]])), header="WRONG STRUCTURES")

        if not_stored:
            self.run.warning("Anvi'o could not read or store what ColabFold produced for %s, so %s %s. Here is "
                             "the error for gene %d: \"%s\"" %
                             (P('gene', len(not_stored)), 'it' if len(not_stored) == 1 else 'they', no_structure(not_stored),
                              not_stored[0], genes_not_stored[not_stored[0]]),
                             header="OUTPUT ANVI'O COULD NOT STORE")

        # the memory a prediction needs grows with the length of the protein, so when colabfold_batch was
        # killed for its memory, the genes it never got to that are at least as long as the gene it was
        # killed on would most likely be killed too. ColabFold predicts the shortest queries first by
        # default, so these are usually all the genes it never got to
        too_long = []
        if diagnosis['killed'] and in_progress:
            too_long = [gene for gene in not_reached if len(clean_sequences[gene]) >= longest(in_progress)]

        set_aside = out_of_memory + (in_progress if diagnosis['killed'] else []) + too_long
        to_retry = [gene for gene in genes_missing if gene not in set_aside]

        prefix = os.path.splitext(self.structure_db_path)[0]
        genes_reached_by_retry = set([])

        if to_retry:
            retry_path = self.get_path_not_taken(prefix + '-COLABFOLD-RETRY', '.txt')
            genes_reached_by_retry = self.write_colabfold_selection_file(to_retry, retry_path)
            num_to_rerun = len(genes_reached_by_retry & self.structure_db.genes_with_structure)

            notes = ''
            if self.input_source.input_type == 'pangenome':
                # a pangenome is updated by gene cluster, so the update reaches every member of these
                # clusters, not only the missing ones
                gene_cluster_of = lambda gene: self.input_source.get_protein_spec(gene)['gene_cluster_id']
                notes += "A pangenome is updated by gene cluster, so the file lists the gene clusters of these genes. "
                shared = sorted(set([gene_cluster_of(g) for g in to_retry]) & set([gene_cluster_of(g) for g in set_aside]))
                if shared:
                    notes += ("Careful: %s (%s) also %s a gene that ran out of memory, which the command will try again too, "
                              "and which may run out of memory again. " %
                              (P('gene cluster', len(shared)), ', '.join(shared[:5]) + (', ...' if len(shared) > 5 else ''),
                               'has' if len(shared) == 1 else 'have'))
            if num_to_rerun:
                notes += ("Since %s this command reaches already %s a structure in the database, the command includes "
                          "--rerun-genes, which replaces %s. " %
                          (P('gene', num_to_rerun), 'has' if num_to_rerun == 1 else 'have', 'it' if num_to_rerun == 1 else 'them'))

            self.run.warning("Anvi'o wrote the %s that can be predicted again to '%s'. The command below will predict "
                             "them and add them to your structure database. %s%s" %
                             (P('gene', len(to_retry)), retry_path, notes, self.get_colabfold_update_command_notes()),
                             header="HOW TO PREDICT THE MISSING GENES", lc='green')
            # written as is, so the command is not wrapped and can be copied as a single line
            self.run.write(self.get_colabfold_update_command(retry_path, num_to_rerun > 0, '-RETRY') + '\n\n')

        if set_aside:
            memory_path = self.get_path_not_taken(prefix + '-COLABFOLD-OUT-OF-MEMORY', '.txt')
            genes_reached = self.write_colabfold_selection_file(set_aside, memory_path)
            # the command above gives a structure to the genes it reaches, so this one must be able to
            # predict them again whichever of the two runs first
            rerun_needed = len(genes_reached & (self.structure_db.genes_with_structure | genes_reached_by_retry)) > 0
            num_ran_out = len(set_aside) - len(too_long)
            self.run.warning("%s ran out of memory%s (the longest is %d aa), so %s would %s on the same machine%s. "
                             "Predicting a protein takes memory that grows with the square of its length, and ColabFold "
                             "uses the main memory of the machine once the GPU memory is full. Anvi'o wrote %s to '%s'. "
                             "To try again on a machine with more memory, run the command below there%s. %s" %
                             (P('gene', num_ran_out),
                              (", and ColabFold never got to %s that %s at least as long as the gene it was killed on" %
                               (P('more gene', len(too_long)), 'is' if len(too_long) == 1 else 'are')) if too_long else '',
                              longest(set_aside), 'it' if len(set_aside) == 1 else 'they',
                              'most likely fail' if too_long else 'fail again',
                              (" and anvi'o left %s out of the command above" % ('it' if len(set_aside) == 1 else 'them')) if to_retry else '',
                              'it' if len(set_aside) == 1 else 'them', memory_path,
                              ' (it includes --rerun-genes, since it reaches genes that have a structure or that the command above will predict)' if rerun_needed else '',
                              # the notes are only given once, with the first command
                              ('What anvi\'o said about the command above applies to this one too.' if self.get_colabfold_update_command_notes() else '')
                               if to_retry else self.get_colabfold_update_command_notes()),
                             header="GENES THAT RAN OUT OF MEMORY")
            self.run.write(self.get_colabfold_update_command(memory_path, rerun_needed, '-OUT-OF-MEMORY') + '\n\n')


    @staticmethod
    def get_path_not_taken(stem, extension=''):
        """Return stem + extension, or stem-2 + extension, stem-3 + extension, ... if it exists.

        Files and directories that report on a ColabFold run get a path of their own, so they do not replace
        those of an earlier run, which may list other genes or be the input of this run.
        """

        path = stem + extension
        suffix = 2
        while os.path.exists(path):
            path = '%s-%d%s' % (stem, suffix, extension)
            suffix += 1

        return path


    def write_colabfold_selection_file(self, genes, output_path):
        """Write the selection that makes anvi-update-structure-database predict `genes` into output_path.

        For a contigs database this is one gene caller id per line (--genes-of-interest). A pangenome is
        updated by gene cluster (--gene-clusters-of-interest), so it is the gene clusters of these genes.
        Returns the genes the update would reach: `genes`, and, when every member of a gene cluster is
        modelled, the other members of these gene clusters. The update refuses to predict those that already
        have a structure without --rerun-genes, such as genes that kept their structure from an earlier run
        when a --rerun-genes update failed to predict them again.
        """

        genes_reached = set(genes)

        if self.input_source.input_type == 'pangenome':
            gene_clusters = sorted(set([self.input_source.get_protein_spec(gene)['gene_cluster_id'] for gene in genes]))
            selection = gene_clusters

            if not self.input_source.select_representative:
                proteins = self.structure_db.get_proteins_dataframe()
                genes_reached |= set(proteins.loc[proteins['gene_cluster_id'].isin(gene_clusters), 'protein_id'].astype(int))
        else:
            selection = [str(gene) for gene in sorted(genes)]

        with open(output_path, 'w') as output:
            output.write('\n'.join(selection) + '\n')

        return genes_reached


    # stands for the path to the ColabFold database in the commands anvi'o prints, when it does not know it. It has
    # no characters the shell would act on, so a command pasted without replacing it fails with a missing path
    colabfold_db_placeholder = 'PATH/TO/COLABFOLD_DB'

    def get_colabfold_update_command(self, selection_path, rerun_needed, dump_dir_suffix):
        """Return the anvi-update-structure-database command that predicts the selection in selection_path.

        dump_dir_suffix is added to the --dump-dir of this run, so commands printed together each get their own.
        """

        A = lambda x: self.args.__dict__.get(x)

        cmd = ['anvi-update-structure-database', '-s', self.structure_db_path]

        if self.input_source.input_type == 'pangenome':
            cmd += ['--pan-db', self.pan_db_path, '--genomes-storage', self.input_source.genomes_storage_path]
            if self.input_source.select_representative:
                cmd += ['--select-representative']
            cmd += ['--gene-clusters-of-interest', selection_path]
        else:
            cmd += ['--contigs-db', self.contigs_db_path, '--genes-of-interest', selection_path]

        if A('colabfold_conda_env'):
            cmd += ['--colabfold-conda-env', A('colabfold_conda_env')]

        # the MSA source is fixed by the database; a local database path is machine-specific and is only
        # known here if it was given to this run (--only-predict does not need one)
        if self.colabfold_params['colabfold_msa_source'] == 'local':
            cmd += ['--colabfold-db', A('colabfold_db') or self.colabfold_db_placeholder]
        else:
            cmd += ['--colabfold-msa-server']

        if self.num_threads:
            cmd += ['--num-threads', str(self.num_threads)]

        if self.dump_dir:
            # the update writes fresh ColabFold output, so it needs a --dump-dir that does not exist yet
            cmd += ['--dump-dir', self.get_path_not_taken(self.dump_dir.rstrip('/') + dump_dir_suffix)]

        if rerun_needed:
            cmd += ['--rerun-genes']

        return ' '.join([shlex.quote(str(x)) for x in cmd])


    def get_colabfold_update_command_notes(self):
        """Return what the user needs to know to run the commands of get_colabfold_update_command, if anything"""

        notes = ''

        if self.only_predict:
            notes += ("This run predicted structures from the MSAs of an earlier --only-msa run. Run the command as it is "
                      "to make the MSAs and predict structures in one go, or, to split the two steps the same way, run it "
                      "first with --only-msa, then again with --only-predict. ")

        if self.colabfold_params['colabfold_msa_source'] == 'local' and not self.args.__dict__.get('colabfold_db'):
            notes += ("Replace %s with the path to your ColabFold database, which this run did not need and so does not "
                      "know. " % self.colabfold_db_placeholder)

        return notes.strip()


    def process_colabfold_gene(self, protein_id, out_dir, sequence):
        """Locate and parse a single gene's ColabFold output into a structure_info dict.

        The structure is only accepted if its residues spell `sequence`, the gene's amino acid sequence;
        otherwise `wrong_sequence` is set and the gene is treated as having no structure. A structure
        without its scores file raises, since ColabFold writes both for every query it finishes. Missing
        genes are reported together after all genes are processed (see report_colabfold_missing_genes).
        """

        structure_info = {
            'protein_id': protein_id,
            'has_structure': False,
        }

        pdb_path, scores_path = self.colabfold.get_output_paths(out_dir, self.colabfold.get_jobname(protein_id))

        if not pdb_path:
            return structure_info

        # the case is ignored, as when the MSAs are checked (see colabfold.ColabFold.check_msas)
        if Structure(pdb_path).get_sequence().upper() != sequence.upper():
            structure_info['wrong_sequence'] = True
            return structure_info

        if not scores_path:
            raise ConfigError("ColabFold wrote a structure for this gene, but not its scores file. This happens when "
                              "colabfold_batch stops while it is saving the results of a gene.")

        # parse the scores JSON once here and pass the dict to both consumers below
        scores = self.read_colabfold_scores(scores_path)

        structure_info['results'] = self.create_results_dict_for_colabfold_structure(protein_id, pdb_path, scores)
        structure_info['has_structure'] = True

        residue_info = self.get_gene_contribution_to_residue_info_table(
            protein_id=protein_id,
            pdb_filepath=pdb_path,
        )
        structure_info['residue_info'] = self.add_plddt_to_residue_info(residue_info, scores)

        return structure_info


    def create_results_dict_for_colabfold_structure(self, protein_id, pdb_path, scores):
        """Build a results dict (mirroring the MODELLER/external contract) for a ColabFold structure

        ColabFold reports confidence with per-residue pLDDT and model-level pTM instead of MODELLER's
        DOPE/GA341/molpdf scores. Here we record the model-level metrics; per-residue pLDDT is added to
        the residue_info table separately (see add_plddt_to_residue_info). `scores` is the parsed
        ColabFold scores dict (or None if it was missing).
        """

        mean_plddt, ptm = None, None
        if scores is not None:
            plddt = scores.get('plddt', [])
            if len(plddt):
                mean_plddt = float(np.mean(plddt))
            if scores.get('ptm', None) is not None:
                ptm = float(scores['ptm'])

        return {
            'templates': {'pdb_id': ['none'], 'chain_id': ['none'], 'proper_percent_similarity': [0], 'percent_similarity': [0], 'align_fraction': [0]},
            'models': {'mean_plddt': [mean_plddt], 'ptm': [ptm], 'picked_as_best': [True]},
            'protein_id': protein_id,
            'structure_exists': True,
            'best_model_path': pdb_path,
            'best_score': mean_plddt,
        }


    def add_plddt_to_residue_info(self, residue_info, scores):
        """Attach ColabFold's per-residue pLDDT to the residue_info dataframe, aligned by codon_order_in_gene

        `scores` is the parsed ColabFold scores dict (or None if it was missing).
        """

        if scores is None:
            return residue_info

        plddt = scores.get('plddt', [])
        plddt_per_codon_order = {codon_order: value for codon_order, value in enumerate(plddt)}
        residue_info['plddt'] = residue_info['codon_order_in_gene'].map(plddt_per_codon_order)

        return residue_info


    def read_colabfold_scores(self, scores_path):
        """Load a ColabFold scores JSON file"""

        with open(scores_path) as f:
            return json.load(f)


    def run_multi_thread(self, genes_of_interest):
        structure_infos = []

        manager = multiprocessing.Manager()
        available_index_queue = manager.Queue()
        output_queue = manager.Queue(self.queue_size)

        # Get the genes of interest
        num_genes = len(genes_of_interest)

        # put contig indices into the queue to be read from within the worker
        for g in genes_of_interest:
            available_index_queue.put(g)

        processes = []
        for _ in range(self.num_threads):
            processes.append(multiprocessing.Process(target=StructureSuperclass.worker, args=(self, available_index_queue, output_queue)))

        for proc in processes:
            proc.start()

        mem_tracker = terminal.TrackMemory(at_most_every=0.1)
        mem_usage, mem_diff = mem_tracker.start()

        num_with_structure = 0
        num_without_structure = 0
        num_tried = 0

        self.progress.new('Using %d threads' % self.num_threads, progress_total_items=num_genes)
        msg = self.msg() % (num_tried, num_genes, num_with_structure, mem_usage, mem_diff)
        self.progress.update(msg)

        while num_tried < num_genes:
            try:
                structure_info = output_queue.get()

                if isinstance(structure_info, Exception):
                    # If thread returns an exception, we raise it and kill the main thread.
                    raise structure_info

                protein_id = structure_info['protein_id']

                # Add it to the storage buffer
                structure_infos.append(structure_info)

                num_tried += 1
                self.structure_db.genes_queried.add(protein_id)
                self.structure_db.register_protein(self.input_source.get_protein_spec(protein_id))

                if structure_info['has_structure']:
                    num_with_structure += 1
                    self.structure_db.genes_with_structure.add(protein_id)
                else:
                    num_without_structure += 1
                    self.structure_db.genes_without_structure.add(protein_id)

                if mem_tracker.measure():
                    mem_usage = mem_tracker.get_last()
                    mem_diff = mem_tracker.get_last_diff()

                self.progress.increment(num_tried)
                msg = self.msg() % (num_tried, num_genes, num_with_structure, mem_usage, mem_diff)
                self.progress.update(msg)

                if self.write_buffer_size > 0 and num_with_structure % self.write_buffer_size == 0:
                    self.progress.update('%d/%d GENES PROCESSED | WRITING TO DB 💾 ...' % (num_tried, num_genes))

                    # Store tables
                    self.store_genes(structure_infos)

                    # Empty storage buffer
                    structure_infos = []

                    # Update self table
                    self.structure_db.persist_proteins()

                    self.progress.update(msg)

            except KeyboardInterrupt:
                self.run.info_single("Anvi'o received SIGINT, terminating all processes...", nl_before=2)
                break

            except Exception as worker_error:
                # An exception was thrown in one of the profile workers. We kill all processes in this case
                self.progress.end()
                for proc in processes:
                    proc.terminate()
                raise worker_error

        for proc in processes:
            proc.terminate()

        self.progress.update('%d/%d GENES PROCESSED | WRITING TO DB 💾 ...' % (num_tried, num_genes))

        # Store tables
        self.store_genes(structure_infos)

        # Empty storage buffer
        structure_infos = []

        # Update self table
        self.structure_db.persist_proteins()

        self.progress.end(timing_filepath='anvio.debug.timing.txt' if anvio.DEBUG else None)

        if not num_with_structure:
            self.warn_no_structures_modelled()

        self.structure_db.disconnect()

        self.run.info("Structure database", self.structure_db_path)


    def run_single_thread(self, genes_of_interest):
        num_genes = len(genes_of_interest)

        mem_tracker = terminal.TrackMemory(at_most_every=0.1)
        mem_usage, mem_diff = mem_tracker.start()

        num_with_structure = 0
        num_without_structure = 0
        num_tried = 0

        self.progress.new('Using 1 thread', progress_total_items=num_genes)
        msg = self.msg() % (num_tried, num_genes, num_with_structure, mem_usage, mem_diff)
        self.progress.update(msg)

        try:
            for protein_id in genes_of_interest:
                structure_info = self.process_gene(protein_id)
                num_tried += 1

                self.progress.increment(num_tried)
                msg = self.msg() % (num_tried, num_genes, num_with_structure, mem_usage, mem_diff)
                self.progress.update(msg)

                if mem_tracker.measure():
                    mem_usage = mem_tracker.get_last()
                    mem_diff = mem_tracker.get_last_diff()

                self.store_gene(structure_info)

                self.dump_raw_results(structure_info)

                self.structure_db.genes_queried.add(protein_id)
                self.structure_db.register_protein(self.input_source.get_protein_spec(protein_id))

                if structure_info['has_structure']:
                    num_with_structure += 1
                    self.structure_db.genes_with_structure.add(protein_id)
                else:
                    num_without_structure += 1
                    self.structure_db.genes_without_structure.add(protein_id)

                # We update self.table every gene because there is no GIL cost with single thread and it
                # allows user to CTRL+C and still have a valid DB
                self.structure_db.persist_proteins()
        except KeyboardInterrupt:
            self.run.info_single("Anvi'o received SIGINT, terminating all processes...", nl_before=2)

        self.progress.end(timing_filepath='anvio.debug.timing.txt' if anvio.DEBUG else None)

        if not num_with_structure:
            self.warn_no_structures_modelled()

        self.structure_db.disconnect()

        self.run.info("Structure database", self.structure_db_path)


    def warn_no_structures_modelled(self):
        """A structure database without any structure is a valid outcome, so we only let the user know."""
        self.run.warning("None of your genes of interest got a structure. Anvi'o will still finish the structure "
                         "database, which records the genes it tried.",
                         header="NO STRUCTURES")


    def msg(self):
        return '│ PROCESSED: %d/%d │ STRUCTURES: %d │ MEMORY: 🧠  %s (%s) │'


    def process_gene(self, protein_id):
        structure_info = {
            'protein_id': protein_id,
            'has_structure': False,
        }

        if self.run_mode == 'modeller':
            directory = filesnpaths.get_temp_directory_path()

            # Export sequence
            target_fasta_path = filesnpaths.get_temp_file_path()
            self.input_source.write_amino_acid_fasta(protein_id, target_fasta_path, simple_headers=True)

            try:
                filesnpaths.is_file_fasta_formatted(target_fasta_path)
            except FilesNPathsError:
                self.run.warning("You wanted to model a structure for gene ID %d, but the exported FASTA file "
                                 "is not what anvi'o considers a FASTA formatted file. The reason why this "
                                 "occassionally happens has not been investigated, but if it is any consolation, "
                                 "it is not your fault. You may want to try again, and maybe it will work. Or "
                                 "maybe it will not. Regardless, at this time anvi'o cannot model the gene. "
                                 "Here is the temporary fasta file path: %s " % (protein_id, target_fasta_path))
                return structure_info

            if self.skip_gene_if_not_clean(protein_id, fasta_path=target_fasta_path):
                return structure_info

            # Model structure
            structure_info['results'] = self.run_modeller(target_fasta_path, directory)

        elif self.run_mode == 'external':

            structure = Structure(self.input_source.get_external_structure_path(protein_id))
            if self.skip_gene_if_not_clean(protein_id, sequence=structure.get_sequence()):
                return structure_info

            structure_info['results'] = self.create_results_dict_for_external_structure(protein_id)

        # Annotate residues
        if structure_info['results']['structure_exists']:
            structure_info['has_structure'] = True

            structure_info['residue_info'] = self.get_gene_contribution_to_residue_info_table(
                protein_id=protein_id,
                pdb_filepath=structure_info['results']['best_model_path'],
            )

        return structure_info


    def create_results_dict_for_external_structure(self, protein_id):
        return {
            'templates': {'pdb_id': ['none'], 'chain_id': ['none'], 'proper_percent_similarity': [0], 'percent_similarity': [0], 'align_fraction': [0]},
            'models': {'molpdf': [0], 'GA341_score': [0], 'DOPE_score': [0], 'picked_as_best': [True]},
            'protein_id': protein_id,
            'structure_exists': True,
            'best_model_path': self.input_source.get_external_structure_path(protein_id),
            'best_score': None,
            'scoring_method': self.modeller_params['scoring_method'],
            'percent_cutoff': self.modeller_params['percent_cutoff'],
            'alignment_fraction_cutoff': self.modeller_params['alignment_fraction_cutoff'],
            'very_fast': self.modeller_params['very_fast'],
            'deviation': self.modeller_params['deviation'],
        }


    def skip_gene_if_not_clean(self, protein_id, fasta_path=None, sequence=None):
        """Do not try modelling gene if it is not clean

        Parameters
        ==========
        protein_id : int
            What is the gene callers id?
        fasta_path : str, None
            Provide either the path to the amino acid fasta
        sequence : str, None
            Or the amino acid sequence itself. Don't provide both
        """

        if not (fasta_path or sequence):
            raise ConfigError("skip_gene_if_not_clean :: provide a fasta_path or sequence")
        if fasta_path and sequence:
            raise ConfigError("skip_gene_if_not_clean :: don't provide both a fasta_path and a sequence")

        if fasta_path:
            fasta = u.SequenceSource(fasta_path); next(fasta)
            sequence = fasta.seq

        try:
            utils.is_gene_sequence_clean(sequence, amino_acid=True, can_end_with_stop=False, must_start_with_met=False)
            return False
        except ConfigError as error:
            self.run.warning("You wanted to model a structure for gene ID %d, but it is not what anvi'o "
                             "considers a 'clean gene'. Anvi'o will move onto the next gene. Here is the "
                             "error that was raised: \"%s\"" % (protein_id, error.e))
            return True


    def get_gene_contribution_to_residue_info_table(self, protein_id, pdb_filepath):
        results = [
            self.dssp.run(pdb_filepath, dont_run=self.skip_DSSP, drop=['aa']),
            self.run_contact_map_annotation(pdb_filepath),
            self.run_residue_identity_annotation(protein_id, pdb_filepath),
        ]
        residue_annotation_for_gene = pd.concat(results, axis=1, sort=True)

        # add protein_id and codon_order_in_gene as 0th and 1st columns
        residue_annotation_for_gene.insert(0, "protein_id", protein_id)
        residue_annotation_for_gene.insert(1, "codon_order_in_gene", residue_annotation_for_gene.index)

        return residue_annotation_for_gene


    def run_residue_identity_annotation(self, protein_id, pdb_filepath):
        """A small routine to return a data frame containing codon numbers, codons, and amino acids"""

        nt_sequence = self.input_source.get_nucleotide_sequence(protein_id)

        seq_dict = {"codon_order_in_gene": [],
                    "codon_number":        [],
                    "codon":               [],
                    "amino_acid":          []}

        last_codon = nt_sequence[-3:]
        if last_codon in ['TAA', 'TAG', 'TGA']:
            gene_length_in_codons = len(nt_sequence)//3 - 1 # subtract 1 because it's the stop codon
        else:
            gene_length_in_codons = len(nt_sequence)//3

        for codon_order_in_gene in range(gene_length_in_codons):
            seq_dict["codon_order_in_gene"].append(codon_order_in_gene)
            seq_dict["codon_number"].append(codon_order_in_gene+1)
            seq_dict["codon"].append(nt_sequence[3*codon_order_in_gene:3*(codon_order_in_gene + 1)])
            seq_dict["amino_acid"].append(constants.codon_to_AA[nt_sequence[3*codon_order_in_gene:3*(codon_order_in_gene + 1)]])

        return pd.DataFrame(seq_dict).set_index("codon_order_in_gene")


    def run_contact_map_annotation(self, pdb_path):
        """Returns the contact map in compressed form with index 'codon_order_in_gene' and column 'contact_numbers'"""

        # Run ContactMap class
        contact_map_long_form = Structure(pdb_path).get_boolean_contact_map(compressed=True, c='number')

        # Customize for this class and return
        column_rename = {
            'codon_number': 'codon_order_in_gene',
            'contacts': 'contact_numbers',
        }

        contact_map_long_form['codon_number'] -= 1

        return contact_map_long_form.rename(columns=column_rename).set_index('codon_order_in_gene')


    def run_modeller(self, target_fasta_path, directory):
        """Calls and returns results of MODELLER.MODELLER driver"""

        return MODELLER.MODELLER(self.args, target_fasta_path, directory=directory, lazy_init=True, skip_warnings=True).process()


    def dump_raw_results(self, structure_info):
        """Dump all raw modeller output into output_gene_dir if a --dump-dir (self.dump_dir) was given"""

        if not self.dump_dir:
            return

        if 'results' not in structure_info:
            return

        # the subdirectory is named after the protein (== gene caller id for a contigs-db input). We use
        # the structure_info key rather than the prediction engine's own results key, which is engine
        # specific (e.g. MODELLER derives it from the FASTA defline).
        output_gene_dir = os.path.join(self.dump_dir, str(structure_info['protein_id']))
        shutil.move(structure_info['results']['directory'], output_gene_dir)


    def store_gene(self, structure_info):
        """Store a gene's info into the structure database"""

        if 'results' not in structure_info:
            # There is nothing to store
            return

        protein_id = structure_info["protein_id"]
        results = structure_info['results']

        # If the gene is present in the database, remove it first
        if protein_id in self.structure_db.genes_with_structure:
            # We do not remove the gene from self because that is handled in _run
            self.structure_db.remove_gene(protein_id, remove_from_self=False)

        # templates is always added, even when structure was not modelled
        templates = pd.DataFrame(results['templates'])
        templates.insert(0, 'protein_id', protein_id)
        self.structure_db.entries[t.templates_table_name] = \
            pd.concat([self.structure_db.entries[t.templates_table_name], templates])
        self.structure_db.store(t.templates_table_name)

        # entries that are only added if a structure was modelled
        if results['structure_exists']:

            # models. Different engines populate different score columns (MODELLER: molpdf/GA341/DOPE;
            # ColabFold: mean_plddt/ptm), so any column the engine did not produce is filled with NULL
            models = pd.DataFrame(results['models'])
            models.insert(0, 'protein_id', protein_id)
            for column in t.models_table_structure:
                if column not in models.columns:
                    models[column] = None
            self.structure_db.entries[t.models_table_name] = \
                pd.concat([self.structure_db.entries[t.models_table_name], models])
            self.structure_db.store(t.models_table_name)

            # pdb file data
            pdb_file = open(results['best_model_path'], 'rb')
            pdb_contents = pdb_file.read()
            pdb_file.close()
            pdb_table_entry = (protein_id, pdb_contents)
            self.structure_db.entries[t.pdb_data_table_name].append(pdb_table_entry)
            self.structure_db.store(t.pdb_data_table_name)

            # residue_info. The per-residue plddt column is only produced by ColabFold, so it is filled
            # with NULL for other engines
            residue_info = structure_info['residue_info']
            for column in t.residue_info_table_structure:
                if column not in residue_info.columns:
                    residue_info[column] = None
            self.structure_db.entries[t.residue_info_table_name] = \
                pd.concat([self.structure_db.entries[t.residue_info_table_name], residue_info])
            self.structure_db.store(t.residue_info_table_name)



    def store_genes(self, structure_infos):
        """Store info for a list of structure_infos. Calls self.store_gene"""

        for structure_info in structure_infos:
            self.store_gene(structure_info)
            self.dump_raw_results(structure_info)


class DSSPClass(object):
    def __init__(self, executable=None, skip_sanity_check=False):
        self.executable = executable
        self.skip_sanity_check = skip_sanity_check

        self.fields = [
            'codon_order_in_gene',
            'aa',
            'sec_struct',
            'rel_solvent_acc',
            'phi',
            'psi',
            'NH_O_1_index',
            'NH_O_1_energy',
            'O_NH_1_index',
            'O_NH_1_energy',
            'NH_O_2_index',
            'NH_O_2_energy',
            'O_NH_2_index',
            'O_NH_2_energy',
        ]

        if not self.skip_sanity_check:
            self.set_executable()
            utils.is_program_exists(self.executable)
            self.is_executable_a_working_DSSP_program()


    def run(self, pdb_filepath, drop=[], dont_run=False):
        """Run DSSP through Biopython. Return a dataframe

        Parameters
        ==========
        pdb_filepath : str
            Path to the pdb file you wish to run on. Assumes first model in file

        drop : list, []
            Which of self.fields do you want to removed from the dataframe?

        dont_run : bool, False
            If True, DSSP is not actually run. Instead, an empty dataframe is populated
        """

        if dont_run:
            # We don't actually run DSSP, we just make a dataframe populated with null values
            return self.get_null_dataframe(pdb_filepath, drop=drop)

        # Determine the model name by loading the structure file
        p = PDBParser()
        structure = p.get_structure(None, pdb_filepath)
        model = structure[0] # pdb files can have multiple models. DSSP assumes the first.

        # run DSSP
        residue_annotation = DSSP(model, pdb_filepath, dssp=self.executable, acc_array='Wilke')

        # convert to a digestible format
        return self.convert_DSSP_output_from_biopython_to_dataframe(residue_annotation, drop=drop)


    def get_null_dataframe(self, pdb_filepath, drop=[]):
        """Return a correctly sized dataframe with all null values, and codon_order_in_gene as the index"""

        # Get number of residues from PDB file
        num_residues = len(PDBParser().get_structure(None, pdb_filepath)[0].child_list[0])

        # Fields that take on null values
        fields = [field for field in self.fields if field not in drop and field != 'codon_order_in_gene']

        # Dict to define which column gets which null value
        fields_to_null_value_dict = {
            field: {'integer': np.nan, 'text': '', 'real': np.nan}[typ]
            for field, typ in zip(t.residue_info_table_structure, t.residue_info_table_types)
            if field in fields
        }

        d = {field: [fields_to_null_value_dict[field]] * num_residues for field in fields}

        return pd.DataFrame(d)


    def set_executable(self):
        """Determine which DSSP executables exist and should be used. Set to self.executable"""

        if self.executable:
            utils.is_program_exists(self.executable, dont_raise=True)
            return

        # Determine what DSSP program should be used. Tries mkdssp and then dssp, and raises
        # error if neither are found. mkdssp is newer and preferred
        if utils.is_program_exists("mkdssp", dont_raise=True):
            self.executable = "mkdssp"
        elif utils.is_program_exists("dssp", dont_raise=True):
            self.executable = "dssp"
        else:
            raise ConfigError("'mkdssp' or 'dssp' must be installed on your system, but "
                              "neither seem to appear in your path :/ If you are certain you have either on your "
                              "system (for instance you can run either by typing 'mkdssp' or 'dssp' in your terminal "
                              "window), you may want to send a detailed bug report. If you want to install DSSP, "
                              "check out http://merenlab.org/2016/06/18/installing-third-party-software/#dssp. "
                              "If you want to skip secondary structure and solvent accessibility annotation, "
                              "provide the flag --skip-DSSP.")


    def is_executable_a_working_DSSP_program(self):
        test_input = os.path.join(os.path.dirname(anvio.__file__), 'tests/sandbox/mock_data_for_structure/STRUCTURES/0.pdb')

        p = PDBParser()
        test_structure = p.get_structure('test', test_input)
        test_model = test_structure[0] # pdb files can have multiple models. DSSP assumes the first.

        # run DSSP
        try:
            test_residue_annotation = DSSP(test_model, test_input, dssp = self.executable, acc_array = "Wilke")
        except Exception:
            raise ConfigError('Your executable of DSSP, `{}`, doesn\'t appear to be working. For information on how to test '
                              'that your version is working correctly, please visit '
                              'http://merenlab.org/2016/06/18/installing-third-party-software/#dssp'
                               .format(self.executable))

        if not len(test_residue_annotation.keys()):
            raise ConfigError("Your executable of DSSP, `{}`, exists but didn't return any meaningful output. This "
                              "is a known issue with certain distributions of DSSP. For information on how to test "
                              "that your version is working correctly, please visit "
                              "http://merenlab.org/2016/06/18/installing-third-party-software/#dssp"
                               .format(self.executable))

        try:
            self.convert_DSSP_output_from_biopython_to_dataframe(test_residue_annotation)
        except:
            import pickle
            with open('troubleshoot_DDSP_output.pickle', 'wb') as output:
                pickle.dump(test_residue_annotation, output, pickle.HIGHEST_PROTOCOL)
            raise ConfigError('Your executable of DSSP ran and produced an output, but anvi\'o wasn\'t able to correctly parse it. '
                              'This is probably our fault. In your working directory should exist a file named "troubleshoot_DDSP_output.pickle". '
                              'Please send this to an anvio developer so that we can help identify what went wrong.')


    def convert_DSSP_output_from_biopython_to_dataframe(self, dssp_biopython_object, drop=[]):
        """Convert the output of the DSSP module in Biopython to a dataframe

        From the DSSP module in Biopython:

            ============ ==================== ================
            Tuple Index  Biopython            Anvi'o
            ============ ==================== ================
            0            DSSP index           codon_order_in_gene
            1            Amino acid           aa
            2            Secondary structure  sec_struct
            3            Relative ASA         rel_solvent_acc
            4            Phi                  phi
            5            Psi                  psi
            6            NH__>O_1_relidx      NH_O_1_index
            7            NH__>O_1_energy      NH_O_1_energy
            8            O__>NH_1_relidx      O_NH_1_index
            9            O__>NH_1_energy      O_NH_1_energy
            10           NH__>O_2_relidx      NH_O_2_index
            11           NH__>O_2_energy      NH_O_2_energy
            12           O__>NH_2_relidx      O_NH_2_index
            13           O__>NH_2_energy      O_NH_2_energy
            ============ ==================== ================

        Changes from Biopython format to anvi'o format:
            - residue index converted from 1Met to 0Met
            - aa converted to 3-letter code
            - ss type "-" is converted to coil (C)
            - relative indicies for h-bonds replaced with absolute residue indices
              (e.g. if relative index = -1 for residue 4, the absolute residue index is 3)

        Parameters
        ==========
        dssp_biopython_object : output of Bio.PDB.DSSP

        drop : list, []
            drop these columns (i.e. ['sec_struct', 'psi'])

        Returns
        =======
        output : pandas DataFrame
        """

        one_to_three = {v: k for k, v in constants.AA_to_single_letter_code.items()}

        # convert biopython object to dictionary d
        d = {}
        for key in dssp_biopython_object.keys():
            d[key] = list(dssp_biopython_object[key])
            d[key][self.fields.index('codon_order_in_gene')] = utils.convert_sequence_indexing(d[key][self.fields.index('codon_order_in_gene')], source='M1', destination='M0')
            d[key][self.fields.index('aa')] = one_to_three[d[key][self.fields.index('aa')]]

            if d[key][self.fields.index('sec_struct')] == '-':
                d[key][self.fields.index('sec_struct')] = 'C'

            for hbond in ['NH_O_1', 'O_NH_1', 'NH_O_2', 'O_NH_2']:
                res_index = d[key][self.fields.index('codon_order_in_gene')]
                rel_index = d[key][self.fields.index(hbond + '_index')]

                if rel_index == 0:
                    d[key][self.fields.index(hbond + '_index')] = np.nan
                    d[key][self.fields.index(hbond + '_energy')] = np.nan

                else:
                    d[key][self.fields.index(hbond + '_index')] = res_index + rel_index

        # convert dictionary d to dataframe df
        return pd.DataFrame(d, index=self.fields).T.set_index('codon_order_in_gene').drop(drop, axis=1)


class PDBDatabase(object):
    """This class manages the PDB database generated and managed by anvi-setup-pdb-database

    This class does not model structures, and does not create 'structure databases'. It generates
    and manages an exhaustive repository of available PDB structures. The database therefore allows
    offline access to the entire 'globe' of available structures.

    The collection of structures this database is a moving target as more structures become solved,
    but our friends at the Sali lab continually update this collection. For more information, see
    https://salilab.org/modeller/supplemental.html and for the list of PDB codes in the current
    version as well as when it was last updated please see
    https://salilab.org/modeller/downloads/pdb_95.cod.gz

    Parameters
    ==========
    pdb_database_path : str, None
        If None, the default data/misc/PDB.db filepath is used

    reset : bool, False
        If True, the DB is totally wiped and recreated from scratch

    update : bool, True
        Check to see if the DB is up to date. If it is not, store the latest additions. This can
        also be used if the previous run was cancelled prematurely.
    """

    def __init__(self, args, run=terminal.Run(), progress=terminal.Progress()):
        self.args = args
        self.run = run
        self.progress = progress

        A = lambda x, t: t(args.__dict__[x]) if x in self.args.__dict__ else None
        null = lambda x: x

        self.reset = A('reset', null)
        self.update = A('update', null)
        self.db_path = A('pdb_database_path', null) or constants.default_pdb_database_path
        self.skip_modeller_update = A('skip_modeller_update', null)

        self.num_threads = A('num_threads', int) or 1
        self.queue_size = self.num_threads * 5
        self.buffer_size = self.num_threads * 10

        self.exists = os.path.exists(self.db_path)
        self.clusters = pd.DataFrame({})


    def process(self):
        """Main method"""

        if self.reset:
            self.reset_db()

        if (self.exists and self.update) or (not self.exists and not self.update):
            self.check_or_create_db()
            self.database_summary()
            self._run()
        elif self.exists and not self.update:
            self.run.warning("Your database already exists, so anvi'o doesn't know what you "
                             "want to do. If you want to update your already existing database "
                             "use --update. If you want to delete it and start fresh use --reset. "
                             "Anvi'o is now in the process of displaying some stats for your "
                             "currently existing database. Afterwards, it will exit.",
                             header = "NOTHING TO DO", lc='yellow')
            self.check_or_create_db()
            self.database_summary()
        elif not self.exists and self.update:
            raise ConfigError("You asked to update the database, but the database was not found.")
        else:
            raise ConfigError("HOW?!")


    def get_clusters_dataframe(self):
        self.progress.new('Downloading')
        self.progress.update('95% clusters')

        clusters_path = self.download_clusters()
        clusters = self.parse_clusters_file(clusters_path)

        self.progress.end()

        self.run.warning("", header="DOWNLOADED CLUSTERS INFO", lc='green')
        self.run.info('Total structures', clusters.shape[0])
        self.run.info('Number of clusters', clusters['cluster'].nunique(), nl_after=1)

        return clusters


    def update_modeller_database(self):
        """Update the search database used by MODELLER so it shares the same proteins as this database"""

        modeller_database_dir = J(os.path.dirname(anvio.__file__), 'data/misc/MODELLER/db')
        pir_db = J(modeller_database_dir, 'pdb_95.pir')
        bin_db = J(modeller_database_dir, 'pdb_95.bin')
        dmnd_db = J(modeller_database_dir, 'pdb_95.dmnd')

        if self.skip_modeller_update or not filesnpaths.is_output_file_writable(pir_db):
            return

        self.progress.new('Updating')
        self.progress.update('MODELLER\'s search DB')

        if filesnpaths.is_file_exists(pir_db, dont_raise=True):
            os.remove(pir_db)

        if filesnpaths.is_file_exists(bin_db, dont_raise=True):
            os.remove(bin_db)

        if filesnpaths.is_file_exists(dmnd_db, dont_raise=True):
            os.remove(dmnd_db)

        db_download_path = os.path.join(modeller_database_dir, "pdb_95.pir.gz")
        utils.download_file("https://salilab.org/modeller/downloads/pdb_95.pir.gz", db_download_path)
        utils.run_command(['gzip', '-d', db_download_path], log_file_path=filesnpaths.get_temp_file_path())

        self.progress.end()

        self.run.info('MODELLER search DB updated', db_download_path.rstrip('.gz'), nl_after=1)


    def _run(self):
        self.clusters = self.get_clusters_dataframe()
        self.update_modeller_database()

        self.run.info_single("Anvi'o will now download structures from the RSCB PDB server. Press CTRL+C once to cancel.", nl_after=1)

        self.progress.new('Setup')
        self.progress.update('setting up threads')

        failed = []
        structures = []

        manager = multiprocessing.Manager()
        available_index_queue = manager.Queue()
        output_queue = manager.Queue(self.queue_size)

        self.progress.update('Determining the set of pdb ids')
        # Consider only PDB ids that aren't already stored
        # NOTE We store as list so order is retained when debugging
        pdb_ids = self.get_representative_ids(self.clusters)
        already_stored = self.get_stored_structure_ids()
        pdb_ids = [pdb_id for pdb_id in pdb_ids if pdb_id not in already_stored]

        num_structures = len(pdb_ids)

        if num_structures == 0:
            raise self.run.warning("The database is up to date :)")

        # put contig indices into the queue to be read from within the worker
        for p in pdb_ids:
            available_index_queue.put(p)

        processes = []
        for _ in range(self.num_threads):
            processes.append(multiprocessing.Process(target=PDBDatabase.get_structure, args=(self, available_index_queue, output_queue)))

        for proc in processes:
            proc.start()

        done = 0
        db_size = self.size_of_database()

        self.progress.end()
        self.progress.new('Using %d threads' % self.num_threads, progress_total_items=num_structures)
        self.progress.update('%d / %d processed | total DB size %s' % (done, num_structures, db_size))

        while done < num_structures:
            try:
                structure = output_queue.get()
                structures.append(structure)

                if structure['failed']:
                    failed.append(structure['id'])

                done += 1

                self.progress.increment(done)
                self.progress.update('%d / %d processed | total DB size %s' % (done, num_structures, db_size))

                if len(structures) > self.buffer_size:
                    self.store_buffer(structures)
                    db_size = self.size_of_database()
                    structures = []

            except KeyboardInterrupt:
                self.run.warning("", header="!!! DON'T TOUCH ANYTHING !!!", nl_before=2, nl_after=0, lc='yellow')
                self.run.info_single("Ending upon user request. Please wait patiently for anvi'o to "
                                     "die gracefully, or else risk a corrupted DB", nl_before=0)
                break

        for proc in processes:
            proc.terminate()

        self.store_buffer(structures)

        if len(failed):
            self.run.warning("The following structures (%d in total) couldn't be downloaded for whatever reason. Anvi'o "
                             "suggests you run this again with the --update flag to see if you can download "
                             "them. If you can't don't worry. %s" % (len(failed), failed))

        self.progress.end()


    @staticmethod
    def get_structure(self, available_index_queue, output_queue):
        while True:
            pdb_id = available_index_queue.get(True)

            structure = {}
            structure['id'] = pdb_id
            structure['pdb_content'] = self.download_and_return_pdb_content(pdb_id)
            structure['failed'] = False if structure['pdb_content'] else True
            structure['cluster_info'] = self.get_cluster_info(pdb_id)

            output_queue.put(structure)

        # Never reaches here because process is killed by main thread
        return


    def get_cluster_info(self, representative_id):
        cluster_id = self.clusters.loc[self.clusters['id'] == representative_id, 'cluster'].iloc[0]

        return self.clusters.loc[self.clusters['cluster'] == cluster_id, :]


    def download_and_return_pdb_content(self, pdb_id):
        """Download and return binary pdb content. pdb_id is a 5-letter code (PDB code + chain ID)"""

        temp_path = filesnpaths.get_temp_file_path()

        four_letter_code = pdb_id[:4]
        chain_id = pdb_id[-1]

        path = utils.download_protein_structure(four_letter_code, output_path=temp_path, chain=chain_id, raise_if_fail=False)

        if path:
            with open(path, 'rb') as f:
                pdb_content = f.read()
        else:
            # The structure could not be downloaded. Interesting :\
            self.run.warning("%s, chain %s was not downloaded :\\" % (pdb_id[:4], pdb_id[-1]))
            pdb_content = None

        if filesnpaths.is_file_exists(temp_path, dont_raise=True):
            os.remove(temp_path)

        return pdb_content


    def store_buffer(self, structures):
        pdb_db = self.load_db(write=True)

        # Remove any already existing entries
        new_clusters = set([])
        new_structure_ids = set([])

        for structure in structures:
            new_clusters.add(structure['cluster_info']['cluster'].iloc[0])
            new_structure_ids.add(structure['id'])

        if len(new_clusters):
            pdb_db.remove_some_rows_from_table('clusters', 'cluster IN (%s)' % ','.join(['"' + x + '"' for x in new_clusters]))

        if len(new_structure_ids):
            pdb_db.remove_some_rows_from_table('structures', 'representative_id IN (%s)' % ','.join(['"' + x + '"' for x in new_structure_ids]))

        # Add the new entries
        for structure in structures:
            # store the pdb content
            pdb_db.insert('structures', (structure['id'], structure['pdb_content']))

            # store the cluster
            pdb_db.insert_rows_from_dataframe('clusters', structure['cluster_info'])

        pdb_db.set_meta_value('last_update', str(datetime.datetime.now()))
        pdb_db.disconnect()


    def parse_clusters_file(self, path):
        """Parse a clusters file and return a clusters dataframe

        Returns
        =======
        output : pandas DataFrame
            output has columns Index(['cluster', 'id', 'representative'])
        """

        d = {'cluster': [], 'id': [], 'representative': []}

        with open(path, 'r') as f:
            for cluster, line in enumerate(f.readlines()):
                line = line.strip()
                rep_id, ids = line.split(':')
                rep_id = rep_id.strip()
                ids = ids.strip().split(' ')

                for pdb_id in ids:
                    d['cluster'].append('cluster_%06d' % cluster)
                    d['id'].append(pdb_id)
                    d['representative'].append(1 if pdb_id == rep_id else 0)

        return pd.DataFrame(d)


    def download_clusters(self, directory=None):
        """Downloads the current 95% cluster groups

        Downloads https://salilab.org/modeller/downloads/pdb_95.grp.gz and then decompresses the
        file with `gzip -d`

        Parameters
        ==========
        directory : str
            Directory that the file will be placed in. Temporary directory assumed if None

        Returns
        =======
        output : str
            The path of the downloaded and decompressed file.
        """

        if not directory:
            directory = filesnpaths.get_temp_directory_path()

        path = os.path.join(directory, "pdb_95.grp.gz")
        utils.download_file("https://salilab.org/modeller/downloads/pdb_95.grp.gz", path)
        utils.run_command(['gzip', '-d', path], log_file_path=filesnpaths.get_temp_file_path())

        return path.rstrip('.gz')


    def load_db(self, write=False):
        """Load the PDB database

        Parameters
        ==========
        write : bool, False
            Should the database be opened with write permissions enabled?
        """

        return db.DB(self.db_path, '0.1', new_database=False, read_only=(not write))


    def check_or_create_db(self):
        """Check the DB. Complain if it sucks. Create it if it doesn't exist"""

        if self.exists:
            try:
                pdb_db = self.load_db()
            except:
                raise ConfigError("Anvi'o is not convinced %s was generated with anvi-setup-pdb-database" % self.db_path)

            table_names = pdb_db.get_table_names()

            if 'structures' not in table_names:
                pdb_db.disconnect()
                raise ConfigError("Anvi'o was expecting to find the table with the name 'structures' in %s" % self.db_path)

            if 'clusters' not in table_names:
                pdb_db.disconnect()
                raise ConfigError("Anvi'o was expecting to find the table with the name 'clusters' in %s" % self.db_path)


        if not self.exists:
            pdb_db = db.DB(self.db_path, '0.1', new_database=True)
            pdb_db.set_meta_value('last_update', str(datetime.datetime.now()))
            pdb_db.set_meta_value('clustered_at', '95%')
            pdb_db.create_table('structures', ['representative_id', 'pdb_content'], ['text', 'blob'])
            pdb_db.create_table('clusters', ['cluster', 'id', 'representative'], ['text', 'text', 'integer'])

        # Create an index for `representative_id` for fast lookup
        pdb_db._exec("CREATE INDEX IF NOT EXISTS chain_index ON structures (representative_id);")

        pdb_db.disconnect()


    def reset_db(self):
        if not self.exists:
            raise ConfigError("You asked to --reset the database, but the database doesn't exist")

        self.run.warning("You want to --reset the database (size %s), which seems potentially rash. "
                         "Anvi'o is putting you in time out for 20 seconds before deleting. Press "
                         "CTRL+C at any time during your time out to cancel the deletion."
                            % self.size_of_database())
        time.sleep(20)
        os.remove(self.db_path)
        self.exists = False


    def database_summary(self):
        self.run.warning("", header="DATABASE INFO", lc='green')
        self.run.info('Previous database found', self.exists)
        self.run.info('Database path', self.db_path)
        self.run.info('DB size', self.size_of_database())

        pdb_db = self.load_db()
        self.run.info('Last updated', pdb_db.get_meta_value('last_update'))
        self.run.info('Number of structures', pdb_db.get_row_counts_from_table('structures'), nl_after=1)
        pdb_db.disconnect()


    def get_representative_ids(self, clusters):
        """Get representative IDs from a clusters dataframe"""

        return clusters.loc[clusters['representative'] == 1, 'id'].tolist()


    def get_stored_structure_ids(self):
        """Get structure IDs of those stored in DB"""

        self.stored_structure_ids = self.get_representative_ids(self.get_clusters())

        return self.stored_structure_ids


    def get_clusters(self):
        """Get 'clusters' table as a dataframe"""

        pdb_db = self.load_db()
        clusters = pdb_db.get_table_as_dataframe('clusters', error_if_no_data=False)
        pdb_db.disconnect()

        return clusters


    def export_pdb(self, pdb_id, output_path=None):
        if not output_path:
            output_path = filesnpaths.get_temp_file_path()

        pdb_db = self.load_db()

        as_bytes = pdb_db.get_some_rows_from_table_as_dict('structures', 'representative_id = "%s"' % pdb_id)[pdb_id]['pdb_content']

        if as_bytes is None:
            raise ConfigError("PDB ID %s was found in the database, but its content is empty. That's weird--sorry." % pdb_db)

        with open(output_path, 'wb') as f:
            f.write(as_bytes)

        pdb_db.disconnect()

        return output_path


    def size_of_database(self):
        return utils.human_readable_file_size(os.path.getsize(self.db_path))


class Structure(object):
    def __init__(self, pdb_path):
        """Object to handle the analysis of PDB files"""

        self.distances_methods_dict = {
            'CA': self.calc_CA_dist, # alpha-carbon distances
            'COM': self.calc_COM_dist, # side chain centroid (center-of-mass) distances
        }

        self.path = pdb_path
        self._load_pdb_file(self.path)


    def _load_pdb_file(self, pdb_path, name_id='structure', model_index=0, chain_index=0):
        """Loads exactly one chain from one model of a PDB"""

        p = PDBParser()
        structure_obj = p.get_structure(name_id, pdb_path)

        if not len(structure_obj.get_list()):
            raise FilesNPathsError(f"Biopython was unable to parse {pdb_path} as a PDB file...")

        model = structure_obj.get_list()[model_index]
        self.structure = model.get_list()[chain_index]


    def get_sequence(self):
        return ''.join([constants.AA_to_single_letter_code[res.resname.capitalize()] for res in self.structure.get_list()])


    def get_contact_map(self, distance_method='CA', compressed=False, c='order'):
        """Returns a contact map (pairwise distances in Angstroms)

        Parameters
        ==========
        distance_method : str, 'CA'
            Which distance method? 'CA' is for alpha carbon distances. See
            self.distances_methods_dict for options

        compressed : bool, False
            Converts to long-form format (3 columns instead of square matrix)

        c : str, 'order'
            Determines whether contacts are defined according to codon_order_in_gene (i.e. 1st Met
            is 0) or codon_number (i.e. 1st Met is 1). Choose 'order' for codon_order_in_gene and
            'number' for codon_number. Valid only if compressed == True.

        Returns
        =======
        output: NxN 2-dim array
            Where N is the # of AAs

        Notes
        =====
        - See also `get_boolean_contact_map`
        """

        contact_map = np.zeros((len(self.structure), len(self.structure)))
        for i, residue1 in enumerate(self.structure):
            for j, residue2 in enumerate(self.structure):
                if i > j:
                    contact_map[i, j] = contact_map[j, i]
                else:
                    contact_map[i, j] = self.get_residue_to_residue_distance(residue1, residue2, distance_method)

        if compressed:
            return self.get_compressed_representation(contact_map, c=c)
        else:
            return contact_map


    def get_boolean_contact_map(self, distance_method='CA', threshold=6, compressed=False, c='order'):
        """Returns a boolean contact map (1 for touching, 0 for not)

        Parameters
        ==========
        distance_method : str, 'CA'
            Which distance method? 'CA' is for alpha carbon distances. See
            self.distances_methods_dict for options

        threshold : int or float, 6
            Residues are considered touching if their distances are less than or equal to this
            amount. Units are in Angstroms

        compressed : bool, False
            Converts to long-form format (3 columns instead of square matrix)

        c : str, 'order'
            Determines whether contacts are defined according to codon_order_in_gene (i.e. 1st Met
            is 0) or codon_number (i.e. 1st Met is 1). Choose 'order' for codon_order_in_gene and
            'number' for codon_number. Valid only if compressed == True.

        Returns
        =======
        output: NxN 2-dim array
            Where N is the # of AAs

        Notes
        =====
        - See also `get_contact_map`
        """

        contact_map = self.get_contact_map(distance_method=distance_method, compressed=False)

        contact_map[contact_map <= threshold] = 1
        contact_map[contact_map >  threshold] = 0

        if compressed:
            return self.get_compressed_representation(contact_map, c=c)
        else:
            return contact_map


    def get_compressed_representation(self, contact_map, c='order'):
        """Converts contact map into condensed representation

        Parameters
        ==========
        c : str, 'order'
            Determines whether contacts are defined according to codon_order_in_gene (i.e. 1st Met
            is 0) or codon_number (i.e. 1st Met is 1). Choose 'order' for codon_order_in_gene and
            'number' for codon_number

        Returns
        =======
        output : pandas DataFrame
            A dataframe with 2 columns, 'codon_order_in_gene'/'codon_number' (see Parameters for
            which it will be), and 'contacts'
        """

        col_name = 'codon_order_in_gene' if c == 'order' else 'codon_number'

        contacts_dict = {
            col_name: [],
            'contacts': [],
        }

        for codon_order_in_gene in range(contact_map.shape[0]):
            contacts = np.add(np.where(contact_map[codon_order_in_gene, :] == 1)[0], 1)

            # logic that handles if user wants in terms of codon_order_in_gene or codon_number
            if c == 'order':
                contacts = utils.convert_sequence_indexing(contacts, source='M1', destination='M0')
                index = codon_order_in_gene
            else:
                index = utils.convert_sequence_indexing(codon_order_in_gene, source='M0', destination='M1')

            # residues are not contacts with themselves
            contacts = contacts[contacts != index]

            contacts_dict[col_name].append(index)
            contacts_dict['contacts'].append(",".join([str(x) for x in contacts]))

        return pd.DataFrame(contacts_dict)


    def get_residue_to_residue_distance(self, residue1, residue2, method='CA'):
        return self.distances_methods_dict[method](residue1, residue2)


    def get_residue(self, codon_order_in_gene):
        """Return the residue object for a given codon_order_in_gene aka the 0-indexed residue position"""

        return self.structure.child_list[codon_order_in_gene]


    def get_residue_center_of_mass(self, residue):
        """Return the CoM of the sidechain of a Residue object (alpha-carbon included)"""

        M = 0
        weighted_coords = np.zeros(3)

        backbone = {'C', 'N', 'O'}

        for name, atom in residue.child_dict.items():
            if name in backbone:
                continue

            M += atom.mass
            weighted_coords += atom.coord * atom.mass

        return weighted_coords/M


    def calc_CA_dist(self, residue1, residue2):
        """Returns the C-alpha distance between two residues"""

        return residue1["CA"] - residue2["CA"]


    def calc_COM_dist(self, residue1, residue2):
        """Returns the distance between the sidechain center of masses between two residues"""

        COM1 = self.get_residue_center_of_mass(residue1)
        COM2 = self.get_residue_center_of_mass(residue2)

        return np.sqrt(np.sum((COM1 - COM2)**2))


class ExternalStructuresFile(object):
    """Parse and validate a user-provided external-structures file for a given input source.

    The file lists pre-computed structure (PDB) files to import instead of predicting structures. Its
    header determines the format, and the format must be one the input source accepts:
      - contigs-db:  gene_callers_id, path
      - pangenome:   genome_name, gene_callers_id, path

    This class is source-agnostic: it parses the TSV, auto-detects the format, checks for duplicates and
    that every path exists, then hands the rows to the input source. The source validates natural-key
    existence (and later mints protein_ids and checks each PDB's sequence via check_external_integrity).
    This class reads no database itself.
    """

    # header layout -> ordered column names (the last column is always 'path'; the rest are the row's key)
    FORMAT_HEADERS = {
        'contigs':        ['gene_callers_id', 'path'],
        'pangenome_gene': ['genome_name', 'gene_callers_id', 'path'],
    }

    def __init__(self, path, input_source, p=terminal.Progress(), r=terminal.Run()):
        self.run, self.progress = r, p
        self.path = path
        self.input_source = input_source

        filesnpaths.is_file_tab_delimited(self.path)
        self.content = pd.read_csv(self.path, sep='\t')

        if not len(self.content):
            raise ConfigError("Your external-structures file ('%s') has a header but no rows, so there are no "
                              "structures to import and nothing for anvi'o to do. Please add at least one structure "
                              "to it, or drop --external-structures." % self.path)

        self.format = self._detect_format()
        accepted = input_source.accepted_external_formats()
        if self.format not in accepted:
            raise ConfigError("Your external-structures file is in the '%s' format, but a '%s' input expects one of "
                              "these header layouts: %s. Please provide a file whose header matches your input type."
                              % (self.format, input_source.input_type,
                                 '; '.join('[%s]' % ', '.join(self.FORMAT_HEADERS[f]) for f in accepted)))

        self.is_duplicates()
        self.is_files_exist()

        # hand the validated rows to the source: it checks natural-key existence and stashes them for
        # protein_id minting (see the source's load_external_rows / enumerate_candidate_proteins)
        input_source.load_external_rows(self.format, self.content)


    def _detect_format(self):
        headers = list(self.content.columns)
        for external_format, expected in self.FORMAT_HEADERS.items():
            if headers == expected:
                return external_format

        accepted = '; '.join('[%s]' % ', '.join(cols) for cols in self.FORMAT_HEADERS.values())
        raise FilesNPathsError("Anvi'o could not recognize the header of your external-structures file. Its columns "
                               "were '%s', but they must exactly match one of these layouts: %s."
                               % (', '.join(str(h) for h in headers), accepted))


    def _key_columns(self):
        # every column but 'path' identifies a row (the natural key for this format)
        return [c for c in self.FORMAT_HEADERS[self.format] if c != 'path']


    def is_duplicates(self):
        key_columns = self._key_columns()
        counts = self.content.groupby(key_columns).size()
        multiple = counts[counts > 1].index.tolist()
        if len(multiple):
            raise FilesNPathsError("Only one structure can be assigned to each %s. But the following are present multiple "
                                   "times in your external-structures file: %s" % (' + '.join(key_columns), multiple))


    def is_files_exist(self):
        """Check that all files pointed to in the file actually exist"""
        for _, row in self.content.iterrows():
            if not filesnpaths.is_file_exists(row['path'], dont_raise=True):
                raise FilesNPathsError("Your external-structures file points to '%s', but that path is not a file :\\"
                                       % row['path'])

        return True
