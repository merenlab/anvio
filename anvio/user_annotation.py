# pylint: disable=line-too-long
"""
Setup and run custom functional annotation databases (HMM or protein FASTA-based).

This module provides two classes:

  UserAnnotationDBSetup  --  prepares user-provided HMM or FASTA files as
                             annotation sources and writes them to a structured
                             output directory with a manifest.json index.

  UserAnnotationRunner   --  reads that manifest and runs the appropriate
                             search for each database:
                               * HMM sources  → hmmscan/hmmsearch, results stored
                                 in the gene_functions table with source suffix
                                 '_HMM' (e.g. 'MyModels_HMM')
                               * FASTA sources → DIAMOND or NCBI BLASTP, results stored
                                 in the gene_functions table with source suffix
                                 '_DIAMOND' or '_BLASTP'
                             The source-name suffix lets users instantly identify
                             the search method used for any annotation.
"""

import os
import re
import json
import gzip
import shutil
import datetime
import math
import tempfile
from contextlib import contextmanager

import anvio
import anvio.dbops as dbops
import anvio.utils as utils
import anvio.terminal as terminal
import anvio.filesnpaths as filesnpaths
import anvio.fastalib as fastalib

from anvio.errors import ConfigError, FilesNPathsError
from anvio.drivers.diamond import Diamond
from anvio.drivers.blast import BLAST
from anvio.tables.genefunctions import TableForGeneFunctions
from anvio.tables.hmmhits import TablesForHMMHits
from anvio import constants


__copyright__ = "Copyleft 2015-2024, The Anvi'o Project (http://anvio.org/)"
__license__ = "GPL 3.0"
__version__ = anvio.__version__
__authors__ = ['lgallucc']


run = terminal.Run()
progress = terminal.Progress()
pp = terminal.pretty_print
P = terminal.pluralize


MANIFEST_FILENAME = 'manifest.json'
HMM_SUBDIR = 'hmm'
DIAMOND_SUBDIR = 'diamond'
BLAST_SUBDIR = 'blast'

HMM_SOURCE_SUFFIX = '_HMM'
DIAMOND_SOURCE_SUFFIX = '_DIAMOND'
BLASTP_SOURCE_SUFFIX = '_BLASTP'
HMM_CUTOFF_CHOICES = ('ga', 'tc', 'nc', 'evalue', 'auto')

CUTOFF_REPORT_FIELDS = {
    'hmm': ['database', 'source', 'model', 'accession', 'program', 'cutoff',
            'sequence_bitscore', 'domain_bitscore', 'e_value', 'origin', 'status'],
    'diamond': ['database', 'source', 'program', 'e_value', 'e_value_origin', 'min_pident',
                'qcov', 'max_target_seqs', 'max_hsps', 'sensitivity', 'status'],
    'blastp': ['database', 'source', 'program', 'e_value', 'e_value_origin', 'min_pident',
               'qcov', 'max_target_seqs', 'max_hsps', 'status'],
}


@contextmanager
def _diamond_log(run, progress, path):
    """Temporarily redirect the shared logger, restoring it even if DIAMOND fails."""
    previous_path = run.log_file_path
    run.log_file_path = path
    try:
        yield
    finally:
        progress.end()
        run.log_file_path = previous_path


def _check_num_threads(value):
    if isinstance(value, bool) or not isinstance(value, int) or value < 1:
        raise ConfigError(f"--num-threads must be a positive integer; received '{value}'.")


def _read_manifest(directory):
    """Read and validate the user annotation registry before consuming its entries."""
    path = os.path.join(directory, MANIFEST_FILENAME)
    try:
        with open(path) as f:
            manifest = json.load(f)
    except (OSError, ValueError) as e:
        raise ConfigError(f"Could not read annotation manifest '{path}': {e}. "
                          f"Restore a valid manifest or rebuild the annotation directory.") from e
    if not isinstance(manifest, dict):
        raise ConfigError(f"The manifest '{path}' must map database names to entries.")
    for name, entry in manifest.items():
        utils.is_this_name_OK_for_database('annotation database name', name)
        if not isinstance(entry, dict) or entry.get('type') not in ('hmm', 'fasta', 'diamond'):
            raise ConfigError(f"Invalid manifest entry for '{name}': expected type 'hmm' or 'fasta'.")
        if entry['type'] == 'diamond':
            entry['type'] = 'fasta'
        if 'companion_diamond' in entry:
            if 'companion_fasta' in entry:
                raise ConfigError(f"Manifest entry '{name}' contains both legacy and current companion entries. Keep only one.")
            entry['companion_fasta'] = entry.pop('companion_diamond')
        entries = [entry]
        if 'companion_fasta' in entry:
            companion = entry['companion_fasta']
            if entry['type'] != 'hmm' or not isinstance(companion, dict) or companion.get('type') not in ('fasta', 'diamond'):
                raise ConfigError(f"Invalid companion FASTA entry for '{name}'.")
            companion['type'] = 'fasta'
            entries.append(companion)
        for source in entries:
            keys = ['hmm_dir'] if source['type'] == 'hmm' else []
            if source['type'] == 'fasta':
                if not source.get('dmnd_path') and not source.get('blast_db_prefix'):
                    raise ConfigError(f"Manifest entry '{name}' has no prepared FASTA search index.")
                if 'dmnd_path' in source:
                    keys.append('dmnd_path')
                if 'blast_db_prefix' in source:
                    keys.extend(['blast_dir', 'blast_db_prefix', 'blast_id_mapping_path'])
                    paths = source.get('blast_db_files')
                    if not isinstance(paths, list) or not paths or any(not isinstance(path, str) or not path.strip() for path in paths):
                        raise ConfigError(f"Manifest entry '{name}' requires a nonempty 'blast_db_files' list.")
                    count = source.get('num_sequences')
                    if isinstance(count, bool) or not isinstance(count, int) or count < 1:
                        raise ConfigError(f"Manifest entry '{name}' requires a positive BLAST sequence count.")
            for key in keys:
                if not isinstance(source.get(key), str) or not source[key].strip():
                    raise ConfigError(f"Manifest entry '{name}' requires a nonempty '{key}' path.")
    return manifest


def _read_annotation_tsv(path, columns, header_aliases, indexing_field=0, repeat_last=False):
    """Normalize comments and optional final fields, then use anvi'o's tabular reader."""
    filesnpaths.is_file_exists(path)
    with tempfile.TemporaryDirectory(prefix='anvio_annotation_tsv_') as temp_dir:
        normalized = os.path.join(temp_dir, 'input.tsv')
        line_numbers = []
        first_row = True
        with open(path) as source, open(normalized, 'w') as destination:
            destination.write('\t'.join(columns) + '\n')
            for line_num, line in enumerate(source, 1):
                if not line.strip() or line.lstrip().startswith('#'):
                    continue
                fields = [field.strip() for field in line.rstrip('\r\n').split('\t')]
                if len(fields) not in (len(columns) - 1, len(columns)):
                    raise ConfigError(f"Invalid row {line_num} in '{path}': expected {len(columns) - 1} or {len(columns)} tab-separated columns.")
                if first_row and fields[0].lower() in header_aliases and fields[1].lower() == columns[1] and (not repeat_last or fields[2].lower() == columns[2]):
                    if [field.lower() for field in fields[1:]] != list(columns[1:len(fields)]):
                        raise ConfigError(f"Invalid header in '{path}': expected columns {', '.join(columns)}.")
                    first_row = False
                    continue
                first_row = False
                if len(fields) == len(columns) - 1:
                    fields.append(fields[-1] if repeat_last else '')
                elif repeat_last and not fields[-1]:
                    fields[-1] = fields[-2]
                destination.write('\t'.join(fields) + '\n')
                line_numbers.append(line_num)
        if not line_numbers:
            raise ConfigError(f"No data rows found in '{path}'.")
        try:
            rows = utils.get_TAB_delimited_file_as_dictionary(normalized, expected_fields=list(columns),
                                                               only_expected_fields=True, indexing_field=indexing_field)
        except (ConfigError, FilesNPathsError) as e:
            raise ConfigError(str(e).replace(normalized, path)) from e
        return rows, line_numbers


def _check_evalue(value):
    if not isinstance(value, (int, float)) or not math.isfinite(value) or value <= 0:
        raise ConfigError(f"--min-e-value must be finite and greater than zero; received '{value}'.")


def _auto_normalize_id(raw_id):
    """Auto-detect and normalize common protein database ID formats.

    Handles:
      - UniProt  sp|P12345|GENE_SPECIES  → P12345
      - UniProt  tr|A0A000|GENE_SPECIES  → A0A000
      - NCBI     ref|NP_123.1|           → NP_123.1
      - NCBI     gb|AAA12.1|             → AAA12.1
      - NCBI     WP_012345678.1          → WP_012345678.1
      - Pfam     PF00001.23              → PF00001.23
      - PDB      pdb|4HHB|A             → 4HHB_A
      - lcl|id                           → id
      - unknown pipe-delimited           → shortest informative field
      - plain ids                        → as-is
    """
    if not raw_id or raw_id == '-':
        return raw_id

    if '|' in raw_id:
        parts = raw_id.split('|')
        prefix = parts[0].lower()

        if prefix in ('sp', 'tr'):
            # Keep the stable accession; the entry name may repeat across species.
            return (parts[1] or raw_id).strip()

        if prefix in ('ref', 'gb', 'emb', 'dbj', 'prf', 'pir', 'tpe', 'tpg', 'tpd'):
            acc = (parts[1] if len(parts) > 1 else raw_id).strip()
            return acc or raw_id

        if prefix == 'pdb':
            struct = (parts[1] or '').strip()
            chain = (parts[2] if len(parts) > 2 else '').strip()
            return f"{struct}_{chain}" if chain else struct or raw_id

        if prefix == 'lcl':
            return (parts[1] if len(parts) > 1 else raw_id).strip()

        # Unknown pipe-delimited: take the first short alphanumeric-looking field
        for p in parts:
            p = p.strip()
            if p and 2 <= len(p) <= 25 and re.match(r'^[A-Za-z0-9_.:-]+$', p):
                return p
        return parts[-1].strip() or raw_id

    return raw_id


def _normalize_hmm_acc(acc):
    """Strip HMM file extensions from accession strings.

    File  GT5.hmm      → GT5
          GT5.hmm.gz   → GT5
    PF/TIGR version suffixes (PF00001.23, TIGR00001.1) are intentionally
    preserved — they carry version information that may matter for lookups.
    Other formats returned unchanged.
    """
    if not acc:
        return acc
    return re.sub(r'\.hmm(?:\.gz)?$', '', acc, flags=re.IGNORECASE)


def _resolve_manifest_entry(entry, annotation_dir):
    """Resolve prepared paths against the annotation directory, including legacy manifests."""
    resolved = dict(entry)
    for key in ('hmm_dir', 'dmnd_path', 'dmnd_base', 'id_mapping_path', 'blast_dir', 'blast_db_prefix', 'blast_id_mapping_path'):
        path = entry.get(key)
        if not path:
            continue
        if not entry.get('path_format'):
            # Old manifests included the output directory in each prepared path.
            subdir = HMM_SUBDIR if key == 'hmm_dir' else DIAMOND_SUBDIR
            parts = path.split(os.sep)
            if subdir in parts[:-1]:
                path = os.path.join(subdir, os.path.basename(path))
        resolved[key] = os.path.abspath(os.path.join(annotation_dir, path))
    if entry.get('blast_db_files'):
        resolved['blast_db_files'] = [os.path.abspath(os.path.join(annotation_dir, path)) for path in entry['blast_db_files']]
    resolved['path_format'] = 'absolute'
    if entry.get('companion_fasta'):
        resolved['companion_fasta'] = _resolve_manifest_entry(entry['companion_fasta'], annotation_dir)
    return resolved


def _read_hmm_cutoff_overrides(path):
    """Read explicit database/model cutoff policies with the standard TSV reader."""
    rows, _ = _read_annotation_tsv(path, ('database', 'model', 'cutoff'), ('database', 'db'), indexing_field=-1)
    overrides = {}
    for row in rows.values():
        database, model, cutoff = row['database'], row['model'], row['cutoff'].lower()
        utils.is_this_name_OK_for_database('HMM cutoff database name', database)
        if not model or cutoff not in HMM_CUTOFF_CHOICES:
            raise ConfigError(f"Invalid HMM cutoff override in '{path}': supply a model and one of {', '.join(HMM_CUTOFF_CHOICES)}.")
        if model in overrides.setdefault(database, {}):
            raise ConfigError(f"Duplicate HMM cutoff override for '{database}' / '{model}' in '{path}'.")
        overrides[database][model] = cutoff
    return overrides


class UserAnnotationHMMHits(TablesForHMMHits):
    """Collect functional HMM hits without writing intermediate sources to the database."""

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.functions_dict = {}


    def check_sources(self, sources):
        # The runner handles existing sources and stores results after all searches succeed.
        pass


    def append_to_gene_functions_table(self, source, search_results_dict):
        for hit in search_results_dict.values():
            accession = hit['gene_hmm_id']
            self.functions_dict[len(self.functions_dict)] = {
                'gene_callers_id': hit['gene_callers_id'],
                'source': source,
                'accession': hit['gene_name'] if accession == '-' else accession,
                'function': hit['gene_name'],
                'e_value': hit['e_value'],
            }


class UserAnnotationDBSetup:
    """Prepares user-provided HMM or FASTA databases for use with `anvi-run-user-annotation`.

    Parameters
    ==========
    args : argparse.Namespace
        Uses input_tsv, annotation_db_dir, num_threads, reset, and min_e_value.
    """

    def __init__(self, args, run=run, progress=progress):
        self.args = args
        self.run = run
        self.progress = progress

        A = lambda x: args.__dict__[x] if x in args.__dict__ else None

        self.fasta_program = A('fasta_program') or 'diamond'
        self.hmm_cutoff = A('hmm_cutoff') or 'ga'
        self.hmm_cutoff_overrides_path = A('hmm_cutoff_overrides')
        self.hmm_cutoff_overrides = {}
        self.input_tsv = A('input_tsv')
        self.output_dir = A('annotation_db_dir') or constants.default_user_annotation_data_dir
        self.min_e_value = A('min_e_value') if A('min_e_value') is not None else anvio.K('min-e-value')['default']
        self.num_threads = A('num_threads') if A('num_threads') is not None else 1
        self.reset = A('reset') or False
        self.list_databases_only = A('list') or False
        self.remove_database = A('remove')

        self.sanity_check()
        if self.hmm_cutoff_overrides_path:
            self.hmm_cutoff_overrides = _read_hmm_cutoff_overrides(self.hmm_cutoff_overrides_path)


    def sanity_check(self):
        _check_evalue(self.min_e_value)
        if self.hmm_cutoff not in HMM_CUTOFF_CHOICES:
            raise ConfigError(f"--hmm-cutoff must be one of {', '.join(HMM_CUTOFF_CHOICES)}.")
        if (self.list_databases_only or self.remove_database is not None) and (getattr(self.args, 'hmm_cutoff', None) is not None or self.hmm_cutoff_overrides_path is not None):
            raise ConfigError('--hmm-cutoff and --hmm-cutoff-overrides cannot be combined with --list or --remove.')
        if self.fasta_program not in ('diamond', 'blastp', 'both'):
            raise ConfigError("--fasta-program must be diamond, blastp, or both during setup.")
        if (self.list_databases_only or self.remove_database is not None) and getattr(self.args, 'fasta_program', None) is not None:
            raise ConfigError('--fasta-program cannot be combined with --list or --remove.')
        if not self.list_databases_only:
            parent = os.path.abspath(self.output_dir)
            while not os.path.exists(parent):
                parent = os.path.dirname(parent)
            filesnpaths.is_output_dir_writable(parent)
        _check_num_threads(self.num_threads)
        if self.list_databases_only and self.remove_database is not None:
            raise ConfigError('--list and --remove are mutually exclusive. Choose one operation.')
        if self.remove_database is not None:
            utils.is_this_name_OK_for_database('database to remove', self.remove_database)

        if (self.list_databases_only or self.remove_database is not None) and self.input_tsv:
            flag = '--list' if self.list_databases_only else f'--remove {self.remove_database}'
            raise ConfigError(f"'{flag}' is a standalone operation and cannot be combined with --input-tsv. "
                              f"Use it on its own to inspect or modify an existing annotation directory "
                              f"(see `anvi-setup-user-annotation-db --help`).")

        if (self.list_databases_only or self.remove_database is not None) and self.reset:
            flag = '--list' if self.list_databases_only else '--remove'
            raise ConfigError(f"'{flag}' is a standalone operation and cannot be combined with --reset "
                              f"(see `anvi-setup-user-annotation-db --help`).")

        if self.list_databases_only or self.remove_database is not None:
            if not os.path.isdir(self.output_dir):
                raise ConfigError(f"The directory '{self.output_dir}' does not exist. "
                                  f"You need to run `anvi-setup-user-annotation-db --input-tsv <FILE>` "
                                  f"first to prepare your annotation databases.")
            manifest_path = os.path.join(self.output_dir, MANIFEST_FILENAME)
            if not os.path.exists(manifest_path):
                raise ConfigError(f"No manifest found in '{self.output_dir}'. "
                                  f"You need to run `anvi-setup-user-annotation-db --input-tsv <FILE>` "
                                  f"first to prepare your annotation databases, or point --annotation-db-dir "
                                  f"to an existing annotation directory.")
            return

        if not self.input_tsv:
            raise ConfigError("You must provide an input TSV file with --input-tsv.")

        filesnpaths.is_file_exists(self.input_tsv)


    def list_databases(self):
        """Print a summary of all databases registered in the manifest."""
        manifest_path = os.path.join(self.output_dir, MANIFEST_FILENAME)
        manifest = _read_manifest(self.output_dir)

        if not manifest:
            self.run.warning(f"The manifest in '{self.output_dir}' is empty.")
            return

        self.run.warning(None, header=f"DATABASES IN {self.output_dir}", lc="cyan")

        for name, entry in manifest.items():
            db_type = entry.get('type', 'unknown').upper()
            added = entry.get('added_on', 'unknown')

            if db_type == 'HMM':
                cutoff_groups = entry.get('cutoff_groups', {})
                if len(cutoff_groups) > 1:
                    cutoff_str = 'mixed (' + ', '.join(f"{k}: {len(v)} models" for k, v in cutoff_groups.items()) + ')'
                else:
                    cutoff_str = entry.get('noise_cutoff_terms', '?')
                detail = (f"{entry.get('num_models', '?')} models | "
                          f"cutoff: {cutoff_str} | "
                          f"source: {name}{HMM_SOURCE_SUFFIX}")
                if entry.get('companion_fasta'):
                    detail += f" + {self._fasta_source_names(name, entry['companion_fasta'])} (companion)"
            else:
                detail = (f"{entry.get('num_sequences', '?')} sequences | "
                          f"sources: {self._fasta_source_names(name, entry)}")

            self.run.info(f"[{db_type}] {name}", f"{detail} (added {added})")


    def _fasta_source_names(self, name, entry):
        """List the search engines prepared for a FASTA source."""
        return ', '.join(f'{name}{suffix}' for key, suffix in (('dmnd_path', DIAMOND_SOURCE_SUFFIX), ('blast_db_prefix', BLASTP_SOURCE_SUFFIX)) if entry.get(key))


    def remove_database_entry(self, name):
        """Remove a database from the manifest and delete its prepared files."""
        manifest_path = os.path.join(self.output_dir, MANIFEST_FILENAME)
        manifest = _read_manifest(self.output_dir)

        if name not in manifest:
            available = ', '.join(f"'{k}'" for k in manifest) or 'none'
            raise ConfigError(f"Database '{name}' not found in the manifest. "
                              f"Available: {available}.")

        entry = _resolve_manifest_entry(manifest.pop(name), self.output_dir)
        db_type = entry.get('type')

        root = os.path.realpath(self.output_dir)
        for source in (entry, entry.get('companion_fasta', {})):
            paths = [source.get(key) for key in ('hmm_dir', 'dmnd_path', 'id_mapping_path', 'blast_dir', 'blast_db_prefix', 'blast_id_mapping_path')] + source.get('blast_db_files', [])
            for path in paths:
                if path and (os.path.realpath(path) == root or os.path.commonpath([root, os.path.realpath(path)]) != root):
                    raise ConfigError(f"Cannot remove '{name}': manifest path '{path}' is not inside the annotation directory.")

        deleted = []

        if db_type == 'hmm':
            hmm_dir = entry.get('hmm_dir', '')
            if os.path.isdir(hmm_dir):
                shutil.rmtree(hmm_dir)
                deleted.append(hmm_dir)
            diamond_entry = entry.get('companion_fasta', {})
        else:
            diamond_entry = entry

        for key in ('dmnd_path', 'id_mapping_path'):
            path = diamond_entry.get(key)
            if path and os.path.isfile(path):
                os.remove(path)
                deleted.append(path)

        blast_dir = diamond_entry.get('blast_dir')
        if blast_dir and os.path.isdir(blast_dir):
            shutil.rmtree(blast_dir)
            deleted.append(blast_dir)

        with open(manifest_path, 'w') as f:
            json.dump(manifest, f, indent=2)

        self.run.info(f"Removed '{name}' from manifest", '')
        for path in deleted:
            self.run.info('Deleted', path)
        self.run.info('Remaining databases', len(manifest))


    def process(self):
        """Parse the input TSV, detect file types, validate content, and prepare each database."""
        if self.list_databases_only:
            self.list_databases()
            return

        if self.remove_database is not None:
            self.remove_database_entry(self.remove_database)
            return

        entries = self._load_sources()
        unknown = set(self.hmm_cutoff_overrides) - set(entries)
        if unknown:
            raise ConfigError(f"Unknown databases in --hmm-cutoff-overrides: {', '.join(sorted(unknown))}. Use names from the source TSV.")
        if (getattr(self.args, 'hmm_cutoff', None) is not None or self.hmm_cutoff_overrides_path is not None) and not self._has_hmm_inputs(entries):
            raise ConfigError('--hmm-cutoff and --hmm-cutoff-overrides require an HMM source in the setup input.')
        if getattr(self.args, 'fasta_program', None) is not None and not self._has_fasta_inputs(entries):
            raise ConfigError('--fasta-program was supplied, but no FASTA source or HMM companion is present.')
        if self.reset:
            root = os.path.realpath(self.output_dir)
            inputs = [path for path in (self.input_tsv, self.hmm_cutoff_overrides_path) if path] + [path for entry in entries.values() for path in (entry['path'], entry['companion_fasta']) if path]
            for path in inputs:
                if os.path.commonpath([root, os.path.realpath(path)]) == root:
                    raise ConfigError(f"--reset would delete input '{path}'. Move the input outside '{self.output_dir}' first.")
        manifest, manifest_path = self._load_manifest()
        failures, skipped = {}, []

        for name, info in entries.items():
            self._process_entry(name, info, manifest, manifest_path, failures, skipped)

        self._report_results(entries, failures, skipped, manifest_path)


    def _has_hmm_inputs(self, entries):
        """Check applicability without replacing the existing per-source content validation."""
        for info in entries.values():
            try:
                if self._sniff_file_type(info['path']) != 'fasta':
                    return True
            except (OSError, EOFError):
                return True
        return False


    def _has_fasta_inputs(self, entries):
        """Detect meaningful FASTA options without changing per-source validation failures."""
        for info in entries.values():
            try:
                if info['companion_fasta'] or self._sniff_file_type(info['path']) != 'hmm':
                    return True
            except (OSError, EOFError):
                return True
        return False


    def _load_manifest(self):
        """Prepare output directory and load existing manifest. Returns (manifest dict, manifest path)."""
        if self.reset:
            filesnpaths.gen_output_directory(self.output_dir, run=self.run, delete_if_exists=True, dont_warn=True)
        else:
            filesnpaths.gen_output_directory(self.output_dir, run=self.run)

        manifest_path = os.path.join(self.output_dir, MANIFEST_FILENAME)
        manifest = {}
        if os.path.exists(manifest_path) and not self.reset:
            manifest = _read_manifest(self.output_dir)

        return manifest, manifest_path


    def _process_entry(self, name, info, manifest, manifest_path, failures, skipped):
        """Attempt setup for one TSV entry. Appends to failures or skipped on error/skip."""
        path = info['path']
        companion_fasta = info['companion_fasta']

        if name in manifest:
            self.run.warning(f"'{name}' is already in the manifest — skipping. "
                             f"Use `--remove {name}` first if you want to replace it.")
            skipped.append(name)
            return

        self.run.warning(None, header=f"SETTING UP: {name}", lc="green")

        try:
            db_type = self.validate_and_detect_db_type(path)
            self.run.info('Database name', name)
            self.run.info('Source path', path)
            self.run.info('Type', db_type)

            entry = self._setup_entry(name, path, db_type, companion_fasta)
            manifest[name] = entry

            # Write manifest after every successful entry so a failure mid-run does
            # not orphan already-prepared databases without a registry entry.
            with open(manifest_path, 'w') as f:
                json.dump(manifest, f, indent=2)

        except (ConfigError, FilesNPathsError) as e:
            failures[name] = str(e)
            self.run.warning(f"Anvi'o could not set up '{name}' and will skip it. Error: {e}")


    def _setup_entry(self, name, path, db_type, companion_fasta):
        """Build and return manifest entry dict for one database (HMM or FASTA)."""
        if db_type == 'hmm':
            entry = self.setup_hmm_source(name, path)
            if companion_fasta:
                companion_type = self.validate_and_detect_db_type(companion_fasta)
                if companion_type != 'fasta':
                    raise ConfigError(f"The companion FASTA provided for '{name}' does not look like "
                                      f"a protein FASTA file (it starts with content expected from an "
                                      f"HMM profile or has unrecognised format). The companion file "
                                      f"must be a protein FASTA.")
                self.run.warning(None, header=f"SETTING UP COMPANION FASTA: {name}", lc="cyan")
                self.run.info('Companion FASTA', companion_fasta)
                entry['companion_fasta'] = self.setup_fasta_source(name, companion_fasta)
        else:
            if name in self.hmm_cutoff_overrides:
                raise ConfigError(f"HMM cutoff overrides were supplied for FASTA database '{name}'.")
            if companion_fasta:
                raise ConfigError(f"A companion FASTA was provided for '{name}', but this entry is a "
                                  f"FASTA database (not an HMM profile). The companion FASTA "
                                  f"column is only meaningful for HMM databases. Please remove the "
                                  f"companion FASTA path from the TSV row for '{name}' and try again.")
            entry = self.setup_fasta_source(name, path)

        return entry


    def _report_results(self, entries, failures, skipped, manifest_path):
        """Log summary of setup results."""
        self.run.info('Manifest written to', manifest_path)
        num_ok = len(entries) - len(failures) - len(skipped)
        newly_set_up = [k for k in entries if k not in failures and k not in skipped]
        self.run.info('Databases set up', f"{num_ok} ({', '.join(newly_set_up)})" if num_ok else "0")

        if skipped:
            self.run.info('Already in manifest (skipped)', ', '.join(skipped))

        if failures:
            self.run.warning(
                f"{len(failures)} database(s) failed and were skipped: "
                f"{', '.join(failures.keys())}. The manifest only contains the databases that succeeded. "
                f"Re-run setup for the failed databases after fixing the issues above."
            )


    def _load_sources(self):
        """Load named HMM/FASTA sources with anvi'o's tab-delimited file reader."""
        entries, _ = _read_annotation_tsv(self.input_tsv, ('name', 'path', 'companion_fasta'),
                                          ('name', 'db_name', 'database'))
        for name, entry in entries.items():
            utils.is_this_name_OK_for_database('annotation database name', name)
            if not entry['path']:
                raise ConfigError(f"The source path for '{name}' is empty in '{self.input_tsv}'.")
            for key in ('path', 'companion_fasta'):
                if entry[key]:
                    entry[key] = os.path.abspath(entry[key])
                    filesnpaths.is_file_exists(entry[key])
        return entries


    def _copy_hmm_with_clean_accessions(self, src_path, dst_gz_path, models):
        """Write prepared accessions into every HMM header while preserving model names."""
        accessions = {model['name']: model['acc'] for model in models}
        opener_in = gzip.open if src_path.lower().endswith('.gz') else open

        with opener_in(src_path, 'rt', encoding='utf-8', errors='replace') as f_in, \
             gzip.open(dst_gz_path, 'wt', encoding='utf-8') as f_out:
            for line in f_in:
                if line.startswith('NAME'):
                    f_out.write(line)
                    parts = line.split()
                    f_out.write(f"ACC  {accessions[parts[1]]}\n")
                elif not line.startswith('ACC'):
                    f_out.write(line)


    def _sniff_file_type(self, file_path):
        """Peek at the file content and return 'hmm', 'fasta', or None."""
        is_gzipped = file_path.lower().endswith('.gz')
        opener = gzip.open if is_gzipped else open
        with opener(file_path, 'rt', encoding='utf-8', errors='ignore') as f:
            header = f.read(64)
        if header.startswith('HMMER3'):
            return 'hmm'
        if header.lstrip().startswith('>'):
            return 'fasta'
        return None


    def validate_and_detect_db_type(self, file_path):
        """Determine whether a file is an HMM profile or a FASTA file, and verify the content."""
        lower = file_path.lower()
        basename = os.path.basename(file_path)

        if lower.endswith(('.fna', '.fna.gz')):
            raise ConfigError(f"'{basename}' has a nucleotide FASTA extension. Please supply protein sequences.")

        if lower.endswith('.hmm') or lower.endswith('.hmm.gz'):
            extension_type = 'hmm'
        elif any(lower.endswith(ext) for ext in ['.faa', '.fasta', '.fa', '.fas']):
            extension_type = 'fasta'
        else:
            extension_type = None

        content_type = self._sniff_file_type(file_path)

        if extension_type is not None and content_type is not None and extension_type != content_type:
            type_labels = {'hmm': 'an HMM profile (HMMER3 format)',
                           'fasta': 'a protein FASTA file'}
            raise ConfigError(f"The file extension of '{basename}' suggests it is {type_labels[extension_type]}, "
                              f"but the actual file content looks like {type_labels[content_type]}. "
                              f"Please verify that the file is what you think it is, and rename or correct it "
                              f"before running setup again.")

        detected = extension_type or content_type

        if detected is None:
            raise ConfigError(f"Cannot determine the type of '{basename}'. Its extension is not recognised "
                              f"and the content does not match either a valid HMM profile (which should start "
                              f"with 'HMMER3/f') or a protein FASTA file (which should contain sequences "
                              f"starting with '>'). Supported extensions are: .hmm or .hmm.gz for HMM profiles; "
                              f".faa, .fasta, .fa, or .fas for protein FASTA files.")

        if detected == 'fasta':
            self._validate_protein_fasta(file_path)

        return detected


    def _validate_protein_fasta(self, file_path):
        """Check the alphabet of the first ten sequences before building a protein database."""
        try:
            sequences = fastalib.SequenceSource(file_path)
        except fastalib.FastaLibError as e:
            raise ConfigError(f"Invalid protein FASTA '{file_path}': {e}.") from e
        observed = set()
        protein_alphabet = set('ACDEFGHIKLMNPQRSTVWYBXZJUO*')
        try:
            for _ in range(10):
                if not next(sequences):
                    break
                sequence = sequences.seq.upper()
                if not sequence:
                    raise ConfigError(f"Empty sequence '{sequences.id}' in protein FASTA '{file_path}'.")
                invalid = set(sequence) - protein_alphabet
                if invalid:
                    raise ConfigError(f"Invalid protein characters in '{file_path}': {', '.join(sorted(invalid))}.")
                observed.update(sequence)
        finally:
            sequences.close()

        if not observed:
            raise ConfigError(f"No protein sequences found in '{file_path}'.")
        if observed <= set('ACGTUN'):
            raise ConfigError(f"The first sequences in '{file_path}' contain only nucleotide characters "
                              f"(A, C, G, T, U, N). Please supply a protein FASTA file.")


    @staticmethod
    def parse_hmm_models(hmm_path):
        """Parse an HMMER3 profile file and return a list of per-model metadata dicts.

        Each dict contains name, acc, has_tc/ga/nc and tc/ga/nc score pairs.
        Cutoff selection is performed separately according to the requested policy.
        """
        models = []
        opener = gzip.open if hmm_path.lower().endswith('.gz') else open

        current = None
        try:
            with opener(hmm_path, 'rt', encoding='utf-8', errors='replace') as f:
                for line_num, line in enumerate(f, 1):
                    line = line.rstrip()
                    if line.startswith('HMMER3/'):
                        if current is not None:
                            raise ConfigError(f"Missing '//' before the next HMM model at line {line_num} in '{hmm_path}'.")
                        current = {'name': None, 'acc': None, 'has_tc': False, 'has_ga': False, 'has_nc': False}
                    elif current is None:
                        continue
                    elif line.startswith('NAME'):
                        parts = line.split()
                        if len(parts) < 2:
                            raise ConfigError(f"Malformed NAME line at line {line_num} in '{hmm_path}': '{line}'")
                        current['name'] = parts[1]
                    elif line.startswith('ACC'):
                        parts = line.split()
                        if len(parts) >= 2:
                            current['acc'] = parts[1]
                    elif line.startswith(('TC ', 'TC\t', 'GA ', 'GA\t', 'NC ', 'NC\t')):
                        kind = line[:2].lower()
                        try:
                            scores = tuple(float(value) for value in line[2:].strip().rstrip(';').split())
                        except ValueError as e:
                            raise ConfigError(f"Invalid {kind.upper()} scores at line {line_num} in '{hmm_path}'.") from e
                        if len(scores) != 2 or not all(math.isfinite(value) for value in scores):
                            raise ConfigError(f"Expected two finite {kind.upper()} scores at line {line_num} in '{hmm_path}'.")
                        current[f'has_{kind}'] = True
                        current[kind] = scores
                    elif line == '//':
                        models.append(UserAnnotationDBSetup._finalize_hmm_model(current, line_num, hmm_path))
                        current = None
        except (OSError, EOFError) as e:
            raise ConfigError(f"Could not read '{hmm_path}': {e}. Is this a valid HMMER3 profile file?")

        if current is not None:
            raise ConfigError(f"Unterminated HMM model in '{hmm_path}': the final '//' is missing.")

        if not models:
            raise ConfigError(f"No HMMER3 models found in '{hmm_path}'. A valid HMMER3 profile starts "
                              f"with a 'HMMER3/f' header and contains at least one model terminated by '//'.")

        UserAnnotationDBSetup._check_duplicate_model_names(models, hmm_path)
        return models


    @staticmethod
    def _finalize_hmm_model(current, line_num, hmm_path):
        """Validate a completed HMM model record and return its metadata."""
        if current['name'] is None:
            raise ConfigError(f"Found an HMM model without a NAME field near line {line_num} "
                              f"in '{hmm_path}'. Every model in a valid HMMER3 profile must "
                              f"have a NAME line.")
        return current


    @staticmethod
    def _check_duplicate_model_names(models, hmm_path):
        """Raise ConfigError if any model NAME appears more than once in the parsed model list."""
        names_seen = set()
        duplicates = []
        for m in models:
            if m['name'] in names_seen:
                duplicates.append(m['name'])
            names_seen.add(m['name'])
        if duplicates:
            raise ConfigError(f"The HMM file '{hmm_path}' contains {P('model', len(duplicates))} with "
                              f"duplicate NAME fields: {', '.join(sorted(set(duplicates)))}. Every model in "
                              f"an HMM profile must have a unique NAME. Please deduplicate your profiles "
                              f"before running setup.")


    def determine_noise_cutoff(self, models, db_name):
        """Select a cutoff for each model, with named overrides preceding the source policy."""
        overrides = self.hmm_cutoff_overrides.get(db_name, {})
        unknown = set(overrides) - {model['name'] for model in models}
        if unknown:
            raise ConfigError(f"Unknown models in HMM cutoff overrides for '{db_name}': {', '.join(sorted(unknown))}.")
        fallback_flag = f'-E {self.min_e_value}'
        cutoff_groups = {}
        for model in models:
            policy = overrides.get(model['name'], self.hmm_cutoff)
            if policy == 'auto':
                policy = next((kind for kind in ('ga', 'tc', 'nc') if model[f'has_{kind}']), 'evalue')
            if policy == 'evalue':
                flag = fallback_flag
            else:
                if not model[f'has_{policy}']:
                    raise ConfigError(f"Model '{model['name']}' in '{db_name}' lacks the requested {policy.upper()} cutoff. "
                                      f"Choose --hmm-cutoff auto, or supply an explicit --hmm-cutoff-overrides row for this model.")
                flag = f'--cut_{policy}'
            cutoff_groups.setdefault(flag, []).append(model['name'])
        if len(cutoff_groups) == 1:
            return next(iter(cutoff_groups)), cutoff_groups
        summary = ', '.join(f'{flag}: {len(names)} model(s)' for flag, names in cutoff_groups.items())
        self.run.info_single(f"Models in '{db_name}' will be searched in the selected cutoff groups: {summary}.", cut_after=None)
        return None, cutoff_groups


    def setup_hmm_source(self, db_name, hmm_path):
        """Create a standard anvi'o HMM source directory from a raw HMMER3 profile file."""
        utils.is_this_name_OK_for_database('annotation database name', db_name)
        self.progress.new(f"Setting up HMM source '{db_name}'")
        try:
            self.progress.update("Parsing models...")

            models = self.parse_hmm_models(hmm_path)
            cutoff_flag, cutoff_groups = self.determine_noise_cutoff(models, db_name)

            # noise_cutoff_terms.txt in the main dir uses the primary flag; for mixed
            # files we write the fallback so the dir is still a valid HMM source.
            primary_cutoff = cutoff_flag or f'-E {self.min_e_value}'

            hmm_dir = os.path.join(self.output_dir, HMM_SUBDIR, db_name)
            filesnpaths.gen_output_directory(hmm_dir, run=self.run, delete_if_exists=True, dont_warn=True)

            models_no_acc = [m['name'] for m in models if not m['acc'] or m['acc'] == '-']
            if models_no_acc:
                self.run.warning(
                    f"{len(models_no_acc)} model(s) in '{db_name}' have missing or placeholder HMM accessions: "
                    f"{', '.join(models_no_acc)}. Anvi'o will use the model name as the accession for these models."
                )

            for model in models:
                raw_acc = model['acc'] if model['acc'] and model['acc'] != '-' else model['name']
                model['acc'] = _normalize_hmm_acc(raw_acc)
                if not model['acc']:
                    self.progress.end()
                    raise ConfigError(f"Model '{model['name']}' has an empty accession after removing its HMM file extension.")

            self.progress.update("Writing genes.txt...")
            with open(os.path.join(hmm_dir, 'genes.txt'), 'w') as f:
                f.write('gene\taccession\thmmsource\n')
                for m in models:
                    f.write(f"{m['name']}\t{m['acc']}\tuser-provided\n")

            self.progress.update("Writing metadata files...")
            with open(os.path.join(hmm_dir, 'kind.txt'), 'w') as f:
                f.write('user_annotation')

            with open(os.path.join(hmm_dir, 'target.txt'), 'w') as f:
                f.write('AA:GENE')

            with open(os.path.join(hmm_dir, 'noise_cutoff_terms.txt'), 'w') as f:
                f.write(primary_cutoff)

            with open(os.path.join(hmm_dir, 'reference.txt'), 'w') as f:
                f.write(f"User-provided HMM database. Original file: {hmm_path}")

            self.progress.update("Copying and compressing HMM file...")
            hmm_gz_path = os.path.join(hmm_dir, 'genes.hmm.gz')
            self._copy_hmm_with_clean_accessions(hmm_path, hmm_gz_path, models)

            self.progress.end()

            self.run.info('HMM models found', len(models))
            if cutoff_flag:
                self.run.info('Noise cutoff strategy', cutoff_flag)
            else:
                self.run.info('Noise cutoff strategy', f"mixed ({len(cutoff_groups)} groups — applied dynamically at run time)")
            self.run.info('HMM source directory', hmm_dir)

            return {
                'type': 'hmm',
                'source_path': hmm_path,
                'path_format': 'relative',
                'hmm_dir': os.path.relpath(hmm_dir, self.output_dir),
                'num_models': len(models),
                'noise_cutoff_terms': primary_cutoff,
                'cutoff_groups': cutoff_groups,
                'cutoff_policy': self.hmm_cutoff,
                'model_cutoff_overrides': self.hmm_cutoff_overrides.get(db_name, {}),
                'added_on': str(datetime.date.today()),
            }
        finally:
            self.progress.end()


    def _build_sequence_id_mapping(self, fasta_path):
        """Parse FASTA headers and return {sseqid: {'clean_id': ..., 'description': ...}}.

        sseqid    = FASTA header up to first space (what DIAMOND reports in column 2)
        clean_id  = auto-normalized version of sseqid
        description = rest of header after first space (human-readable protein name)
        """
        mapping = {}
        sequences = None
        try:
            sequences = fastalib.SequenceSource(fasta_path)
            while next(sequences):
                fields = sequences.id.split(maxsplit=1)
                if not fields or not sequences.seq:
                    raise ConfigError(f"Empty FASTA identifier or sequence in '{fasta_path}'.")
                sseqid = fields[0]
                if sseqid in mapping:
                    raise ConfigError(f"Duplicate FASTA identifier '{sseqid}' in '{fasta_path}'. "
                                      f"Each reference sequence must have a unique identifier.")
                mapping[sseqid] = {'clean_id': _auto_normalize_id(sseqid),
                                  'description': fields[1] if len(fields) == 2 else ''}
        except (OSError, EOFError, fastalib.FastaLibError) as e:
            raise ConfigError(f"Could not read protein FASTA '{fasta_path}': {e}.") from e
        finally:
            if sequences is not None:
                sequences.close()

        return mapping


    def setup_fasta_source(self, db_name, fasta_path):
        """Prepare only the explicitly selected indices; annotation never builds an index."""
        entry = {}
        if self.fasta_program in ('diamond', 'both'):
            entry.update(self.setup_diamond_source(db_name, fasta_path))
        if self.fasta_program in ('blastp', 'both'):
            entry.update(self.setup_blastp_source(db_name, fasta_path))
        return entry


    def setup_blastp_source(self, db_name, fasta_path):
        """Prepare BLAST's native protein index with reversible, safe target identifiers."""
        utils.is_this_name_OK_for_database('annotation database name', db_name)
        self.validate_and_detect_db_type(fasta_path)
        mapping = self._build_sequence_id_mapping(fasta_path)
        blast_dir = os.path.join(self.output_dir, BLAST_SUBDIR, db_name)
        if os.path.commonpath([os.path.realpath(blast_dir), os.path.realpath(fasta_path)]) == os.path.realpath(blast_dir):
            raise ConfigError(f"Input FASTA '{fasta_path}' is inside its prepared BLAST directory. Move it elsewhere first.")
        if os.path.exists(blast_dir):
            raise ConfigError(f"The BLAST output directory '{blast_dir}' already exists. Move it aside before retrying setup.")
        utils.is_program_exists('makeblastdb')
        utils.is_program_exists('blastp')
        filesnpaths.gen_output_directory(blast_dir, run=self.run)
        temp_dir = filesnpaths.get_temp_directory_path()
        success = False
        try:
            safe_fasta = os.path.join(temp_dir, 'proteins.faa')
            sequences = fastalib.SequenceSource(fasta_path)
            output = fastalib.FastaOutput(safe_fasta)
            safe_mapping = {}
            try:
                while next(sequences):
                    identifier = sequences.id.split(maxsplit=1)[0]
                    safe_id = f'anvioua_{len(safe_mapping):08d}'
                    safe_mapping[safe_id] = dict(mapping[identifier], original_id=identifier)
                    output.write_id(safe_id)
                    output.write_seq(sequences.seq)
            finally:
                sequences.close()
                output.close()
            prefix = os.path.join(blast_dir, 'database')
            blast = BLAST(query_fasta=safe_fasta, run=self.run, progress=self.progress, num_threads=self.num_threads)
            blast.log_file_path = os.path.join(temp_dir, f'{db_name}_makeblastdb.log')
            blast.makedb(output_db_path=prefix, dbtype='prot')
            index_files = sorted(os.path.join(blast_dir, filename) for filename in os.listdir(blast_dir) if filename.startswith('database.') and os.path.isfile(os.path.join(blast_dir, filename)))
            mapping_path = os.path.join(blast_dir, 'id_mapping.json')
            with open(mapping_path, 'w') as f:
                json.dump(safe_mapping, f)
            success = True
        finally:
            self.progress.end()
            if success and not anvio.DEBUG:
                shutil.rmtree(temp_dir)
            else:
                self.run.info('BLASTP setup output retained', temp_dir)
        self.run.info('BLAST protein database', prefix)
        return {
            'type': 'fasta', 'source_path': fasta_path, 'path_format': 'relative',
            'blast_dir': os.path.relpath(blast_dir, self.output_dir),
            'blast_db_prefix': os.path.relpath(prefix, self.output_dir),
            'blast_db_files': [os.path.relpath(path, self.output_dir) for path in index_files],
            'blast_id_mapping_path': os.path.relpath(mapping_path, self.output_dir),
            'num_sequences': len(safe_mapping), 'added_on': str(datetime.date.today()),
        }


    def setup_diamond_source(self, db_name, fasta_path):
        """Build a DIAMOND database from a protein FASTA file."""
        utils.is_this_name_OK_for_database('annotation database name', db_name)
        self.validate_and_detect_db_type(fasta_path)
        utils.is_program_exists('diamond')

        diamond_dir = os.path.join(self.output_dir, DIAMOND_SUBDIR)
        filesnpaths.gen_output_directory(diamond_dir, run=self.run)

        dmnd_base = os.path.join(diamond_dir, db_name)

        id_mapping = self._build_sequence_id_mapping(fasta_path)
        temp_dir = filesnpaths.get_temp_directory_path()
        log_path = os.path.join(temp_dir, f'{db_name}_diamond_makedb.log')
        success = False
        try:
            with _diamond_log(self.run, self.progress, log_path):
                diamond = Diamond(query_fasta=fasta_path, run=self.run, progress=self.progress, num_threads=self.num_threads)
                diamond.makedb(output_file_path=dmnd_base)
            dmnd_path = dmnd_base + '.dmnd'
            if not os.path.isfile(dmnd_path):
                raise ConfigError(f"DIAMOND makedb completed but '{dmnd_path}' was not created. Check '{log_path}'.")
            success = True
        finally:
            if success and not anvio.DEBUG:
                shutil.rmtree(temp_dir)
            else:
                self.run.info('DIAMOND setup output retained', temp_dir)

        num_seqs = len(id_mapping)

        mapping_path = os.path.join(diamond_dir, f'{db_name}_id_mapping.json')
        with open(mapping_path, 'w') as f:
            json.dump(id_mapping, f)

        has_descriptions = sum(1 for v in id_mapping.values() if v['description'])

        self.run.info('DIAMOND database', dmnd_path)
        self.run.info('Sequences in source FASTA', num_seqs or 'unknown')
        self.run.info('IDs with descriptions', f"{has_descriptions}/{len(id_mapping)}")

        return {
            'type': 'fasta',
            'source_path': fasta_path,
            'path_format': 'relative',
            'dmnd_path': os.path.relpath(dmnd_path, self.output_dir),
            'dmnd_base': os.path.relpath(dmnd_base, self.output_dir),
            'num_sequences': num_seqs,
            'id_mapping_path': os.path.relpath(mapping_path, self.output_dir),
            'added_on': str(datetime.date.today()),
        }


class UserAnnotationRunner:
    """Runs functional annotation using databases set up by `anvi-setup-user-annotation-db`.

    Results for all database types are stored in the gene_functions table.
    The annotation source name encodes the search method used:
      - HMM profile databases  → source = '{db_name}_HMM'
      - Protein FASTA databases → source = '{db_name}_DIAMOND' or '{db_name}_BLASTP'

    For HMM sources the gene_functions fields are:
      accession  — HMM model accession (ACC field) or the model name if ACC is absent
      function   — HMM model name (NAME field)
      e_value    — full-sequence E-value from HMMER

    For FASTA sources:
      accession  — target sequence ID for each reported BLASTP alignment
      function   — protein description or normalized sequence ID
      e_value    — BLASTP E-value

    Parameters
    ==========
    args : argparse.Namespace
        Must contain: contigs_db, annotation_db_dir.
        Optional: database (comma-separated list), skip_companion, report_path, num_threads,
                  hmmer_program, min_e_value, max_target_seqs.
    """

    def __init__(self, args, run=run, progress=progress):
        self.args = args
        self.run = run
        self.progress = progress

        A = lambda x: args.__dict__[x] if x in args.__dict__ else None

        self.fasta_program = A('fasta_program') or 'diamond'
        self.contigs_db_path = A('contigs_db')
        self.annotation_db_dir = A('annotation_db_dir') or constants.default_user_annotation_data_dir
        self.database = A('database')
        self.skip_companion = A('skip_companion') or False
        self.num_threads = A('num_threads') if A('num_threads') is not None else 1
        self.force_overwrite = A('force_overwrite') or False
        self.report_path = A('report_path')
        self.cutoff_run_dir = None
        self.cutoff_report_rows = {engine: {} for engine in CUTOFF_REPORT_FIELDS}
        self.cutoff_report_files = {}
        self.work_dir = None
        self.aa_sequences_path = None
        self.hmmer_program = A('hmmer_program') or 'hmmscan'
        self.evalue = A('min_e_value') if A('min_e_value') is not None else anvio.K('min-e-value')['default']
        self.hmm_evalue_override = A('min_e_value')
        self.max_target_seqs = A('max_target_seqs') if A('max_target_seqs') is not None else 1
        self.min_pident = A('min_pident')
        self.qcov = A('qcov')
        self.max_hsps = A('max_hsps')
        self.diamond_sensitivity = A('diamond_sensitivity')
        self.custom_tc_map = self._parse_custom_tc_tsv(A('cut_tc')) if A('cut_tc') else {}

        self.sanity_check()


    def sanity_check(self):
        _check_num_threads(self.num_threads)
        if self.fasta_program not in ('diamond', 'blastp'):
            raise ConfigError('--fasta-program must be diamond or blastp during annotation.')
        if self.fasta_program == 'blastp' and self.diamond_sensitivity is not None:
            raise ConfigError('--diamond-sensitivity applies only to --fasta-program diamond.')
        if self.report_path is not None and not str(self.report_path).strip():
            raise ConfigError('--report-path must name a nonempty directory.')
        if self.hmmer_program not in ('hmmscan', 'hmmsearch'):
            raise ConfigError(f"Unsupported HMMER program '{self.hmmer_program}'; use hmmscan or hmmsearch.")
        _check_evalue(self.evalue)
        if isinstance(self.max_target_seqs, bool) or not isinstance(self.max_target_seqs, int) or self.max_target_seqs < 0:
            raise ConfigError('--max-target-seqs must be a nonnegative integer (0 reports all targets).')
        for flag, value, minimum, maximum in (('--min-pident', self.min_pident, 0, 100),
                                              ('--qcov', self.qcov, 0, 100)):
            if value is None:
                continue
            if not isinstance(value, (int, float)) or not math.isfinite(value) or value < minimum or (maximum is not None and value > maximum):
                raise ConfigError(f"Invalid {flag} value '{value}'. Use a finite positive e-value or a percentage from 0 to 100.")
        if self.max_hsps is not None and (isinstance(self.max_hsps, bool) or not isinstance(self.max_hsps, int) or self.max_hsps < 0):
            raise ConfigError('--max-hsps must be a nonnegative integer (0 reports all HSPs).')

        if not os.path.isdir(self.annotation_db_dir):
            raise ConfigError(f"The annotation database directory does not exist: '{self.annotation_db_dir}'.")

        manifest_path = os.path.join(self.annotation_db_dir, MANIFEST_FILENAME)
        if not os.path.exists(manifest_path):
            raise ConfigError(f"No manifest file found in '{self.annotation_db_dir}'. "
                              f"Is this a directory created by `anvi-setup-user-annotation-db`? "
                              f"Expected to find a file named '{MANIFEST_FILENAME}'.")

        if not self.contigs_db_path:
            raise ConfigError("You must provide a contigs database with --contigs-db.")

        utils.is_contigs_db(self.contigs_db_path)


    def load_manifest(self):
        manifest_path = os.path.join(self.annotation_db_dir, MANIFEST_FILENAME)
        return _read_manifest(self.annotation_db_dir)


    def process(self):
        """Run annotation for all (or selected) databases in the manifest."""
        manifest = self.load_manifest()

        if not manifest:
            raise ConfigError(f"The manifest in '{self.annotation_db_dir}' is empty. "
                              f"Run `anvi-setup-user-annotation-db` first.")

        if self.database and self.database.lower() != 'all':
            requested = [n.strip() for n in self.database.split(',') if n.strip()]
            if not requested:
                raise ConfigError('--database must name at least one database, or all.')
            missing = [n for n in requested if n not in manifest]
            if missing:
                available = ', '.join(f"'{k}'" for k in manifest)
                raise ConfigError(f"The following requested database {P('name', len(missing))} "
                                  f"{P('is', len(missing), alt='are')} not in the manifest: "
                                  f"{', '.join(missing)}. Available: {available}.")
            selected = {n: manifest[n] for n in requested}
        else:
            selected = manifest

        if self.skip_companion and not any(entry.get('type') == 'hmm' and entry.get('companion_fasta') for entry in selected.values()):
            raise ConfigError("--skip-companion was requested, but none of the selected HMM databases has a companion. "
                              "Remove --skip-companion or select a database that has a companion.")

        has_fasta = any(entry['type'] == 'fasta' or (entry.get('companion_fasta') and not self.skip_companion) for entry in selected.values())
        if not has_fasta:
            ignored = [f"--{name.replace('_', '-')}" for name in ('fasta_program', 'min_pident', 'qcov', 'max_hsps', 'max_target_seqs', 'diamond_sensitivity')
                       if getattr(self.args, name, None) is not None]
            if ignored:
                raise ConfigError(f"{', '.join(ignored)} apply to FASTA searches, but none is selected.")
        if not any(entry['type'] == 'hmm' for entry in selected.values()) and getattr(self.args, 'hmmer_program', None) is not None:
            raise ConfigError('--hmmer-program was supplied, but no HMM database is selected.')

        for name, entry in selected.items():
            fasta = entry if entry['type'] == 'fasta' else entry.get('companion_fasta') if not self.skip_companion else None
            if fasta is not None:
                key = 'dmnd_path' if self.fasta_program == 'diamond' else 'blast_db_prefix'
                if not fasta.get(key):
                    raise ConfigError(f"Database '{name}' has no {self.fasta_program.upper()} index. Rebuild it with --fasta-program {self.fasta_program} or both during setup.")

        has_hmm = any(entry['type'] == 'hmm' for entry in selected.values())
        self.report_path = filesnpaths.check_output_directory(self.report_path or f'{self.contigs_db_path}.cutoffs', ok_if_exists=True)

        self._validate_custom_tc_databases(manifest)

        self.run.info('Contigs DB', self.contigs_db_path)
        self.run.info('Annotation DB dir', self.annotation_db_dir)
        self.run.info(f"Databases to run ({len(selected)})", ', '.join(selected.keys()))

        if any(entry['type'] == 'hmm' for entry in selected.values()):
            self.run.warning("Anvi'o will use 'HMMER' by Eddy (doi:10.1371/journal.pcbi.1002195) to search your "
                             "contigs database against the HMM profiles in this database. When you publish your "
                             "findings, please do not forget to properly credit their work.", lc='green', header="CITATION")
        if has_fasta and self.fasta_program == 'diamond':
            self.run.warning("Anvi'o will use 'DIAMOND' by Buchfink et al. (doi:10.1038/nmeth.3176) to search your "
                             "contigs database against this protein database. When you publish your findings, "
                             "please do not forget to properly credit their work.", lc='green', header="CITATION")

        if has_fasta and self.fasta_program == 'blastp':
            self.run.warning("Anvi'o will use NCBI BLAST+ by Camacho et al. (doi:10.1186/1471-2105-10-421). "
                             "Please cite their work when publishing your findings.", lc='green', header='CITATION')

        self.aa_sequences_path = None
        self.cutoff_report_rows = {engine: {} for engine in CUTOFF_REPORT_FIELDS}
        self.cutoff_report_files = {}
        self.work_dir = filesnpaths.get_temp_directory_path()
        self.run.info('Annotation work directory', self.work_dir)
        success = False
        try:
            self._prepare_cutoff_reports(has_hmm, has_fasta)
            try:
                for name, entry in selected.items():
                    self.run.warning(None, header=f"ANNOTATING WITH: {name}", lc="green")
                    db_type = entry.get('type')

                    if db_type == 'hmm':
                        self.run_hmm_annotation(name, entry)
                    elif db_type == 'fasta':
                        self.run_fasta_annotation(name, entry)
                    else:
                        raise ConfigError(f"Unknown database type '{db_type}' for '{name}'. "
                                          f"Expected 'hmm' or 'fasta'. Was this manifest created by "
                                          f"`anvi-setup-user-annotation-db`?")

            finally:
                for engine, report_file in self.cutoff_report_files.items():
                    utils.store_dict_as_TAB_delimited_file(self.cutoff_report_rows[engine], report_file.name,
                                                          file_obj=report_file,
                                                          headers=['entry'] + CUTOFF_REPORT_FIELDS[engine],
                                                          do_not_write_key_column=True)
                    self.run.info(f'{engine.upper()} cutoff report', report_file.name)
            success = True
        finally:
            self.progress.end()
            for report_file in self.cutoff_report_files.values():
                if not report_file.closed:
                    report_file.close()
            if success and not anvio.DEBUG:
                shutil.rmtree(self.work_dir)
            else:
                self.run.info('Annotation work directory retained', self.work_dir)


    def _prepare_cutoff_reports(self, has_hmm, has_fasta):
        """Keep one persistent report directory per invocation without replacing earlier reports."""
        try:
            os.makedirs(self.report_path, exist_ok=True)
            prefix = datetime.datetime.now(datetime.timezone.utc).strftime('run_%Y%m%dT%H%M%SZ_')
            self.cutoff_run_dir = tempfile.mkdtemp(prefix=prefix, dir=self.report_path)
            for engine, selected in (('hmm', has_hmm), (self.fasta_program, has_fasta)):
                if selected:
                    path = os.path.join(self.cutoff_run_dir, f'{engine}-cutoffs.tsv')
                    self.cutoff_report_files[engine] = open(path, 'x')
        except OSError as e:
            raise FilesNPathsError(f"Could not create cutoff reports in '{self.report_path}': {e}.") from e
        self.run.info('Cutoff report directory', self.cutoff_run_dir)


    def _record_skipped_source(self, engine, db_name, source_name):
        row = dict.fromkeys(CUTOFF_REPORT_FIELDS[engine])
        row.update(database=db_name, source=source_name, status='skipped_existing')
        rows = self.cutoff_report_rows[engine]
        rows[len(rows)] = row


    def _get_source_work_dir(self, source_name):
        path = os.path.join(self.work_dir, source_name)
        os.makedirs(path, exist_ok=True)
        return path


    def _get_aa_sequences_path(self):
        """Export the shared protein query once, lazily when the first search needs it."""
        if self.aa_sequences_path is None:
            query_dir = self._get_source_work_dir('query')
            path = os.path.join(query_dir, 'proteins.faa')
            self.progress.new('Exporting shared AA sequences from contigs DB')
            try:
                contig_sc = dbops.ContigsSuperclass(self.args, r=terminal.Run(verbose=False), p=terminal.Progress(verbose=False))
                contig_sc.get_sequences_for_gene_callers_ids(output_file_path=path,
                                                             simple_headers=True,
                                                             rna_alphabet=False,
                                                             report_aa_sequences=True)
                filesnpaths.is_file_exists(path)
                self.aa_sequences_path = path
            finally:
                self.progress.end()
        return self.aa_sequences_path


    def _get_cutoff_report_rows(self, db_name, entry, cutoff_groups, custom_tc_models):
        """Record effective searches, including models without hits; mark a source complete only after storage."""
        models = UserAnnotationDBSetup.parse_hmm_models(os.path.join(entry['hmm_dir'], 'genes.hmm.gz'))
        models = {model['name']: model for model in models}
        if len(cutoff_groups) <= 1 and not custom_tc_models:
            sources = utils.get_HMM_sources_dictionary([entry['hmm_dir']])
            flag = next(iter(sources.values()))['noise_cutoff_terms']
            if self.hmm_evalue_override is not None and flag.startswith('-E '):
                flag = f'-E {self.hmm_evalue_override}'
            cutoff_groups = {flag: list(models)}

        rows = []
        seen = set()
        for flag, names in cutoff_groups.items():
            if not isinstance(names, list) or not names:
                raise ConfigError(f"Invalid or empty cutoff group '{flag}' in '{db_name}'. Rebuild this HMM source.")
            for name in names:
                if name not in models or name in seen:
                    raise ConfigError(f"Invalid cutoff group assignment for model '{name}' in '{db_name}'. Rebuild this HMM source.")
                seen.add(name)
                row = dict.fromkeys(CUTOFF_REPORT_FIELDS['hmm'])
                row.update(database=db_name, source=f'{db_name}{HMM_SOURCE_SUFFIX}', model=name,
                           accession=models[name]['acc'] if models[name]['acc'] not in (None, '', '-') else name, program=self.hmmer_program, status='failed')
                if flag == '--cut_tc_custom':
                    row.update(cutoff='--cut_tc', origin='custom')
                    row['sequence_bitscore'], row['domain_bitscore'] = custom_tc_models[name]
                elif flag in ('--cut_tc', '--cut_ga', '--cut_nc'):
                    scores = models[name].get(flag.removeprefix('--cut_'))
                    if scores is None:
                        raise ConfigError(f"Model '{name}' in '{db_name}' lacks the scores required by '{flag}'.")
                    row.update(cutoff=flag, origin='embedded')
                    row['sequence_bitscore'], row['domain_bitscore'] = scores
                elif flag.startswith('-E '):
                    try:
                        e_value = float(flag.split()[1])
                    except (ValueError, IndexError) as e:
                        raise ConfigError(f"Invalid fallback cutoff '{flag}' for '{db_name}'.") from e
                    row.update(cutoff='-E', e_value=e_value,
                               origin='runtime_fallback' if self.hmm_evalue_override is not None else 'setup_fallback')
                    _check_evalue(row['e_value'])
                else:
                    raise ConfigError(f"Cannot report unsupported cutoff terms '{flag}' for '{db_name}'. Rebuild this HMM source.")
                rows.append(row)
        for row in rows:
            self.cutoff_report_rows['hmm'][len(self.cutoff_report_rows['hmm'])] = row
        return rows


    def _handle_existing_source(self, source_name):
        """Check whether to search, leaving existing annotations intact until results are ready."""
        contigs_database = dbops.ContigsDatabase(self.contigs_db_path)
        try:
            existing_raw = contigs_database.db.get_meta_value('gene_function_sources', return_none_if_not_in_table=True)
        finally:
            contigs_database.disconnect()
        existing = set(existing_raw.split(',') if existing_raw else [])
        if source_name not in existing or self.force_overwrite:
            return True

        self.run.warning(f"Source '{source_name}' is already in the gene_functions table. Skipping. "
                         f"Pass --force-overwrite to replace this annotation after a successful search.")
        return False


    def _store_functions(self, source_name, functions_dict):
        """Replace a completed source, registering it even when the search returned no hits."""
        table = TableForGeneFunctions(self.contigs_db_path, run=self.run, progress=self.progress)
        if functions_dict:
            table.create(functions_dict)
        else:
            contigs_database = dbops.ContigsDatabase(self.contigs_db_path)
            try:
                if source_name in table.get_function_sources_in_db(contigs_database.db):
                    table.drop_functions(contigs_database.db, sources_to_drop=[source_name])
            finally:
                contigs_database.disconnect()
            table.add_empty_sources_to_functional_sources({source_name})


    def _parse_custom_tc_tsv(self, path):
        """Read database, model, sequence cutoff, and optional domain cutoff columns."""
        rows, line_numbers = _read_annotation_tsv(path, ('database', 'model', 'seq_tc', 'dom_tc'),
                                                  ('database', 'db'), indexing_field=-1, repeat_last=True)
        result = {}
        for i, row in enumerate(rows.values()):
            db_name, model = row['database'], row['model']
            utils.is_this_name_OK_for_database('trusted cutoff database name', db_name)
            if not model:
                raise ConfigError(f"Missing model name at row {line_numbers[i]} in '{path}'.")
            try:
                seq_tc, dom_tc = float(row['seq_tc']), float(row['dom_tc'])
            except (TypeError, ValueError) as e:
                raise ConfigError(f"Invalid trusted cutoff at row {line_numbers[i]} in '{path}': numeric values are required.") from e
            if not all(math.isfinite(value) for value in (seq_tc, dom_tc)):
                raise ConfigError(f"Non-finite trusted cutoff at row {line_numbers[i]} in '{path}'.")
            if model in result.get(db_name, {}):
                raise ConfigError(f"Duplicate --cut-tc model '{model}' for database '{db_name}' at row {line_numbers[i]} in '{path}'.")
            result.setdefault(db_name, {})[model] = (seq_tc, dom_tc)
        self.run.info('Custom TC overrides loaded', sum(len(v) for v in result.values()))
        return result


    def _validate_custom_tc_databases(self, manifest):
        """Report unknown database names once, including overrides targeting non-HMM databases."""
        unknown = sorted(set(self.custom_tc_map) - set(manifest))
        if unknown:
            self.run.warning(f"Unknown database names in --cut-tc: {', '.join(unknown)}. "
                             f"These overrides will be ignored. Check the names in manifest.json.")
        non_hmm = sorted(name for name in self.custom_tc_map if name in manifest and manifest[name]['type'] != 'hmm')
        if non_hmm:
            self.run.warning(f"--cut-tc overrides target non-HMM databases: {', '.join(non_hmm)}. "
                             f"These overrides will be ignored.")


    def _apply_custom_tc_to_groups(self, db_name, cutoff_groups):
        """Rewrite cutoff_groups to move custom-TC models into a dedicated group.

        db_name is the user-defined database name (used to look up db-specific entries).

        Returns (custom_tc_models, new_cutoff_groups) where:
          custom_tc_models  – {model_name: (seq_tc, dom_tc)} for models found in this DB
          new_cutoff_groups – rebuilt cutoff_groups with a '--cut_tc_custom' key for overrides
        """
        relevant = self.custom_tc_map.get(db_name, {})

        all_models = {name for names in cutoff_groups.values() for name in names}
        custom_tc_models = {m: v for m, v in relevant.items() if m in all_models}

        # Warn about entries intended for this db that don't match any model
        unmatched = sorted(set(relevant) - set(custom_tc_models))
        if unmatched:
            self.run.warning(
                f"{len(unmatched)} name(s) from your --cut-tc file were not found among the models "
                f"of '{db_name}' and will be ignored: {', '.join(unmatched)}. "
                f"Use `grep '^NAME' your_file.hmm` or inspect genes.txt in the HMM source "
                f"directory to find the exact model names."
            )

        if not custom_tc_models:
            return {}, cutoff_groups

        custom_set = set(custom_tc_models)
        new_groups = {}
        for flag, names in cutoff_groups.items():
            remaining = [n for n in names if n not in custom_set]
            if remaining:
                new_groups[flag] = remaining
        new_groups['--cut_tc_custom'] = list(custom_tc_models)

        overridden = ', '.join(sorted(custom_tc_models))
        self.run.info_single(
            f"Custom TC overrides applied to {len(custom_tc_models)} model(s) in '{db_name}': {overridden}.",
            cut_after=None
        )
        return custom_tc_models, new_groups


    def _extract_models_from_hmm(self, hmm_gz_path, model_names, output_path, tc_overrides=None):
        """Extract a subset of models from a gzipped HMM file into a temp plain HMM file.

        tc_overrides: optional {model_name: (seq_tc, dom_tc)} — injects or replaces TC lines
        for specified models so they carry the custom values when searched with --cut_tc.

        Returns the path to the temporary (plain, uncompressed) HMM file.
        output_path belongs to the caller's temporary directory.
        """
        model_names_set = set(model_names)
        tc_overrides = tc_overrides or {}
        temp_hmm_path = output_path

        opener = gzip.open if hmm_gz_path.lower().endswith('.gz') else open

        with opener(hmm_gz_path, 'rt', encoding='utf-8', errors='replace') as f_in, \
             open(temp_hmm_path, 'w') as f_out:
            in_model = False
            keep = False
            current_name = None
            current_lines = []
            saw_tc = False

            for line in f_in:
                if line.startswith('HMMER3/'):
                    in_model = True
                    keep = False
                    current_name = None
                    current_lines = [line]
                    saw_tc = False
                elif in_model:
                    if line.startswith('NAME') and len(line.split()) >= 2:
                        current_name = line.split()[1]
                        keep = current_name in model_names_set
                        current_lines.append(line)
                    elif line.startswith('TC ') or line.startswith('TC\t'):
                        saw_tc = True
                        current_lines.append(self._get_tc_line(current_name, tc_overrides, line))
                    elif line.rstrip() == 'HMM' or line.startswith('HMM '):
                        saw_tc = self._inject_missing_tc(keep, current_name, tc_overrides, saw_tc, current_lines)
                        current_lines.append(line)
                    elif line.strip() == '//':
                        current_lines.append(line)
                        if keep:
                            f_out.writelines(current_lines)
                        in_model = False
                        keep = False
                        current_name = None
                        current_lines = []
                        saw_tc = False
                    else:
                        current_lines.append(line)

        return temp_hmm_path


    def _get_tc_line(self, current_name, tc_overrides, original_line):
        """Return TC line to write: formatted override if present, else the original line."""
        if current_name in tc_overrides:
            seq_tc, dom_tc = tc_overrides[current_name]
            return f'TC    {seq_tc}  {dom_tc};\n'
        return original_line


    def _inject_missing_tc(self, keep, current_name, tc_overrides, saw_tc, current_lines):
        """Inject TC line before HMM parameters if an override exists and TC was not yet written. Returns updated saw_tc."""
        if keep and current_name in tc_overrides and not saw_tc:
            seq_tc, dom_tc = tc_overrides[current_name]
            current_lines.append(f'TC    {seq_tc}  {dom_tc};\n')
            return True
        return saw_tc


    def _run_hmm_annotation_single_cutoff(self, internal_source_name, hmm_dir, work_dir):
        """Search one source and return functional hits without modifying the contigs database."""
        sources = utils.get_HMM_sources_dictionary([hmm_dir])
        original_key = next(iter(sources))
        sources[internal_source_name] = sources.pop(original_key)
        if self.hmm_evalue_override is not None and sources[internal_source_name]['noise_cutoff_terms'].startswith('-E '):
            sources[internal_source_name]['noise_cutoff_terms'] = f'-E {self.hmm_evalue_override}'
        search_tables = UserAnnotationHMMHits(self.contigs_db_path,
                                              num_threads_to_use=self.num_threads,
                                              run=self.run,
                                              progress=self.progress,
                                              hmm_program_to_use=self.hmmer_program,
                                              add_to_functions_table=True)
        search_tables.populate_search_tables(sources, target_files_dict={'AA:GENE': self._get_aa_sequences_path()}, work_dir=work_dir)
        return search_tables.functions_dict


    def _run_hmm_annotation_mixed_cutoffs(self, db_name, entry, cutoff_groups, internal_source_name, custom_tc_models=None):
        """Collect all cutoff groups in the run workspace before storing the final source."""
        custom_tc_models = custom_tc_models or {}
        hmm_dir = entry['hmm_dir']
        hmm_gz_path = os.path.join(hmm_dir, 'genes.hmm.gz')
        genes = utils.get_TAB_delimited_file_as_dictionary(os.path.join(hmm_dir, 'genes.txt'))
        functions = {}

        temp_dir = self._get_source_work_dir(internal_source_name)
        for i, (cutoff_flag, model_names) in enumerate(cutoff_groups.items()):
            is_custom_tc = cutoff_flag == '--cut_tc_custom'
            self.run.info(f"Running cutoff group '{cutoff_flag}'", f"{len(model_names)} model(s)")
            label = re.sub('[^A-Za-z0-9_]', '_', cutoff_flag.split()[0].lstrip('-'))
            source_dir = os.path.join(temp_dir, f'group_{i}_{label}')
            os.makedirs(source_dir)
            extracted_hmm = self._extract_models_from_hmm(hmm_gz_path, model_names,
                                                           os.path.join(source_dir, 'extracted.hmm'),
                                                           tc_overrides=custom_tc_models if is_custom_tc else None)
            with open(os.path.join(source_dir, 'genes.txt'), 'w') as f:
                f.write('gene\taccession\thmmsource\n')
                for name in model_names:
                    gene = genes[name]
                    f.write(f"{name}\t{gene['accession']}\t{gene['hmmsource']}\n")
            for filename in ('kind.txt', 'target.txt', 'reference.txt'):
                shutil.copy2(os.path.join(hmm_dir, filename), os.path.join(source_dir, filename))
            with open(os.path.join(source_dir, 'noise_cutoff_terms.txt'), 'w') as f:
                f.write('--cut_tc' if is_custom_tc else cutoff_flag)
            with open(extracted_hmm, 'rb') as f_in, gzip.open(os.path.join(source_dir, 'genes.hmm.gz'), 'wb') as f_out:
                shutil.copyfileobj(f_in, f_out)
            os.remove(extracted_hmm)

            group_functions = self._run_hmm_annotation_single_cutoff(internal_source_name, source_dir, source_dir)
            for hit in group_functions.values():
                functions[len(functions)] = hit

        return functions


    def run_hmm_annotation(self, db_name, entry):
        """Search an HMM source and store hits in the gene_functions table.

        Results are written with source name '{db_name}_HMM'. If the source already
        exists, it is replaced only after all searches for this source complete successfully.
        For databases with mixed cutoff types, each group is searched separately with its
        selected cutoff flag and results are merged under the final source name.

        Parameters
        ==========
        db_name : str
            User-defined database name.
        entry : dict
            Manifest entry for this database.
        """
        entry = _resolve_manifest_entry(entry, self.annotation_db_dir)
        hmm_dir = entry['hmm_dir']
        cutoff_groups = entry.get('cutoff_groups', {})
        if self.hmm_evalue_override is not None:
            cutoff_groups = {(f'-E {self.hmm_evalue_override}' if flag.startswith('-E ') else flag): models
                             for flag, models in cutoff_groups.items()}
        internal_source_name = f'{db_name}{HMM_SOURCE_SUFFIX}'

        if not os.path.isdir(hmm_dir):
            raise ConfigError(f"The HMM source directory for '{db_name}' no longer exists at '{hmm_dir}'. "
                              f"Please run `anvi-setup-user-annotation-db` again.")

        if not self._handle_existing_source(internal_source_name):
            self._record_skipped_source('hmm', db_name, internal_source_name)
            self._run_companion(db_name, entry)
            return

        custom_tc_models = {}
        if self.custom_tc_map:
            custom_tc_models, cutoff_groups = self._apply_custom_tc_to_groups(db_name, cutoff_groups)

        report_rows = self._get_cutoff_report_rows(db_name, entry, cutoff_groups, custom_tc_models)
        if len(cutoff_groups) > 1 or custom_tc_models:
            functions = self._run_hmm_annotation_mixed_cutoffs(db_name, entry, cutoff_groups, internal_source_name, custom_tc_models)
        else:
            functions = self._run_hmm_annotation_single_cutoff(internal_source_name, hmm_dir, self._get_source_work_dir(internal_source_name))

        self._store_functions(internal_source_name, functions)

        for row in report_rows:
            row['status'] = 'completed'

        self.run.info('Results stored in', f"gene_functions table (source: '{internal_source_name}')")

        self._run_companion(db_name, entry)


    def _run_companion(self, db_name, entry):
        companion = entry.get('companion_fasta')
        if companion and not self.skip_companion:
            self.run.warning(None, header=f"COMPANION FASTA VALIDATION: {db_name}", lc="cyan")
            self.run_fasta_annotation(db_name, companion)


    def run_fasta_annotation(self, db_name, entry):
        """Search a prepared FASTA database and store one best eligible hit per query in the gene_functions table.

        Results are written with source name '{db_name}_DIAMOND' or '{db_name}_BLASTP'. Existing sources are
        skipped unless replacement is requested, and are replaced only after a successful search.

        Parameters
        ==========
        db_name : str
            User-defined database name.
        entry : dict
            Manifest entry for this database.
        """
        entry = _resolve_manifest_entry(entry, self.annotation_db_dir)
        engine = self.fasta_program
        source_name = f'{db_name}{DIAMOND_SOURCE_SUFFIX if engine == "diamond" else BLASTP_SOURCE_SUFFIX}'
        required_files = [entry.get('dmnd_path', '')] if engine == 'diamond' else entry['blast_db_files'] + [entry['blast_id_mapping_path']]
        for path in required_files:
            if not os.path.isfile(path):
                raise ConfigError(f"The {engine.upper()} database for '{db_name}' is incomplete: missing '{path}'. "
                                  f"Please run `anvi-setup-user-annotation-db` again.")
        if not self._handle_existing_source(source_name):
            self._record_skipped_source(engine, db_name, source_name)
            return

        report_row = {
            'database': db_name, 'source': source_name, 'program': 'diamond blastp' if engine == 'diamond' else 'blastp',
            'e_value': self.evalue,
            'e_value_origin': 'runtime' if self.hmm_evalue_override is not None else 'shared_default',
            'min_pident': self.min_pident, 'qcov': self.qcov, 'max_target_seqs': self.max_target_seqs,
            'max_hsps': self.max_hsps, 'sensitivity': self.diamond_sensitivity, 'status': 'failed',
        }
        if engine == 'blastp':
            report_row.pop('sensitivity')
        self.cutoff_report_rows[engine][len(self.cutoff_report_rows[engine])] = report_row

        temp_dir = self._get_source_work_dir(source_name)
        aa_sequences_path = self._get_aa_sequences_path()

        # Load ID-normalization mapping if available
        id_mapping = {}
        mapping_path = entry.get('id_mapping_path' if engine == 'diamond' else 'blast_id_mapping_path')
        if mapping_path and os.path.exists(mapping_path):
            try:
                with open(mapping_path) as f:
                    id_mapping = json.load(f)
            except (OSError, ValueError) as e:
                raise ConfigError(f"Could not read ID mapping '{mapping_path}': {e}.") from e
            if not isinstance(id_mapping, dict) or any(not isinstance(meta, dict) or not isinstance(meta.get('description', ''), str) or not isinstance(meta.get('clean_id', identifier), str) for identifier, meta in id_mapping.items()):
                raise ConfigError(f"Invalid ID mapping '{mapping_path}': expected identifiers mapped to accession/description objects.")

        if engine == 'blastp' and (len(id_mapping) != entry['num_sequences'] or any(not meta.get('clean_id') or not isinstance(meta.get('original_id'), str) or not meta['original_id'] for meta in id_mapping.values())):
            raise ConfigError(f"Invalid BLASTP ID mapping '{mapping_path}'. Restore the matching setup directory before annotating.")

        tabular_output_path = os.path.join(temp_dir, f'{db_name}_{engine}_results.txt')
        log_path = os.path.join(temp_dir, f'{db_name}_{engine}_blastp.log')
        if engine == 'diamond':
            self._search_diamond(entry, aa_sequences_path, tabular_output_path, log_path, temp_dir)
        else:
            self._search_blastp(entry, aa_sequences_path, tabular_output_path, log_path)
        if not os.path.isfile(tabular_output_path):
            raise ConfigError(f"{engine.upper()} produced no output for '{db_name}'. Check '{log_path}'.")

        functions_dict = self._get_fasta_functions(tabular_output_path, db_name, id_mapping)

        if not functions_dict:
            self.run.warning(f"No {engine.upper()} hits found for '{db_name}'. Registering an empty functional source.")
        self._store_functions(source_name, functions_dict)
        report_row['status'] = 'completed'

        self.run.info('Results stored in', f"gene_functions table (source: '{source_name}')")


    def _search_diamond(self, entry, query_path, output_path, log_path, temp_dir):
        """Run the existing DIAMOND search with its native defaults."""
        with _diamond_log(self.run, self.progress, log_path):
            diamond = Diamond(query_fasta=query_path, run=self.run, progress=self.progress, num_threads=self.num_threads,
                              outfmt='6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen')
            diamond.tmp_dir = temp_dir
            diamond.target_fasta = entry.get('dmnd_base', entry['dmnd_path'].removesuffix('.dmnd'))
            diamond.tabular_output_path = output_path
            diamond.max_target_seqs = self.max_target_seqs
            diamond.evalue = self.evalue
            if self.min_pident is not None:
                diamond.min_pct_id = self.min_pident
            extra_params = []
            if self.max_target_seqs == 0:
                extra_params.append('--max-target-seqs 0')
            if self.diamond_sensitivity:
                extra_params.append(f'--{self.diamond_sensitivity}')
            if self.qcov is not None:
                extra_params.append(f'--query-cover {self.qcov}')
            if self.max_hsps is not None:
                extra_params.append(f'--max-hsps {self.max_hsps}')
            if extra_params:
                diamond.additional_params_for_blastp = ' '.join(extra_params)
            diamond.blastp()


    def _search_blastp(self, entry, query_path, output_path, log_path):
        """Use the native BLAST driver without changing any shared driver defaults."""
        blast = BLAST(query_fasta=query_path, target_fasta=entry['blast_db_prefix'], search_program='blastp',
                      run=self.run, progress=self.progress, num_threads=self.num_threads)
        blast.log_file_path = log_path
        blast.search_output_path = output_path
        blast.evalue = self.evalue
        blast.max_target_seqs = self.max_target_seqs or entry['num_sequences']
        extra_params = ['-task blastp']
        if self.qcov is not None:
            extra_params.append(f'-qcov_hsp_perc {self.qcov}')
        if self.max_hsps:
            extra_params.append(f'-max_hsps {self.max_hsps}')
        blast.additional_params_for_blast = ' '.join(extra_params)
        blast.blast(outputfmt='6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen nident')


    def _filter_fasta_hit(self, query_id, hit, id_mapping):
        """Validate every alignment and apply BLASTP identity filtering before hit selection."""
        if query_id < 0 or not hit['hit'] or hit['length'] < 1 or hit['qlen'] < 1 or not all(math.isfinite(hit[key]) for key in ('pident', 'evalue', 'bitscore')) or not 0 <= hit['pident'] <= 100 or hit['evalue'] < 0:
            raise ValueError('invalid identifier, alignment length, or numeric score')
        if self.fasta_program == 'blastp':
            if not 0 <= hit['nident'] <= hit['length']:
                raise ValueError('invalid identical-residue count')
            if hit['hit'] not in id_mapping:
                raise ConfigError(f"Unknown BLASTP target '{hit['hit']}'. Restore the matching ID mapping.")
            if self.min_pident is not None and 100 * hit['nident'] / hit['length'] < self.min_pident:
                return False
        return True


    def _get_fasta_functions(self, tabular_output_path, db_name, id_mapping):
        """Convert the standard helper's best eligible hits into functional annotations."""
        additional_fields = {'pident': (2, float), 'length': (3, int), 'bitscore': (11, float), 'qlen': (12, int)}
        if self.fasta_program == 'blastp':
            additional_fields['nident'] = (13, int)
        hits = utils.get_BLAST_tabular_output_as_dict(tabular_output_path,
                                                     query_id_parser_func=int,
                                                     target_id_parser_func=lambda identifier: identifier.removeprefix('lcl|') if self.fasta_program == 'blastp' else identifier,
                                                     additional_fields=additional_fields,
                                                     hit_filter_func=lambda query_id, hit: self._filter_fasta_hit(query_id, hit, id_mapping))
        source_name = f'{db_name}{DIAMOND_SOURCE_SUFFIX if self.fasta_program == "diamond" else BLASTP_SOURCE_SUFFIX}'
        functions = {}
        for query_id, hit in hits.items():
            identifier = hit['hit']
            meta = id_mapping.get(identifier, {})
            accession = meta.get('clean_id', _auto_normalize_id(identifier))
            prefix = identifier.split('|', 1)[0].lower()
            if prefix in ('sp', 'tr', 'ref', 'gb', 'emb', 'dbj', 'prf', 'pir', 'tpe', 'tpg', 'tpd') or re.match(r'^(?:[A-Z]{1,3}_?\d+|PF\d+|TIGR\d+)\.\d+$', identifier):
                accession = _auto_normalize_id(identifier)
            functions[len(functions)] = {'gene_callers_id': query_id, 'source': source_name,
                                         'accession': accession, 'function': meta.get('description') or accession,
                                         'e_value': hit['evalue']}
        return functions
