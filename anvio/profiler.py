"""Provides the necessary class to profile BAM files."""

import gc
import os
import sys
import copy
import json
import queue
import shutil
import argparse
import numpy as np

# We use TWO multiprocessing libraries:
#
# 1) `multiprocess` (dill-based) — for Process spawning. Dill can serialize lambdas and
#    closures that stdlib pickle cannot, which avoids pickling errors like:
#      >>> AttributeError: Can't pickle local object 'SOMEFUNCTION.<locals>.<lambda>'
#
# 2) `multiprocessing` (stdlib) — for Queue only. stdlib Queue uses OS pipes with a
#    per-process feeder thread, while multiprocess's manager.Queue() funnels everything
#    through a single-threaded Manager process over sockets. The stdlib Queue removes
#    that bottleneck and roughly doubles throughput.
#
# This combination works because Process uses fork() on Linux/macOS, so Queue objects
# are inherited by child processes rather than serialized.
import multiprocessing as stdlib_multiprocessing
import multiprocess as multiprocessing

from collections import OrderedDict

import anvio
import anvio.db as db
import anvio.tables as t
import anvio.dbops as dbops
import anvio.utils as utils
import anvio.bamops as bamops
import anvio.terminal as terminal
import anvio.contigops as contigops
import anvio.constants as constants
import anvio.clustering as clustering
import anvio.filesnpaths as filesnpaths
import anvio.auxiliarydataops as auxiliarydataops

from anvio.errors import ConfigError
from anvio.tables.views import TablesForViews
from anvio.tables.indels import TableForIndels
from anvio.tables.miscdata import TableForLayerAdditionalData
from anvio.tables.variability import TableForVariability
from anvio.tables.codonfrequencies import TableForCodonFrequencies


__copyright__ = "Copyleft 2015-2024, The Anvi'o Project (http://anvio.org/)"
__credits__ = []
__license__ = "GPL 3.0"
__version__ = anvio.__version__
__maintainer__ = "A. Murat Eren"
__email__ = "a.murat.eren@gmail.com"

null_progress = terminal.Progress(verbose=False)
null_run = terminal.Run(verbose=False)
pp = terminal.pretty_print


def _cleanup_shared_memory(shm_name, run=None):
    """Safely close and unlink a shared memory segment, warn on failure."""
    if not shm_name:
        return
    try:
        from multiprocessing.shared_memory import SharedMemory
        shm = SharedMemory(name=shm_name, create=False)
        shm.close()
        shm.unlink()
    except Exception as e:
        if run:
            run.warning(f"Failed to clean up shared memory segment '{shm_name}': {e}")
        else:
            sys.stderr.write(f"WARNING: Failed to clean up shared memory segment '{shm_name}': {e}\n")


def _pack_shared_memory_worker(result_queue, contigs_db_path, split_names_of_interest, contig_names):
    """Subprocess target: loads contig data and packs into SharedMemory segments.

    Creates a fresh ContigsSuperclass, loads contig_sequences and nt_positions_info,
    builds per-contig JSON blobs, and packs everything into 3 SharedDataStore segments.
    Sends segment names and indices back via result_queue.
    """
    try:
        # Build a minimal args object for ContigsSuperclass
        args = argparse.Namespace(contigs_db=contigs_db_path)

        # Create fresh ContigsSuperclass with only the splits we need
        cs = dbops.ContigsSuperclass(args, r=null_run, p=null_progress)
        if split_names_of_interest:
            cs.split_names_of_interest = split_names_of_interest

        # Load contig sequences for only the contigs we need
        result_queue.put("Loading contig sequences ...")
        cs.init_contig_sequences(contig_names_of_interest=set(contig_names))

        # Pack contig_sequences into shared memory (mode='bytes')
        result_queue.put("Packing contig sequences into shared memory ...")
        seq_data = {}
        for name in contig_names:
            if name in cs.contig_sequences:
                seq_data[name] = cs.contig_sequences[name]['sequence']
        seq_store = SharedDataStore(seq_data, mode='bytes')
        result_queue.put(('shm_name', seq_store.shm.name))
        del seq_data

        # Pack nt_positions_info into shared memory (mode='numpy_uint8')
        result_queue.put("Loading nucleotide position info ...")
        _ = cs.nt_positions_info
        result_queue.put("Packing nucleotide position info into shared memory ...")
        nt_data = {}
        for name in contig_names:
            if name in cs.nt_positions_info:
                nt_data[name] = cs.nt_positions_info[name]
        nt_store = SharedDataStore(nt_data, mode='numpy_uint8')
        result_queue.put(('shm_name', nt_store.shm.name))
        del nt_data

        # Build per-contig JSON blobs with compact keys:
        # 's' = splits (from splits_basic_info), 'g' = genes (from contig_name_to_genes)
        result_queue.put("Packing contig metadata into shared memory ...")
        _ = cs.splits_basic_info
        _ = cs.contig_name_to_genes

        # Build a reverse index from parent contig name to its splits (avoids O(contigs * splits) loop)
        parent_to_splits = {}
        for split_name, info in cs.splits_basic_info.items():
            parent = info['parent']
            if parent not in parent_to_splits:
                parent_to_splits[parent] = {}
            parent_to_splits[parent][split_name] = {
                'start': info['start'],
                'end': info['end'],
                'order_in_parent': info['order_in_parent'],
            }

        contig_meta = {}
        for name in contig_names:
            blob = {}

            # Splits for this contig
            blob['s'] = parent_to_splits.get(name, {})

            # Genes for this contig
            if name in cs.contig_name_to_genes:
                blob['g'] = [[gid, start, stop] for gid, start, stop in cs.contig_name_to_genes[name]]
            else:
                blob['g'] = []

            # genes_in_contigs_dict entries for genes in this contig
            gene_dicts = {}
            if name in cs.contig_name_to_genes:
                for gid, start, stop in cs.contig_name_to_genes[name]:
                    if gid in cs.genes_in_contigs_dict:
                        gene_dicts[str(gid)] = cs.genes_in_contigs_dict[gid]
            blob['d'] = gene_dicts

            contig_meta[name] = json.dumps(blob)

        meta_store = SharedDataStore(contig_meta, mode='bytes')
        result_queue.put(('shm_name', meta_store.shm.name))
        del contig_meta

        # Unregister from resource tracker so the subprocess doesn't unlink on exit
        from multiprocessing import resource_tracker
        for store in [seq_store, nt_store, meta_store]:
            resource_tracker.unregister('/' + store.shm.name, 'shared_memory')

        result_queue.put({
            'seq_shm_name': seq_store.shm.name,
            'seq_index': seq_store.index,
            'nt_shm_name': nt_store.shm.name,
            'nt_index': nt_store.index,
            'meta_shm_name': meta_store.shm.name,
            'meta_index': meta_store.index,
        })

    except Exception as e:
        import traceback
        # Send error as a plain string — ConfigError is not safely picklable across
        # stdlib multiprocessing boundaries (AnvioError.__init__ doesn't pass args to
        # Exception.__init__, so pickle reconstruction loses the message).
        result_queue.put(RuntimeError(f"Shared memory setup failed: {e}\n\n{traceback.format_exc()}"))


def profile_contig_worker(ctx, available_index_queue, output_queue):
    """Module-level worker function for multi-threaded profiling.

    Attaches to shared memory segments, deserializes per-contig data,
    and calls ctx.process_contig() for each contig index from the queue.
    """
    bam_file = bamops.BAMFileObject(ctx.input_file_path)
    bam_file.fetch_filter = ctx.fetch_filter

    # Attach to shared memory segments
    seq_proxy = SharedContigSequencesProxy(
        SharedDataStore.from_existing(ctx.seq_shm_name, ctx.seq_index, mode='bytes'))
    nt_proxy = SharedNtPositionsProxy(
        SharedDataStore.from_existing(ctx.nt_shm_name, ctx.nt_index, mode='numpy_uint8'))
    meta_store = SharedDataStore.from_existing(ctx.meta_shm_name, ctx.meta_index, mode='bytes')

    ctx.contig_sequences = seq_proxy
    ctx.nt_positions_info = nt_proxy

    shm_handles = [seq_proxy.store.shm, nt_proxy.store.shm, meta_store.shm]

    try:
        while True:
            try:
                index = available_index_queue.get(True)
            except Exception:
                break

            # None sentinel signals graceful shutdown
            if index is None:
                break

            contig_name = ctx.contig_names[index]
            contig_length = ctx.contig_lengths[index]

            # Deserialize per-contig metadata from shared memory
            meta_json = meta_store.get(contig_name)
            meta = json.loads(meta_json)

            # Populate contig_name_to_splits, splits_basic_info, contig_name_to_genes,
            # genes_in_contigs_dict from the deserialized blob
            ctx.contig_name_to_splits = {contig_name: list(meta['s'].keys())}
            ctx.splits_basic_info = meta['s']
            ctx.contig_name_to_genes = {contig_name: [
                (gid, start, stop) for gid, start, stop in meta['g']
            ]}
            ctx.genes_in_contigs_dict = {int(k): v for k, v in meta['d'].items()}

            try:
                contig = ctx.process_contig(bam_file, contig_name, contig_length)
                output_queue.put(contig)
                # NOTE: Do NOT delete contig attributes here. stdlib multiprocessing.Queue
                # serializes asynchronously via a feeder thread. The contig must remain
                # intact until the feeder thread has pickled it. Memory is freed naturally
                # when `contig` is reassigned on the next iteration.
            except Exception as e:
                import traceback
                output_queue.put(RuntimeError(f"Worker error: {e}\n\n{traceback.format_exc()}"))
    finally:
        bam_file.close()
        for shm in shm_handles:
            shm.close()


class SharedDataStore:
    """Pack a dict of data into a single OS-level shared memory segment.

    Two-pass algorithm:
    - Pass 1: iterate data, calculate offsets, build self.index dict {key: (offset, length)}
    - Pass 2: allocate SharedMemory(size=total_size), copy data entry-by-entry

    Modes:
    - 'bytes': values are strings (encoded to UTF-8 bytes)
    - 'numpy_uint8': values are numpy uint8 arrays (stored as raw bytes)
    """

    def __init__(self, data, mode='bytes'):
        from multiprocessing.shared_memory import SharedMemory

        self.mode = mode
        self.index = {}

        # Pass 1: calculate total size and build index (no encoded data retained)
        offset = 0
        for key, value in data.items():
            if mode == 'bytes':
                length = len(value.encode('utf-8') if isinstance(value, str) else value)
            elif mode == 'numpy_uint8':
                length = value.nbytes
            else:
                raise ConfigError(f"SharedDataStore: unknown mode '{mode}'")

            self.index[key] = (offset, length)
            offset += length

        total_size = max(offset, 1)  # SharedMemory requires size > 0

        # Pass 2: allocate buffer and encode directly into it
        self.shm = SharedMemory(create=True, size=total_size)
        for key, value in data.items():
            entry_offset, length = self.index[key]
            if mode == 'bytes':
                encoded = value.encode('utf-8') if isinstance(value, str) else value
            else:
                encoded = value.tobytes()
            self.shm.buf[entry_offset:entry_offset + length] = encoded

    @classmethod
    def from_existing(cls, shm_name, index, mode='bytes'):
        """Attach to an existing shared memory segment (for use in workers)."""
        from multiprocessing.shared_memory import SharedMemory
        from multiprocessing import resource_tracker

        obj = cls.__new__(cls)
        obj.mode = mode
        obj.index = index
        obj.shm = SharedMemory(name=shm_name, create=False)

        # Worker doesn't own cleanup — unregister from resource tracker
        resource_tracker.unregister('/' + obj.shm.name, 'shared_memory')

        return obj

    def get(self, key):
        """Return decoded string or numpy array from buffer."""
        offset, length = self.index[key]
        raw = bytes(self.shm.buf[offset:offset + length])

        if self.mode == 'bytes':
            return raw.decode('utf-8')
        elif self.mode == 'numpy_uint8':
            return np.frombuffer(raw, dtype=np.uint8)

    def __contains__(self, key):
        return key in self.index

    def __len__(self):
        return len(self.index)

    def keys(self):
        return self.index.keys()


class SharedContigSequencesProxy:
    """Dict-like wrapper over a SharedDataStore that mimics contig_sequences[name]['sequence']."""

    def __init__(self, store):
        self.store = store

    def __getitem__(self, key):
        return {'sequence': self.store.get(key)}

    def __contains__(self, key):
        return key in self.store

    def __len__(self):
        return len(self.store)

    def __bool__(self):
        return len(self.store) > 0

    def keys(self):
        return self.store.keys()

    def __iter__(self):
        return iter(self.store.keys())


class SharedNtPositionsProxy:
    """Dict-like wrapper over a SharedDataStore that mimics nt_positions_info[name]."""

    def __init__(self, store):
        self.store = store

    def __getitem__(self, key):
        return self.store.get(key)

    def get(self, key, default=None):
        if key in self.store:
            return self.store.get(key)
        return default

    def __contains__(self, key):
        return key in self.store

    def __len__(self):
        return len(self.store)

    def __bool__(self):
        return len(self.store) > 0

    def keys(self):
        return self.store.keys()

    def __iter__(self):
        return iter(self.store.keys())


class BAMProfilerQuick:
    """A class for rapid profiling of BAM files that produce text files rather than profile dbs"""

    def __init__(self, args, skip_sanity_check=False, run=terminal.Run(), progress=terminal.Progress()):
        self.args = args
        self.run = run
        self.progress = progress

        A = lambda x: args.__dict__[x] if x in args.__dict__ else None
        self.bam_file_paths = A('bam_files')
        self.contigs_db_path = A('contigs_db')
        self.output_file_path = A('output_file')
        self.gene_level_stats = A('gene_mode')
        self.gene_caller = A('gene_caller')
        self.gene_caller_ids = A('gene_caller_ids')
        self.genes_of_interest_file = A('genes_of_interest')
        self.report_minimal = A('report_minimal')
        self.collection_txt_path = A('collection_txt')
        self.window_length = A('window_length')
        self.window_length_as_percentage = A('window_length_as_percentage')
        self.min_window_length = A('min_window_length')
        self.max_window_length = A('max_window_length')
        self.alpha = A('alpha')
        self.discov_formula = A('discov_formula')
        self.discov_min_reads = A('discov_min_reads') if A('discov_min_reads') is not None else constants.discov_default_min_reads
        self.gen_window_level_output = A('gen_window_level_output')
        self.window_output_file_path = None
        if self.gen_window_level_output and self.output_file_path:
            base, ext = os.path.splitext(self.output_file_path)
            self.window_output_file_path = f"{base}-WINDOWS{ext}"

        if not self.gene_caller:
            self.gene_caller = utils.get_default_gene_caller(self.contigs_db_path)

        if not skip_sanity_check:
            self.sanity_check()

        self.run.info('Contigs DB', self.contigs_db_path)
        self.run.info('Num BAM files', len(self.bam_file_paths))
        self.run.info('Reporting', 'MINIMAL' if self.report_minimal else 'EVERYTHING', mc="red" if self.report_minimal else "green")
        if not self.report_minimal and not self.gene_level_stats: # report parameters for discov
            self.run.info('Discov window length', self.window_length if self.window_length else f"{self.window_length_as_percentage}% of sequence")
            if self.window_length_as_percentage:
                self.run.info('Minimum window length', self.min_window_length)
                self.run.info('Maximum window length', self.max_window_length if self.max_window_length else 'no limit')
            self.run.info('Discov alpha value', self.alpha)
            self.run.info('Discov formula', self.discov_formula)
            self.run.info('Minimum number of mapped reads for full discov calculation', self.discov_min_reads)
        if self.gen_window_level_output:
            self.run.info('Window-level output', self.window_output_file_path)

        # if requested, load genes of interest
        self.gene_ids_of_interest = set([])
        id_list = []
        if self.genes_of_interest_file:
            id_list = [g.strip() for g in open(self.genes_of_interest_file, 'r').readlines()]
        elif self.gene_caller_ids:
            id_list = self.gene_caller_ids.split(',')
        nonnumeric = [i for i in id_list if not i.isnumeric()]
        self.gene_ids_of_interest = set(int(i) for i in id_list if i not in nonnumeric)
        if nonnumeric:
            raise ConfigError("Some of the gene caller IDs you requested do not look like gene caller IDs. Here they are "
                             f"so you can remove them from your request: {', '.join(nonnumeric)}")

        # to be filled later if necessary
        self.contigs_basic_info = {}
        self.gene_calls_per_contig = {}
        self.collection_bins = OrderedDict()
        self.contig_names_to_process = []

        # set per BAM file in `report_stats` (see `get_identity_histogram_eligibility_of_bam_files`)
        self.compute_identity_histograms_per_bam_file = {}
        self.compute_identity_histograms = False


    def sanity_check(self):
        if not self.contigs_db_path:
            raise ConfigError("You need to provide an anvi'o contigs database for this to work :/")

        utils.is_contigs_db(self.contigs_db_path)

        if not len(self.bam_file_paths):
            raise ConfigError("You need to provide at least one BAM file for this to work.")

        if not self.output_file_path:
            raise ConfigError("Please provide an output file path.")

        filesnpaths.is_output_file_writable(self.output_file_path, ok_if_exists=False)
        if self.collection_txt_path:
            if self.gene_level_stats:
                raise ConfigError("The flag `--collection-txt` is only available when reporting contig-level "
                                  "stats. Please drop --gene-mode or skip the collection.")
            filesnpaths.is_file_plain_text(self.collection_txt_path)

        if not self.gene_level_stats and (self.gene_caller_ids or self.genes_of_interest_file):
            raise ConfigError("You requested genes of interest but not --gene-mode, which doesn't make sense. So "
                              "we are stopping you right here, just to make sure you know what you be doin'")
        if self.gene_caller_ids and self.genes_of_interest_file:
            raise ConfigError("The parameter --gene-caller-ids is not compatible with --genes-of-interest. "
                              "Please provide only one.")
        elif self.genes_of_interest_file:
            filesnpaths.is_file_exists(self.genes_of_interest_file)

        # find all the bad BAM files
        self.progress.new("Sanity checking BAM files")
        self.progress.update('...')
        bad_bam_files = [f for f in self.bam_file_paths if not filesnpaths.is_file_bam_file(f, dont_raise=True)]
        if len(bad_bam_files):
            self.progress.reset()
            raise ConfigError(f"Not all of your BAM files look like BAM files. Here is the list that "
                              f"samtools didn't like: {', '.join(bad_bam_files)}")
        self.progress.end()

        if self.gene_level_stats:
            contigs_db = dbops.ContigsDatabase(self.contigs_db_path)
            genes_are_called = contigs_db.meta['genes_are_called']
            gene_callers_list = contigs_db.meta['gene_callers']
            contigs_db.disconnect()

            if not genes_are_called:
                raise ConfigError("There are no gene calls in this contigs database :/ You can't use the flag "
                                  "`--gene-mode`. Yes.")

            gene_callers = [tpl[0] for tpl in gene_callers_list]
            if self.gene_caller not in gene_callers:
                dbops.ContigsDatabase(self.contigs_db_path).list_gene_caller_sources()
                raise ConfigError(f"The gene caller '{self.gene_caller}' is not among those that are found in "
                                  f"the contigs database (and shown above for your convenience).")

        # discov parameter sanity checks
        if not self.report_minimal and not self.gene_level_stats:
            utils.validate_discov_params(self.window_length, self.window_length_as_percentage,
                                         self.min_window_length, self.max_window_length, self.alpha, self.discov_formula,
                                         self.discov_min_reads, require_window_param=True)

        if self.gen_window_level_output:
            if self.gene_level_stats:
                raise ConfigError("The flag `--gen-window-level-output` is not compatible with `--gene-mode`, as there "
                                  "are no windows to report for gene-level stats.")
            if self.report_minimal:
                raise ConfigError("The flag `--gen-window-level-output` requires full output (the discov windows must "
                                  "be computed), and is therefore not compatible with `--report-minimal`.")
            if self.window_output_file_path:
                filesnpaths.is_output_file_writable(self.window_output_file_path, ok_if_exists=False)


    def process(self):
        contigs_db = dbops.ContigsDatabase(self.contigs_db_path)

        self.run.warning(None, header="CONTIGS DB", lc="green")
        self.run.info("Number of contigs", pp(contigs_db.meta['num_contigs']))
        self.run.info("Total num nucleotides", pp(contigs_db.meta['total_length']))
        self.run.info("Genes are called", "Yes" if contigs_db.meta['genes_are_called'] else "No :/")

        self.run.info("Reporting mode", "GENES" if self.gene_level_stats else "CONTIGS", mc='green')
        if self.gene_level_stats:
            self.run.info("Gene caller", self.gene_caller)
            self.run.info("Number of genes", pp([tpl[1] for tpl in contigs_db.meta['gene_callers'] if tpl[0] == self.gene_caller][0]))
            self.run.info("Gene caller IDs of interest", "ALL GENES" if not self.gene_ids_of_interest else ",".join([str(i) for i in self.gene_ids_of_interest]))


        self.progress.new('Reading data into memory')
        self.progress.update('Contigs basic info table ...')
        self.contigs_basic_info = contigs_db.db.get_table_as_dict(t.contigs_info_table_name)
        self.progress.end()

        contigs_db.disconnect()

        self.contig_names_to_process = list(self.contigs_basic_info.keys())

        if self.collection_txt_path:
            self.init_collection_bins()
        elif self.window_length:
            # sanity check contig lengths for discov
            contigs_smaller_than_window = []
            for cname in self.contig_names_to_process:
                if self.contigs_basic_info[cname]['length'] < self.window_length:
                    contigs_smaller_than_window.append(cname)
            if contigs_smaller_than_window:
                self.run.warning(f"{len(contigs_smaller_than_window)} out of {len(self.contig_names_to_process)} contigs "
                                 f"({(len(contigs_smaller_than_window)/len(self.contig_names_to_process)):.2f}%) are smaller "
                                 f"than the requested window size for the discov metric. These contigs will not be split into "
                                 f"multiple windows when computing discov, and hence their spread (S) score will become BINARY "
                                 f"(0 if no reads mapped, or 1 if any reads mapped to the contig). Just so you know. In case "
                                 f"the percentage of affected contigs is very high, you probably want to consider using a "
                                 f"percentage-based window length instead (ie, with `--window-length-as-percentage`). Here "
                                 f"is one of the affected contigs (in case you want to check): {contigs_smaller_than_window[0]}")

        if self.gene_level_stats:
            self.recover_gene_data()

        self.report_stats()


    def recover_gene_data(self):
        # if we are working with genes, we need to first read the gene calls table into
        # memory
        self.progress.new('Reading data into memory')
        self.progress.update('Gene calls table ...')
        contigs_db = dbops.ContigsDatabase(self.contigs_db_path)
        genes_where_clause = f"source == '{self.gene_caller}'"
        if self.gene_ids_of_interest:
            genes_where_clause += f" and gene_callers_id in ({', '.join([str(g) for g in self.gene_ids_of_interest])})"
        self.genes_in_contigs = contigs_db.db.get_some_rows_from_table_as_dict(t.genes_in_contigs_table_name, where_clause=genes_where_clause, error_if_no_data=True)

        # little sanity check to make sure we got all the gene calls the user asked for
        if self.gene_ids_of_interest:
            missing_ids = [str(g) for g in self.gene_ids_of_interest if g not in self.genes_in_contigs]
            if missing_ids:
                self.progress.reset()
                raise ConfigError(f"Some of the gene caller IDs you requested were not found in the contigs database. "
                                  f"As this could be Very Bad News depending on what you are doing, we'll stop the show "
                                  f"here and give you a chance to double check those genes (and remove them from your list "
                                  f"of genes of interest, if you find that they actually aren't the IDs you were looking for). "
                                  f"Here are the affected gene caller IDs: {', '.join(missing_ids)}")

        # and then update contigs basic info to easily track gene calls in a given contig
        # for reporting purposes
        contigs_with_genes = set()
        self.progress.update('Updating contigs basic info ...')
        for gene_callers_id in self.genes_in_contigs:
            contig_name = self.genes_in_contigs[gene_callers_id]['contig']
            contigs_with_genes.add(contig_name)

            if 'gene_caller_ids' not in self.contigs_basic_info[contig_name]:
                self.contigs_basic_info[contig_name]['gene_caller_ids'] = set([gene_callers_id])
            else:
                self.contigs_basic_info[contig_name]['gene_caller_ids'].add(gene_callers_id)

        self.progress.end()

        contigs_db.disconnect()

        self.contig_names_to_process = list(contigs_with_genes)
        self.run.info('Contigs with gene calls', len(self.contig_names_to_process))
        if len(self.contig_names_to_process) < len(self.contigs_basic_info):
            self.run.info('Contigs ignored (no genes)', len(self.contigs_basic_info) - len(self.contig_names_to_process))


    def init_collection_bins(self):
        """Load contig-to-bin mappings from a collection-txt and precompute bin metadata.

        The standard collection-txt has two columns (contig name, bin name). Here we validate
        that every contig listed exists in the contigs database and compute per-bin length and
        GC-content so downstream coverage summaries can operate at the bin/genome level.
        """

        collection_entries = utils.get_TAB_delimited_file_as_dictionary(self.collection_txt_path,
                                                                        no_header=True,
                                                                        column_names=['contig', 'bin'])

        self.collection_bins = OrderedDict()
        contig_to_bin = {}
        bins = OrderedDict()
        missing_contigs = set([])

        for contig_name, entry in collection_entries.items():
            bin_name = entry['bin']

            if contig_name in contig_to_bin:
                raise ConfigError(f"The contig '{contig_name}' appears more than once in the collection-txt. "
                                  f"Each contig can only belong to a single bin for `anvi-profile-blitz`.")
            contig_to_bin[contig_name] = bin_name

            if contig_name not in self.contigs_basic_info:
                missing_contigs.add(contig_name)
                continue

            if bin_name not in bins:
                bins[bin_name] = []
            bins[bin_name].append(contig_name)

        if missing_contigs:
            missing_contigs = sorted(list(missing_contigs))
            missing_contig_examples = "', '".join(missing_contigs[:5])
            if len(missing_contigs) > 5:
                missing_contig_examples += f"', and {len(missing_contigs) - 5} more"
            raise ConfigError(f"The collection-txt lists contigs that are not present in your contigs database :/ "
                              f"Here is an example: '{missing_contig_examples}'). Someone's gotta do something "
                              f"about it.")

        if not len(bins):
            raise ConfigError("None of the contigs listed in your collection-txt are present in the contigs database o_O "
                              "There is nothing to report (apart from this).")

        for bin_name, contigs in bins.items():
            bin_length = 0
            weighted_gc = 0

            for contig_name in contigs:
                contig_length = int(self.contigs_basic_info[contig_name]['length'])
                gc_content = float(self.contigs_basic_info[contig_name]['gc_content'])
                bin_length += contig_length
                weighted_gc += gc_content * contig_length

            gc_content = (weighted_gc / bin_length) if bin_length else 0

            # contigs are sorted by name so that the bin-level coverage array (and therefore the discov windows)
            # does not depend on the order of the collection-txt, and matches the one in anvi-summarize
            self.collection_bins[bin_name] = {'contigs': sorted(contigs),
                                              'length': bin_length,
                                              'gc_content': gc_content}

        self.contig_names_to_process = [contig for data in self.collection_bins.values() for contig in data['contigs']]

        self.run.info('Collection', self.collection_txt_path)
        self.run.info('Bins in collection', len(self.collection_bins))
        self.run.info('Contigs in collection', len(self.contig_names_to_process))
        if len(self.contig_names_to_process) < len(self.contigs_basic_info):
            self.run.info('Contigs ignored (not in collection)', len(self.contigs_basic_info) - len(self.contig_names_to_process))


    def summarize_bin_coverages(self, coverage_arrays):
        """Concatenate contig coverages so bin metrics rely on nucleotide-level values.

        Bin-level detection and coverage can not be inferred from per-contig averages, so we
        stitch all contig coverage arrays together and let downstream statistics treat the bin
        as a single genome.
        """
        if not len(coverage_arrays):
            return None

        return np.concatenate(coverage_arrays)


    def _update_progress(self, mem_tracker, mem_usage, mem_diff, bam_index, contig_index, num_contigs, total_num_bam_files):
        if contig_index == 1 or contig_index % 100 == 0:
            if mem_tracker.measure():
                mem_usage = mem_tracker.get_last()
                mem_diff = mem_tracker.get_last_diff()

            self.progress.increment(increment_to=((bam_index * num_contigs) + contig_index))
            self.progress.update(f"BAM {bam_index + 1}/{pp(total_num_bam_files)} :: CONTIG {pp(contig_index)}/"
                                 f"{pp(num_contigs)} :: MEMORY 🧠 {mem_usage} ({mem_diff})")

        return mem_usage, mem_diff


    def report_stats(self):
        """Iterates through bam files, reports contigs stats"""

        contig_names = self.contig_names_to_process if len(self.contig_names_to_process) else list(self.contigs_basic_info.keys())
        num_contigs = len(contig_names)

        if not num_contigs:
            raise ConfigError("There are no contigs to profile. Please check your inputs.")

        # the total number of items we will process is equal to the number of contigs that will
        # have to be processed for each BAM file
        total_num_items = len(self.bam_file_paths) * num_contigs
        total_num_bam_files = len(self.bam_file_paths)
        reporting_bins = len(self.collection_bins) > 0
        reporting_genes = self.gene_level_stats and not reporting_bins

        # read identity histograms are computed for each BAM file whose reads carry the information needed to
        # determine their percent identity, but only for full reports of contigs or bins, since those are the
        # only outputs that include their peaks. we learn this before starting the progress bar, so warnings
        # about BAM files without it can be displayed properly
        if not self.report_minimal and not self.gene_level_stats:
            self.compute_identity_histograms_per_bam_file = self.get_identity_histogram_eligibility_of_bam_files()
        else:
            self.compute_identity_histograms_per_bam_file = dict([(p, False) for p in self.bam_file_paths])

        self.progress.new("Bleep bloop", progress_total_items=total_num_items)
        self.progress.update('...')

        mem_tracker = terminal.TrackMemory(at_most_every=5)
        mem_usage, mem_diff = mem_tracker.start()

        window_output = filesnpaths.AppendableFile(self.window_output_file_path, append_type=dict) if self.gen_window_level_output else None

        with open(self.output_file_path, 'w') as output:
            header = self._get_header(reporting_bins, reporting_genes)

            output.write('\t'.join(header) + '\n')

            for i in range(0, total_num_bam_files):
                bam_file_path = self.bam_file_paths[i]

                bam = bamops.BAMFileObject(bam_file_path, 'rb')
                bam_file_name = os.path.splitext(os.path.basename(bam_file_path))[0]
                self.compute_identity_histograms = self.compute_identity_histograms_per_bam_file[bam_file_path]

                if reporting_bins:
                    mem_usage, mem_diff = self._process_bins_for_bam(bam, bam_file_name, output, mem_tracker, mem_usage, mem_diff, i, num_contigs, total_num_bam_files, window_output=window_output)
                elif reporting_genes:
                    mem_usage, mem_diff = self._process_genes_for_bam(bam, bam_file_name, output, contig_names, mem_tracker, mem_usage, mem_diff, i, num_contigs, total_num_bam_files)
                else:
                    mem_usage, mem_diff = self._process_contigs_for_bam(bam, bam_file_name, output, contig_names, mem_tracker, mem_usage, mem_diff, i, num_contigs, total_num_bam_files, window_output=window_output)

                bam.close()

            self.progress.end()

        if window_output:
            window_output.close()


    def get_identity_histogram_eligibility_of_bam_files(self):
        """Returns a dict of BAM file paths and whether read identity histograms can be computed for them

        Uses the same criterion as `anvi-profile` (see BAMProfiler.init_profile_from_BAM), and warns about
        BAM files that do not meet it.
        """

        # as in anvi-profile, as many as 1% of sampled reads may lack the information needed to determine
        # their percent identity
        requirement = lambda x: sum(x) / len(x) >= 0.99

        eligibility = {}
        for bam_file_path in self.bam_file_paths:
            bam = bamops.BAMFileObject(bam_file_path, 'rb')
            eligibility[bam_file_path] = bam.reads_have_identity_information(require=requirement)
            bam.close()

        bam_files_without_identity = [os.path.basename(p) for p, eligible in eligibility.items() if not eligible]
        if bam_files_without_identity:
            self.run.warning(f"Anvi'o can't determine the percent identity of many of the reads in "
                             f"{pp(len(bam_files_without_identity))} of your {pp(len(self.bam_file_paths))} BAM files, "
                             f"since they lack MD or NM tags (and their CIGAR strings don't use the '=' and 'X' "
                             f"operations instead of 'M'). This does not affect any of the other numbers reported by "
                             f"this program, but anvi'o will not compute histograms of read percent identities for these "
                             f"BAM files, so their `read_identity_peak` and `fraction_of_reads_near_peak` values will be "
                             f"NA: {', '.join(bam_files_without_identity)}.", header="NO READ IDENTITY HISTOGRAMS")

        return eligibility


    def _get_header(self, reporting_bins, reporting_genes):
        if reporting_bins:
            if self.report_minimal:
                return ['bin', 'sample', 'length', 'gc_content', 'num_mapped_reads', 'detection', 'mean_cov']
            else:
                return ['bin', 'sample', 'length', 'gc_content', 'num_mapped_reads', 'detection', 'mean_cov', 'q2q3_cov', 'median_cov', 'min_cov', 'max_cov', 'std_cov', 'num_windows', 'actual_prop_windows_covered', 'expected_prop_windows_covered', 'normalized_spread', 'window_depth_evenness', 'spread_evenness_score', 'discov', 'read_identity_peak', 'fraction_of_reads_near_peak']

        elif reporting_genes:
            if self.report_minimal:
                return ['gene_callers_id', 'contig', 'sample', 'length', 'detection', 'mean_cov']
            else:
                return ['gene_callers_id', 'contig', 'sample', 'length', 'num_mapped_reads', 'detection', 'mean_cov', 'q2q3_cov', 'median_cov', 'min_cov', 'max_cov', 'std_cov']

        else:
            if self.report_minimal:
                return ['contig', 'sample', 'length', 'gc_content', 'num_mapped_reads', 'detection', 'mean_cov']
            else:
                return ['contig', 'sample', 'length', 'gc_content', 'num_mapped_reads', 'detection', 'mean_cov', 'q2q3_cov', 'median_cov', 'min_cov', 'max_cov', 'std_cov', 'num_windows', 'actual_prop_windows_covered', 'expected_prop_windows_covered', 'normalized_spread', 'window_depth_evenness', 'spread_evenness_score', 'discov', 'read_identity_peak', 'fraction_of_reads_near_peak']

        raise ConfigError("This function reached a point it should have never :(")


    def _process_bins_for_bam(self, bam, bam_file_name, output, mem_tracker, mem_usage, mem_diff, bam_index, num_contigs, total_num_bam_files, window_output=None):
        """Process bin-level reporting for a single BAM file."""

        contigs_processed = 0

        for bin_name, bin_data in self.collection_bins.items():
            bin_num_reads = 0
            total_positions = 0
            total_cov = 0
            total_detected_positions = 0

            combined_coverage = None
            cursor = 0
            contig_boundaries = []  # list of (offset, contig_name) for window position translation

            # read identity histograms of all contigs in the bin are added up
            bin_identity_histogram = np.zeros(bamops.READ_IDENTITY_BINS.num_bins, dtype=np.int64) if self.compute_identity_histograms else None
            bin_num_below_min_identity = 0

            for contig_name in bin_data['contigs']:
                contigs_processed += 1
                mem_usage, mem_diff = self._update_progress(mem_tracker, mem_usage, mem_diff, bam_index, contigs_processed, num_contigs, total_num_bam_files)

                coverage_obj = self._get_contig_coverage(bam, contig_name)
                if coverage_obj is None:
                    continue

                bin_num_reads += coverage_obj.num_reads

                if self.compute_identity_histograms:
                    bin_identity_histogram += coverage_obj.identity_histograms[0]
                    bin_num_below_min_identity += int(coverage_obj.num_below_min_identity[0])

                # this part of the code could be written in a much more easy-to-read fashion. but it is the
                # way it is just to achieve maximum memory use efficiency .. especially in minimal mode.
                # when --report-minimal is used in collection mode, the coverages will  accumulate on the fly,
                # so per-bin nucleotide arrays will not be kept in memory. and for full reports, bin coverages
                # are written into a single preallocated numpy array per bin (without any concatenation as
                # data accummulates) which reduces peak RAM. while this code makes sure minimal mode is as
                # fast and as memory-efficient as possible, the full bin mode will still needs one combined
                # coverage array per bin to compute detection and quantiles, but at least it avoids
                # double-buffering overhead during copy :/
                if self.report_minimal:
                    total_positions += len(coverage_obj.c)
                    total_cov += np.sum(coverage_obj.c)
                    total_detected_positions += np.count_nonzero(coverage_obj.c)
                else:
                    if combined_coverage is None:
                        combined_coverage = np.empty(bin_data['length'], dtype=coverage_obj.c.dtype)

                    contig_boundaries.append((cursor, contig_name))
                    combined_coverage[cursor:cursor + len(coverage_obj.c)] = coverage_obj.c
                    cursor += len(coverage_obj.c)

            if self.report_minimal:
                if not total_positions:
                    continue

                mean = total_cov / total_positions
                detection = total_detected_positions / total_positions
                self._write_bin_stats_minimal(output, bin_name, bam_file_name, bin_data, mean, detection, bin_num_reads)
                continue

            if combined_coverage is None or cursor == 0:
                continue

            combined_coverage = combined_coverage[:cursor]

            self._write_bin_stats(output, bin_name, bam_file_name, bin_data, combined_coverage, bin_num_reads, window_output=window_output,
                                  contig_boundaries=contig_boundaries, identity_histogram=bin_identity_histogram, num_below_min_identity=bin_num_below_min_identity)

        return mem_usage, mem_diff


    def _process_contigs_for_bam(self, bam, bam_file_name, output, contig_names, mem_tracker, mem_usage, mem_diff, bam_index, num_contigs, total_num_bam_files, window_output=None):
        """Process contig-level reporting for a single BAM file."""

        contigs_processed = 0

        for contig_name in contig_names:
            contigs_processed += 1
            mem_usage, mem_diff = self._update_progress(mem_tracker, mem_usage, mem_diff, bam_index, contigs_processed, num_contigs, total_num_bam_files)

            coverage_obj = self._get_contig_coverage(bam, contig_name)
            if coverage_obj is None:
                continue

            self._write_contig_stats(output, contig_name, bam_file_name, coverage_obj, window_output=window_output)

        return mem_usage, mem_diff


    def _process_genes_for_bam(self, bam, bam_file_name, output, contig_names, mem_tracker, mem_usage, mem_diff, bam_index, num_contigs, total_num_bam_files):
        """Process gene-level reporting for a single BAM file."""

        contigs_processed = 0

        for contig_name in contig_names:
            contigs_processed += 1
            mem_usage, mem_diff = self._update_progress(mem_tracker, mem_usage, mem_diff, bam_index, contigs_processed, num_contigs, total_num_bam_files)

            if 'gene_caller_ids' not in self.contigs_basic_info[contig_name]:
                continue

            coverage_obj = self._get_contig_coverage(bam, contig_name)
            if coverage_obj is None:
                continue

            for gene_callers_id in self.contigs_basic_info[contig_name]['gene_caller_ids']:
                g = self.genes_in_contigs[gene_callers_id]
                gc = coverage_obj.c[g['start']:g['stop']]

                if self.report_minimal:
                    num_mapped_reads = None
                else:
                    num_mapped_reads = 0
                    for r in bam.fetch_only(contig_name, start=g['start'], end=g['stop']):
                        num_mapped_reads += 1

                self._write_gene_stats(output, gene_callers_id, contig_name, bam_file_name, g['stop'] - g['start'], num_mapped_reads, gc)

        return mem_usage, mem_diff


    def _get_contig_coverage(self, bam, contig_name):
        coverage_obj = bamops.Coverage()

        try:
            coverage_obj.run(bam, contig_name, read_iterator='fetch', skip_coverage_stats=True, compute_identity_histograms=self.compute_identity_histograms)
        except KeyError:
            # the contig is not among the references of this BAM file
            return None

        return coverage_obj


    def _get_read_identity_peak_values(self, identity_histogram, num_below_min_identity):
        """Returns the formatted `read_identity_peak` and `fraction_of_reads_near_peak` values for the output

        Both are NA if there is no histogram (i.e., the reads in the BAM file lack the information needed to
        determine their percent identity), or no reads in any of its bins (see
        `bamops.ReadIdentityBins.get_histogram_peak`).
        """

        if identity_histogram is None:
            return 'NA', 'NA'

        peak_identity, peak_fraction = bamops.READ_IDENTITY_BINS.get_histogram_peak(identity_histogram, num_below_min_identity)
        if peak_identity is None:
            return 'NA', 'NA'

        return f"{peak_identity}", f"{peak_fraction:.4}"


    def _write_bin_stats(self, output, bin_name, bam_file_name, bin_data, coverage_array, num_reads, window_output=None, contig_boundaries=None, identity_histogram=None, num_below_min_identity=0):
        if self.report_minimal:
            mean = np.mean(coverage_array)
            detection = np.sum(coverage_array > 0) / len(coverage_array)
            self._write_bin_stats_minimal(output, bin_name, bam_file_name, bin_data, mean, detection, num_reads)
        else:
            C = utils.CoverageStats(coverage_array, skip_outliers=True, discov_window_length=self.window_length,
                        discov_window_percentage = self.window_length_as_percentage, discov_min_window_len = self.min_window_length,
                        discov_max_window_len = self.max_window_length, discov_alpha=self.alpha, discov_formula=self.discov_formula,
                        discov_min_reads=self.discov_min_reads, return_window_info=window_output is not None, num_reads=num_reads, report_discov=True)
            read_identity_peak, fraction_of_reads_near_peak = self._get_read_identity_peak_values(identity_histogram, num_below_min_identity)
            output.write(f"{bin_name}\t"
                         f"{bam_file_name}\t"
                         f"{bin_data['length']}\t"
                         f"{float(bin_data['gc_content']):.3}\t"
                         f"{num_reads}\t"
                         f"{C.detection:.4}\t"
                         f"{C.mean:.4}\t"
                         f"{C.mean_Q2Q3:.4}\t"
                         f"{C.median}\t"
                         f"{C.min}\t"
                         f"{C.max}\t"
                         f"{C.std:.4}\t"
                         f"{C.num_windows}\t"
                         f"{C.prop_win_covered:.4}\t"
                         f"{C.spread_expected:.4}\t"
                         f"{C.spread_norm:.4}\t"
                         f"{C.window_depth_evenness:.4}\t"
                         f"{C.spread_evenness_score:.4}\t"
                         f"{C.discov:.4}\t"
                         f"{read_identity_peak}\t"
                         f"{fraction_of_reads_near_peak}\n")
            if window_output:
                self._write_window_rows(window_output, bam_file_name, C.windows, bin_name=bin_name, contig_boundaries=contig_boundaries)


    def _write_bin_stats_minimal(self, output, bin_name, bam_file_name, bin_data, mean, detection, num_reads):
        output.write(f"{bin_name}\t"
                     f"{bam_file_name}\t"
                     f"{bin_data['length']}\t"
                     f"{float(bin_data['gc_content']):.3}\t"
                     f"{num_reads}\t"
                     f"{detection:.4}\t"
                     f"{mean:.4}\n")


    def _write_contig_stats(self, output, contig_name, bam_file_name, coverage_obj, window_output=None):
        if self.report_minimal:
            mean = np.mean(coverage_obj.c)
            detection = np.sum(coverage_obj.c > 0) / len(coverage_obj.c)
            output.write(f"{contig_name}\t"
                         f"{bam_file_name}\t"
                         f"{self.contigs_basic_info[contig_name]['length']}\t"
                         f"{float(self.contigs_basic_info[contig_name]['gc_content']):.3}\t"
                         f"{coverage_obj.num_reads}\t"
                         f"{detection:.4}\t"
                         f"{mean:.4}\n")
        else:
            C = utils.CoverageStats(coverage_obj.c, skip_outliers=True, discov_window_length=self.window_length,
                        discov_window_percentage = self.window_length_as_percentage, discov_min_window_len = self.min_window_length,
                        discov_max_window_len = self.max_window_length, discov_alpha=self.alpha, discov_formula=self.discov_formula,
                        discov_min_reads=self.discov_min_reads, return_window_info=window_output is not None, num_reads=coverage_obj.num_reads, report_discov=True)
            if self.compute_identity_histograms:
                read_identity_peak, fraction_of_reads_near_peak = self._get_read_identity_peak_values(coverage_obj.identity_histograms[0], coverage_obj.num_below_min_identity[0])
            else:
                read_identity_peak, fraction_of_reads_near_peak = self._get_read_identity_peak_values(None, 0)
            output.write(f"{contig_name}\t"
                         f"{bam_file_name}\t"
                         f"{self.contigs_basic_info[contig_name]['length']}\t"
                         f"{float(self.contigs_basic_info[contig_name]['gc_content']):.3}\t"
                         f"{coverage_obj.num_reads}\t"
                         f"{C.detection:.4}\t"
                         f"{C.mean:.4}\t"
                         f"{C.mean_Q2Q3:.4}\t"
                         f"{C.median}\t"
                         f"{C.min}\t"
                         f"{C.max}\t"
                         f"{C.std:.4}\t"
                         f"{C.num_windows}\t"
                         f"{C.prop_win_covered:.4}\t"
                         f"{C.spread_expected:.4}\t"
                         f"{C.spread_norm:.4}\t"
                         f"{C.window_depth_evenness:.4}\t"
                         f"{C.spread_evenness_score:.4}\t"
                         f"{C.discov:.4}\t"
                         f"{read_identity_peak}\t"
                         f"{fraction_of_reads_near_peak}\n")
            if window_output:
                self._write_window_rows(window_output, bam_file_name, C.windows, contig_name=contig_name)


    def _write_gene_stats(self, output, gene_callers_id, contig_name, bam_file_name, gene_length, num_mapped_reads, coverage_array):
        if self.report_minimal:
            mean = np.mean(coverage_array)
            detection = np.sum(coverage_array > 0) / len(coverage_array)
            output.write(f"{gene_callers_id}\t"
                         f"{contig_name}\t"
                         f"{bam_file_name}\t"
                         f"{gene_length}\t"
                         f"{detection:.4}\t"
                         f"{mean:.4}\n")
        else:
            GC = utils.CoverageStats(coverage_array, skip_outliers=True)
            output.write(f"{gene_callers_id}\t"
                         f"{contig_name}\t"
                         f"{bam_file_name}\t"
                         f"{gene_length}\t"
                         f"{num_mapped_reads}\t"
                         f"{GC.detection:.4}\t"
                         f"{GC.mean:.4}\t"
                         f"{GC.mean_Q2Q3:.4}\t"
                         f"{GC.median}\t"
                         f"{GC.min}\t"
                         f"{GC.max}\t"
                         f"{GC.std:.4}\n")


    def _write_window_rows(self, window_output, bam_file_name, windows, contig_name=None, bin_name=None, contig_boundaries=None):
        """Append per-window stats to the window-level output file.

        Parameters
        ==========
        window_output : AppendableFile
            Open AppendableFile for window-level output.
        bam_file_name : str
            Sample name derived from the BAM filename.
        windows : dict
            Dict-of-dicts from CoverageStats.windows, keyed by sequential integer.
        contig_name : str
            For contig mode: the contig all windows belong to. Window positions are
            already relative to this contig.
        bin_name : str
            For bin mode: the bin these windows belong to.
        contig_boundaries : list
            For bin mode: list of (offset, contig_name) pairs sorted by offset, used
            to translate concatenated-array positions back to per-contig coordinates.
        """
        if contig_boundaries:
            # bin mode: translate concatenated positions back to per-contig coordinates
            offsets = np.array([b[0] for b in contig_boundaries])
            enriched = {}
            for i, w in windows.items():
                idx = int(np.searchsorted(offsets, w['start'], side='right')) - 1
                ctg_name = contig_boundaries[idx][1]
                ctg_offset = contig_boundaries[idx][0]
                enriched[i] = {'bin': bin_name,
                               'contig': ctg_name,
                               'sample': bam_file_name,
                               'window_start': w['start'] - ctg_offset,
                               'window_stop': w['stop'] - ctg_offset,
                               'window_length': w['length'],
                               'has_coverage': w['has_coverage'],
                               'mean_coverage': w['mean_coverage'],
                               'num_bases_with_coverage': w['num_bases_with_coverage']}
            headers = ['key', 'bin', 'contig', 'sample', 'window_start', 'window_stop', 'window_length', 'has_coverage', 'mean_coverage', 'num_bases_with_coverage']
        else:
            # contig mode: positions are already relative to the contig
            enriched = {}
            for i, w in windows.items():
                enriched[i] = {'contig': contig_name,
                               'sample': bam_file_name,
                               'window_start': w['start'],
                               'window_stop': w['stop'],
                               'window_length': w['length'],
                               'has_coverage': w['has_coverage'],
                               'mean_coverage': w['mean_coverage'],
                               'num_bases_with_coverage': w['num_bases_with_coverage']}
            headers = ['key', 'contig', 'sample', 'window_start', 'window_stop', 'window_length', 'has_coverage', 'mean_coverage', 'num_bases_with_coverage']

        window_output.append(enriched, headers=headers, do_not_write_key_column=True)


class BAMProfiler(dbops.ContigsSuperclass):
    """Creates an über class for BAM file operations"""

    def __init__(self, args, r=terminal.Run(width=50), p=terminal.Progress()):
        self.args = args
        self.progress = p
        self.run = r

        A = lambda x: args.__dict__[x] if x in args.__dict__ else None
        self.input_file_path = A('input_file')
        self.contigs_db_path = A('contigs_db')
        self.serialized_profile_path = A('serialized_profile')
        self.output_directory = A('output_dir')
        self.list_contigs_and_exit = A('list_contigs')
        self.min_contig_length = A('min_contig_length') or 0
        self.max_contig_length = A('max_contig_length') or sys.maxsize
        self.min_coverage_for_variability = A('min_coverage_for_variability')
        self.contigs_shall_be_clustered = A('cluster_contigs')
        self.skip_hierarchical_clustering = A('skip_hierarchical_clustering')
        self.sample_id = A('sample_name')
        self.report_variability_full = A('report_variability_full')
        self.skip_edges = A('skip_edges')
        self.overwrite_output_destinations = A('overwrite_output_destinations')
        self.skip_SNV_profiling = A('skip_SNV_profiling')
        self.skip_INDEL_profiling = A('skip_INDEL_profiling')
        self.profile_SCVs = A('profile_SCVs')
        self.min_percent_identity = A('min_percent_identity')
        self.fetch_filter = A('fetch_filter')
        self.gen_serialized_profile = A('gen_serialized_profile')
        self.distance = A('distance') or constants.distance_metric_default
        self.linkage = A('linkage') or constants.linkage_method_default
        self.num_threads = int(A('num_threads') or 1)
        self.queue_size = int(A('queue_size') if A('queue_size') is not None else 0)
        self.write_buffer_size = int(A('write_buffer_size') or A('write_buffer_size_per_thread') or 5000)
        self.buffer_splits = 0
        self.total_length_of_all_contigs = 0
        self.total_coverage_values_for_all_contigs = 0
        self.total_reads_kept = 0
        self.description_file_path = A('description')

        # read identity histograms are computed whenever the reads in the BAM file carry the information
        # needed to determine their percent identity (see `init_profile_from_BAM`), and stored in the
        # auxiliary database. the number below is the reads with an identity below the first bin
        self.compute_identity_histograms = False
        self.num_reads_below_min_identity = 0

        # this will be set to `True` by `_apply_bam_index_prefilter` if there is not a single read
        # in the BAM file that is mapped to any of the contigs we are interested in. in that case
        # anvi'o will not profile anything, but will still generate a proper single profile database
        # in which every contig and split has zero coverage
        self.nothing_to_profile = False

        if self.fetch_filter:
            valid_fetch_filters = [k for k in constants.fetch_filters.keys() if k]

            if self.fetch_filter not in valid_fetch_filters:
                raise ConfigError(f"Your fetch filter '{self.fetch_filter}' is not among those anvi'o knows about :/ If you "
                                  f"would like to try again with a different one, here is a list for your consideration: "
                                  f"{', '.join(valid_fetch_filters)}.")

        # these are the views this class will be filling in:
        self.essential_data_fields_for_anvio_profiles = copy.deepcopy(constants.essential_data_fields_for_anvio_profiles)

        # but the views should not include the view `variability` if SNVs are not going to be profiled:
        if 'variability' in self.essential_data_fields_for_anvio_profiles and self.skip_SNV_profiling:
            self.essential_data_fields_for_anvio_profiles.pop(self.essential_data_fields_for_anvio_profiles.index('variability'))

        # make sure early on that both the distance and linkage is OK.
        clustering.is_distance_and_linkage_compatible(self.distance, self.linkage)

        # whether the profile database is a blank (without any BAM files or reads):
        self.blank = A('blank_profile')

        if self.skip_SNV_profiling and self.skip_edges > 0:
            raise ConfigError(f"You can't ask anvi'o to skip profiling of SNVs and also ask to ignore {self.skip_edges} "
                              f"nucleotides from the beginning and the end of short reads while profiling of SNVs. You "
                              f"either need to drop the `--skip-SNV-profiling` flag, or the `--skip-edges` flag :/")

        if not self.blank and self.contigs_shall_be_clustered and self.skip_hierarchical_clustering:
            raise ConfigError("You are confused, and confusing anvi'o, too. You can't as hierarchical clustering "
                              "to be performed with one flag, and try to skip it with another one :(")

        if self.blank and self.contigs_shall_be_clustered and self.skip_hierarchical_clustering:
            raise ConfigError("So you want to generate a blank profile, and you both want hierarchical clustering "
                              "of your contigs to be performed, and skipped. No.")

        if self.blank and self.contigs_shall_be_clustered:
            raise ConfigError("When the blank profile is asked to be generated, there is no need to ask for the "
                              "hierarchical clustering of contigs. It is going to be done by default. If it is "
                              "not changing anything, why is anvi'o upset with you? Because. Let's don't use flags "
                              "we don't need.")

        if self.blank and not self.skip_hierarchical_clustering:
            self.contigs_shall_be_clustered = True

        if A('contigs_of_interest'):
            filesnpaths.is_file_exists(args.contigs_of_interest)
            self.contig_names_of_interest = set([c.strip() for c in open(args.contigs_of_interest).readlines()
                                                                           if c.strip() and not c.startswith('#')])
        else:
            self.contig_names_of_interest = set([])

        self._user_specified_contigs_of_interest = bool(self.contig_names_of_interest)

        if self.list_contigs_and_exit:
            self.list_contigs()
            sys.exit()

        if not self.contigs_db_path:
            raise ConfigError("No contigs database, no profilin'. Bye.")

        # Pre-filter contigs using BAM index to skip zero-coverage contigs. This must happen
        # BEFORE ContigsSuperclass.__init__ so that split_names_of_interest is set, causing
        # all LazyProperties to only load data for contigs with coverage.
        self._contigs_skipped_by_prefilter = set()
        if not self.blank and self.input_file_path:
            self._apply_bam_index_prefilter()

        # store our run object. 'why?', you may ask. well, keep reading.
        my_run = self.run

        # Initialize contigs db (contig_sequences are loaded lazily — in profile_single_thread
        # or via shared memory in profile_multi_thread)
        dbops.ContigsSuperclass.__init__(self, self.args, r=null_run, p=self.progress)

        # Use a lightweight SQL query to get all contig names instead of triggering
        # the contigs_basic_info LazyProperty for ALL contigs (which would defeat
        # the purpose of pre-filtering)

        _db = db.DB(self.contigs_db_path, None, ignore_version=True)
        self.contig_names_in_contigs_db = set(_db.get_single_column_from_table(
            t.contigs_info_table_name, 'contig'))
        _db.disconnect()

        # restore our run object. OK. take deep breath. because you are a good programmer, you have
        # this voice in your head tellin gyou that the tinkering with self.run here feels kind of out
        # of place. that voice is right, but the voice doesn't know the struggles of poor souls that
        # had to resort to a solution like this. You see, we don't want to see any run messages from
        # ContigsSuper in profiler output. But when we pass a `run=null_run` to the class, due to
        # inheritance, it also modifies our own `self.run` with the null one, making the profilesuper
        # go all quiet. so here we basically need to re-engage our `self.run`. But then if the user
        # actually ASKED for ProfileSuper to be quiet, then we can't simply just inherit another Run
        # object and move on with our lives in a single line right here. We in fact need to store our
        # previous run object and then re-engage that one instead of a brand new one. There you have
        # it (yes. funny detail, no one cares, but I do because I have no friends -- IF YOU ARE
        # READING THESE LINES YOU ARE AUTOMATICALLY MY FRIEND, so SORRY):
        self.run = my_run

        self.bam = None
        self.contigs = []

        self.database_paths = {'CONTIGS.db': os.path.abspath(self.contigs_db_path)}

        self.profile_db_path = None

        self.clustering_configs = constants.clustering_configs['blank' if self.blank else 'single']

        # if genes are not called, yet the user is asking for codon frequencies to be profiled, we give
        # a warning and force-turn that flag off.
        if (not self.a_meta['genes_are_called']) and self.profile_SCVs:
            self.run.warning("You asked the codon frequencies to be profiled, but genes were not called "
                             "for your contigs database. Anvi'o is assigning `False` to the --profile-SCVs "
                             "flag, overruling your request like a boss.")
            self.profile_SCVs = False

        # we don't know what we are about
        self.description = None

        # additional layer data will be filled later
        self.layer_additional_keys = []
        self.layer_additional_data = {}


    def _get_contigs_with_coverage(self):
        """Scan the BAM index to identify contigs with at least one mapped read.

        This is essentially free (reads only the .bai index, not the BAM data) and returns
        a set of contig names that have coverage > 0.
        """

        bam = bamops.BAMFileObject(self.input_file_path, 'rb')

        contigs_with_coverage = set()
        for stat in bam.get_index_statistics():
            if stat.mapped > 0:
                contigs_with_coverage.add(stat.contig)

        bam.close()

        return contigs_with_coverage


    def _apply_bam_index_prefilter(self):
        """Use BAM index statistics to pre-filter contigs before heavy initialization.

        Sets self.split_names_of_interest so that ContigsSuperclass.__init__ only loads
        data for contigs with coverage. Tracks skipped contigs in self._contigs_skipped_by_prefilter
        for later zero-coverage backfill.
        """

        contigs_with_coverage = self._get_contigs_with_coverage()

        # Get all contig names from the contigs DB
        _db = db.DB(self.contigs_db_path, None, ignore_version=True)
        all_contig_names = set(_db.get_single_column_from_table(
            t.contigs_info_table_name, 'contig'))

        # Preserve the BAM-vs-contigs-DB mismatch check that init_profile_from_BAM performs
        # on master. Without this, covered BAM contigs not in the contigs DB would be silently
        # dropped by the prefilter, masking a "wrong contigs DB" mistake.
        if not self._user_specified_contigs_of_interest:
            covered_but_missing = contigs_with_coverage - all_contig_names
            if covered_but_missing:
                example = covered_but_missing.pop()
                example_db = all_contig_names.pop() if all_contig_names else 'N/A'
                _db.disconnect()
                raise ConfigError("At least one contig name in your BAM file does not match contig names stored in the "
                                  "contigs database. For instance, this is one contig name found in your BAM file: '%s', "
                                  "and this is another one found in your contigs database: '%s'. You may be using an "
                                  "contigs database for profiling that has nothing to do with the BAM file you are "
                                  "trying to profile, or you may have failed to fix your contig names in your FASTA file "
                                  "prior to mapping, which is described here: %s"
                                        % (example, example_db, 'http://goo.gl/Q9ChpS'))

        # If user specified contigs of interest, intersect with those
        if self.contig_names_of_interest:
            eligible_contigs = self.contig_names_of_interest & all_contig_names
        else:
            eligible_contigs = all_contig_names

        if self._user_specified_contigs_of_interest and not eligible_contigs:
            _db.disconnect()
            raise ConfigError("None of the contig names you have declared via `--contigs-of-interest` match to any of "
                              "the contig names in your contigs database :/ Perhaps you have a typo, or you are using "
                              "the wrong contigs database for this analysis?")

        # Contigs with coverage that are also eligible
        contigs_to_profile = contigs_with_coverage & eligible_contigs
        self._contigs_skipped_by_prefilter = eligible_contigs - contigs_to_profile

        if not contigs_to_profile:
            # there is not a single read in this BAM file that is mapped to any of the contigs we
            # care about. this is not an error: when one recruits reads from a large number of
            # metagenomes using a small reference, some of those metagenomes will have nothing that
            # matches it. so here anvi'o gives up on profiling, and lets the rest of the class know
            # that every eligible contig (all of which are already in
            # `self._contigs_skipped_by_prefilter`) will be backfilled with zero coverage by
            # `store_zero_coverage_for_skipped_splits`. the resulting profile database is a
            # first-class citizen: it has the same number of contigs, splits, and nucleotides as
            # any other profile database generated from the same contigs database, thus it can be
            # merged with them, and the sample will show up in downstream results with zero
            # coverage everywhere.
            _db.disconnect()

            self.nothing_to_profile = True

            if self._user_specified_contigs_of_interest:
                self.run.warning("None of the contigs you specified via `--contigs-of-interest` have any mapped reads "
                                 "in this BAM file (even though the BAM file does contain reads that are mapped to "
                                 "other contigs). Anvi'o will still generate a single profile database for this "
                                 "sample, but every contig in it will have zero coverage.",
                                 header="NOTHING MAPPED TO YOUR CONTIGS OF INTEREST 🤷", lc="yellow")
            else:
                self.run.warning("There is not a single read in this BAM file that is mapped to any of the contigs in "
                                 "your contigs database. Anvi'o will still generate a single profile database for this "
                                 "sample so it can be merged with others and be visible in your downstream analyses, "
                                 "but every contig in it will have zero coverage. If this is unexpected, you may want "
                                 "to take a look at your mapping results.",
                                 header="NOTHING MAPPED TO ANYTHING 🤷", lc="yellow")

            return

        # Get split names for the contigs we will actually profile.
        # Uses a temp table + JOIN with parameterized inserts to avoid SQL injection
        # from contig names (which come from the BAM header and are user-controlled).
        if contigs_to_profile != all_contig_names:
            _db._exec("CREATE TEMP TABLE contigs_to_profile (name TEXT)")
            _db._exec_many("INSERT INTO contigs_to_profile VALUES (?)",
                           [(c,) for c in contigs_to_profile])
            cursor = _db._exec(
                "SELECT s.split FROM %s s JOIN contigs_to_profile p ON s.parent = p.name"
                % t.splits_info_table_name)
            split_names_for_covered = set(row[0] for row in cursor)

            self.split_names_of_interest = split_names_for_covered

            # Also update contig_names_of_interest so init_contig_sequences only loads
            # sequences for contigs with coverage
            self.contig_names_of_interest = contigs_to_profile

        _db.disconnect()

        num_skipped = len(self._contigs_skipped_by_prefilter)
        if num_skipped > 0:
            self.run.info('BAM index pre-filter',
                          f'{pp(len(contigs_to_profile))} contigs with coverage '
                          f'({pp(num_skipped)} zero-coverage contigs will be backfilled)')


    def init_dirs_and_dbs(self):
        if not self.contigs_db_path:
            raise ConfigError("You can not run profiling without a contigs database. You can create "
                               "one using 'anvi-gen-contigs-database'. Not sure how? Please see the "
                               "tutorial: http://merenlab.org/2015/05/02/anvio-tutorial/")

        if self.description_file_path:
            filesnpaths.is_file_plain_text(self.description_file_path)
            self.description = open(os.path.abspath(self.description_file_path), 'r').read()

        if self.output_directory:
            self.output_directory = filesnpaths.check_output_directory(self.output_directory, ok_if_exists=self.overwrite_output_destinations)
        else:
            output_dir_path = os.path.dirname(os.path.abspath(self.input_file_path))

            if self.sample_id:
                self.output_directory = filesnpaths.check_output_directory(os.path.join(output_dir_path, self.sample_id), ok_if_exists=self.overwrite_output_destinations)
            else:
                raise ConfigError("There is no `self.sample_id`, there is no `self.output_directory` :/ Anvi'o needs an adult :(")

        self.progress.new('Initializing')

        self.progress.update('Creating the output directory ...')
        filesnpaths.gen_output_directory(self.output_directory, self.progress, delete_if_exists=self.overwrite_output_destinations)

        self.progress.update('Creating a new single profile database with contigs hash "%s" ...' % self.a_meta['contigs_db_hash'])
        self.profile_db_path = self.generate_output_destination('PROFILE.db')
        profile_db = dbops.ProfileDatabase(self.profile_db_path)

        if self.blank:
            # if we are about to generate a blank profile, there is no
            # SNV profiling
            self.skip_SNV_profiling = True

        if self.skip_SNV_profiling:
            self.profile_SCVs = False
            self.skip_INDEL_profiling = True
            self.skip_edges = 0

        meta_values = {'db_type': 'profile',
                       'anvio': __version__,
                       'sample_id': self.sample_id,
                       'samples': self.sample_id,
                       'merged': False,
                       'blank': self.blank,
                       'items_ordered': False,
                       'default_view': 'mean_coverage',
                       'min_contig_length': self.min_contig_length,
                       'max_contig_length': self.max_contig_length,
                       'SNVs_profiled': not self.skip_SNV_profiling,
                       'SCVs_profiled': self.profile_SCVs,
                       'INDELs_profiled': not self.skip_INDEL_profiling,
                       'num_reads_stored': not self.blank,
                       'min_percent_identity': self.min_percent_identity or 0,
                       'fetch_filter': self.fetch_filter,
                       'min_coverage_for_variability': self.min_coverage_for_variability,
                       'report_variability_full': self.report_variability_full,
                       'skip_edges_for_variant_profiling': self.skip_edges,
                       'contigs_db_hash': self.a_meta['contigs_db_hash'],
                       'description': self.description if self.description else '_No description is provided_'}
        profile_db.create(meta_values)

        self.progress.update('Creating a new auxiliary database with contigs hash "%s" ...' % self.a_meta['contigs_db_hash'])
        self.auxiliary_db_path = self.generate_output_destination('AUXILIARY-DATA.db')
        self.auxiliary_db = auxiliarydataops.AuxiliaryDataForSplitCoverages(self.auxiliary_db_path,
                                                                            self.a_meta['contigs_db_hash'],
                                                                            create_new=True,
                                                                            run=null_run,
                                                                            progress=null_progress)

        self.progress.end()

        if not self.skip_SNV_profiling:
            self.variable_nts_table = TableForVariability(self.profile_db_path, progress=null_progress)

        if self.profile_SCVs:
            self.variable_codons_table = TableForCodonFrequencies(self.profile_db_path, progress=null_progress)

        if not self.skip_INDEL_profiling:
            self.indels_table = TableForIndels(self.profile_db_path, progress=null_progress)



    def _log_mem(self, stage):
        """Log memory usage at a key profiler stage (always written to RUNLOG.txt)."""
        mem = utils.get_total_memory_usage()
        if mem:
            self.run.info("Memory [%s]" % stage, mem, display_only=True)


    def _run(self):
        self.check_args()

        self.set_sample_id()

        self.init_dirs_and_dbs()

        self.run.log_file_path = self.generate_output_destination('RUNLOG.txt')
        self._log_mem("after DB init")
        self.run.info('Sample name set', self.sample_id)
        self.run.info('Description', 'Found (%d characters)' % len(self.description) if self.description else None)
        self.run.info('Profile DB path', self.profile_db_path, display_only=True)
        self.run.info('Contigs DB path', self.contigs_db_path)
        self.run.info('Contigs DB hash', self.a_meta['contigs_db_hash'])
        self.run.info('Command line', utils.get_cmd_line(), align_long_values=False, nl_after=1)

        self.run.info('Minimum percent identity of reads to be profiled', self.min_percent_identity, mc='green')
        self.run.info('Fetch filter engaged', self.fetch_filter, mc='green', nl_after=1)

        if self.min_percent_identity or self.fetch_filter:
            self.run.warning("Please keep in mind that the read filtering you have requested (via `--min-percent-identity` "
                             "and/or `--fetch-filter`) will not only affect the coverage values stored in your profile and "
                             "auxiliary databases, but also the number of reads per split and per contig that anvi'o stores "
                             "in the profile database. Therefore, any downstream calculations that rely on these numbers, such "
                             "as the distribution of coverage (discov) scores, will be computed from the filtered reads only, and "
                             "will not be directly comparable to those computed from unfiltered reads (i.e., by "
                             "`anvi-profile-blitz`). YOU HAVE BEEN WARNED.")

        self.run.info('Is merged profile?', False)
        self.run.info('Is blank profile?', self.blank)
        self.run.info('Skip contigs shorter than', self.min_contig_length)
        self.run.info('Skip contigs longer than', self.max_contig_length)
        self.run.info('Perform hierarchical clustering of contigs?', self.contigs_shall_be_clustered, nl_after=1)

        self.run.info('Profile single-nucleotide variants (SNVs)?', not self.skip_SNV_profiling)
        self.run.info('Ancient DNA friendly profiling?', 'True' if self.skip_edges else 'False')
        if self.skip_edges:
            self.run.info(' - How many edge nts ignore for SNV profiling?', self.skip_edges, mc='red')
        self.run.info('Profile single-codon variants (SCVs/+SAAVs)?', self.profile_SCVs)
        self.run.info('Profile insertion/deletions (INDELs)?', not self.skip_INDEL_profiling)
        self.run.info('Minimum coverage to calculate SNVs', self.min_coverage_for_variability)
        self.run.info('Report FULL variability data?', self.report_variability_full)

        self.run.warning("Your minimum contig length is set to %s base pairs. So anvi'o will not take into "
                         "consideration anything below that. If you need to kill this an restart your "
                         "analysis with another minimum contig length value, feel free to press CTRL+C."
                                                % (pp(self.min_contig_length)))

        if self.max_contig_length < sys.maxsize:
            self.run.warning("Your maximum contig length is set to %s base pairs. Which means anvi'o will remove "
                             "any contigs that are longer than this value." % pp(self.max_contig_length))

        # this is kinda important. we do not run full-blown profile function if we are dealing with a summarized
        # profile...
        if self.blank:
            self.init_mock_profile()

            # creating a null view_data_splits dict:
            for view in self.essential_data_fields_for_anvio_profiles:
                for table_name in [f"{view}_{target}" for target in ['splits', 'contigs']]:
                    TablesForViews(self.profile_db_path).remove(view, table_names_to_blank=[table_name])
                    TablesForViews(self.profile_db_path,
                                   progress=self.progress) \
                                        .create_new_view(view_data=[],
                                                         table_name=table_name,
                                                         skip_sanity_check=True,
                                                         view_name=None if table_name.endswith('contigs') else view)
        elif self.input_file_path:
            self.init_profile_from_BAM()
            if self.nothing_to_profile:
                # there are no contigs to distribute among workers. the single-threaded code path
                # will simply backfill zero coverage for every contig and split:
                self.profile_single_thread()
            elif self.num_threads > 1 or self.args.force_multi:
                if self.num_splits > 200000 and self.num_threads > 20:
                    self.run.warning(f"We noticed that you have more than 200,000 splits and are using more than 20 "
                                     f"threads. In fact, you have {self.num_splits:,} splits and are using "
                                     f"{self.num_threads} threads. Based on our experience, the memory requirement for "
                                     f"this many threads with this many splits is not worth the time gained by "
                                     f"multithreading. If your job fails because of an out-of-memory (OOM) error, "
                                     f"please consider re-running with a lower number of threads.")
                self.profile_multi_thread()
            else:
                self.profile_single_thread()
        else:
            raise ConfigError("What are you doing? :( Whatever it is, anvi'o will have none of it.")

        # update layer additional data table content
        if self.layer_additional_data:
            self.progress.new("Additional layer data")
            self.progress.update("Updating the profile db ...")
            layer_additional_data_table = TableForLayerAdditionalData(argparse.Namespace(profile_db=self.profile_db_path), r=null_run, p=null_progress)
            layer_additional_data_table.add({self.sample_id: self.layer_additional_data}, self.layer_additional_keys)
            self.progress.end()

            self.run.info("Additional data added to the new profile DB", f"{', '.join(self.layer_additional_keys)}", nl_before=1)

        self._log_mem("before clustering")

        if self.contigs_shall_be_clustered and self.nothing_to_profile:
            self.run.warning("You asked anvi'o to cluster your contigs, but since there is not a single read in this "
                             "BAM file that is mapped to any of them, there is no data to cluster them with. Anvi'o "
                             "is skipping the hierarchical clustering step for this sample.")
        elif self.contigs_shall_be_clustered:
            self.cluster_contigs()

        if self.bam:
            self.bam.close()

        self._log_mem("end of run")

        self.run.info_single('Happy 😇', nl_before=1, nl_after=1)

        self.run.quit()


    def generate_variable_codons_table(self):
        if self.skip_SNV_profiling or not self.profile_SCVs:
            return

        for contig in self.contigs:
            for split in contig.splits:
                for gene_callers_id in split.SCV_profiles:
                    # We reorder to the profiles in the order they will appear in the output table
                    split.SCV_profiles[gene_callers_id] = OrderedDict(
                        [(col, split.SCV_profiles[gene_callers_id][col]) for col in t.variable_codons_table_structure]
                    )

                    entries = zip(*split.SCV_profiles[gene_callers_id].values())
                    for entry in entries:
                        self.variable_codons_table.append(entry)

        self.variable_codons_table.store()


    def generate_variable_nts_table(self):
        if self.skip_SNV_profiling:
            return

        for contig in self.contigs:
            for split in contig.splits:
                if split.num_SNV_entries == 0:
                    continue

                # We reorder to the profiles in the order they will appear in the output table
                split.SNV_profiles = OrderedDict(
                    [(col, split.SNV_profiles[col]) for col in t.variable_nts_table_structure]
                )

                entries = zip(*split.SNV_profiles.values())
                for entry in entries:
                    self.variable_nts_table.append(entry)

        self.variable_nts_table.store()


    def generate_indels_table(self):
        if self.skip_INDEL_profiling:
            return

        for contig in self.contigs:
            for split in contig.splits:
                for entry in split.INDEL_profiles.values():
                    self.indels_table.append([self.sample_id] + list(entry.values()))

        self.indels_table.store()


    def store_split_coverages(self):
        for contig in self.contigs:
            for split in contig.splits:
                self.auxiliary_db.append(split.name, self.sample_id, split.coverage.c)

                if self.compute_identity_histograms:
                    # each split has a single row of identity histograms (see Contig.analyze_coverage)
                    self.auxiliary_db.append_identity_histogram(split.name,
                                                                self.sample_id,
                                                                split.coverage.num_below_min_identity[0],
                                                                split.coverage.identity_histograms[0])

        self.auxiliary_db.store()


    def store_identity_histogram_meta(self):
        """Records how to interpret the read identity histograms in the auxiliary database, if there are any"""

        if not self.compute_identity_histograms:
            return

        self.auxiliary_db.set_identity_histogram_meta(bamops.READ_IDENTITY_BINS)


    def report_identity_histograms(self):
        if not self.compute_identity_histograms:
            self.run.info("Read identity histograms stored", False, mc='red')
            return

        self.run.info("Read identity histograms stored", True)
        self.run.info(f"Num reads below {bamops.READ_IDENTITY_BINS.min_identity}% identity", self.num_reads_below_min_identity)


    def store_zero_coverage_for_skipped_splits(self):
        """Backfill zero-coverage data for contigs that were skipped by BAM index pre-filtering.

        This ensures the profile DB and auxiliary DB contain entries for ALL length-eligible
        contigs, not just those with coverage, producing output identical to profiling without
        pre-filtering.

        Uses SQLite temp tables and cursor streaming (fetchmany) to avoid materializing millions
        of split names in Python. The query planner handles the heavy lifting via indexed JOINs.
        """

        if not self._contigs_skipped_by_prefilter:
            return

        fetch_size = self.write_buffer_size if self.write_buffer_size > 0 else 5000

        contigs_db = db.DB(self.contigs_db_path, None, ignore_version=True)

        # Open profile DB once for all atomic data inserts. This bypasses the per-field
        # TablesForViews overhead (repeated DB open/close and sanity_check, which iterates
        # all rows twice just to validate types — wasteful at millions of rows).
        profile_db = dbops.ProfileDatabase(self.profile_db_path, quiet=True)

        # Step 1: Bulk-insert skipped contig names into a temp table
        contigs_db._exec("CREATE TEMP TABLE skipped_contigs (name TEXT)")
        contigs_db._exec_many("INSERT INTO skipped_contigs VALUES (?)",
                              [(c,) for c in self._contigs_skipped_by_prefilter])

        # Step 2: Query length-eligible contigs via JOIN, streaming results to build
        # the eligible set and accumulate total length without a big Python dict
        cursor = contigs_db._exec(
            """SELECT c.contig, c.length FROM %s c
               JOIN skipped_contigs s ON c.contig = s.name
               WHERE c.length BETWEEN %d AND %d""" % (
                t.contigs_info_table_name, self.min_contig_length, self.max_contig_length))

        eligible_names = []
        skipped_total_length = 0
        while True:
            rows = cursor.fetchmany(fetch_size)
            if not rows:
                break
            for contig_name, length in rows:
                eligible_names.append(contig_name)
                skipped_total_length += length

        num_skipped_contigs = len(eligible_names)

        if num_skipped_contigs == 0:
            contigs_db.disconnect()
            profile_db.disconnect()
            return

        # Step 3: Write to zero_coverage_contigs instead of view tables
        zero_cov_contig_rows = [(contig_name, self.sample_id) for contig_name in eligible_names]
        profile_db.db._exec_many(
            'INSERT INTO %s VALUES (?,?)' % t.zero_coverage_contigs_table_name, zero_cov_contig_rows)
        del zero_cov_contig_rows

        # Step 4: Insert eligible contig names into a temp table for the splits JOIN
        contigs_db._exec("CREATE TEMP TABLE eligible_contigs (name TEXT)")
        contigs_db._exec_many("INSERT INTO eligible_contigs VALUES (?)",
                              [(c,) for c in eligible_names])
        del eligible_names

        # Step 5: Stream splits via JOIN, writing to auxiliary DB + zero_coverage_splits
        cursor = contigs_db._exec(
            """SELECT s.split, s.length FROM %s s
               JOIN eligible_contigs e ON s.parent = e.name""" % t.splits_info_table_name)

        num_skipped_splits = 0
        while True:
            rows = cursor.fetchmany(fetch_size)
            if not rows:
                break

            # Auxiliary DB: store integer length directly, skipping wasteful np.zeros()
            # allocation. auxiliary_db.append() would create an all-zero array only to
            # detect it's all zeros and store the integer length — we shortcut that.
            for split_name, length in rows:
                self.auxiliary_db.coverage_entries.append((split_name, self.sample_id, length))

            # same shortcut for read identity histograms: an all-zero histogram is stored as the
            # number of bins (see AuxiliaryDataForSplitCoverages.append_identity_histogram)
            if self.compute_identity_histograms:
                for split_name, _ in rows:
                    self.auxiliary_db.identity_histogram_entries.append((split_name, self.sample_id, 0, bamops.READ_IDENTITY_BINS.num_bins))

            self.auxiliary_db.store()

            # Write to zero_coverage_splits instead of view tables
            zero_cov_split_rows = [(split_name, self.sample_id) for split_name, _ in rows]
            profile_db.db._exec_many(
                'INSERT INTO %s VALUES (?,?)' % t.zero_coverage_splits_table_name, zero_cov_split_rows)

            # Track split names for downstream use (e.g. clustering)
            for split_name, _ in rows:
                self.split_names.add(split_name)

            num_skipped_splits += len(rows)

        contigs_db.disconnect()

        if num_skipped_splits == 0:
            profile_db.disconnect()
            return

        # Update total_length_of_all_contigs to include skipped contigs (needed for
        # correct overall_mean_coverage computation)
        self.total_length_of_all_contigs += skipped_total_length

        # Update profile DB metadata to include skipped contigs/splits
        current_num_splits = int(profile_db.db.get_meta_value('num_splits'))
        current_num_contigs = int(profile_db.db.get_meta_value('num_contigs'))
        current_total_length = int(profile_db.db.get_meta_value('total_length'))
        profile_db.db.set_meta_value('num_splits', current_num_splits + num_skipped_splits)
        profile_db.db.set_meta_value('num_contigs', current_num_contigs + num_skipped_contigs)
        profile_db.db.set_meta_value('total_length', current_total_length + skipped_total_length)
        profile_db.disconnect()

        # Update instance variables so downstream code (like clustering) sees the full set
        self.num_splits += num_skipped_splits
        self.num_contigs += num_skipped_contigs
        self.total_length += skipped_total_length


    def _setup_shared_memory_via_subprocess(self):
        """Load contig data in a subprocess and pack into shared memory segments.

        Uses stdlib multiprocessing (not multiprocess/dill) with 'fork' on Linux,
        'spawn' on macOS. Returns dict with 6 keys (3 segments x name+index).
        """
        import multiprocessing as stdlib_mp

        ctx_method = 'fork' if sys.platform.startswith('linux') else 'spawn'
        mp_ctx = stdlib_mp.get_context(ctx_method)

        result_queue = mp_ctx.Queue()

        # split_names_of_interest is always set by ContigsSuperclass.__init__
        split_names = self.split_names_of_interest

        self.progress.new('Setting up shared memory')
        self.progress.update('Starting subprocess ...')

        proc = mp_ctx.Process(
            target=_pack_shared_memory_worker,
            args=(result_queue, self.contigs_db_path,
                  split_names,
                  self.contig_names)
        )
        proc.start()

        # Poll the queue for progress messages, shm_name registrations, errors, or the final result.
        # There is no fixed timeout — we wait as long as the subprocess is alive.
        shm_names_so_far = []
        result = None

        try:
            while True:
                try:
                    msg = result_queue.get(timeout=30)
                except queue.Empty:
                    if not proc.is_alive():
                        raise ConfigError(
                            f"Shared memory setup subprocess died unexpectedly "
                            f"(exit code {proc.exitcode}). This may indicate the subprocess "
                            f"ran out of memory while loading contig data.")
                    continue  # subprocess still alive, keep waiting

                if isinstance(msg, tuple) and len(msg) == 2 and msg[0] == 'shm_name':
                    shm_names_so_far.append(msg[1])
                elif isinstance(msg, str):
                    self.progress.update(msg)
                    self.run.info("Shared memory setup", msg, display_only=True, progress=self.progress)
                elif isinstance(msg, Exception):
                    raise msg
                elif isinstance(msg, dict):
                    result = msg
                    break
        except BaseException:
            # Clean up any shared memory segments created before the failure
            for name in shm_names_so_far:
                _cleanup_shared_memory(name, run=self.run)
            proc.terminate()
            proc.join()
            self.progress.end()
            raise

        proc.join()
        self.progress.end()

        return result


    def _build_worker_context(self, shm_info):
        """Build a lightweight WorkerContext with the attributes needed by workers."""
        ctx = WorkerContext()

        # BAM file info
        ctx.input_file_path = self.input_file_path
        ctx.fetch_filter = self.fetch_filter

        # Contig name/length arrays
        ctx.contig_names = self.contig_names
        ctx.contig_lengths = self.contig_lengths

        # Shared memory segment info (3 segments x name+index)
        ctx.seq_shm_name = shm_info['seq_shm_name']
        ctx.seq_index = shm_info['seq_index']
        ctx.nt_shm_name = shm_info['nt_shm_name']
        ctx.nt_index = shm_info['nt_index']
        ctx.meta_shm_name = shm_info['meta_shm_name']
        ctx.meta_index = shm_info['meta_index']

        # Profiling flags
        ctx.skip_SNV_profiling = self.skip_SNV_profiling
        ctx.skip_INDEL_profiling = self.skip_INDEL_profiling
        ctx.profile_SCVs = self.profile_SCVs
        ctx.min_coverage_for_variability = self.min_coverage_for_variability
        ctx.report_variability_full = self.report_variability_full
        ctx.min_percent_identity = self.min_percent_identity
        ctx.compute_identity_histograms = self.compute_identity_histograms
        ctx.skip_edges = self.skip_edges

        # Metadata
        ctx.a_meta = self.a_meta
        ctx.sample_id = self.sample_id

        # These will be populated per-contig by the worker from shared memory
        ctx.contig_sequences = None
        ctx.nt_positions_info = None
        ctx.contig_name_to_splits = {}
        ctx.splits_basic_info = {}
        ctx.contig_name_to_genes = {}
        ctx.genes_in_contigs_dict = {}

        return ctx


    def set_sample_id(self):
        if self.sample_id:
            utils.check_sample_id(self.sample_id)
        else:
            if self.input_file_path:
                self.input_file_path = os.path.abspath(self.input_file_path)
                self.sample_id = os.path.splitext(os.path.basename(self.input_file_path))[0]
                self.sample_id = self.sample_id.replace('-', '_').replace('.', '_').replace(' ', '_')

                if self.sample_id[0] in constants.digits:
                    self.sample_id = 's' + self.sample_id

                if self.fetch_filter:
                    self.sample_id = f"{self.sample_id}_{self.fetch_filter.upper().replace('-', '_').replace('.', '_').replace(' ', '_')}"

                utils.check_sample_id(self.sample_id)
            if self.serialized_profile_path:
                self.serialized_profile_path = os.path.abspath(self.serialized_profile_path)
                self.sample_id = os.path.basename(os.path.dirname(self.serialized_profile_path))


    def check_contigs_without_any_gene_calls(self, contig_names):
        if not self.a_meta['genes_are_called']:
            self.run.warning("The contigs database '%s' does not contain any gene calls. Which means the profiling step "
                             "will not be able to characterize 'gene coverages'. If you are OK with this, anvi'o will be "
                             "OK with it as well." % (self.contigs_db_path))
            return

        # Use a lightweight SQL query to find contigs with genes, instead of triggering
        # the contig_name_to_genes LazyProperty which would load all gene/contig data

        _db = db.DB(self.contigs_db_path, None, ignore_version=True)
        contigs_with_genes = set(_db.get_single_column_from_table(
            t.genes_in_contigs_table_name, 'contig', unique=True))
        _db.disconnect()

        contig_names = set(contig_names)
        contigs_without_any_gene_calls = [c for c in contig_names if c not in contigs_with_genes]

        if len(contigs_without_any_gene_calls):
            import random
            P = lambda x: 'are %d contigs' % (x) if x > 1 else 'there is one contig'
            self.run.warning('According to the data generated in the contigs database, there %s in your BAM file '
                             'with 0 gene calls. Which may not be unusual if (a) some of your contigs are very short, '
                             'or (b) your the gene caller was not capable of dealing with the type of data you had. '
                             'If you would like to take a look yourself, here is one contig that is missing any genes: %s"' %
                                      (P(len(contigs_without_any_gene_calls)), random.choice(contigs_without_any_gene_calls)))


    def list_contigs(self):
        import signal
        signal.signal(signal.SIGPIPE, signal.SIG_DFL)

        self.progress.new('Init')
        self.progress.update('Reading BAM File')
        self.bam = bamops.BAMFileObject(self.input_file_path, 'rb')
        self.bam.fetch_filter = self.fetch_filter
        self.progress.end()

        self.contig_names = self.bam.references
        self.contig_lengths = self.bam.lengths

        utils.check_contig_names(self.contig_names)

        for tpl in sorted(zip(self.contig_lengths, self.contig_names), reverse=True):
            print('%-40s %s' % (tpl[1], pp(int(tpl[0]))))


    def remove_contigs_based_on_min_max_contig_length(self):
        """Removes contigs that are shorter or longer than user defined values"""

        contigs_with_good_lengths = set()

        for i in range(0, len(self.contig_names)):
            if self.contig_lengths[i] >= self.min_contig_length and self.contig_lengths[i] <= self.max_contig_length:
                contigs_with_good_lengths.add(i)

        if not len(contigs_with_good_lengths):
            try:
                filesnpaths.shutil.rmtree(self.output_directory)
            except:
                pass

            raise ConfigError("Anvi'o applied your min/max length criteria for contigs to filter out the bad ones "
                              "and has bad news: not a single contig in your contigs database was greater than %s "
                              "and smaller than %s nts :( So this profiling attempt did not really go anywhere. "
                              "Please remove your half-baked output directory if it is still there: '%s'."
                                        % (pp(self.min_contig_length), pp(self.max_contig_length), self.output_directory))
        else:
            self.contig_names = [self.contig_names[i] for i in contigs_with_good_lengths]
            self.contig_lengths = [self.contig_lengths[i] for i in contigs_with_good_lengths]
            self.num_contigs = len(self.contig_names)    # we will store these two
            self.total_length = sum(self.contig_lengths) # into the db in a second.

        contigs_with_good_lengths = set(self.contig_names) # for fast access
        self.split_names = set([])
        self.contig_name_to_splits = {}
        for split_name in sorted(self.splits_basic_info.keys()):
            parent = self.splits_basic_info[split_name]['parent']

            if parent not in contigs_with_good_lengths:
                continue

            self.split_names.add(split_name)

            if parent in self.contig_name_to_splits:
                self.contig_name_to_splits[parent].append(split_name)
            else:
                self.contig_name_to_splits[parent] = [split_name]

        self.num_splits = len(self.split_names)


    def init_profile_from_BAM(self):
        filesnpaths.is_file_bam_file(self.input_file_path)

        self.progress.new('Init')
        self.progress.update('Reading BAM File')

        try:
            self.bam = bamops.BAMFileObject(self.input_file_path)
        except Exception as e:
            raise ConfigError(f"Sorry, this BAM file does not look like a BAM file :( Here is "
                              f"the complaint coming from the depths of the codebase: '{e}'.")

        self.bam.fetch_filter = self.fetch_filter
        self.num_reads_mapped = self.bam.mapped
        self.progress.end()

        self.contig_names = self.bam.references
        self.contig_lengths = self.bam.lengths

        # We will permit as many as 1% of sampled reads to lack the information needed to
        # determine their percent identity, for whatever crazy mapping reason, although it is
        # most probable that if 1 read is missing it, they all are. This information is required
        # for --min-percent-identity, and for read identity histograms.
        requirement = lambda x: sum(x) / len(x) >= 0.99
        self.compute_identity_histograms = self.bam.reads_have_identity_information(require=requirement)

        if not self.compute_identity_histograms:
            if self.min_percent_identity:
                raise ConfigError("Anvi'o can't determine the percent identity of many of the reads in your "
                                  "BAM file :/ This requires reads to have an MD tag or an NM tag (or a CIGAR "
                                  "string that uses the '=' and 'X' operations instead of 'M'), which give "
                                  "essential information about mismatches between reads and the reference. "
                                  "Unfortunately, this is required to use --min-percent-identity. Please "
                                  "remove this flag or redo your mapping.")
            else:
                self.run.warning("Anvi'o can't determine the percent identity of many of the reads in your BAM "
                                 "file, since they lack MD or NM tags (and their CIGAR strings don't use the '=' "
                                 "and 'X' operations instead of 'M'). This is not a problem for profiling, but "
                                 "anvi'o will not compute histograms of read percent identities for this sample, "
                                 "and the auxiliary database will not include them. If you need them, you can "
                                 "add MD tags to your BAM file with `samtools calmd`, or redo your mapping.",
                                 header="NO READ IDENTITY HISTOGRAMS")

        utils.check_contig_names(self.contig_names)

        self.run.info('Input BAM', self.input_file_path)
        self.run.info('Output directory path', self.output_directory, display_only=True, nl_after=1)

        self.run.info('Number of reads in the BAM file', pp(int(self.num_reads_mapped)))
        self.run.info('Number of sequences in the contigs DB', pp(len(self.contig_names)))

        if self.nothing_to_profile:
            # `_apply_bam_index_prefilter` has already established that not a single read in this
            # BAM file is mapped to any of our contigs. everything below sets the stage for
            # `store_zero_coverage_for_skipped_splits` to do all the work: it will add every
            # length-eligible contig and split to the profile database with zero coverage, and
            # will increment the three `self` table variables anvi'o sets to zero here (which is
            # critical, since `anvi-merge` requires them to be identical across profile databases).
            if not set(self.contig_names) & self.contig_names_in_contigs_db:
                raise ConfigError("Not only there are no reads in this BAM file that are mapped to any of your contigs, "
                                  "but also not a single contig name in the BAM file matches to a contig name in your "
                                  "contigs database. Which means you are most likely using a contigs database that has "
                                  "nothing to do with this BAM file. Here is a contig name from your BAM file: '%s', and "
                                  "here is one from your contigs database: '%s'. If they look like they should have "
                                  "matched, you may have failed to fix your contig names in your FASTA file prior to "
                                  "mapping, which is described here: %s"
                                        % (self.contig_names[0] if len(self.contig_names) else 'N/A',
                                           next(iter(self.contig_names_in_contigs_db), 'N/A'),
                                           'http://goo.gl/Q9ChpS'))

            self.contig_names = []
            self.contig_lengths = []
            self.contig_name_to_splits = {}
            self.split_names = set([])
            self.num_contigs = 0
            self.num_splits = 0
            self.total_length = 0

            profile_db = dbops.ProfileDatabase(self.profile_db_path, quiet=True)
            profile_db.db.set_meta_value('num_splits', self.num_splits)
            profile_db.db.set_meta_value('num_contigs', self.num_contigs)
            profile_db.db.set_meta_value('total_length', self.total_length)
            profile_db.disconnect()

            self.run.info('Contigs with at least one mapped read', 'None. Every contig will have zero coverage',
                          mc='red', nl_after=1)

            self.layer_additional_data['total_reads_mapped'] = self.num_reads_mapped
            self.layer_additional_keys.append('total_reads_mapped')

            self._log_mem("after BAM init")

            return

        if self.contig_names_of_interest:
            contig_name_to_index = {name: i for i, name in enumerate(self.contig_names)}
            indexes = [contig_name_to_index[r] for r in self.contig_names_of_interest if r in contig_name_to_index]
            self.contig_names = [self.contig_names[i] for i in indexes]
            self.contig_lengths = [self.contig_lengths[i] for i in indexes]
            self.run.info('Number of contigs selected for analysis', pp(len(self.contig_names)), mc='green')

        # it brings good karma to let the user know what the hell is wrong with their data:
        self.check_contigs_without_any_gene_calls(self.contig_names)

        # check for the -M parameter.
        self.remove_contigs_based_on_min_max_contig_length()

        # let's see whether the user screwed up to follow the simple instructions
        # mentioned here: http://merenlab.org/2015/05/01/anvio-tutorial/#preparation
        for contig_name in self.contig_names:
            if contig_name not in self.contig_names_in_contigs_db:
                raise ConfigError("At least one contig name in your BAM file does not match contig names stored in the "
                                   "contigs database. For instance, this is one contig name found in your BAM file: '%s', "
                                   "and this is another one found in your contigs database: '%s'. You may be using an "
                                   "contigs database for profiling that has nothing to do with the BAM file you are "
                                   "trying to profile, or you may have failed to fix your contig names in your FASTA file "
                                   "prior to mapping, which is described here: %s"
                                        % (contig_name, self.contig_names_in_contigs_db.pop(), 'http://goo.gl/Q9ChpS'))

        self.run.info('Number of contigs to be conisdered (after -M)', self.num_contigs, display_only=True)
        self.run.info('Number of splits', self.num_splits)
        self.run.info('Number of nucleotides', self.total_length)

        profile_db = dbops.ProfileDatabase(self.profile_db_path, quiet=True)
        profile_db.db.set_meta_value('num_splits', self.num_splits)
        profile_db.db.set_meta_value('num_contigs', self.num_contigs)
        profile_db.db.set_meta_value('total_length', self.total_length)
        profile_db.disconnect()

        self.layer_additional_data['total_reads_mapped'] = self.num_reads_mapped
        self.layer_additional_keys.append('total_reads_mapped')

        self._log_mem("after BAM init")


    def init_mock_profile(self):
        self.progress.new('Init')
        self.progress.update('...')
        self.num_reads_mapped = 0
        self.progress.end()

        self.contig_names = list(self.contigs_basic_info.keys())
        self.contig_lengths = [self.contigs_basic_info[contig_name]['length'] for contig_name in self.contigs_basic_info]
        self.total_length = sum(self.contig_lengths)
        self.num_contigs = len(self.contig_names)

        utils.check_contig_names(self.contig_names)

        self.run.info('input_bam', None)
        self.run.info('output_dir', self.output_directory, display_only=True)

        # check for the -M parameter.
        self.remove_contigs_based_on_min_max_contig_length()

        self.run.info('num_contigs_after_M', self.num_contigs, display_only=True)
        self.run.info('num_contigs', self.num_contigs, quiet=True)
        self.run.info('num_splits', self.num_splits)
        self.run.info('total_length', self.total_length)

        profile_db = dbops.ProfileDatabase(self.profile_db_path, quiet=True)
        profile_db.db.set_meta_value('num_splits', self.num_splits)
        profile_db.db.set_meta_value('num_contigs', self.num_contigs)
        profile_db.db.set_meta_value('total_length', self.total_length)
        profile_db.disconnect()

        self.layer_additional_data['total_reads_mapped'] = self.num_reads_mapped
        self.layer_additional_keys.append('total_reads_mapped')


    def generate_output_destination(self, postfix, directory=False):
        return_path = os.path.join(self.output_directory, postfix)

        if directory == True:
            if os.path.exists(return_path):
                shutil.rmtree(return_path)
            os.makedirs(return_path)

        return return_path


    def populate_gene_info_for_splits(self, contig):
        """Stores info available to the ContigsSuperClass into contigops.Split objects

        Populates Split.per_position_info as a dictionary of arrays, each with length equal to the
        split.
        """

        if self.skip_SNV_profiling:
            return

        info_of_interest = [
            'corresponding_gene_call',
            'codon_order_in_gene',
            'base_pos_in_codon',
            'in_noncoding_gene_call',
            'in_coding_gene_call',
        ]

        if self.profile_SCVs:
            # NOTE The people want SCVs, and that means Split needs to know about gene calls. Rather
            #      than giving each split a dictionary of gene calls, in an ugly but much faster
            #      fashion, we add these 3 pieces of information which provide sufficient gene call
            #      information to calculate SCV. Previously, we parsed the genes_in_contigs dict
            #      which is fine for small databases, but the cost is enormous for very large
            #      (100,000+ contigs) databases. To give perspective, it was about 1s per contig,
            #      which is 30 hours for 100,000 contigs. That code elegantly looked like this:
            #
            #      for split in contig.splits:
            #          gene_ids_in_split = set(gc['gene_callers_id']
            #                                  for key, gc in self.genes_in_splits.items()
            #                                  if key in self.split_name_to_genes_in_splits_entry_ids[split.name])
            #          split.gene_calls = {gene_id: self.genes_in_contigs_dict[gene_id] for gene_id in gene_ids_in_split}
            info_of_interest.extend([
                'forward',
                'gene_start',
                'gene_stop',
            ])

        nt_info = self.get_gene_info_for_each_position(contig.name, info=info_of_interest)

        for split in contig.splits:
            for info in info_of_interest:
                split.per_position_info[info] = nt_info[info][split.start:split.end]


    def process_contig(self, bam_file, contig_name, contig_length):
        timer = terminal.Timer(initial_checkpoint_key='Start')

        contig = contigops.Contig(contig_name)
        contig.length = contig_length
        contig.split_length = self.a_meta['split_length']
        contig.skip_SNV_profiling = self.skip_SNV_profiling
        timer.make_checkpoint('Initialization done')

        # populate contig with empty split objects
        for split_name in self.contig_name_to_splits[contig_name]:
            s = self.splits_basic_info[split_name]
            split_sequence = self.contig_sequences[contig_name]['sequence'][s['start']:s['end']]
            split = contigops.Split(split_name, split_sequence, contig_name, s['order_in_parent'], s['start'], s['end'])
            contig.splits.append(split)

        timer.make_checkpoint('Split objects initialized')

        self.populate_gene_info_for_splits(contig)
        timer.make_checkpoint('Gene info for split added')

        # analyze coverage for each split
        contig.analyze_coverage(bam_file, self.min_percent_identity, compute_identity_histograms=self.compute_identity_histograms)
        timer.make_checkpoint('Coverage done')

        if not self.skip_SNV_profiling:
            for split in contig.splits:
                split.auxiliary = contigops.Auxiliary(split,
                                                      profile_SCVs=self.profile_SCVs,
                                                      skip_INDEL_profiling=self.skip_INDEL_profiling,
                                                      skip_SNV_profiling=self.skip_SNV_profiling,
                                                      min_coverage_for_variability=self.min_coverage_for_variability,
                                                      report_variability_full=self.report_variability_full,
                                                      min_percent_identity=self.min_percent_identity,
                                                      skip_edges=self.skip_edges)

                split.auxiliary.process(bam_file)

                if split.num_SNV_entries == 0:
                    continue

                # Add these redundant data ad-hoc
                split.SNV_profiles['split_name'] = [split.name] * split.num_SNV_entries
                split.SNV_profiles['sample_id'] = [self.sample_id] * split.num_SNV_entries
                split.SNV_profiles['pos_in_contig'] = split.SNV_profiles['pos'] + split.start

                for gene_id in split.SCV_profiles:
                    split.SCV_profiles[gene_id]['sample_id'] = [self.sample_id] * split.num_SCV_entries[gene_id]
                    split.SCV_profiles[gene_id]['corresponding_gene_call'] = [gene_id] * split.num_SCV_entries[gene_id]

            timer.make_checkpoint('Auxiliary analyzed')

        # output_queue.put(contig) is an expensive operation that does not handle large data
        # structures well. So we delete everything we can
        del contig.coverage.c # only split coverage array is needed
        for split in contig.splits:
            del split.per_position_info

        if anvio.DEBUG:
            timer.gen_report('%s Time Report' % contig.name)

        return contig


    def profile_single_thread(self):
        """The main method for anvi-profile when num_threads is 1"""

        if self.num_contigs and not self.contig_sequences:
            self.init_contig_sequences(contig_names_of_interest=set(self.contig_names))

        self._log_mem("after loading contig sequences")

        bam_file = bamops.BAMFileObject(self.input_file_path)
        bam_file.fetch_filter = self.fetch_filter

        received_contigs = 0

        self.progress.new('Profiling w/1 thread', progress_total_items=self.num_contigs)

        mem_tracker = terminal.TrackMemory(at_most_every=5)
        mem_usage, mem_diff = mem_tracker.start()

        self.progress.update('contigs are being processed ...')
        for index in range(self.num_contigs):
            contig_name = self.contig_names[index]
            contig_length = self.contig_lengths[index]

            contig = self.process_contig(bam_file, contig_name, contig_length)

            self.contigs.append(contig)

            received_contigs += 1

            if mem_tracker.measure():
                mem_usage = mem_tracker.get_last()
                mem_diff = mem_tracker.get_last_diff()

            self.progress.increment(received_contigs)
            msg = '%d/%d contigs ⚙  | MEMORY 🧠  %s (%s)' % (received_contigs, self.num_contigs, mem_usage, mem_diff)
            self.progress.update(msg)

            # Track splits for buffer flushing
            if contig is not None:
                self.buffer_splits += len(contig.splits)

            # Here you're about to witness the poor side of Python (or our use of it). Although
            # we couldn't find any refs to these objects, garbage collecter kept them in the
            # memory. So here we are accessing to the atomic data structures in our split
            # objects to try to relieve the memory by encouraging the garbage collector to
            # realize what's up. Afterwards, we explicitly call the garbage collector
            if self.write_buffer_size > 0 and self.buffer_splits >= self.write_buffer_size:
                self.progress.update(f"{received_contigs}/{self.num_contigs} contigs ⚙ | WRITING TO DB 💾 ...")
                self.store_contigs_buffer()
                for c in self.contigs:
                    for split in c.splits:
                        del split.coverage
                        del split.auxiliary
                        del split
                    del c.splits[:]
                    del c.coverage
                    del c
                del self.contigs[:]
                self.buffer_splits = 0
                gc.collect()

        self.progress.update(f"{received_contigs}/{self.num_contigs} contigs ⚙ | WRITING TO DB 💾 ...")
        self.store_contigs_buffer()
        self.store_zero_coverage_for_skipped_splits()
        self.store_identity_histogram_meta()
        self.auxiliary_db.close()

        self._log_mem("after profiling + DB writes")

        self.progress.end(timing_filepath='anvio.debug.timing.txt' if anvio.DEBUG else None)

        overall_mean_coverage = 1
        if self.total_length_of_all_contigs != 0:
            overall_mean_coverage = self.total_coverage_values_for_all_contigs / self.total_length_of_all_contigs

        # FIXME: We know this is ugly. You can keep your opinion to yourself.
        if overall_mean_coverage > 0.0:
            # avoid dividing by zero
            dbops.ProfileDatabase(self.profile_db_path).db._exec("UPDATE abundance_splits SET value = value / " + str(overall_mean_coverage) + " * 1.0;")
            dbops.ProfileDatabase(self.profile_db_path).db._exec("UPDATE abundance_contigs SET value = value / " + str(overall_mean_coverage) + " * 1.0;")

        if not self.skip_SNV_profiling:
            self.layer_additional_data['num_SNVs_reported'] = self.variable_nts_table.num_entries
            self.layer_additional_keys.append('num_SNVs_reported')
            self.run.info("Num SNVs reported", self.layer_additional_data['num_SNVs_reported'], nl_before=1)

        if not self.skip_INDEL_profiling:
            self.layer_additional_data['num_INDELs_reported'] = self.indels_table.num_entries
            self.layer_additional_keys.append('num_INDELs_reported')
            self.run.info("Num INDELs reported", self.layer_additional_data['num_INDELs_reported'])

        if self.profile_SCVs:
            self.layer_additional_data['num_SCVs_reported'] = self.variable_codons_table.num_entries
            self.layer_additional_keys.append('num_SCVs_reported')
            self.run.info("Num SCVs reported", self.layer_additional_data['num_SCVs_reported'])

        self.report_identity_histograms()

        if self.total_reads_kept != self.num_reads_mapped:
            # Num reads in profile do not equal num reads in bam
            diff = self.num_reads_mapped - self.total_reads_kept
            perc = (1 - self.total_reads_kept / self.num_reads_mapped) * 100

            if self._user_specified_contigs_of_interest:
                self.run.warning(f"There were {pp(diff)} reads present in the BAM file that did not end up being used "
                                 f"by the profiler, which corresponds to about {perc}% of all reads. This is "
                                 f"most likely due to the parameter `--contigs-of-interest`. Regardless, anvi'o "
                                 f"thought you should know about this.")
            elif self.fetch_filter:
                self.run.warning(f"There were {pp(diff)} reads present in the BAM file that did not end up being used "
                                 f"by the profiler, which corresponds to about {perc}% of all reads. This is "
                                 f"most likely due to your `--fetch-filter`, which, depending on the filter, can "
                                 f"make use of a very tiny fraction of all reads. If you think this is much more or "
                                 f"much less than what you would have expected, you may want to investigate it.")
            else:
                self.run.warning(f"There were {pp(diff)} reads present in the BAM file that did not end up being used "
                                 f"by the profiler, which corresponds to about {perc}% of all reads. Since you "
                                 f"don't seem to have used parameters such as `--contigs-of-interest` or `--fetch-filter` "
                                 f"anvi'o is Jon Snow here. There are other reasons why some of your reads may end up "
                                 f"not being considered by the profiler. For instance, if pysam encounteres reads that "
                                 f"it can't deal with (i.e., mapped reads in the BAM file with no defined sequences, or "
                                 f"read with defined sequences without mapping). Another reason can be that you have used "
                                 f"a new paramter in the profiler that removes contigs or reads from consideration. "
                                 f"Regardless, if you think this is worth your attention, now you know.")

        self.layer_additional_data['total_reads_kept'] = self.total_reads_kept
        self.layer_additional_keys.append('total_reads_kept')

        if not self.nothing_to_profile:
            self.check_contigs(num_contigs=received_contigs)
        elif not self.num_splits:
            # nothing was profiled AND nothing was backfilled with zero coverage, which means the
            # min/max contig length criteria have removed every single contig from consideration:
            raise ConfigError("Anvi'o applied your min/max length criteria for contigs to filter out the bad ones "
                              "and has bad news: not a single contig in your contigs database was greater than %s "
                              "and smaller than %s nts :( So this profiling attempt did not really go anywhere. "
                              "Please remove your half-baked output directory if it is still there: '%s'."
                                    % (pp(self.min_contig_length), pp(self.max_contig_length), self.output_directory))


    def profile_multi_thread(self):
        """The main method for anvi-profile when num_threads is >1"""

        # Step 1: Load contig data in a subprocess and pack into shared memory
        self._shm_names = []
        shm_info = self._setup_shared_memory_via_subprocess()
        self._shm_names = [shm_info['seq_shm_name'], shm_info['nt_shm_name'], shm_info['meta_shm_name']]

        try:
            self._log_mem("after shared memory setup")

            # Step 2: Build lightweight WorkerContext
            ctx = self._build_worker_context(shm_info)

            # Step 3: Save parent objects that workers don't need, then clear them
            # to reduce copy-on-write surface area
            self.bam.close()
            self.bam = None

            # Drop lazy-loaded caches entirely before forking. If any are needed later,
            # they can be lazily reloaded from the DB.
            self._lazy_loaded_data.clear()

            saved_contigs_skipped = getattr(self, '_contigs_skipped_by_prefilter', set())
            saved_split_names_of_interest = getattr(self, 'split_names_of_interest', set())
            saved_contig_names_of_interest = getattr(self, 'contig_names_of_interest', set())

            self.split_names = set()
            self._contigs_skipped_by_prefilter = set()
            self.split_names_of_interest = set()
            self.contig_names_of_interest = set()

            # Step 4: Collect garbage and try to release freed memory back to OS
            gc.collect()

            try:
                import ctypes
                ctypes.CDLL("libc.so.6").malloc_trim(0)
            except Exception:
                pass

            self._log_mem("before forking workers")

            # Step 5: Fork workers. We use stdlib multiprocessing.Queue (pipe-based, pickle)
            # instead of multiprocess manager.Queue (socket-based, dill) to avoid the
            # single-threaded Manager process bottleneck that caps throughput.
            available_index_queue = stdlib_multiprocessing.Queue()
            output_queue = stdlib_multiprocessing.Queue(self.queue_size)

            for i in range(0, self.num_contigs):
                available_index_queue.put(i)

            processes = []
            for i in range(0, self.num_threads):
                processes.append(multiprocessing.Process(target=profile_contig_worker, args=(ctx, available_index_queue, output_queue)))

            for proc in processes:
                proc.start()

            received_contigs = 0

            self.progress.new('Profiling w/%d threads' % self.num_threads, progress_total_items=self.num_contigs)
            self.progress.update('initializing threads ...')

            mem_tracker = terminal.TrackMemory(at_most_every=5)
            mem_usage, mem_diff = mem_tracker.start()

            # Step 6: Processing loop
            self.progress.update('contigs are being processed ...')
            while received_contigs < self.num_contigs:
                try:
                    contig = output_queue.get()

                    if isinstance(contig, Exception):
                        raise contig

                    self.contigs.append(contig)

                    received_contigs += 1

                    if mem_tracker.measure():
                        mem_usage = mem_tracker.get_last()
                        mem_diff = mem_tracker.get_last_diff()

                    self.progress.increment(received_contigs)
                    self.progress.update(f"{received_contigs}/{self.num_contigs} contigs ⚙ | MEMORY 🧠  {mem_usage} ({mem_diff}) ...")

                    if contig is not None:
                        for split in contig.splits:
                            self.split_names.add(split.name)
                        self.buffer_splits += len(contig.splits)

                    if self.write_buffer_size > 0 and self.buffer_splits >= self.write_buffer_size:
                        self.progress.update(f"{received_contigs}/{self.num_contigs} contigs ⚙ | WRITING TO DB 💾 ...")
                        self.store_contigs_buffer()
                        for c in self.contigs:
                            for split in c.splits:
                                del split.coverage
                                del split.auxiliary
                                del split
                            del c.splits[:]
                            del c.coverage
                            del c
                        del self.contigs[:]
                        self.buffer_splits = 0
                        gc.collect()

                except KeyboardInterrupt:
                    self.run.info_single("Anvi'o profiler received SIGINT, terminating all processes...", nl_before=2)
                    break

                except Exception as worker_error:
                    self.progress.end()
                    for _ in processes:
                        available_index_queue.put(None)
                    for proc in processes:
                        proc.join(timeout=5)
                        if proc.is_alive():
                            proc.terminate()
                    raise worker_error

            # Send sentinel to each worker for graceful shutdown
            for _ in processes:
                available_index_queue.put(None)
            for proc in processes:
                proc.join(timeout=10)
                if proc.is_alive():
                    proc.terminate()

            # Step 7: Restore saved objects for post-processing
            self._contigs_skipped_by_prefilter = saved_contigs_skipped
            self.split_names_of_interest = saved_split_names_of_interest
            self.contig_names_of_interest = saved_contig_names_of_interest

            self.progress.update(f"{received_contigs}/{self.num_contigs} contigs ⚙ | WRITING TO DB 💾 ...")
            self.store_contigs_buffer()
            self.store_zero_coverage_for_skipped_splits()
            self.store_identity_histogram_meta()
            self.auxiliary_db.close()

            self._log_mem("after profiling + DB writes")

            self.progress.end(timing_filepath='anvio.debug.timing.txt' if anvio.DEBUG else None)

            overall_mean_coverage = 1
            if self.total_length_of_all_contigs != 0:
                overall_mean_coverage = self.total_coverage_values_for_all_contigs / self.total_length_of_all_contigs

            # FIXME: We know this is ugly. You can keep your opinion to yourself.
            if overall_mean_coverage > 0.0:
                dbops.ProfileDatabase(self.profile_db_path).db._exec("UPDATE abundance_splits SET value = value / " + str(overall_mean_coverage) + " * 1.0;")
                dbops.ProfileDatabase(self.profile_db_path).db._exec("UPDATE abundance_contigs SET value = value / " + str(overall_mean_coverage) + " * 1.0;")

            if not self.skip_SNV_profiling:
                self.layer_additional_data['num_SNVs_reported'] = self.variable_nts_table.num_entries
                self.layer_additional_keys.append('num_SNVs_reported')
                self.run.info("Num SNVs reported", self.layer_additional_data['num_SNVs_reported'], nl_before=1)

            if not self.skip_INDEL_profiling:
                self.layer_additional_data['num_INDELs_reported'] = self.indels_table.num_entries
                self.layer_additional_keys.append('num_INDELs_reported')
                self.run.info("Num INDELs reported", self.layer_additional_data['num_INDELs_reported'])

            if self.profile_SCVs:
                self.layer_additional_data['num_SCVs_reported'] = self.variable_codons_table.num_entries
                self.layer_additional_keys.append('num_SCVs_reported')
                self.run.info("Num SCVs reported", self.layer_additional_data['num_SCVs_reported'])

            self.report_identity_histograms()

            if self.total_reads_kept != self.num_reads_mapped:
                diff = self.num_reads_mapped - self.total_reads_kept
                perc = (1 - self.total_reads_kept / self.num_reads_mapped) * 100
                self.run.warning("There were %d reads present in the BAM file that did not end up being used "
                                 "by anvi'o. That corresponds to about %.2f percent of all reads in the bam file. "
                                 "This could be either because you supplied --contigs-of-interest, "
                                 "or because pysam encountered reads it could not deal with, e.g. they mapped "
                                 "but had no defined sequence, or they had a sequence but did not map. "
                                 "Regardless, anvi'o thought you should be aware of this." % (diff, perc))

            self.layer_additional_data['total_reads_kept'] = self.total_reads_kept
            self.layer_additional_keys.append('total_reads_kept')

            self.check_contigs(num_contigs=received_contigs)

        finally:
            # Always clean up shared memory segments
            for shm_name in self._shm_names:
                _cleanup_shared_memory(shm_name, run=self.run)


    def store_contigs_buffer(self):
        for contig in self.contigs:
            self.total_length_of_all_contigs += contig.length
            self.total_coverage_values_for_all_contigs += contig.coverage.mean * contig.length

            # we will divide every abundance after profiling is done.
            contig.abundance = contig.coverage.mean
            for split in contig.splits:
                split.abundance = split.coverage.mean

            self.total_reads_kept += contig.coverage.num_reads

            if self.compute_identity_histograms:
                self.num_reads_below_min_identity += sum(int(split.coverage.num_below_min_identity[0]) for split in contig.splits)

        self.generate_variable_nts_table()
        self.generate_variable_codons_table()
        self.generate_indels_table()
        self.store_split_coverages()

        # Identify zero-coverage contigs and splits. A contig can have zero coverage despite being
        # profiled if none of its reads survived (e.g., all were removed by read filters, or the BAM
        # index counted alignments without a CIGAR or sequence). Such contigs, and all of their splits,
        # are recorded in the zero_coverage tables just like the contigs skipped by the BAM index
        # prefilter. Splits within covered contigs may also have zero coverage if the reads did not
        # cover every split. Instead of writing zero rows to all view tables, we record all of these
        # in zero_coverage tables and skip them during atomic data generation.
        zero_cov_contig_names = set()
        zero_cov_split_names = set()
        for contig in self.contigs:
            if contig.coverage.mean == 0:
                zero_cov_contig_names.add(contig.name)
                zero_cov_split_names.update(split.name for split in contig.splits)
                continue

            for split in contig.splits:
                if split.coverage.mean == 0:
                    zero_cov_split_names.add(split.name)

        if zero_cov_contig_names or zero_cov_split_names:
            profile_db = dbops.ProfileDatabase(self.profile_db_path, quiet=True)
            if zero_cov_contig_names:
                profile_db.db._exec_many(
                    'INSERT INTO %s VALUES (?,?)' % t.zero_coverage_contigs_table_name,
                    [(name, self.sample_id) for name in zero_cov_contig_names])
            if zero_cov_split_names:
                profile_db.db._exec_many(
                    'INSERT INTO %s VALUES (?,?)' % t.zero_coverage_splits_table_name,
                    [(name, self.sample_id) for name in zero_cov_split_names])
            profile_db.disconnect()

        # the crux of the profiling
        for atomic_data_field in self.essential_data_fields_for_anvio_profiles:
            view_data_splits, view_data_contigs = contigops.get_atomic_data(self.sample_id, self.contigs, atomic_data_field,
                                                                            zero_cov_splits=zero_cov_split_names,
                                                                            zero_cov_contigs=zero_cov_contig_names)

            table_name = '_'.join([atomic_data_field, 'splits'])
            TablesForViews(self.profile_db_path,
                           progress=self.progress) \
                                .create_new_view(view_data=view_data_splits,
                                                 table_name=table_name,
                                                 view_name=atomic_data_field,
                                                 append_mode=True)

            table_name = '_'.join([atomic_data_field, 'contigs'])
            TablesForViews(self.profile_db_path,
                           progress=self.progress) \
                                .create_new_view(view_data=view_data_contigs,
                                                 table_name=table_name,
                                                 view_name=None,
                                                 append_mode=True)

        # the number of reads per split and contig are stored like atomic data. zero values
        # are not stored: zero-coverage contigs and splits are already skipped (and every contig with coverage
        # has at least one read), but a split with coverage may still have no reads assigned to it (if all reads
        # covering it have most of their aligned bases in neighboring splits). those splits go into the
        # zero_read_splits table instead
        num_reads_splits, num_reads_contigs = contigops.get_atomic_data(self.sample_id, self.contigs, 'num_reads',
                                                                        zero_cov_splits=zero_cov_split_names,
                                                                        zero_cov_contigs=zero_cov_contig_names)
        TablesForViews(self.profile_db_path,
                       progress=self.progress) \
                            .create_new_view(view_data=[d for d in num_reads_splits if d[2] > 0],
                                             table_name=t.num_reads_splits_table_name,
                                             view_name=None,
                                             append_mode=True)

        TablesForViews(self.profile_db_path,
                       progress=self.progress) \
                            .create_new_view(view_data=num_reads_contigs,
                                             table_name=t.num_reads_contigs_table_name,
                                             view_name=None,
                                             append_mode=True)

        zero_read_split_rows = [(item, layer) for item, layer, value in num_reads_splits if value == 0]
        if zero_read_split_rows:
            profile_db = dbops.ProfileDatabase(self.profile_db_path, quiet=True)
            profile_db.db._exec_many('INSERT INTO %s VALUES (?,?)' % t.zero_read_splits_table_name, zero_read_split_rows)
            profile_db.disconnect()


    def check_contigs(self, num_contigs=None):
        if not num_contigs:
            num_contigs = len(self.contigs)

        if not num_contigs:
            raise ConfigError("0 contigs to work with. Bye.")


    def cluster_contigs(self):
        default_clustering_config = constants.blank_default if self.blank else constants.single_default

        dbops.do_hierarchical_clustering_of_items(self.profile_db_path, self.clustering_configs, self.split_names, self.database_paths,
                                                  input_directory=self.output_directory, default_clustering_config=default_clustering_config,
                                                  distance=self.distance, linkage=self.linkage, run=self.run, progress=self.progress)


    def check_args(self):
        if self.blank:
            self.run.warning("You are about to generate a blank profile. This is what we do when we have nothing "
                             "but a contigs database to play with. Because anvi'o is lazy, it will not check the "
                             "rest of the parameters you may have declred. Most of them will not matter.")

            if not self.output_directory:
                raise ConfigError("If you want to generate a blank profile, you need to declare an output directory path.")
            if not self.sample_id:
                raise ConfigError("Mock profiles require a sample name to be declared. Because :/")
            return

        if (not self.input_file_path) and (not self.serialized_profile_path):
            raise ConfigError("You didn't declare any input files :/ If you intend to create a blank profile without any,\
                                input file, you should be a bit more explicit about your intention (you know, in the help\
                                there is a flag for it and all). Otherwise you should either provide an input BAM file, or\
                                a serialized anvi'o profile. See '--help' maybe?")
        if self.input_file_path and self.serialized_profile_path:
            raise ConfigError("You can't declare both an input file and a serialized profile.")
        if self.serialized_profile_path and (not self.output_directory):
            raise ConfigError("When loading serialized profiles, you need to declare an output directory.")
        if self.input_file_path and not os.path.exists(self.input_file_path):
            raise ConfigError("No such file: '%s'" % self.input_file_path)
        if self.serialized_profile_path and not os.path.exists(self.serialized_profile_path):
            raise ConfigError("No such file: '%s'" % self.serialized_profile_path)
        if not self.min_coverage_for_variability >= 0:
            raise ConfigError("Minimum coverage for variability must be 0 or larger.")
        if not self.min_contig_length >= 0:
            raise ConfigError("Minimum contig length must be 0 or larger.")
        if not self.max_contig_length >= 100:
            raise ConfigError("Maximum contig length can't be less than 100 base pairs.")
        if self.min_contig_length >= self.max_contig_length:
            raise ConfigError("Maximum contig length (%s) must be larger than the minimum "
                              "contig length (%s). Seriously though." % (pp(self.max_contig_length), pp(self.min_contig_length)))

        if self.num_threads < 1:
            raise ConfigError("Nice try. Obviously, number of threds can not be less than 1.")

        if not self.queue_size:
            self.queue_size = self.num_threads * 2

        if not self.write_buffer_size:
            self.run.warning("You set the write buffer size to 0. Which means, the profiling data will be kept in memory until "
                             "the very end of the processing.")

        if self.write_buffer_size < 0:
            raise ConfigError('No. Write buffer size can not have a negative value.')


class WorkerContext:
    """Lightweight stand-in for BAMProfiler in multi-threaded workers.

    Carries only the attributes needed by process_contig() and its callees,
    avoiding the need to pickle/fork the full BAMProfiler object.
    Must be defined AFTER BAMProfiler since it references its methods.

    The bound methods below form a closed set: process_contig calls
    populate_gene_info_for_splits, which calls get_gene_info_for_each_position
    and get_gene_start_stops_in_contig. These methods access the following
    attributes on `self` (i.e. the WorkerContext instance):

        contig_sequences, contig_name_to_splits, splits_basic_info,
        contig_name_to_genes, genes_in_contigs_dict, nt_positions_info,
        a_meta, sample_id, skip_SNV_profiling, skip_INDEL_profiling,
        profile_SCVs, min_coverage_for_variability, report_variability_full,
        min_percent_identity, compute_identity_histograms, skip_edges, input_file_path, fetch_filter,
        contig_names, contig_lengths

    If process_contig or its callees are modified to access new attributes,
    those must be added to _build_worker_context() as well.
    """

    # Bind the methods workers need directly from BAMProfiler / ContigsSuperclass.
    # In Python 3, unbound methods are plain functions, so this works as long as
    # these methods only access attributes listed above on `self`.
    process_contig = BAMProfiler.process_contig
    populate_gene_info_for_splits = BAMProfiler.populate_gene_info_for_splits
    get_gene_info_for_each_position = dbops.ContigsSuperclass.get_gene_info_for_each_position
    get_gene_start_stops_in_contig = dbops.ContigsSuperclass.get_gene_start_stops_in_contig

    def init_contig_sequences(self, **kwargs):
        raise ConfigError("WorkerContext.init_contig_sequences() should never be called. "
                          "Workers use shared memory for contig sequences.")
