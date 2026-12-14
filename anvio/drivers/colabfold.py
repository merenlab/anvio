"""Interface to ColabFold (AlphaFold2 protein structure prediction).

ColabFold exposes two command-line programs:

    - colabfold_search : CPU-heavy multiple sequence alignment (MSA) generation against a
                         local database. Produces `.a3m` files.
    - colabfold_batch  : the predictor. In online mode it generates the MSA using the public
                         MMseqs2 server AND predicts the structure in one call. Given a
                         directory of `.a3m` files it skips the MSA and only predicts.

So the MSA step runs either online (public server) or locally (colabfold_search against a
downloaded database). This driver handles both. ColabFold is not assumed to be on the $PATH:
if the user provides a conda environment name, every command is prefixed with
`conda run -n <NAME>`; otherwise the colabfold programs are expected to be directly callable
(e.g. on the $PATH).

This driver is a thin wrapper around the two programs. Locating and parsing the per-gene output
files (best model PDB and confidence scores) happens in anvio.structureops, which orchestrates
a single batched run over all genes of interest.
"""

import os
import re
import glob
import shlex
import signal
import subprocess

import anvio
import anvio.utils as utils
import anvio.terminal as terminal
import anvio.filesnpaths as filesnpaths

from anvio.errors import ConfigError


__copyright__ = "Copyleft 2015-2024, The Anvi'o Project (http://anvio.org/)"
__credits__ = []
__license__ = "GPL 3.0"
__version__ = anvio.__version__
__authors__ = ['Florian_Trigodet']


run = terminal.Run()
progress = terminal.Progress()


class ColabFold:
    def __init__(self, args, run=run, progress=progress, skip_sanity_check=False):
        self.run = run
        self.progress = progress
        self.args = args

        A = lambda x, t: t(args.__dict__[x]) if x in args.__dict__ and args.__dict__[x] is not None else None
        null = lambda x: x

        self.conda_env = A('colabfold_conda_env', str)
        self.use_msa_server = A('colabfold_msa_server', bool)
        self.local_db = A('colabfold_db', null)
        self.num_models = A('num_models', int)
        self.num_recycle = A('num_recycle', int)
        self.amber = A('amber', bool)
        self.additional_params = A('colabfold_additional_parameters', str)

        # checkpoint flags that split the run into its MSA (colabfold_search) and prediction
        # (colabfold_batch) halves. Only one may be set (see sanity_check).
        self.only_msa = A('only_msa', bool)
        self.only_predict = A('only_predict', bool)

        # anvi'o's --num-threads is authoritative: it is always forwarded to the colabfold programs,
        # overriding their own defaults (e.g. colabfold_search defaults to 64 threads). So if the user
        # leaves anvi'o's default of 1, colabfold_search is run with a single thread too.
        self.num_threads = A('num_threads', int)

        self.citation = ("ColabFold: Mirdita et al. 2022 (doi:10.1038/s41592-022-01488-1); "
                         "AlphaFold2: Jumper et al. 2021 (doi:10.1038/s41586-021-03819-2)")
        self.web = "https://github.com/sokrypton/ColabFold"

        # every colabfold command is run inside the user's conda environment. when no environment
        # name is given, the programs are expected to be directly available (e.g. on the $PATH).
        self.command_prefix = ['conda', 'run', '--no-capture-output', '-n', self.conda_env] if self.conda_env else []

        # the MSA is generated either locally (colabfold_search against self.local_db) or online
        # (colabfold_batch queries the public MMseqs2 server)
        self.msa_source = 'local' if self.local_db else 'server'

        # --only-predict resumes from a directory of .a3m files an earlier --only-msa run produced, so
        # its prediction is always fed a local MSA directory regardless of whether an MSA source was
        # given on the command line
        if self.only_predict:
            self.msa_source = 'local'

        self.search_program = 'colabfold_search'
        self.batch_program = 'colabfold_batch'

        # set by process() to the exit code of colabfold_batch (None when it did not run, as with
        # --only-msa). A negative value means it was terminated by a signal.
        self.batch_exit_code = None
        # where the output of the last colabfold_batch run starts in the log, which may hold earlier runs
        self.batch_log_offset = 0

        if not skip_sanity_check:
            self.sanity_check()


    def sanity_check(self):
        if self.num_models is not None and not (1 <= self.num_models <= 5):
            raise ConfigError("ColabFold can predict between 1 and 5 models per protein, but you asked for %d with "
                              "--num-models. Please pick a value in that range." % self.num_models)

        if self.only_msa and self.only_predict:
            raise ConfigError("You asked for both --only-msa and --only-predict, but these are the two halves of a "
                              "single split ColabFold run and are mutually exclusive. Run --only-msa first (it "
                              "generates the MSAs on, say, a CPU node), then --only-predict (it predicts structures "
                              "from those MSAs on a GPU node).")

        # --only-predict resumes from a local MSA checkpoint on disk: it needs only the predictor (and a
        # GPU), not an MSA source, since the MSAs already exist.
        if self.only_predict:
            self.check_program(self.batch_program)
            self.check_gpu()
            return

        # from here on, the MSA step will run (either as part of a full run, or standalone with
        # --only-msa), so an MSA source is required
        if self.local_db and self.use_msa_server:
            raise ConfigError("You asked ColabFold to use both a local database (--colabfold-db) and the "
                              "public MSA server (--colabfold-msa-server) for the MSA step. Please pick only one.")

        if not self.local_db and not self.use_msa_server:
            raise ConfigError("ColabFold needs to know how to generate the multiple sequence alignment (MSA). "
                              "Please use either --colabfold-msa-server to query the public MMseqs2 server (fine "
                              "for a handful of sequences), or --colabfold-db to point to a local ColabFold "
                              "database directory (recommended for many sequences).")

        if self.only_msa and self.msa_source != 'local':
            raise ConfigError("--only-msa splits the ColabFold run at the MSA step, which anvi'o only runs locally "
                              "(with colabfold_search against --colabfold-db). It cannot be combined with "
                              "--colabfold-msa-server, because the public server generates the MSA and predicts the "
                              "structure in a single step that cannot be split. Please provide a local ColabFold "
                              "database with --colabfold-db instead.")

        if self.local_db:
            if not filesnpaths.is_file_exists(self.local_db, dont_raise=True) or not os.path.isdir(self.local_db):
                raise ConfigError("The ColabFold database path you provided with --colabfold-db does not seem to be a "
                                  "directory that exists: '%s'. This should be the directory you set up with ColabFold's "
                                  "`setup_databases.sh` script." % self.local_db)
            self.check_program(self.search_program)

        # --only-msa stops after the MSA step, so it needs neither the predictor nor a GPU
        if not self.only_msa:
            self.check_program(self.batch_program)
            self.check_gpu()


    def check_program(self, program):
        """Confirm a colabfold program is callable (inside the conda env, if one was given)"""

        log_file_path = filesnpaths.get_temp_file_path()

        try:
            ret_val = utils.run_command(self.command_prefix + [program, '--help'], log_file_path)
        except ConfigError:
            ret_val = -1

        if ret_val != 0:
            env_msg = (" inside the conda environment '%s'" % self.conda_env) if self.conda_env else \
                      (". Since you did not provide a --colabfold-conda-env, anvi'o looked for it on your $PATH")
            raise ConfigError("Anvi'o could not run ColabFold's '%s' program%s. If ColabFold is installed in a conda "
                              "environment, provide its name with --colabfold-conda-env so anvi'o can run it via "
                              "`conda run -n <NAME>`. The command anvi'o tried to run is in this log file, in case it "
                              "helps: %s" % (program, env_msg, log_file_path))

        os.remove(log_file_path) if filesnpaths.is_file_exists(log_file_path, dont_raise=True) else None


    def check_gpu(self):
        """Best-effort, pre-run check of whether ColabFold will see a GPU, so the user is not surprised
        by a slow CPU-only run.

        We ask the JAX runtime (the same one colabfold_batch uses) which devices it can see. This is a
        best-effort check: if we can't run it (e.g. JAX is not importable from the python we reach), we
        say so and rely on the post-run log check (see report_gpu_usage_from_log) instead. It never
        raises.
        """

        # a one-liner that asks JAX what devices it sees and prints a token we can parse
        probe = ("import jax; "
                 "devices = jax.devices(); "
                 "gpus = [d for d in devices if d.platform != 'cpu']; "
                 "print('ANVIO_GPU_CHECK|%d|%s' % (len(gpus), ','.join(sorted({d.platform for d in devices}))))")

        try:
            output = utils.run_command_and_get_output(self.command_prefix + ['python', '-c', probe], raise_on_error=False)
        except Exception:
            output = ''

        token = None
        for line in (output or '').splitlines():
            if line.startswith('ANVIO_GPU_CHECK|'):
                token = line.strip()
                break

        if token is None:
            self.run.warning("Anvi'o could not check ahead of time whether ColabFold will use a GPU (it was not able "
                             "to query the JAX runtime that ColabFold uses). No worries: the structure prediction will "
                             "still run, and anvi'o will tell you at the end whether a GPU or the CPU was actually "
                             "used.", header="GPU CHECK: COULD NOT DETERMINE", lc="yellow")
            return

        _, num_gpus, platforms = token.split('|')

        if int(num_gpus) > 0:
            self.run.info_single("ColabFold's runtime sees %s GPU device(s) (%s), so the structure prediction should "
                                 "run on the GPU. Nice." % (num_gpus, platforms), mc='green', nl_before=1, nl_after=1)
        else:
            self.run.warning("ColabFold's runtime does not see a GPU, so the structure prediction will run on the CPU. "
                             "This works, but it is *much* slower -- a single protein can take many minutes. If you do "
                             "have a GPU, make sure ColabFold (and its JAX installation) can see it before running. "
                             "Press CTRL+C now if you would like to stop.", header="GPU CHECK: NO GPU DETECTED")


    def report_gpu_usage_from_log(self, log_file_path):
        """After a run, report from ColabFold's own log whether it used a GPU or fell back to the CPU.

        ColabFold logs `no GPU detected, will be using CPU` when it falls back to the CPU; the absence
        of that message means it used the GPU. This is best-effort and never raises.
        """

        if not filesnpaths.is_file_exists(log_file_path, dont_raise=True):
            return

        try:
            with open(log_file_path) as log_file:
                log_content = log_file.read().lower()
        except Exception:
            return

        if 'no gpu detected' in log_content:
            self.run.warning("Heads up: ColabFold reported that no GPU was detected, so this run used the CPU. That is "
                             "why it may have been slow. If you expected a GPU to be used, check that ColabFold and its "
                             "JAX installation can see your GPU.", header="COLABFOLD USED THE CPU")
        else:
            self.run.info_single("ColabFold did not report falling back to the CPU, so the GPU was used for this run.",
                                 mc='green', nl_before=1, nl_after=1)


    def run_search(self, fasta_path, msa_dir, log_file_path):
        """Generate MSAs locally with colabfold_search. Produces .a3m files in msa_dir.

        Kept as a distinct step so --only-msa can stop after it.
        """

        cmd_line = self.command_prefix + [self.search_program, fasta_path, self.local_db, msa_dir]

        if self.num_threads is not None:
            cmd_line += ['--threads', str(self.num_threads)]

        self.run.info('ColabFold MSA source', 'local database (%s)' % self.local_db)
        self.run.info('ColabFold search cmd', ' '.join([str(x) for x in cmd_line]), quiet=(not anvio.DEBUG))

        self.progress.new('ColabFold')
        self.progress.update('Generating MSAs locally with %s (this is CPU-heavy) ...' % self.search_program)
        # append so we don't clobber a log the prediction step will also write to (see process())
        ret_val = utils.run_command(cmd_line, log_file_path, remove_log_file_if_exists=False)
        self.progress.end()

        if ret_val != 0 or not len(glob.glob(os.path.join(msa_dir, '*.a3m'))):
            raise ConfigError("Something went wrong while ColabFold was generating MSAs with '%s'. Please take a look at "
                              "the log file to find out what happened: %s" % (self.search_program, log_file_path))

        return msa_dir


    def run_batch(self, input_path, out_dir, log_file_path):
        """Run colabfold_batch to predict structures.

        When self.msa_source is 'server', input_path is the query FASTA and the MSA is generated on the
        fly via the public server. When it is 'local', input_path is the directory of .a3m files
        produced by run_search.
        """

        # colabfold_batch has no threads flag: the prediction is GPU-bound and manages its own device
        # parallelism. The only case where a CPU thread count matters is a CPU-only run, which respects
        # OMP_NUM_THREADS, so we set it via `env` (it has no effect when a GPU is used).
        thread_env = ['env', 'OMP_NUM_THREADS=%d' % self.num_threads] if self.num_threads is not None else []

        cmd_line = self.command_prefix + thread_env + [self.batch_program, input_path, out_dir]

        if self.msa_source == 'server':
            cmd_line += ['--msa-mode', 'mmseqs2_uniref_env']

        if self.num_models is not None:
            cmd_line += ['--num-models', str(self.num_models)]

        if self.num_recycle is not None:
            cmd_line += ['--num-recycle', str(self.num_recycle)]

        if self.amber:
            cmd_line += ['--amber', '--num-relax', '1']

        if self.additional_params:
            # shlex.split (not str.split) so quoted values with spaces, e.g. paths, survive intact
            cmd_line += shlex.split(self.additional_params)

        self.run.info('ColabFold predict cmd', ' '.join([str(x) for x in cmd_line]), quiet=(not anvio.DEBUG))

        self.progress.new('ColabFold')
        self.progress.update('Predicting structures with %s (this is GPU-heavy) ...' % self.batch_program)
        # the log is appended to, so the MSA step's log is kept (both steps share one log; see process()).
        # utils.run_command is not used, since it raises when the process is stopped by a signal, and
        # which signal stopped it is what tells an out-of-memory kill from other stops
        cmd_line = [str(x) for x in cmd_line]
        filesnpaths.is_output_file_writable(log_file_path)
        self.batch_log_offset = os.path.getsize(log_file_path) if os.path.exists(log_file_path) else 0
        try:
            with open(log_file_path, 'a') as log_file:
                log_file.write('# DATE: %s\n# CMD LINE: %s\n' % (utils.get_date(), ' '.join(cmd_line)))
                log_file.flush()
                ret_val = subprocess.call(cmd_line, shell=False, stdout=log_file, stderr=subprocess.STDOUT)
        except OSError as e:
            self.progress.end()
            raise ConfigError("Anvi'o could not run ColabFold's '%s': %s. The command was: '%s'" %
                              (self.batch_program, e, ' '.join(cmd_line)))
        self.progress.end()

        # a failure here is not raised: the predictions ColabFold finished before failing are still on
        # disk, so the caller stores them and reports what is missing (see diagnose_batch_run). A process
        # stopped by a signal has the negative of that signal's number as its exit code
        return ret_val


    def describe_batch_exit(self):
        """Return how colabfold_batch ended, in words, e.g. 'exit code 1' or 'signal 9, SIGKILL'"""

        if self.batch_exit_code is not None and self.batch_exit_code < 0:
            try:
                name = signal.Signals(-self.batch_exit_code).name
            except ValueError:
                name = 'unknown'
            return 'signal %d, %s' % (-self.batch_exit_code, name)

        return 'exit code %s' % self.batch_exit_code


    def process(self, fasta_path, out_dir):
        """Run ColabFold end-to-end over a (multi-sequence) FASTA, writing the results into out_dir.

        Locally generated MSAs are checked against the query FASTA (see check_msas) before anything is
        predicted from them; a bad MSA step raises. A failed prediction step does not raise: its exit
        code is kept in self.batch_exit_code, and the caller stores whatever was predicted and reports
        the rest (see diagnose_batch_run). Per-gene output parsing is done by the caller
        (anvio.structureops) via get_output_paths.
        """

        self.batch_exit_code = None

        filesnpaths.gen_output_directory(out_dir, delete_if_exists=False, dont_warn=True)
        log_file_path = os.path.join(out_dir, '00_log.txt')
        msa_dir = os.path.join(out_dir, 'msas')

        # the MSA and prediction steps both append to this single log (each writing its own command
        # header + output), so we start it fresh here in case a previous run left one behind (e.g.
        # when reusing a --dump-dir). --only-predict is the exception: it resumes an --only-msa run, so
        # we keep that run's MSA log and append the prediction log to it for a complete record.
        if not self.only_predict and filesnpaths.is_file_exists(log_file_path, dont_raise=True):
            os.remove(log_file_path)

        self.run.info('Log file path', log_file_path)

        if self.only_msa:
            # generate the MSAs locally and stop; --only-predict will resume from this directory
            self.run_search(fasta_path, msa_dir, log_file_path)
            self.check_msas(msa_dir, fasta_path)
            return out_dir

        if self.only_predict:
            # the MSAs were produced by an earlier --only-msa run, and the caller has already checked
            # them against the query FASTA; skip straight to prediction
            self.batch_exit_code = self.run_batch(msa_dir, out_dir, log_file_path)
        elif self.msa_source == 'local':
            self.run_search(fasta_path, msa_dir, log_file_path)
            self.check_msas(msa_dir, fasta_path)
            self.batch_exit_code = self.run_batch(msa_dir, out_dir, log_file_path)
        else:
            self.batch_exit_code = self.run_batch(fasta_path, out_dir, log_file_path)

        # report from ColabFold's own log whether it used the GPU or fell back to the CPU
        self.report_gpu_usage_from_log(log_file_path)

        return out_dir


    @staticmethod
    def get_jobname(protein_id):
        """Return the ColabFold jobname (FASTA header, and so the prefix of every output file) of a protein.

        The jobname must not be a bare integer: after unpacking its MSAs as `0.a3m`, `1.a3m`, ... (one
        per query, in FASTA order), colabfold_search renames each one to `<jobname>.a3m` while the later
        ones are still waiting to be read. An integer jobname can therefore overwrite another query's
        MSA, which silently loses MSAs and attaches the survivors to the wrong proteins.
        """

        return 'protein_%d' % protein_id


    @staticmethod
    def read_query_fasta(fasta_path):
        """Return {jobname: sequence} for the query FASTA anvi'o writes for ColabFold (one-line sequences)"""

        queries = {}
        jobname = None
        with open(fasta_path) as fasta:
            for line in fasta:
                line = line.strip()
                if not line:
                    continue
                if line.startswith('>'):
                    jobname = line[1:].split()[0]
                    queries[jobname] = ''
                else:
                    queries[jobname] += line

        return queries


    @staticmethod
    def get_a3m_query_sequence(a3m_path):
        """Return the query sequence of a ColabFold .a3m file: its first record, after the `#` header lines.

        Only the first record is read, so this stays cheap even for very large MSAs.
        """

        sequence = []
        in_query = False
        with open(a3m_path) as a3m:
            for line in a3m:
                line = line.strip()
                if not line or line.startswith('#'):
                    continue
                if line.startswith('>'):
                    if in_query:
                        break
                    in_query = True
                    continue
                if in_query:
                    sequence.append(line)

        return ''.join(sequence).upper()


    def check_msas(self, msa_dir, fasta_path):
        """Make sure msa_dir holds exactly one MSA per query in fasta_path, each built for that query.

        Every query must have a `<jobname>.a3m` whose query sequence is the sequence in the FASTA, and
        there must be no other .a3m file. Predicting from anything else would waste the GPU time on
        missing or foreign MSAs, or attach structures to the wrong proteins, so any problem raises.
        """

        queries = self.read_query_fasta(fasta_path)

        self.progress.new('ColabFold')
        self.progress.update('Checking the MSAs against the query sequences ...')

        a3m_paths = glob.glob(os.path.join(msa_dir, '*.a3m')) if os.path.isdir(msa_dir) else []
        msa_jobnames = set([os.path.basename(p)[:-len('.a3m')] for p in a3m_paths])

        missing = [jobname for jobname in queries if jobname not in msa_jobnames]
        unexpected = sorted(msa_jobnames - set(queries.keys()))
        mismatched = [jobname for jobname in queries if jobname in msa_jobnames and \
                      self.get_a3m_query_sequence(os.path.join(msa_dir, jobname + '.a3m')) != queries[jobname].upper()]

        self.progress.end()

        if not (missing or unexpected or mismatched):
            self.run.info('MSAs checked', '%d of %d queries have an MSA built for their own sequence' % (len(queries), len(queries)))
            return

        examples = lambda x: ', '.join(x[:5]) + (' (...)' if len(x) > 5 else '')
        problems = []
        if missing:
            problems.append("%d of the %d queries have no MSA (%s)" % (len(missing), len(queries), examples(missing)))
        if mismatched:
            problems.append("%d MSAs were not built for the sequence of the query they are named after (%s)" % (len(mismatched), examples(mismatched)))
        if unexpected:
            problems.append("%d MSAs do not belong to any query (%s)" % (len(unexpected), examples(unexpected)))

        raise ConfigError("The MSAs in '%s' do not match the genes anvi'o is predicting structures for: %s. Anvi'o will not predict structures "
                          "from these MSAs, as it would lose some proteins and could attach structures to the wrong "
                          "ones. Please generate the MSAs again (if you ran --only-msa, run it again with a new "
                          "--dump-dir). If this happens again, please let the anvi'o developers know, along with the "
                          "version of ColabFold you are using." % (msa_dir, '; '.join(problems)))


    def diagnose_batch_run(self, out_dir):
        """Learn from ColabFold's own log why colabfold_batch did not predict some queries.

        ColabFold logs each query as it starts it, and logs (then skips) a query whose MSA, input
        features, or prediction failed; a prediction that fails this way is most often one that did not
        fit in the GPU memory. When colabfold_batch itself dies (killed by the system, often for using
        too much memory, or crashed), the query it was working on when it stopped is the last one it
        started without finishing. Returns a dict with:

            - `killed`: whether colabfold_batch was stopped by a SIGKILL, which is usually an out-of-memory
              kill. Other signals, such as the SIGTERM of a job scheduler's time limit, are not
            - `crashed`: whether colabfold_batch ended with a non-zero exit code or a signal (including being killed)
            - `in_progress`: the jobname of the query being processed when colabfold_batch stopped, or None
            - `gpu_memory`, `msa_failed`, `features_failed`: sets of jobnames ColabFold reported failing

        This is best-effort and never raises: a missing or unreadable log gives empty answers.
        """

        diagnosis = {'killed': False,
                     'crashed': self.batch_exit_code not in [None, 0],
                     'in_progress': None,
                     'gpu_memory': set([]),
                     'msa_failed': set([]),
                     'features_failed': set([])}

        query_pattern = re.compile(r'Query \d+/\d+: (\S+) \(length \d+\)')
        failure_patterns = {'gpu_memory': re.compile(r'Could not predict (\S+)\. Not Enough GPU memory'),
                            'msa_failed': re.compile(r'Could not get MSA/templates for (\S+?):'),
                            'features_failed': re.compile(r'Could not generate input features (\S+?):')}

        last_query = None
        colabfold_log_path = os.path.join(out_dir, 'log.txt')
        try:
            with open(colabfold_log_path) as colabfold_log:
                for line in colabfold_log:
                    match = query_pattern.search(line)
                    if match:
                        last_query = match.group(1)
                        continue
                    for failure, pattern in failure_patterns.items():
                        match = pattern.search(line)
                        if match:
                            diagnosis[failure].add(match.group(1))
        except Exception:
            pass

        if diagnosis['crashed']:
            # when colabfold_batch runs directly, a SIGKILL shows up as the exit code -9. Through `conda
            # run`, bash reports a SIGKILLed child as 'Killed' and exits with 128 + 9. Only the part of the
            # log written by this run is searched, since the log may hold earlier runs
            killed_in_log = False
            try:
                with open(os.path.join(out_dir, '00_log.txt'), 'rb') as anvio_log:
                    anvio_log.seek(0, os.SEEK_END)
                    anvio_log.seek(max(self.batch_log_offset, anvio_log.tell() - 10000))
                    killed_in_log = re.search(rb'\bKilled\b', anvio_log.read()) is not None
            except Exception:
                pass

            diagnosis['killed'] = self.batch_exit_code in [-signal.SIGKILL, 128 + signal.SIGKILL] or killed_in_log

            # the last query started is the one in progress, unless ColabFold finished it (it writes a
            # `<jobname>.done.txt` marker when it does)
            if last_query and not os.path.exists(os.path.join(out_dir, last_query + '.done.txt')):
                diagnosis['in_progress'] = last_query

        return diagnosis


    def get_output_paths(self, out_dir, jobname):
        """Locate the best-model PDB and its scores JSON for a given jobname in a results directory.

        ColabFold names the best model `rank_001` and, with --amber, also writes its relaxed variant.
        Returns a (pdb_path, scores_path) tuple, with None for a file that is not found. With --amber only
        the relaxed model is accepted. ColabFold relaxes the best model of a query before it gives any of
        that model's files their rank_001 name, renaming the unrelaxed model first and the relaxed one last,
        so a rank_001 unrelaxed model alone is that of a query colabfold_batch stopped between the two renames.
        """

        tag = 'relaxed' if self.amber else 'unrelaxed'

        pdb_hits = sorted(glob.glob(os.path.join(out_dir, '%s_%s_rank_001_*.pdb' % (jobname, tag))))

        scores_hits = sorted(glob.glob(os.path.join(out_dir, '%s_scores_rank_001_*.json' % jobname)))

        pdb_path = pdb_hits[0] if pdb_hits else None
        scores_path = scores_hits[0] if scores_hits else None

        return pdb_path, scores_path
