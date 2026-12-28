#!/usr/bin/env python

import sys
from argparse import SUPPRESS

import anvio

from anvio.user_annotation import UserAnnotationRunner
from anvio.errors import ConfigError, FilesNPathsError
from anvio.terminal import time_program
from anvio import constants


__copyright__ = "Copyleft 2015-2024, The Anvi'o Project (http://anvio.org/)"
__license__ = "GPL 3.0"
__version__ = anvio.__version__
__authors__ = ['l-gallucci', 'iwilkie']
__requires__ = ['contigs-db', 'user-annotation-db']
__provides__ = ['functions']
__can_provide__ = ['user-annotation-hmm-cutoffs-txt', 'user-annotation-diamond-cutoffs-txt', 'user-annotation-blastp-cutoffs-txt']
__description__ = ("Run custom functional annotation using databases prepared by "
                   "`anvi-setup-user-annotation-db`. HMM sources are searched with "
                   "hmmscan/hmmsearch and FASTA sources with DIAMOND or NCBI BLASTP. All "
                   "results are stored in the gene_functions table.")


@time_program
def main():
    args = get_args()

    try:
        runner = UserAnnotationRunner(args)
        runner.process()
    except ConfigError as e:
        print(e)
        sys.exit(-1)
    except FilesNPathsError as e:
        print(e)
        sys.exit(-1)


def get_args():
    from anvio.argparse import ArgumentParser

    parser = ArgumentParser(description=__description__)

    groupA = parser.add_argument_group("REQUIRED", "The contigs database and the prepared annotation databases.")
    groupA.add_argument(*anvio.A('contigs-db'), **anvio.K('contigs-db'))
    groupA.add_argument(*anvio.A('annotation-db-dir'), **anvio.K('annotation-db-dir', {
        'default': constants.default_user_annotation_data_dir,
        'help': "Directory prepared by anvi-setup-user-annotation-db. Default: %(default)s"}))
    groupA.add_argument(*anvio.A('min-e-value'), **anvio.K('min-e-value', {
        'default': SUPPRESS,
        'help': f"E-value for FASTA and HMM fallback searches. Embedded TC/GA/NC cutoffs are preserved. "
                f"When omitted, FASTA searches use {anvio.K('min-e-value')['default']:g} and HMM sources retain their setup fallback."}))


    groupB = parser.add_argument_group("DATABASE SELECTION",
                                       "By default all databases in the annotation directory are used. "
                                       "Use `anvi-setup-user-annotation-db --list` to see what is registered.")
    groupB.add_argument('--database', default=None, metavar='NAME[,NAME,...]',
                        help="A comma-separated list of database names (as defined in the input TSV "
                             "given to `anvi-setup-user-annotation-db`) to run. If omitted, all "
                             "databases in the annotation directory are used. Use 'all' to run "
                             "every database explicitly.")
    groupB.add_argument('--skip-companion', default=False, action='store_true',
                        help="Skip companion FASTA searches for the selected HMM databases. "
                             "Standalone FASTA databases are still searched. Requires at least "
                             "one selected HMM database with a companion.")

    groupR = parser.add_argument_group("CUTOFF REPORTS", "Reports are always generated in a new subdirectory for each invocation.")
    groupR.add_argument('--report-path', default=None, metavar='DIR',
                        help="Parent folder for persistent HMM, DIAMOND, and BLASTP cutoff reports. "
                             "Default: <contigs-db>.cutoffs beside the contigs database. "
                             "Each invocation creates a new run directory; previous reports are preserved.")

    groupC = parser.add_argument_group("PERFORMANCE")
    groupC.add_argument(*anvio.A('num-threads'), **anvio.K('num-threads'))

    groupChmm = parser.add_argument_group("HMM OPTIONS", "Applies only to HMM-based databases.")
    groupChmm.add_argument(*anvio.A('hmmer-program'), **anvio.K('hmmer-program'))
    groupChmm.add_argument('--cut-tc', default=None, metavar='FILE',
                           help="Path to custom trusted cutoffs: database<TAB>model<TAB>seq_tc[<TAB>dom_tc] "
                                "The database column is required; colon syntax is not supported. "
                                "Domain cutoff defaults to sequence cutoff. Unknown databases and models "
                                "produce warnings. Other models keep their embedded cutoffs or evalue fallback.")


    groupD = parser.add_argument_group("FASTA OPTIONS", "Applies to standalone protein FASTA databases and enabled HMM companions.")
    groupD.add_argument('--fasta-program', default=SUPPRESS, choices=['diamond', 'blastp'],
                        help="Protein search engine: diamond (default) or NCBI blastp. Requires the matching prepared index. "
                             "Sources are stored separately as NAME_DIAMOND or NAME_BLASTP.")
    groupD.add_argument('--max-target-seqs', default=SUPPRESS, type=int, metavar='INT',
                        help="Maximum candidate target sequences per query gene. Default: 1; 0 searches all targets. Only the best eligible hit per query and source is imported.")
    groupD.add_argument('--min-pident', default=None, type=float, metavar='FLOAT',
                        help="Minimum identity percentage (0–100). DIAMOND filters during search; BLASTP alignments "
                             "are filtered before import, after BLAST's target/HSP limits have been applied.")
    groupD.add_argument('--qcov', default=None, type=float, metavar='FLOAT',
                        help="Minimum query coverage percentage (0–100). BLASTP uses per-HSP query coverage.")
    groupD.add_argument('--max-hsps', default=None, type=int, metavar='INT',
                        help="Maximum candidate HSPs per target/query pair. Use 0 for all HSPs. Only one hit per query and source is imported. Omit to use the chosen engine's "
                             "native default; BLASTP has no HSP limit by default.")
    groupD = parser.add_argument_group("DIAMOND OPTIONS", "Applies only with --fasta-program diamond.")
    groupD.add_argument('--diamond-sensitivity', default=None, metavar='MODE',
                        choices=['fast', 'mid-sensitive', 'sensitive', 'very-sensitive', 'ultra-sensitive'],
                        help="DIAMOND sensitivity mode. Options (slowest = most sensitive): "
                             "fast, mid-sensitive, sensitive, very-sensitive, ultra-sensitive. "
                             "Default: DIAMOND's built-in default (between fast and mid-sensitive). "
                             "Applies only to DIAMOND searches.")

    groupE = parser.add_argument_group("AUTHORITY")
    groupE.add_argument('--force-overwrite', default=False, action='store_true',
                        help="By default, databases that have already been annotated in the contigs "
                             "database are skipped (a warning is printed). Use this flag to replace "
                             "existing annotations after a successful search. Each database is evaluated "
                             "independently, so you can safely mix already-annotated and new databases "
                             "in one run — only the ones needing re-annotation require this flag.")

    return parser.get_args(parser)


if __name__ == '__main__':
    main()
