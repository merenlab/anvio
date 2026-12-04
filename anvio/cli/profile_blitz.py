#!/usr/bin/env python

import sys

import anvio
import anvio.terminal as terminal
import anvio.constants as constants

from anvio.argparse import ArgumentParser
from anvio.errors import ConfigError, FilesNPathsError
from anvio.profiler import BAMProfilerQuick

__copyright__ = "Copyleft 2015-2024, The Anvi'o Project (http://anvio.org/)"
__credits__ = []
__license__ = "GPL 3.0"
__version__ = anvio.__version__
__authors__ = ['meren', 'ivagljiva']
__requires__ = ["bam-file", "contigs-db"]
__can_use__ = ["collection-txt", "genes-of-interest-txt"]
__provides__ = ["bam-stats-txt", "discov-stats"]
__description__ = ("FAST profiling of BAM files to get gene-, contig-, or genome-level coverage and "
                   "detection stats. Unlike `anvi-profile`, which is another anvi'o program that can "
                   "profile BAM files, this program is designed to be very quick and only report "
                   "long-format files for various read recruitment statistics per item. Plase also see "
                   "the program `anvi-script-get-coverage-from-bam` for recovery of data from BAM files "
                   "without an anvi'o contigs database")

COLLECTION_WLEN_DEFAULT = constants.discov_default_bin_window_length
CONTIG_MIN_WLEN_DEFAULT = constants.discov_default_contig_min_window_length
CONTIG_PERCENTAGE_LEN_DEFAULT = constants.discov_default_contig_window_percentage
MAX_WLEN_DEFAULT = constants.discov_default_contig_max_window_length

@terminal.time_program
def main():
    args = get_args()

    # set default window size for discov if no related arguments are provided
    if not args.window_length and not args.window_length_as_percentage:
        if args.collection_txt:
            args.window_length = COLLECTION_WLEN_DEFAULT
        else:
            args.window_length_as_percentage = CONTIG_PERCENTAGE_LEN_DEFAULT
    # percentage-based windows get default min/max window lengths unless the user provides them
    if args.window_length_as_percentage:
        if args.min_window_length is None:
            args.min_window_length = CONTIG_MIN_WLEN_DEFAULT
        if args.max_window_length is None:
            args.max_window_length = MAX_WLEN_DEFAULT

    try:
        p = BAMProfilerQuick(args)
        p.process()
    except ConfigError as e:
        print(e)
        sys.exit(-1)
    except FilesNPathsError as e:
        print(e)
        sys.exit(-1)


def get_args():
    parser = ArgumentParser(description=__description__)

    parser.add_argument('bam_files', metavar = 'BAM_FILE(S)', nargs='+',
                        help = "One or more indexed BAM files")

    groupA = parser.add_argument_group('INPUT DB', "You will need to give this program an anvi'o contigs database.")
    groupA.add_argument(*anvio.A('contigs-db'), **anvio.K('contigs-db', {'required': True}))

    groupB = parser.add_argument_group('GENES?', "You can work with genes instead of contigs")
    groupB.add_argument(*anvio.A('gene-mode'), **anvio.K('gene-mode', {'help': ("This program "
                        "by default will summarize coverage and detection stats for contigs found "
                        "in your contigs database. Declaring this flag will change that behavior "
                        "and report coverage and detection stats for each gene. Brace yourself for "
                        "a huge file for large contigs databases lol :(")}))
    groupB.add_argument(*anvio.A('gene-caller'), **anvio.K('gene-caller'))
    groupB.add_argument(*anvio.A('gene-caller-ids'), **anvio.K('gene-caller-ids'))
    groupB.add_argument(*anvio.A('genes-of-interest'), **anvio.K('genes-of-interest'))

    groupC = parser.add_argument_group('COLLECTION', "Report genome/bin-level stats instead of per-contig stats")
    groupC.add_argument('-C', '--collection-txt', default=None, help="Provide an anvi'o collection-txt artifact "
        "that associates each contig with a bin/genome. When a collection-txt is provided, anvi'o will report "
        "coverage and detection metrics per bin/genome rather than per contig.")

    groupD = parser.add_argument_group('OUTPUT', "How do you want to store your output data.")
    groupD.add_argument(*anvio.A('output-file'), **anvio.K('output-file', {'required': True}))
    groupD.add_argument(*anvio.A('report-minimal'), **anvio.K('report-minimal', {'help': "Using this flag, you can "
                        "ask anvi'o to report minimum amount of data about your genes or contigs (such as mean "
                        "coverage and detection) rather than a full blown output file with as much information as "
                        "anvi'o can offer (such as, mean coverage, detection, Q2Q3 coverage, standard deviation of "
                        "coverage, min/max values of coverage, GC-content and length of items, etc). Using this flag "
                        "can cut your processing time in half. See the help docs for example output files for contigs "
                        "and gene mode."}))
    groupD.add_argument(*anvio.A('gen-window-level-output'), **anvio.K('gen-window-level-output'))

    groupE = parser.add_argument_group('DISCOV SCORE', "Parameters related to computing the distribution of coverage score "
                                        "(discov), where S = proportion of windows with coverage (normalized by the proportion expected "
                                        "if reads were placed randomly) and E = evenness of mean coverage depth across windows. These "
                                        "are combined into a spread-evenness score C = αS + (1-α)E (linear) or C = S^α * E^(1-α) "
                                        "(geometric), and discov = min(1, C + detection^2). Does not apply to --gene-mode.")
    groupE.add_argument(*anvio.A('window-length'), **anvio.K('window-length', {'help': f"How long to make the windows "
                        f"for computing the spread metric: S = # windows with coverage / # windows. For genome/bin-level stats, "
                        f"this is the default when no window length parameters are provided, and the default window size is "
                        f"{COLLECTION_WLEN_DEFAULT}."}))
    groupE.add_argument(*anvio.A('window-length-as-percentage'), **anvio.K('window-length-as-percentage', {'help':
                        f"With this option you can set the window length for the spread metric (S) dynamically as a percentage "
                        f"of a given input sequence length. This works well when your input sequences (contigs or genomes) have "
                        f"a wide size distribution and you don't have a one-size-fits-all window length to use. For instance, if "
                        f"you want the window size to be 5%% of the contig length, you would use `--window-length-as-percentage 5`. "
                        f"You may want to consider also specifying a reasonable minimum window length with the --min-window-length "
                        f"parameter. This is the default window-sizing strategy for contig-level stats, and the default percentage "
                        f"is {CONTIG_PERCENTAGE_LEN_DEFAULT}."}))
    groupE.add_argument(*anvio.A('min-window-length'), **anvio.K('min-window-length', {'help': f"Use with "
                        f"--window-length-as-percentage to ensure that percentage-based window lengths never fall below this value. "
                        f"Whenever percentage-based windows are used, this parameter is set by default to {CONTIG_MIN_WLEN_DEFAULT}."}))
    groupE.add_argument(*anvio.A('max-window-length'), **anvio.K('max-window-length', {'help': f"Use with "
                        f"--window-length-as-percentage to ensure that percentage-based window lengths never exceed this value. "
                        f"This prevents very long sequences (such as large contigs or concatenated genomes) from producing windows "
                        f"that are too large to be informative. Whenever percentage-based windows are used, this parameter is set "
                        f"by default to {MAX_WLEN_DEFAULT}. Set it to 0 if you want percentage-based window lengths to be "
                        f"unbounded (i.e., no maximum)."}))
    groupE.add_argument(*anvio.A('alpha'), **anvio.K('alpha'))
    groupE.add_argument(*anvio.A('discov-formula'), **anvio.K('discov-formula'))
    groupE.add_argument(*anvio.A('discov-min-reads'), **anvio.K('discov-min-reads'))
    groupE.add_argument(*anvio.A('discov-threshold'), **anvio.K('discov-threshold'))

    return parser.get_args(parser)


if __name__ == '__main__':
    main()
