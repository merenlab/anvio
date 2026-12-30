#!/usr/bin/env python

import sys
import argparse

import anvio.db as db
import anvio.utils as utils
import anvio.tables as t
import anvio.terminal as terminal

from anvio.errors import ConfigError


current_version, next_version = [x[1:] for x in __name__.split('_to_')]

run = terminal.Run()
progress = terminal.Progress()


def migrate(db_path):
    if db_path is None:
        raise ConfigError("No database path is given.")

    utils.is_trnaseq_db(db_path)

    trnaseq_db = db.DB(db_path, None, ignore_version=True)
    if str(trnaseq_db.get_version()) != current_version:
        raise ConfigError("Version of this tRNA-seq database is not %s (hence, this script cannot really do anything)." % current_version)

    progress.new("Migrating things")

    progress.update("Adding an empty table of trimmed sequence placements")
    trnaseq_db.create_table(t.trnaseq_trimmed_placements_table_name,
                            t.trnaseq_trimmed_placements_table_structure,
                            t.trnaseq_trimmed_placements_table_types)

    progress.update("Dealing with the self table")
    trnaseq_db.set_meta_value('all_trimmed_placements_recorded', False)

    progress.update("Updating version")
    trnaseq_db.remove_meta_key_value_pair('version')
    trnaseq_db.set_version(next_version)

    progress.update("Committing changes")
    trnaseq_db.disconnect()

    progress.end()

    message = ("Done! Your tRNA-seq db is now version 3. However, you should rerun `anvi-trnaseq` on this sample before "
               "using it with `anvi-merge-trnaseq`. Version 3 has a new table that records which sequences in the "
               "database contain each read. The migration cannot fill this table, only `anvi-trnaseq` can. "
               "`anvi-merge-trnaseq` still accepts the database with the empty table, but there are two consequences. "
               "First, some reads of this sample can be counted more than once in the coverage of a seed. Second, the "
               "number of reads assigned to each seed will be missing for ALL samples in the merge, not just this one. "
               "`anvi-integrate-trnaseq` and `anvi-compute-trnaseq-functional-affinity` need these numbers, and will "
               "not work with the merged data.")

    run.info_single(message, nl_after=1, nl_before=1, mc='green')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='A simple script to upgrade TRNASEQ.db from version %s to version %s' % (current_version, next_version))
    parser.add_argument('trnaseq_db', metavar = 'TRNASEQ_DB', help = 'tRNA-seq database at version %s' % current_version)
    args, unknown = parser.parse_known_args()

    try:
        migrate(args.trnaseq_db)
    except ConfigError as e:
        print(e)
        sys.exit(-1)
