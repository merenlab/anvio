#!/usr/bin/env python
"""Reports EcoPhylo results as a few normalized tables and compares them to expected ones.

The EcoPhylo test runs the workflow on mock data whose truth is known. This script turns
an EcoPhylo output directory into tables that do not depend on how the workflow names or
numbers its sequences: every sequence is identified by the HMM source it was found with,
the mock contig it is on, and its start position on that contig ('source|contig:start').

    report RUN_DIR REPORT_DIR      write the tables of the run in RUN_DIR to REPORT_DIR
    compare REPORT_DIR EXPECTED_DIR
                                   compare two sets of tables, exit with 1 if they differ

Tables, one set per HMM group:

    <group>-sequences.tsv    every sequence that entered clustering
    <group>-clusters.tsv     cluster representative and members
    <group>-tree.tsv         sequences in the final tree
    <group>-stats.tsv        number of sequences left after each step
    <group>-misc.tsv         per-representative misc data (cluster size, genome in cluster)
    <group>-taxonomy.tsv     SCG taxonomy of representatives (when scg-taxonomy ran)
    <group>-coverage.tsv     mean coverage and detection of representatives (profile mode)
    <group>-samples.tsv      samples in the merged profile, reads mapped (profile mode)
"""

import os
import re
import sys
import csv
import glob
import collections
import sqlite3


NUMERIC_TOLERANCE = {'mean_coverage': 0.10, 'detection': 0.05, 'total_reads_mapped': 0.10}


def read_tsv(path, header=True):
    with open(path) as f:
        rows = list(csv.reader(f, delimiter='\t'))
    return rows if not header else (rows[0], rows[1:])


def connect(path):
    """read-only, so that a wrong path fails instead of creating an empty database"""
    return sqlite3.connect(f'file:{path}?mode=ro', uri=True)


def write_tsv(path, header, rows):
    with open(path, 'w') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(header)
        w.writerows(sorted(rows))


class MasterLayout:
    """Reads the output directory of the EcoPhylo workflow."""

    def __init__(self, run_dir):
        self.home = os.path.join(run_dir, 'ECOPHYLO_WORKFLOW')
        self.groups = sorted(os.path.basename(p) for p in glob.glob(os.path.join(self.home, '04_SEQUENCE_STATS', '*')))
        self.profile_mode = os.path.exists(os.path.join(self.home, 'METAGENOMICS_WORKFLOW'))

    def path(self, *parts):
        return os.path.join(self.home, *parts)

    def gene_keys(self, group):
        """renamed sequence name -> 'source|contig:start'"""
        keys = {}
        for new_name, old_name in read_tsv(self.path('02_NR_FASTAS', group, f'{group}-reformat-report-all.txt'), header=False):
            fields = dict(f.split(':', 1) for f in old_name.split(' ', 1)[1].split('|'))
            keys[new_name] = f"{fields['source']}|{fields['contig']}:{fields['start']}"
        return keys

    def sequences(self, group):
        keys = self.gene_keys(group)
        with open(self.path('02_NR_FASTAS', group, f'{group}-all.fna')) as f:
            return [[keys[line[1:].strip()]] for line in f if line.startswith('>')]

    def clusters(self, group):
        """mmseqs clusters, or the clusters with coverage-picked representatives when
        cluster_representative_method is cluster_rep_with_coverages"""
        keys = self.gene_keys(group)
        coverage_clusters = self.path('02_NR_FASTAS', group, f'{group}-coverage_cluster.tsv')
        if os.path.exists(coverage_clusters):
            _, rows = read_tsv(coverage_clusters)
        else:
            rows = read_tsv(self.path('02_NR_FASTAS', group, f'{group}-mmseqs_NR_cluster.tsv'), header=False)
        return [[keys[r], keys[m]] for r, m in rows]

    def tree(self, group):
        keys = self.gene_keys(group)
        with open(self.path('05_TREES', group, f'{group}_renamed.nwk')) as f:
            tips = re.findall(r'([^(),:;]+)_split_00001', f.read())
        return [[keys[t]] for t in tips]

    def stats(self, group):
        _, rows = read_tsv(self.path('04_SEQUENCE_STATS', group, f'{group}_stats.tsv'))
        return [[r[0], r[1]] for r in rows]

    def misc(self, group):
        keys = self.gene_keys(group)
        header, rows = read_tsv(self.path('06_MISC_DATA', group, f'{group}_misc.tsv'))
        i = {h: n for n, h in enumerate(header)}
        return [[keys[r[i['split_name']].replace('_split_00001', '')], r[i['contigs_db_type']],
                 r[i['genomic_seq_in_cluster']], r[i['cluster_size']]] for r in rows]

    def taxonomy(self, group):
        path = self.path('06_MISC_DATA', group, f'{group}_scg_taxonomy_data.tsv')
        if not os.path.exists(path):
            return None
        keys = self.gene_keys(group)
        header, rows = read_tsv(path)
        i = {h: n for n, h in enumerate(header)}
        levels = ['t_domain', 't_phylum', 't_class', 't_order', 't_family', 't_genus', 't_species']
        return [[keys[r[i['split_name']].replace('_split_00001', '')]] + [r[i[l]] for l in levels] for r in rows]

    def merged_profile(self, group):
        path = self.path('METAGENOMICS_WORKFLOW', '06_MERGED', group, 'PROFILE.db')
        return path if os.path.exists(path) else None

    def coverage(self, group):
        path = self.merged_profile(group)
        if not path:
            return None
        keys = self.gene_keys(group)
        db = connect(path)
        samples = [s.strip() for s in db.execute("SELECT value FROM self WHERE key = 'samples'").fetchone()[0].split(',')]
        contigs_db = self.path('METAGENOMICS_WORKFLOW', '03_CONTIGS', f'{group}.db')
        items = [r[0] for r in connect(contigs_db).execute('SELECT contig FROM contigs_basic_info')]
        values = {}
        for table, column in [('mean_coverage_contigs', 'mean_coverage'), ('detection_contigs', 'detection')]:
            for item, layer, value in db.execute(f'SELECT item, layer, value FROM {table}'):
                values[(item, layer, column)] = value
        return [[keys[item], sample, f"{values.get((item, sample, 'mean_coverage'), 0):.2f}",
                 f"{values.get((item, sample, 'detection'), 0):.3f}"] for item in items for sample in samples]

    def samples(self, group):
        path = self.merged_profile(group)
        if not path:
            return None
        db = connect(path)
        return [[sample, reads] for sample, reads in
                db.execute("SELECT item_name, data_value FROM layer_additional_data WHERE data_key = 'total_reads_mapped'")]


TABLES = {
    'sequences': ['gene'],
    'clusters': ['representative', 'member'],
    'tree': ['gene'],
    'stats': ['rule_name', 'num_sequences_left'],
    'misc': ['representative', 'contigs_db_type', 'genomic_seq_in_cluster', 'cluster_size'],
    'taxonomy': ['representative', 't_domain', 't_phylum', 't_class', 't_order', 't_family', 't_genus', 't_species'],
    'coverage': ['representative', 'sample', 'mean_coverage', 'detection'],
    'samples': ['sample', 'total_reads_mapped'],
}


def report(run_dir, report_dir):
    layout = MasterLayout(run_dir)
    if not layout.groups:
        raise SystemExit(f'no EcoPhylo results in {run_dir}')
    os.makedirs(report_dir, exist_ok=True)
    for group in layout.groups:
        for table, header in TABLES.items():
            rows = getattr(layout, table)(group)
            if rows is not None:
                write_tsv(os.path.join(report_dir, f'{group}-{table}.tsv'), header, rows)
    print(f'{len(layout.groups)} group(s) reported in {report_dir}: {", ".join(layout.groups)}')


def values_match(column, observed, expected):
    if observed == expected:
        return True
    if column not in NUMERIC_TOLERANCE:
        return False
    try:
        observed, expected = float(observed), float(expected)
    except ValueError:
        return False
    return abs(observed - expected) <= NUMERIC_TOLERANCE[column] * max(abs(expected), 1.0)


def compare(report_dir, expected_dir):
    problems = []
    observed_files = {os.path.basename(p) for p in glob.glob(os.path.join(report_dir, '*.tsv'))}
    expected_files = {os.path.basename(p) for p in glob.glob(os.path.join(expected_dir, '*.tsv'))}
    for name in sorted(expected_files - observed_files):
        problems.append(f'{name}: expected, but not reported')
    for name in sorted(observed_files - expected_files):
        problems.append(f'{name}: reported, but not expected')

    for name in sorted(observed_files & expected_files):
        header, observed = read_tsv(os.path.join(report_dir, name))
        expected_header, expected = read_tsv(os.path.join(expected_dir, name))
        if header != expected_header:
            problems.append(f'{name}: columns differ ({header} vs {expected_header})')
            continue
        numeric = [n for n, h in enumerate(header) if h in NUMERIC_TOLERANCE]
        key = lambda row: tuple(v for n, v in enumerate(row) if n not in numeric)
        observed_by_key = {key(r): r for r in observed}
        expected_by_key = {key(r): r for r in expected}
        # the same row twice (e.g. a gene reported twice) must not pass for a single one
        observed_counts = collections.Counter(key(r) for r in observed)
        expected_counts = collections.Counter(key(r) for r in expected)
        for k in sorted(observed_counts.keys() & expected_counts.keys()):
            if observed_counts[k] != expected_counts[k]:
                problems.append(f'{name}: {observed_counts[k]} rows, expected {expected_counts[k]}: {list(k)}')
        for k in sorted(expected_by_key.keys() - observed_by_key.keys()):
            problems.append(f'{name}: missing   {expected_by_key[k]}')
        for k in sorted(observed_by_key.keys() - expected_by_key.keys()):
            problems.append(f'{name}: unexpected {observed_by_key[k]}')
        for k in sorted(observed_by_key.keys() & expected_by_key.keys()):
            o, e = observed_by_key[k], expected_by_key[k]
            for n in numeric:
                if not values_match(header[n], o[n], e[n]):
                    problems.append(f'{name}: {header[n]} of {list(k)} is {o[n]}, expected {e[n]}')

    if problems:
        print(f'{len(problems)} difference(s) between {report_dir} and {expected_dir}:')
        for p in problems:
            print(f'  {p}')
        sys.exit(1)
    print(f'{report_dir} matches {expected_dir} ({len(expected_files)} tables)')


if __name__ == '__main__':
    if len(sys.argv) != 4 or sys.argv[1] not in ('report', 'compare'):
        print(__doc__)
        sys.exit(2)
    {'report': report, 'compare': compare}[sys.argv[1]](sys.argv[2], sys.argv[3])
