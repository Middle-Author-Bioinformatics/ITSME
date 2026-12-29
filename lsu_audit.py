#!/usr/bin/env python3
"""Summarize saved LSU evidence without changing taxonomic decisions."""
import argparse
import csv
from pathlib import Path
import sys


def read(path):
    if path.is_file():
        with path.open(newline='') as f:
            yield from csv.DictReader(f, delimiter='\t')


def audit(directory):
    # Resolve promoted graph IDs back to the original BLAST query.
    mapped = {r['locus']: r['source_path'] for r in read(directory/'locus_source_map.tsv')
              if not r.get('path_status', '').startswith('COLLAPSED')}
    tax = {r['contig']: r for r in read(directory/'taxonomy_validation.tsv')}
    hits = {}
    for row in read(directory/'ncbi_blast_top_hits.tsv'):
        if row['marker'] == 'LSU':
            hits.setdefault(row['query'], []).append(row)
    for locus in read(directory/'master_summary.tsv'):
        name = locus['contig']
        query = mapped.get(name, name)
        evidence = tax.get(query, {})
        ranked = sorted(hits.get(query, []), key=lambda h: -float(h['bitscore']))
        top = ranked[0] if ranked else {}
        asteroid = next((h for h in ranked if h['class'] == 'Asteroidea'), {})
        yield [directory.parent.name, name, query, evidence.get('SSU_consensus_taxonomy',''),
               evidence.get('LSU_consensus_taxonomy',''), evidence.get('LSU_near_top_hits',''),
               *[top.get(field, '') for field in ('accession','species','percent_identity',
                 'aligned_bp','query_coverage_hsp','bitscore')], len(ranked),
               asteroid.get('accession',''), asteroid.get('bitscore','')]


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run', type=Path, help='MITSscan run, sample, or ITSME output')
    root = parser.parse_args().run.resolve()
    dirs = sorted({p.parent for p in root.glob('*/ITSME/master_summary.tsv')} |
                  {d for d in (root, root/'final', root/'ITSME') if (d/'master_summary.tsv').is_file()})
    if not dirs:
        parser.error('No master_summary.tsv found')
    writer = csv.writer(sys.stdout, delimiter='\t', lineterminator='\n')
    writer.writerow('sample locus query SSU LSU LSU_near_top_hits accession species identity_pct aligned_bp coverage_pct bitscore retained_hits best_Asteroidea_accession best_Asteroidea_bitscore'.split())
    for directory in dirs:
        writer.writerows(audit(directory))
