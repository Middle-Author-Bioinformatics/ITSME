#!/usr/bin/env python3
"""Verify uncertain 5.8S annotations; optionally rebuild saved native reports.

Reference sequences must be complete, annotated 5.8S genes, not full loci.
No reads are mapped, no assembly runs, and saved BLAST evidence is reused.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import shutil

DEFAULT_REFERENCES = Path(__file__).resolve().parent / 'references' / 'five8s.fasta'
VERSION = '1.9.3'


def fasta(path):
    result = {}
    if not path.is_file():
        return result
    name, parts = None, []
    for line in path.read_text().splitlines() + ['>']:
        if line.startswith('>'):
            if name:
                key = name.split()[0]
                if key in result:
                    raise ValueError(f'Duplicate FASTA identifier: {key}')
                result[key] = (name, ''.join(parts).upper())
            name, parts = line[1:], []
        else:
            parts.append(line.strip())
    return result


def write_fasta(path, records):
    with path.open('w') as handle:
        for description, sequence in records:
            handle.write('>' + description + '\n')
            for i in range(0, len(sequence), 80):
                handle.write(sequence[i:i + 80] + '\n')


def read_tsv(path):
    if not path.is_file():
        return []
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def write_tsv(path, fields, rows):
    with path.open('w') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def interval(value):
    match = re.fullmatch(r'(\d+)-(\d+)', value or '')
    return tuple(map(int, match.groups())) if match else None


def reference_matches(sequence, references):
    """Require an unambiguous full-reference, ungapped alignment >=95% identity.

    A whole-reference comparison avoids inferring missing reference ends from a
    short conserved motif. Searches include every position, so repeated copies
    cannot silently become a single confident placement.
    """
    hits = []
    for accession, (_, reference) in references.items():
        if not 100 <= len(reference) <= 250 or set(reference) - set('ACGT'):
            raise ValueError(f'{accession}: references must be unambiguous complete 5.8S genes (100–250 bp)')
        # Locate all strong ungapped full-reference placements, including copies
        # with slightly different scores. Identity is deliberately conservative.
        n = len(reference)
        for start in range(len(sequence) - n + 1):
            target = sequence[start:start + n]
            if set(target) - set('ACGT'):
                continue
            matches = sum(a == b for a, b in zip(reference, target))
            identity = matches / n
            if identity >= 0.95:
                hits.append({'accession': accession, 'start': start + 1,
                             'end': start + n, 'identity': identity})
    return hits


def verify_five8s(sequence, row, references):
    if str(row.get('length', '')).isdigit() and int(row['length']) != len(sequence):
        return None, 'saved ITSx length does not match the candidate sequence'
    ssu, lsu = interval(row.get('SSU')), interval(row.get('LSU'))
    its1, its2 = interval(row.get('ITS1')), interval(row.get('ITS2'))
    if row.get('status') != 'PARTIAL_ITS' or interval(row.get('5.8S')):
        return None, 'not an isolated uncertain 5.8S boundary'
    if row.get('5.8S') not in {'No end', 'No start', 'Not found', 'NA'}:
        return None, 'unsupported 5.8S annotation state'
    if not all((ssu, lsu, its1, its2)):
        return None, 'other ITS/rRNA boundaries are missing'
    if not (1 <= ssu[0] <= ssu[1] < its1[0] <= its1[1] < its2[0] <= its2[1] < lsu[0] <= lsu[1] <= len(sequence)):
        return None, 'nonserial or out-of-range ITS/rRNA boundaries'
    hits = reference_matches(sequence[ssu[1]:lsu[0] - 1], references)
    # De-duplicate versioned records from the same accession as supporting votes.
    clusters = []
    for hit in sorted(hits, key=lambda h: (h['start'], h['end'])):
        group = next((g for g in clusters
                      if abs(g[0]['start'] - hit['start']) <= 3 and
                      abs(g[0]['end'] - hit['end']) <= 3), None)
        if group is None:
            clusters.append([hit])
        else:
            group.append(hit)
    if len(clusters) != 1:
        return None, 'no unique full-length 5.8S placement'
    hits = clusters[0]
    if len({h['accession'].split('.')[0] for h in hits}) < 2:
        return None, 'fewer than two independent reference accessions support the placement'
    # A supported boundary must remain close to the existing uncertain region;
    # never use a remote second copy to invent an ITS layout.
    best = max(hits, key=lambda h: (h['identity'], -(h['end'] - h['start']), h['accession']))
    start, end = best['start'] + ssu[1], best['end'] + ssu[1]
    if not (its1[0] < start <= its1[1] + 25 and its2[0] - 25 <= end < its2[1]):
        return None, '5.8S homology placement is inconsistent with the existing ITS cassette'
    return {'start': start, 'end': end,
            'identity': min(h['identity'] for h in hits),
            'references': ';'.join(sorted({h['accession'] for h in hits}))}, ''


def annotate(output, references_path=DEFAULT_REFERENCES):
    output = Path(output)
    final = output / 'final'
    table = final / 'itsx_validation.tsv'
    rows = read_tsv(table)
    if not table.is_file():
        raise ValueError(f'Missing ITSx validation table: {table}')
    references = fasta(Path(references_path))
    if not references:
        raise ValueError(f'No 5.8S reference sequences: {references_path}')
    records = fasta(final / 'oriented_dual_anchor_contigs.fasta')
    layouts = {r['contig']: r for r in read_tsv(final / 'contig_validation.tsv')}
    evidence_dir = output / 'validation'
    evidence_dir.mkdir(exist_ok=True)
    audit = []
    changed = 0
    for row in rows:
        name = row['contig']
        row.setdefault('structure_method', 'ITSx')
        row.setdefault('structure_note', '')
        if name not in records or row.get('status') != 'PARTIAL_ITS':
            continue
        result, reason = (verify_five8s(records[name][1], row, references)
                          if layouts.get(name, {}).get('layout_status') == 'PASS_dual_anchor'
                          else (None, 'dual-anchor layout did not pass'))
        entry = {'contig': name, 'original_5.8S': row.get('5.8S', 'NA'),
                 'status': 'verified' if result else 'not_verified', 'coordinates': '',
                 'minimum_reference_identity': '', 'reference_accessions': '', 'reason': reason}
        if result:
            start, end = result['start'], result['end']
            old_its1, old_its2 = interval(row['ITS1']), interval(row['ITS2'])
            row.update({'ITS1': f'{old_its1[0]}-{start - 1}',
                        '5.8S': f'{start}-{end}', 'ITS2': f'{end + 1}-{old_its2[1]}',
                        'status': 'PASS_complete_ITS',
                        'structure_method': '5.8S_reference_homology',
                        'structure_note': '5.8S/ITS1/ITS2 boundaries inferred from full-length annotated reference homology; original ITSx call retained'})
            entry.update({'coordinates': row['5.8S'],
                          'minimum_reference_identity': f'{100 * result["identity"]:.3f}',
                          'reference_accessions': result['references']})
            changed += 1
        audit.append(entry)
    raw = final / 'itsx_validation.raw.tsv'
    if not raw.exists():
        shutil.copyfile(table, raw)
    fields = list(rows[0]) if rows else ['contig', 'length', 'SSU', 'ITS1', '5.8S', 'ITS2', 'LSU', 'status', 'structure_method', 'structure_note']
    write_tsv(table, fields, rows)
    write_tsv(evidence_dir / 'five8s_homology.tsv',
              ['contig', 'original_5.8S', 'status', 'coordinates',
               'minimum_reference_identity', 'reference_accessions', 'reason'], audit)
    # Re-extract region FASTAs, including corrected boundaries. This is also
    # necessary after an older run filtered all region FASTAs to empty files.
    regions = {'complete_ITS.fasta': None, 'ITS1.fasta': 'ITS1',
               '5_8S.fasta': '5.8S', 'ITS2.fasta': 'ITS2'}
    for filename, marker in regions.items():
        entries = []
        for row in rows:
            if row['contig'] not in records:
                continue
            span = interval(row.get(marker)) if marker else None
            if marker is None and row.get('status') == 'PASS_complete_ITS':
                left, right = interval(row.get('ITS1')), interval(row.get('ITS2'))
                if left and right:
                    span = (left[0], right[1])
            if span and 1 <= span[0] <= span[1] <= len(records[row['contig']][1]):
                entries.append((row['contig'], records[row['contig']][1][span[0] - 1:span[1]]))
        write_fasta(final / filename, entries)
    return changed


def recover(source, destination, references_path=DEFAULT_REFERENCES):
    source, destination = Path(source).resolve(), Path(destination).resolve()
    if destination.exists():
        raise ValueError(f'Output already exists; choose a new directory: {destination}')
    if source == destination or source in destination.parents or destination in source.parents:
        raise ValueError('Recovery output must be outside the original run directory')
    required = ['itsx_validation.tsv', 'locus_catalog.tsv', 'contig_validation.tsv',
                'ncbi_blast_top_hits.tsv']
    for name in required:
        if not (source / 'final' / name).is_file():
            raise ValueError(f'Missing saved evidence: {source / "final" / name}')
    candidates = source / 'validation' / 'oriented_locus_candidates.fasta'
    if not candidates.is_file():
        raise ValueError(f'Missing unfiltered candidate FASTA: {candidates}')
    records = fasta(candidates)
    if not records:
        raise ValueError('Saved unfiltered candidate FASTA is empty')
    graph_names = {r['contig'] for r in read_tsv(source / 'final' / 'locus_catalog.tsv') if r.get('source') == 'graph_path'}
    if graph_names:
        for name in ['graph_path_summary.tsv', 'junction_support.tsv', 'graph_candidate_paths.fasta']:
            if not (source / 'validation' / 'graph_paths' / name).is_file():
                raise ValueError(f'Missing graph-validation evidence: {name}; do not bypass this check')
    destination.mkdir(parents=True)
    final = destination / 'final'
    final.mkdir()
    validation = destination / 'validation'
    validation.mkdir()
    # Copy reports and sequences, not heavy reads, mappings or assembly work.
    for path in (source / 'final').iterdir():
        if path.is_file() and path.suffix in {'.tsv', '.csv', '.fasta', '.gfa', '.fastg', '.txt', '.log'}:
            shutil.copyfile(path, final / path.name)
    shutil.copyfile(candidates, final / 'oriented_dual_anchor_contigs.fasta')
    for name in ['contigs_vs_18S.tsv', 'contigs_vs_28S.tsv']:
        if (source / 'validation' / name).is_file():
            shutil.copyfile(source / 'validation' / name, validation / name)
    graphs = validation / 'graph_paths'
    graphs.mkdir()
    for name in ['graph_path_summary.tsv', 'junction_support.tsv',
                 'duplicate_native_paths.tsv', 'graph_candidate_paths.fasta']:
        original = source / 'validation' / 'graph_paths' / name
        if original.is_file():
            shutil.copyfile(original, graphs / name)
    settings = {}
    if (source / 'run_summary.txt').is_file():
        for line in (source / 'run_summary.txt').read_text().splitlines():
            key, separator, value = line.partition(': ')
            if separator:
                settings[key] = value
    changed = annotate(destination, references_path)
    from itsme_locus_summary import build_locus_summary
    expected = settings.get('Expected-taxon rescue query', '')
    expected = '' if expected == 'NA' else expected
    build_locus_summary(final, expected,
                        float(settings.get('Taxonomy near-top fraction', '0.95')),
                        int(settings.get('Minimum templates per graph junction', '3')),
                        int(settings.get('Minimum reported locus length', '150')))
    result = {'version': VERSION, 'source': str(source), 'output': str(destination),
              'recovered_5.8S_annotations': changed,
              'reported_loci': len(fasta(final / 'reported_loci.fasta')),
              'reference_sha256': hashlib.sha256(Path(references_path).read_bytes()).hexdigest(),
              'reference_file': str(Path(references_path).resolve()),
              'saved_blast_reused': True, 'assembly_rerun': False,
              'taxonomy_near_top_fraction': settings.get('Taxonomy near-top fraction', '0.95 (legacy default)')}
    (destination / 'annotation_recovery.json').write_text(json.dumps(result, indent=2) + '\n')
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path, help='Native ITSME output directory, containing final/ and validation/')
    parser.add_argument('-o', '--outdir', type=Path, help='New recovery directory; original results remain unchanged')
    parser.add_argument('--references', type=Path, default=DEFAULT_REFERENCES,
                        help='Annotated complete 5.8S reference FASTA (default: bundled sea-star panel)')
    parser.add_argument('--annotate-only', action='store_true', help=argparse.SUPPRESS)
    args = parser.parse_args()
    try:
        if args.annotate_only:
            if args.outdir:
                parser.error('--annotate-only cannot be combined with --outdir')
            print(f'5.8S homology verification recovered {annotate(args.output, args.references)} annotation(s).')
        else:
            if not args.outdir:
                parser.error('Provide -o with a new recovery directory')
            result = recover(args.output, args.outdir, args.references)
            print(f'Reported loci: {result["reported_loci"]}')
            print(f'Locus FASTA: {args.outdir / "final" / "reported_loci.fasta"}')
            print(f'ITS cassette: {args.outdir / "final" / "complete_ITS.fasta"}')
    except (ValueError, OSError) as error:
        parser.exit(1, f'ERROR: {error}\n')


if __name__ == '__main__':
    main()
