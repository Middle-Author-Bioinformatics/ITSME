"""Shared native and saved-run locus reporting; no assembly or mapping."""
import csv
import re
import sys
from pathlib import Path


def cassette_counts(sequence):
    """Count ambiguous positions in the oriented ITS cassette only."""
    if not sequence:
        return {}
    sequence = sequence.upper()
    n = sequence.count('N')
    other = sum(base not in 'ACGTN' for base in sequence)
    return dict(its_n_bp=n, its_other_ambiguous_bp=other, its_ambiguous_bp=n+other,
                its_longest_n_run_bp=max((len(r) for r in re.findall('N+', sequence)), default=0))


def collapse_cassettes(root, master_rows, reported_entries, read_fasta, write_fasta, fields):
    """Group accepted loci after all biological checks. Do not alter path evidence."""
    regions = {name: read_fasta(root / (name + '.fasta'))
               for name in ('complete_ITS', 'ITS1', '5_8S', 'ITS2')}
    representatives = {}
    membership = {}
    for row in master_rows:
        name = row['contig']
        sequence = regions['complete_ITS'].get(name, ('', ''))[1].upper()
        row.update(cassette_counts(sequence))
        # A missing cassette is never evidence of identity.
        membership[name] = representatives.setdefault(sequence, name) if sequence else name

    keep = set(membership.values())
    with (root / 'all_locus_records.tsv').open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(master_rows)
    with (root / 'its_membership.tsv').open('w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['representative', 'member', 'consensus_taxonomy'])
        for row in master_rows:
            member = row['contig']
            writer.writerow([membership[member], member, row['consensus_taxonomy']])

    write_fasta(root / 'all_reported_loci.fasta', reported_entries)
    for region, records in regions.items():
        write_fasta(root / ('all_' + region + '.fasta'), records.values())
        write_fasta(root / (region + '.fasta'),
                    [records[k] for k in membership if k in keep and k in records])
    lineages = {}
    for row in master_rows:
        lineages.setdefault(membership[row['contig']], set()).add(row['consensus_taxonomy'])
    concise = []
    for row in master_rows:
        name = row['contig']
        if name in keep:
            if len(lineages[name]) > 1:
                row = dict(row, taxonomy_status='mixed_source_taxonomy', consensus_taxonomy='NA')
            concise.append(row)
    return concise, [(h, seq) for h, seq in reported_entries if h.split()[0] in keep]


def build_locus_summary(root, expected="", near_top_fraction=0.95, min_junction_reads=3, min_report_length=150):
    root = Path(root)
    expected = expected.strip()
    ranks = ('domain','kingdom','phylum','class','order','family','genus','species')

    def rows(path):
        if not path.exists() or path.stat().st_size == 0:
            return []
        with path.open() as handle:
            return list(csv.DictReader(handle, delimiter='\t'))

    def region_length(value):
        m = re.fullmatch(r'(\d+)-(\d+)', value or '')
        return str(abs(int(m.group(2)) - int(m.group(1))) + 1) if m else 'NA'

    def resolved(value):
        return bool(value and value not in {'NA', 'N/A', 'Unclassified', 'unclassified'})

    layout = {r['contig']: r for r in rows(root / 'contig_validation.tsv')}
    itsx = {r['contig']: r for r in rows(root / 'itsx_validation.tsv')}
    catalog = {r['contig']: r for r in rows(root / 'locus_catalog.tsv')}

    def best_anchor_coordinates(path):
        """Return the best query-coordinate interval for each native contig."""
        result = {}
        if not path.exists() or path.stat().st_size == 0:
            return result
        with path.open() as handle:
            for line in handle:
                fields = line.rstrip('\n').split('\t')
                if len(fields) < 13:
                    continue
                try:
                    start, end = int(fields[2]), int(fields[3])
                    bitscore = float(fields[12])
                except ValueError:
                    continue
                query = fields[0]
                if query not in result or bitscore > result[query][0]:
                    result[query] = (bitscore, f'{min(start, end)}-{max(start, end)}')
        return {query: value[1] for query, value in result.items()}

    ssu_anchor_coordinates = best_anchor_coordinates(
        root.parent / 'validation' / 'contigs_vs_18S.tsv')
    lsu_anchor_coordinates = best_anchor_coordinates(
        root.parent / 'validation' / 'contigs_vs_28S.tsv')
    coverage = {}
    for r in rows(root / 'readback_coverage.tsv'):
        key = r.get('#rname') or r.get('rname')
        if key:
            coverage[key] = r

    all_hits = rows(root / 'ncbi_blast_top_hits.tsv')
    best, grouped = {}, {}
    for row in all_hits:
        grouped.setdefault((row['query'], row['marker']), []).append(row)
        if row['rank'] == '1':
            best[(row['query'], row['marker'])] = row

    def hit(contig, marker, field):
        return best.get((contig, marker), {}).get(field, 'NA') or 'NA'

    def marker_consensus(contig, marker):
        marker_hits = grouped.get((contig, marker), [])
        if not marker_hits:
            return {rank: 'NA' for rank in ranks}, 0
        top_bitscore = max(float(row['bitscore']) for row in marker_hits)
        selected = [row for row in marker_hits
                    if float(row['bitscore']) >= top_bitscore * near_top_fraction]
        consensus = {rank: 'NA' for rank in ranks}
        for rank in ranks:
            values = {row[rank].strip() for row in selected if resolved(row.get(rank, ''))}
            if not values:
                continue
            if len(values) != 1:
                break
            consensus[rank] = values.pop()
        return consensus, len(selected)

    def lineage_text(consensus):
        values = [consensus[rank] for rank in ranks if resolved(consensus.get(rank, ''))]
        return '; '.join(values) if values else 'NA'

    def locus_consensus(ssu, lsu):
        consensus = {rank: 'NA' for rank in ranks}
        for rank in ranks:
            left, right = ssu.get(rank, 'NA'), lsu.get(rank, 'NA')
            if not resolved(left) or not resolved(right):
                continue
            if left.casefold() != right.casefold():
                break
            consensus[rank] = left
        return consensus

    def component_conflict_rank(ssu, lsu, tested_ranks=('domain','kingdom','phylum')):
        """Return the first resolved SSU/LSU disagreement at phylum or above."""
        return next((rank for rank in tested_ranks
                     if resolved(ssu.get(rank, 'NA')) and
                     resolved(lsu.get(rank, 'NA')) and
                     ssu[rank].casefold() != lsu[rank].casefold()), None)

    def taxonomy_result(contig, locus_type):
        ssu, ssu_n = marker_consensus(contig, 'SSU')
        its, its_n = marker_consensus(contig, 'ITS')
        lsu, lsu_n = marker_consensus(contig, 'LSU')
        if locus_type == 'PARTIAL_18S':
            combined = ssu
        elif locus_type == 'PARTIAL_28S':
            combined = lsu
        else:
            combined = locus_consensus(ssu, lsu)
        ssu_phylum, lsu_phylum = ssu.get('phylum', 'NA'), lsu.get('phylum', 'NA')
        conflict_rank = component_conflict_rank(ssu, lsu)

        note = ''
        if locus_type in {'PARTIAL_18S', 'PARTIAL_28S'}:
            marker = ssu if locus_type == 'PARTIAL_18S' else lsu
            marker_name = 'SSU' if locus_type == 'PARTIAL_18S' else 'LSU'
            if not resolved(marker.get('phylum', 'NA')):
                status = 'UNRESOLVED'
                note = f'{marker_name}-only locus was unresolved at phylum'
            else:
                status = 'PARTIAL_taxonomically_assigned'
        elif conflict_rank:
            status = 'CHIMERA'
            note = (f'SSU {conflict_rank} {ssu.get(conflict_rank, "NA")} conflicts '
                    f'with LSU {conflict_rank} {lsu.get(conflict_rank, "NA")}')
        elif not resolved(ssu_phylum) or not resolved(lsu_phylum):
            status = 'UNRESOLVED'
            note = 'SSU or LSU consensus was unresolved at phylum'
        else:
            status = 'PASS_taxonomically_coherent'

        component_taxonomies = 'NA'
        if status == 'CHIMERA':
            component_taxonomies = (f'SSU={lineage_text(ssu)} | '
                                    f'LSU={lineage_text(lsu)}')

        return {
            'taxonomy_status': status,
            'conflict_rank': conflict_rank or 'NA',
            **{f'consensus_{rank}': combined[rank] for rank in ranks},
            'consensus_taxonomy': lineage_text(combined),
            'component_taxonomies': component_taxonomies,
            'SSU_consensus_taxonomy': lineage_text(ssu),
            'ITS_consensus_taxonomy': lineage_text(its),
            'LSU_consensus_taxonomy': lineage_text(lsu),
            'SSU_near_top_hits': str(ssu_n),
            'ITS_near_top_hits': str(its_n),
            'LSU_near_top_hits': str(lsu_n),
            'validation_note': note or 'NA'
        }

    taxonomy_fields = ['contig','locus_type','taxonomy_status','conflict_rank',
                       *[f'consensus_{rank}' for rank in ranks],
                       'consensus_taxonomy','component_taxonomies','SSU_consensus_taxonomy',
                       'ITS_consensus_taxonomy','LSU_consensus_taxonomy',
                       'SSU_near_top_hits','ITS_near_top_hits','LSU_near_top_hits',
                       'validation_note']
    taxonomy = {contig: taxonomy_result(contig, row.get('locus_type', 'NA'))
                for contig, row in catalog.items()}
    with (root / 'taxonomy_validation.tsv').open('w', newline='') as handle:
        out = csv.DictWriter(handle, fieldnames=taxonomy_fields, delimiter='\t', lineterminator='\n')
        out.writeheader()
        for contig in sorted(taxonomy):
            out.writerow({'contig': contig,
                          'locus_type': catalog[contig].get('locus_type', 'NA'),
                          **taxonomy[contig]})

    detailed_fields = ['contig','contig_length','locus_type','source','orientation','layout_status','structure_status',
              'structure_method','structure_note',
              'SSU_coordinates','SSU_bp','ITS1_coordinates','ITS1_bp','5.8S_coordinates','5.8S_bp',
              'ITS2_coordinates','ITS2_bp','LSU_coordinates','LSU_bp',
              '18S_anchor_identity','28S_anchor_identity','readback_coverage_percent','readback_mean_depth',
              'readback_mean_mapq','unique_mapped_reads','unique_coverage_percent',
              'unique_mean_depth','taxonomy_status',
              'conflict_rank',
              *[f'consensus_{rank}' for rank in ranks],
              'consensus_taxonomy','component_taxonomies','SSU_consensus_taxonomy','ITS_consensus_taxonomy',
              'LSU_consensus_taxonomy','SSU_near_top_hits','ITS_near_top_hits',
              'LSU_near_top_hits','validation_note']
    for marker in ('SSU','ITS','LSU'):
        detailed_fields += [f'{marker}_top_accession',f'{marker}_top_scientific_name',
                   f'{marker}_top_domain',f'{marker}_top_kingdom',f'{marker}_top_phylum',
                   f'{marker}_top_class',f'{marker}_top_order',f'{marker}_top_family',
                   f'{marker}_top_genus',f'{marker}_top_species',
                   f'{marker}_top_identity',f'{marker}_top_aligned_bp',
                   f'{marker}_top_query_coverage',f'{marker}_top_evalue',
                   f'{marker}_top_bitscore',f'{marker}_top_title']

    with (root / 'rrna_locus_summary.tsv').open('w', newline='') as handle:
        out = csv.DictWriter(handle, fieldnames=detailed_fields, delimiter='\t', lineterminator='\n')
        out.writeheader()
        support = {r['contig']: r for r in rows(root / 'contig_support.tsv')}
        for contig in sorted(catalog):
            x, l, c = itsx.get(contig, {}), layout.get(contig, {}), coverage.get(contig, {})
            candidate, p = catalog[contig], support.get(contig, {})
            row = {'contig':contig, 'contig_length':candidate.get('length_bp', x.get('length','NA')),
                   'locus_type':candidate.get('locus_type','NA'),
                   'source':candidate.get('source','NA'),
                   'orientation':l.get('orientation','NA'), 'layout_status':l.get('layout_status','NA'),
                   'structure_status':x.get('status',candidate.get('locus_type','NA')),
                   'structure_method':x.get('structure_method','ITSx'),
                   'structure_note':x.get('structure_note','NA'),
                   '18S_anchor_identity':l.get('18S_identity','NA'),
                   '28S_anchor_identity':l.get('28S_identity','NA'),
                   'readback_coverage_percent':c.get('coverage','NA'),
                   'readback_mean_depth':c.get('meandepth','NA'),
                   'readback_mean_mapq':c.get('meanmapq','NA'),
                   'unique_mapped_reads':p.get('unique_mapped_reads','NA'),
                   'unique_coverage_percent':p.get('unique_coverage_percent','NA'),
                   'unique_mean_depth':p.get('unique_mean_depth','NA')}
            for marker in ('SSU','ITS1','5.8S','ITS2','LSU'):
                row[f'{marker}_coordinates'] = x.get(marker, 'NA')
                row[f'{marker}_bp'] = region_length(x.get(marker, ''))
            row.update(taxonomy[contig])
            for marker in ('SSU','ITS','LSU'):
                mapping = {'accession':'accession','scientific_name':'scientific_names',
                           'domain':'domain','kingdom':'kingdom','phylum':'phylum',
                           'class':'class','order':'order','family':'family',
                           'genus':'genus','species':'species',
                           'identity':'percent_identity','aligned_bp':'aligned_bp',
                           'query_coverage':'query_coverage_hsp','evalue':'evalue',
                           'bitscore':'bitscore','title':'title'}
                for suffix, source in mapping.items():
                    row[f'{marker}_top_{suffix}'] = hit(contig, marker, source)
            out.writerow(row)

    def fasta_records(path):
        records, name, description, sequence = {}, None, '', []
        if not path.exists() or path.stat().st_size == 0:
            return records
        with path.open() as handle:
            for line in handle:
                line = line.rstrip('\n')
                if line.startswith('>'):
                    if name is not None:
                        records[name] = (description, ''.join(sequence))
                    description = line[1:]
                    name = description.split()[0]
                    sequence = []
                elif name is not None:
                    sequence.append(line.strip())
            if name is not None:
                records[name] = (description, ''.join(sequence))
        return records

    def write_fasta(path, entries):
        with path.open('w') as handle:
            for header, sequence in entries:
                handle.write(f'>{header}\n')
                for start in range(0, len(sequence), 80):
                    handle.write(sequence[start:start + 80] + '\n')

    # Graph paths are internal candidates until they pass structural, junction, and
    # SSU/LSU concordance checks. Every enumerated path remains under validation/.
    graph_dir = root.parent / 'validation' / 'graph_paths'
    path_summary = {r['path_id']: r for r in rows(graph_dir / 'graph_path_summary.tsv')}
    junction_support = {r['path_id']: r for r in rows(graph_dir / 'junction_support.tsv')}
    duplicate_native = {r['path_id']: r for r in rows(graph_dir / 'duplicate_native_paths.tsv')}
    oriented_records = fasta_records(root / 'oriented_dual_anchor_contigs.fasta')
    native_candidate_records = fasta_records(root / 'rrna_candidate_contigs.fasta')
    raw_path_records = fasta_records(graph_dir / 'graph_candidate_paths.fasta')

    path_decisions = {}
    accepted_paths = []
    for path_id in sorted(path_summary):
        summary = path_summary[path_id]
        decision = {
            'path_id': path_id,
            'promoted_locus': 'NA',
            'length_bp': summary.get('length_bp', 'NA'),
            'node_count': summary.get('node_count', 'NA'),
            'junction_count': 'NA',
            'supported_junctions': 'NA',
            'minimum_junction_spanning_templates': 'NA',
            'SSU_phylum': 'NA',
            'ITS_phylum': 'NA',
            'LSU_phylum': 'NA',
            'SSU_taxonomy': 'NA',
            'LSU_taxonomy': 'NA',
            'path_status': 'UNRESOLVED_PATH',
            'consensus_taxonomy': 'NA',
            'reason': 'path was not evaluated',
            'conflict_rank': 'NA',
        }
        if path_id in duplicate_native:
            decision['path_status'] = 'DUPLICATE_NATIVE_CONTIG'
            decision['reason'] = ('exact sequence duplicate of ' +
                                  duplicate_native[path_id]['duplicate_native_contig'])
            path_decisions[path_id] = decision
            continue
        if path_id not in catalog:
            decision['path_status'] = 'FAIL_NOT_ANALYZED'
            decision['reason'] = 'path was absent from the analysis candidate set'
            path_decisions[path_id] = decision
            continue
        if int(summary.get('length_bp', '0') or 0) < min_report_length:
            decision['path_status'] = 'BELOW_REPORT_LENGTH'
            decision['reason'] = f'path was shorter than {min_report_length} bp'
            path_decisions[path_id] = decision
            continue

        path_layout = layout.get(path_id, {}).get('layout_status', 'NA')
        structure = itsx.get(path_id, {}).get('status', 'NA')
        support = junction_support.get(path_id, {})
        junction_count = int(support.get('junction_count', '0') or 0)
        minimum_support_text = support.get('minimum_junction_spanning_templates', 'NA') or 'NA'
        minimum_support = (None if minimum_support_text == 'NA'
                           else int(minimum_support_text))
        ssu, _ = marker_consensus(path_id, 'SSU')
        its, _ = marker_consensus(path_id, 'ITS')
        lsu, _ = marker_consensus(path_id, 'LSU')
        ssu_phylum = ssu.get('phylum', 'NA')
        its_phylum = its.get('phylum', 'NA')
        lsu_phylum = lsu.get('phylum', 'NA')
        conflict_rank = component_conflict_rank(ssu, lsu)
        decision.update({
            'junction_count': str(junction_count),
            'supported_junctions': support.get('supported_junctions', 'NA') or 'NA',
            'minimum_junction_spanning_templates': minimum_support_text,
            'SSU_phylum': ssu_phylum,
            'ITS_phylum': its_phylum,
            'LSU_phylum': lsu_phylum,
            'SSU_taxonomy': lineage_text(ssu),
            'LSU_taxonomy': lineage_text(lsu),
            'consensus_taxonomy': taxonomy[path_id]['consensus_taxonomy'],
            'conflict_rank': conflict_rank or 'NA',
        })

        if path_layout != 'PASS_dual_anchor':
            decision['path_status'] = 'FAIL_ANCHOR_LAYOUT'
            decision['reason'] = f'anchor layout status was {path_layout}'
        elif structure != 'PASS_complete_ITS':
            decision['path_status'] = 'FAIL_STRUCTURE'
            decision['reason'] = f'ITSx structure status was {structure}'
        elif (int(summary.get('node_count', '1') or 1) > 1 and
              (path_id not in junction_support or
               junction_count < int(summary['node_count']) - 1)):
            decision['path_status'] = 'FAIL_NO_JUNCTION_READBACK'
            decision['reason'] = 'junction support did not cover every graph join'
        elif junction_count > 0 and minimum_support is None:
            decision['path_status'] = 'FAIL_NO_JUNCTION_READBACK'
            decision['reason'] = 'junction support was unavailable'
        elif (junction_count > 0 and minimum_support is not None and
              minimum_support < min_junction_reads):
            decision['path_status'] = 'FAIL_UNSUPPORTED_JUNCTION'
            decision['reason'] = (f'minimum junction support {minimum_support} was below '
                                  f'{min_junction_reads} templates')
        elif conflict_rank:
            decision['path_status'] = 'CHIMERA'
            decision['reason'] = (f'conflict at {conflict_rank}; '
                                  f'SSU={lineage_text(ssu)}; '
                                  f'LSU={lineage_text(lsu)}')
        elif not resolved(ssu_phylum) or not resolved(lsu_phylum):
            decision['path_status'] = 'TENTATIVE_COMPLETE_UNRESOLVED'
            decision['reason'] = ('structurally complete and junction-supported; '
                                  'SSU or LSU taxonomy was unresolved at phylum')
            accepted_paths.append(path_id)
        else:
            lower_conflict = next((rank for rank in ('class','order','family','genus','species')
                                   if resolved(ssu.get(rank, 'NA')) and
                                   resolved(lsu.get(rank, 'NA')) and
                                   ssu[rank].casefold() != lsu[rank].casefold()), None)
            if resolved(its_phylum) and its_phylum.casefold() != ssu_phylum.casefold():
                decision['path_status'] = 'WARN_ITS_CONFLICT'
                decision['reason'] = (f'SSU/LSU agree on {ssu_phylum}; '
                                      f'ITS suggests {its_phylum}')
            elif lower_conflict:
                decision['path_status'] = 'WARN_LOWER_RANK_CONFLICT'
                decision['reason'] = (f'SSU and LSU agree at phylum but differ at '
                                      f'{lower_conflict}')
            elif resolved(its_phylum):
                decision['path_status'] = 'PASS_CONCORDANT_ITS_SUPPORTED'
                decision['reason'] = 'SSU, LSU, and ITS agree at phylum'
            else:
                decision['path_status'] = 'PASS_CONCORDANT_PATH'
                decision['reason'] = 'SSU and LSU agree at phylum; ITS unresolved'
            accepted_paths.append(path_id)
        path_decisions[path_id] = decision

    # Preserve sequence differences among validated graph paths, including paths
    # with identical taxonomy. A taxonomic name is not a haplotype identifier.
    # Collapse only identical oriented sequences within the same consensus lineage.
    taxonomy_groups = {}
    for path_id in accepted_paths:
        consensus = taxonomy[path_id]['consensus_taxonomy']
        # Do not collapse unresolved tentative paths merely because their shallow
        # consensus stops at Eukaryota or Metazoa. That would hide real variants.
        key = (f'__{path_id}' if
               path_decisions[path_id]['path_status'] == 'TENTATIVE_COMPLETE_UNRESOLVED'
               else ((consensus.casefold(), oriented_records[path_id][1])
                     if resolved(consensus) and path_id in oriented_records else f'__{path_id}'))
        taxonomy_groups.setdefault(key, []).append(path_id)

    representative_paths = []
    collapsed_to = {}
    for path_ids in taxonomy_groups.values():
        representative = sorted(
            path_ids,
            key=lambda path_id: (-int(path_summary[path_id].get('length_bp', '0') or 0),
                                 path_id),
        )[0]
        representative_paths.append(representative)
        for path_id in path_ids:
            if path_id != representative:
                collapsed_to[path_id] = representative

    accepted_paths = sorted(representative_paths)
    promoted = {path_id: f'ITSME_LOCUS_{number:06d}'
                for number, path_id in enumerate(accepted_paths, 1)}
    for path_id, promoted_id in promoted.items():
        path_decisions[path_id]['promoted_locus'] = promoted_id
    for path_id, representative in collapsed_to.items():
        path_decisions[path_id]['promoted_locus'] = promoted[representative]
        path_decisions[path_id]['path_status'] = 'COLLAPSED_SAME_TAXONOMY'
        path_decisions[path_id]['reason'] = (
            f'identical oriented sequence and consensus taxonomy as {representative}; duplicate retained in validation')

    path_fields = ['path_id','promoted_locus','length_bp','node_count','junction_count',
                   'supported_junctions','minimum_junction_spanning_templates',
                   'SSU_phylum','ITS_phylum','LSU_phylum','SSU_taxonomy','LSU_taxonomy','path_status',
                   'consensus_taxonomy','reason','conflict_rank']
    with (root / 'graph_locus_validation.tsv').open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=path_fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for path_id in sorted(path_decisions):
            writer.writerow(path_decisions[path_id])

    with (root / 'locus_source_map.tsv').open('w', newline='') as handle:
        fields = ['locus','source_path','node_path','path_status']
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for path_id in sorted(set(accepted_paths) | set(collapsed_to)):
            representative = collapsed_to.get(path_id, path_id)
            writer.writerow({'locus': promoted[representative], 'source_path': path_id,
                             'node_path': path_summary[path_id].get('node_path', 'NA'),
                             'path_status': path_decisions[path_id]['path_status']})

    reconstructed_entries = []
    for path_id in accepted_paths:
        if path_id not in oriented_records:
            continue
        _, sequence = oriented_records[path_id]
        decision = path_decisions[path_id]
        reconstructed_entries.append((
            f'{promoted[path_id]} source_path={path_id} '
            f'path_status={decision["path_status"]}', sequence))
    write_fasta(root / 'reconstructed_graph_loci.fasta', reconstructed_entries)

    rejected_entries = []
    for path_id in sorted(path_summary):
        if path_id in promoted or path_id in collapsed_to or path_id not in raw_path_records:
            continue
        _, sequence = raw_path_records[path_id]
        rejected_entries.append((
            f'{path_id} path_status={path_decisions[path_id]["path_status"]}', sequence))
    write_fasta(graph_dir / 'rejected_graph_paths.fasta', rejected_entries)
    # Keep rejected, nonchimeric graph candidates visible without labelling them
    # complete or bypassing their validation failures.
    write_fasta(root / 'unvalidated_graph_loci.fasta',
                [(header, sequence) for header, sequence in rejected_entries
                 if path_decisions[header.split()[0]]['path_status'] not in
                 {'CHIMERA', 'DUPLICATE_NATIVE_CONTIG', 'BELOW_REPORT_LENGTH'}])

    collapsed_entries = []
    for path_id, representative in sorted(collapsed_to.items()):
        if path_id not in raw_path_records:
            continue
        _, sequence = raw_path_records[path_id]
        collapsed_entries.append((
            f'{path_id} representative={promoted[representative]} '
            f'path_status=COLLAPSED_SAME_TAXONOMY', sequence))
    write_fasta(graph_dir / 'collapsed_same_taxonomy_paths.fasta', collapsed_entries)

    # Chimeras that conflict at domain, kingdom, or phylum are excluded from the
    # concise biological outputs but retained here with both component assignments.
    chimera_entries, chimera_rows = [], []
    for contig, (description, sequence) in oriented_records.items():
        source = catalog.get(contig, {}).get('source', 'NA')
        is_chimera = taxonomy.get(contig, {}).get('taxonomy_status') == 'CHIMERA'
        if source == 'graph_path':
            is_chimera = path_decisions.get(contig, {}).get('path_status') == 'CHIMERA'
        if not is_chimera:
            continue
        tax = taxonomy[contig]
        chimera_entries.append((
            f'{description} taxonomy_status=CHIMERA '
            f'conflict_rank={tax.get("conflict_rank", "NA")}', sequence))
        chimera_rows.append({
            'sequence_id': contig,
            'source': source,
            'length_bp': str(len(sequence)),
            'conflict_rank': tax.get('conflict_rank', 'NA'),
            'SSU_taxonomy': tax.get('SSU_consensus_taxonomy', 'NA'),
            'LSU_taxonomy': tax.get('LSU_consensus_taxonomy', 'NA'),
        })
    write_fasta(root / 'taxonomic_chimeras.fasta', chimera_entries)
    with (root / 'taxonomic_chimeras.tsv').open('w', newline='') as handle:
        fields = ['sequence_id','source','length_bp','conflict_rank',
                  'SSU_taxonomy','LSU_taxonomy']
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(chimera_rows)

    # Retain the unfiltered oriented analysis set for complete auditability, then
    # make the final FASTA contain nonchimeric native assemblies plus promoted graph loci.
    write_fasta(root.parent / 'validation' / 'oriented_locus_candidates.fasta',
                [(description, sequence) for description, sequence in oriented_records.values()])
    final_oriented = []
    for contig, (description, sequence) in oriented_records.items():
        source = catalog.get(contig, {}).get('source', 'NA')
        if (source == 'spades_contig' and
                taxonomy.get(contig, {}).get('taxonomy_status') != 'CHIMERA'):
            final_oriented.append((description, sequence))
        elif contig in promoted:
            final_oriented.append((
                f'{promoted[contig]} source_path={contig} '
                f'path_status={path_decisions[contig]["path_status"]}', sequence))
    write_fasta(root / 'oriented_dual_anchor_contigs.fasta', final_oriented)
    write_fasta(root / 'rrna_dual_anchor_contigs.fasta', final_oriented)
    with (root / 'dual_anchor_contig_names.txt').open('w') as handle:
        for description, _ in final_oriented:
            handle.write(description.split()[0] + '\n')

    # The whole-locus FASTA contains complete native loci and accepted reconstructed
    # graph loci. Exact sequence duplicates are collapsed in favor of native contigs.
    complete_locus_entries, complete_sequences = [], set()
    for contig, (description, sequence) in oriented_records.items():
        source = catalog.get(contig, {}).get('source', 'NA')
        if (source != 'spades_contig' or
                itsx.get(contig, {}).get('status') != 'PASS_complete_ITS' or
                taxonomy.get(contig, {}).get('taxonomy_status') == 'CHIMERA'):
            continue
        complete_locus_entries.append((description, sequence))
        complete_sequences.add(sequence)
    for header, sequence in reconstructed_entries:
        if sequence not in complete_sequences:
            complete_locus_entries.append((header, sequence))
            complete_sequences.add(sequence)
    write_fasta(root / 'complete_rDNA_loci.fasta', complete_locus_entries)

    # ITSx was intentionally run on every candidate. Final region FASTAs exclude
    # upper-rank chimeras and retain only taxonomically promoted graph paths.
    for filename in ('complete_ITS.fasta','ITS1.fasta','5_8S.fasta','ITS2.fasta'):
        region_records = fasta_records(root / filename)
        entries = []
        for contig, (description, sequence) in region_records.items():
            source = catalog.get(contig, {}).get('source', 'NA')
            if (source == 'spades_contig' and
                    taxonomy.get(contig, {}).get('taxonomy_status') != 'CHIMERA'):
                entries.append((description, sequence))
            elif contig in promoted:
                entries.append((f'{promoted[contig]} source_path={contig}', sequence))
        write_fasta(root / filename, entries)

    # Keep the master summary focused on complete ITS-containing loci. Incomplete
    # nonchimeric candidates are reported separately in partials.csv/partials.tsv.
    # Upper-rank chimeras remain excluded from both and are retained separately.
    master_fields = ['contig','locus_type','length_bp','SSU_coordinates',
                     'ITS1_coordinates','5.8S_coordinates','ITS2_coordinates',
                     'LSU_coordinates','mean_depth','taxonomy_status',
                     'consensus_taxonomy',
                     'its_n_bp', 'its_other_ambiguous_bp', 'its_ambiguous_bp', 'its_longest_n_run_bp']
    master_rows, partial_rows, reported_entries = [], [], []
    for contig in sorted(catalog):
        x, c, tax = itsx.get(contig, {}), coverage.get(contig, {}), taxonomy[contig]
        candidate = catalog[contig]
        if int(candidate.get('length_bp', '0') or 0) < min_report_length:
            continue
        source = candidate.get('source', 'NA')
        if source == 'graph_path' and contig not in promoted:
            continue
        if tax['taxonomy_status'] == 'CHIMERA':
            continue
        report_name = promoted.get(contig, contig)
        report_type = ('RECONSTRUCTED_GRAPH_LOCUS' if source == 'graph_path'
                       else candidate.get('locus_type','NA'))
        structurally_complete = x.get('status') == 'PASS_complete_ITS'
        if (structurally_complete and
                report_type not in {'COMPLETE_DUAL_ANCHOR', 'RECONSTRUCTED_GRAPH_LOCUS'}):
            report_type = 'TENTATIVE_COMPLETE'
        coordinates = {
            'SSU': x.get('SSU', ssu_anchor_coordinates.get(contig, 'NA')),
            'ITS1': x.get('ITS1', 'NA'),
            '5.8S': x.get('5.8S', 'NA'),
            'ITS2': x.get('ITS2', 'NA'),
            'LSU': x.get('LSU', lsu_anchor_coordinates.get(contig, 'NA')),
        }
        header_depth = 'NA'
        match = re.search(r'_cov_([0-9.]+)', contig)
        if match:
            header_depth = match.group(1)
        master_row = {
            'contig': report_name, 'locus_type':report_type,
            'length_bp': candidate.get('length_bp',x.get('length','NA')),
            'SSU_coordinates': coordinates['SSU'],
            'ITS1_coordinates': coordinates['ITS1'],
            '5.8S_coordinates': coordinates['5.8S'],
            'ITS2_coordinates': coordinates['ITS2'],
            'LSU_coordinates': coordinates['LSU'],
            'mean_depth': c.get('meandepth',header_depth),
            'taxonomy_status': tax['taxonomy_status'],
            'consensus_taxonomy': tax['consensus_taxonomy']
        }
        is_complete = structurally_complete
        if is_complete:
            master_rows.append(master_row)
            sequence_record = (oriented_records.get(contig) or
                               native_candidate_records.get(contig))
            if sequence_record:
                _, sequence = sequence_record
                annotation = ' '.join(
                    f'{field}={master_row[field]}'
                    for field in ('locus_type','SSU_coordinates','ITS1_coordinates',
                                  '5.8S_coordinates','ITS2_coordinates','LSU_coordinates',
                                  'taxonomy_status'))
                reported_entries.append((f'{report_name} {annotation}', sequence))
        else:
            partial_rows.append(master_row)

    master_rows, reported_entries = collapse_cassettes(
        root, master_rows, reported_entries, fasta_records, write_fasta, master_fields)
    write_fasta(root / 'reported_loci.fasta', reported_entries)

    with (root / 'master_summary.tsv').open('w', newline='') as destination:
        writer = csv.DictWriter(destination, fieldnames=master_fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(master_rows)
    with (root.parent / 'master_summary.csv').open('w', newline='') as destination:
        writer = csv.DictWriter(destination, fieldnames=master_fields, lineterminator='\n')
        writer.writeheader()
        writer.writerows(master_rows)
    with (root / 'partials.tsv').open('w', newline='') as destination:
        writer = csv.DictWriter(destination, fieldnames=master_fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(partial_rows)
    with (root.parent / 'partials.csv').open('w', newline='') as destination:
        writer = csv.DictWriter(destination, fieldnames=master_fields, lineterminator='\n')
        writer.writeheader()
        writer.writerows(partial_rows)


if __name__ == "__main__":
    build_locus_summary(Path(sys.argv[1]), sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]))
