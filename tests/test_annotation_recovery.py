"""Exercise reference verification and the actual saved-run reporting path."""
import csv
import hashlib
from pathlib import Path
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from recover_its_annotation import (DEFAULT_REFERENCES, fasta, read_tsv, recover,
                                    verify_five8s, write_fasta, write_tsv)


def fixture(tmp_path, nodes=1, supported=0, chimera=False, missing_gene=False):
    source = tmp_path / 'native'
    final = source / 'final'; final.mkdir(parents=True)
    validation = source / 'validation'; validation.mkdir()
    graph = validation / 'graph_paths'; graph.mkdir()
    name = 'ITSME_BIN_001_PATH_000001'
    gene = next(iter(fasta(DEFAULT_REFERENCES).values()))[1]
    seq = 'A'*220 + 'C'*200 + (('C'*len(gene)) if missing_gene else gene) + 'G'*200 + 'T'*400
    start, end = 421, 420 + len(gene)
    row = dict(contig=name, length=str(len(seq)), SSU='1-220', ITS1='221-426',
               **{'5.8S': 'No end'}, ITS2=f'471-{end+200}', LSU=f'{end+201}-{len(seq)}', status='PARTIAL_ITS')
    write_tsv(final/'itsx_validation.tsv', list(row), [row])
    catalog = dict(contig=name, source='graph_path', locus_type='COMPLETE_DUAL_ANCHOR', length_bp=str(len(seq)))
    write_tsv(final/'locus_catalog.tsv', list(catalog), [catalog])
    layout = dict(contig=name, layout_status='PASS_dual_anchor', orientation='forward')
    write_tsv(final/'contig_validation.tsv', list(layout), [layout])
    records = [(name, seq)]
    write_fasta(validation/'oriented_locus_candidates.fasta', records)
    write_fasta(graph/'graph_candidate_paths.fasta', records)
    (final/'oriented_dual_anchor_contigs.fasta').write_text('')
    summary = dict(path_id=name, length_bp=str(len(seq)), node_count=str(nodes), node_path='1+', path_status='candidate')
    write_tsv(graph/'graph_path_summary.tsv', list(summary), [summary])
    support = dict(path_id=name, junction_count=str(nodes-1), supported_junctions=str(nodes-1 if supported>=3 else 0),
                   minimum_junction_spanning_templates=str(supported) if nodes>1 else 'NA')
    write_tsv(graph/'junction_support.tsv', list(support), [support])
    hits=[]
    for marker in ['SSU','ITS','LSU']:
        phylum = 'Mollusca' if chimera and marker=='LSU' else 'Echinodermata'
        hits.append(dict(query=name, marker=marker, rank='1', bitscore='1000',
                         domain='Eukaryota', kingdom='Metazoa', phylum=phylum,
                         **{'class':'Asteroidea'}, order='NA', family='NA', genus='NA', species='NA'))
    write_tsv(final/'ncbi_blast_top_hits.tsv', list(hits[0]), hits)
    (source/'run_summary.txt').write_text('Minimum templates per graph junction: 3\nMinimum reported locus length: 150\n')
    return source, seq, row, (start, end)


def test_recovery_rebuilds_locus_and_all_regions_without_changing_original(tmp_path):
    source, seq, row, span = fixture(tmp_path)
    before = {str(p.relative_to(source)): hashlib.sha256(p.read_bytes()).hexdigest()
              for p in source.rglob('*') if p.is_file()}
    output = tmp_path/'recovered'
    result = recover(source, output)
    assert result['reported_loci'] == result['recovered_5.8S_annotations'] == 1
    assert next(iter(fasta(output/'final/reported_loci.fasta').values()))[1] == seq
    assert next(iter(fasta(output/'final/5_8S.fasta').values()))[1] == seq[span[0]-1:span[1]]
    fixed = read_tsv(output/'final/itsx_validation.tsv')[0]
    assert fixed['5.8S'] == f'{span[0]}-{span[1]}'
    assert fixed['ITS1'] == f'221-{span[0]-1}'
    assert fixed['ITS2'] == f'{span[1]+1}-{span[1]+200}'
    assert fixed['structure_method'] == '5.8S_reference_homology'
    assert read_tsv(output/'final/itsx_validation.raw.tsv')[0]['5.8S'] == 'No end'
    assert read_tsv(output/'final/rrna_locus_summary.tsv')[0]['structure_method'] == '5.8S_reference_homology'
    assert before == {str(p.relative_to(source)): hashlib.sha256(p.read_bytes()).hexdigest()
                      for p in source.rglob('*') if p.is_file()}


@pytest.mark.parametrize('options,reason', [
    ({'missing_gene': True}, 'FAIL_STRUCTURE'),
    ({'nodes':2,'supported':0}, 'FAIL_UNSUPPORTED_JUNCTION'),
    ({'chimera':True}, 'CHIMERA'),
])
def test_homology_does_not_bypass_missing_gene_junction_or_chimera_checks(tmp_path, options, reason):
    source, *_ = fixture(tmp_path, **options)
    output = tmp_path/'recovered'
    assert recover(source, output)['reported_loci'] == 0
    assert read_tsv(output/'final/graph_locus_validation.tsv')[0]['path_status'] == reason
    if reason != 'CHIMERA':
        assert fasta(output/'final/unvalidated_graph_loci.fasta')


def test_missing_join_evidence_cannot_silently_pass(tmp_path):
    source, *_ = fixture(tmp_path, nodes=2, supported=5)
    path = source/'validation/graph_paths/junction_support.tsv'
    path.write_text(path.read_text().splitlines()[0]+'\n')
    output=tmp_path/'recovered'
    assert recover(source, output)['reported_loci'] == 0
    assert read_tsv(output/'final/graph_locus_validation.tsv')[0]['path_status'] == 'FAIL_NO_JUNCTION_READBACK'


def test_ambiguous_missing_and_repeated_gene_placements_are_not_rescued(tmp_path):
    source, seq, row, span = fixture(tmp_path)
    refs = fasta(DEFAULT_REFERENCES)
    assert verify_five8s(seq, row, refs)[0]
    ambiguous = seq[:span[0]+20]+'N'+seq[span[0]+21:]
    assert verify_five8s(ambiguous, row, refs)[0] is None
    repeated = seq[:span[1]] + seq[span[0]-1:span[1]] + seq[span[1]:]
    changed = dict(row, ITS2=f'471-{span[1]+366}', LSU=f'{span[1]+367}-{len(repeated)}')
    assert verify_five8s(repeated, changed, refs)[0] is None
    missing_boundary = dict(row, LSU='Not found')
    assert verify_five8s(seq, missing_boundary, refs)[0] is None
    assert verify_five8s(seq, dict(row, length='9999'), refs)[0] is None
    assert verify_five8s(seq, row, {next(iter(refs)): next(iter(refs.values()))})[0] is None


def test_recovery_refuses_missing_evidence_or_existing_output(tmp_path):
    source, *_ = fixture(tmp_path)
    output=tmp_path/'recovered'; output.mkdir()
    with pytest.raises(ValueError, match='already exists'):
        recover(source, output)
    (source/'validation/graph_paths/junction_support.tsv').unlink()
    with pytest.raises(ValueError, match='Missing graph-validation evidence'):
        recover(source, tmp_path/'missing')
    assert not (tmp_path/'missing').exists()


def test_same_cassette_different_flanks_retains_both_graph_paths(tmp_path):
    source, seq, _, _ = fixture(tmp_path)
    graph = source/'validation/graph_paths'
    for path in [*source.glob('final/*.tsv'), *graph.glob('*.tsv')]:
        lines = path.read_text().splitlines(keepends=True)
        extra = ''.join(lines[1:]).replace('PATH_000001','PATH_000002')
        path.write_text(''.join(lines) + extra)
    for path in (graph/'graph_candidate_paths.fasta', source/'validation/oriented_locus_candidates.fasta'):
        write_fasta(path, [('ITSME_BIN_001_PATH_000001', seq),
                           ('ITSME_BIN_001_PATH_000002', 'T'+seq[1:])])
    out = tmp_path/'recovered'
    recover(source, out)
    final = out/'final'
    for name in ['complete_ITS', 'reported_loci', 'ITS1','5_8S','ITS2']:
        assert len(fasta(final/(name+'.fasta'))) == 1
        assert len(fasta(final/('all_'+name+'.fasta'))) == 2
    assert len(read_tsv(final/'master_summary.tsv')) == 1
    assert len(read_tsv(final/'locus_source_map.tsv')) == 2
    assert len(read_tsv(final/'graph_locus_validation.tsv')) == 2
    assert len({row['representative'] for row in read_tsv(final/'its_membership.tsv')}) == 1


def test_lsu_audit_uses_source_query_and_keeps_runner_up(tmp_path):
    from lsu_audit import audit
    write_tsv(tmp_path/'master_summary.tsv', ['contig'], [{'contig':'locus1'}])
    write_tsv(tmp_path/'locus_source_map.tsv', ['locus','source_path'],
              [{'locus':'locus1', 'source_path':'p1'}])
    hits = [dict(marker='LSU', query='p1', accession='A', bitscore='90', **{'class':'Asteroidea'}),
            dict(marker='LSU', query='p1', accession='B', bitscore='100', **{'class':'Ophiuroidea'})]
    write_tsv(tmp_path/'ncbi_blast_top_hits.tsv', list(hits[0]), hits)
    result = list(audit(tmp_path))[0]
    assert result[6] == 'B' and result[-2:] == ['A','90']


def test_cassette_ambiguity(tmp_path):
    from itsme_locus_summary import cassette_counts
    assert cassette_counts('aNnRytN') == dict(
        its_n_bp=3, its_other_ambiguous_bp=2, its_ambiguous_bp=5, its_longest_n_run_bp=2)
    assert cassette_counts('') == {}
    source, _, _, _ = fixture(tmp_path)
    recover(source, tmp_path/'out')
    for name in ('master_summary.tsv', 'all_locus_records.tsv'):
        row, = read_tsv(tmp_path/'out'/'final'/name)
        assert row['its_n_bp'] == row['its_other_ambiguous_bp'] == row['its_ambiguous_bp'] == '0'
