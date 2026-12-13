"""Exercise the shared native reporting code that promotes validated paths."""
from pathlib import Path
from textwrap import dedent


def promoted_groups(sequences, lineages=None, tentative=()):
    script = (Path(__file__).resolve().parents[1]/'itsme_locus_summary.py').read_text()
    start = script.index('    # Preserve sequence differences among validated graph paths')
    end = script.index('accepted_paths = sorted(representative_paths)',start)
    context = {'accepted_paths':list(sequences),
               'taxonomy':{name:{'consensus_taxonomy':(lineages or {}).get(name,'Metazoa; Siphonophorae')} for name in sequences},
               'path_decisions':{name:{'path_status':'TENTATIVE_COMPLETE_UNRESOLVED' if name in tentative else 'PASS_CONCORDANT_PATH'} for name in sequences},
               'path_summary':{name:{'length_bp':str(len(seq))} for name,seq in sequences.items()},
               'oriented_records':{name:(name,seq) for name,seq in sequences.items()},
               'resolved':lambda taxon:taxon not in {'','NA','unresolved'}}
    exec(compile(dedent(script[start:end]), 'native_graph_promotion', 'exec'),context)
    return context['representative_paths'],context['collapsed_to']


def test_same_taxonomy_preserves_substitutions_and_length_variants():
    representatives,collapsed = promoted_groups({'path1':'ACGT','path2':'ACGA','path3':'ACGTT','duplicate':'ACGT'})
    assert len(representatives) == 3
    assert len(collapsed) == 1
    # The only collapsed pair must have exactly identical sequences.
    assert set(collapsed.items()) in [{('path1','duplicate')},{('duplicate','path1')}]


def test_same_sequence_with_conflicting_taxonomy_is_not_collapsed():
    representatives,collapsed = promoted_groups({'a':'ACGT','b':'ACGT'}, {'a':'Taxon one','b':'Taxon two'})
    assert set(representatives) == {'a','b'} and not collapsed


def test_tentative_unresolved_paths_remain_separate_even_when_identical():
    representatives,collapsed = promoted_groups({'a':'ACGT','b':'ACGT'},tentative={'a','b'})
    assert set(representatives) == {'a','b'} and not collapsed

