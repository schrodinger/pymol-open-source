import pytest

from pymol.seqalign import needle_alignment


@pytest.mark.parametrize('s1, s2, expected', [
    ('ACDEFGHIKLMNPQRS', 'ACDIKLMNP', ['ACDEFGHIKLMNPQRS', 'ACD----IKLMNP---']),
    ('-----ACDIKLM-----NP-', 'ACDIKLMNP',
     ['-----ACDIKLM-----NP-', '-----ACDIKLM-----NP-']),
    pytest.param('AC?DEuU', 'A?CDEU', ['AC?DEuU', 'A?CDEU-'], id='non-blosum'),
    pytest.param('MKTA', 'KTAH', ['MKTA-', '-KTAH'], id='free-end-gaps'),
    pytest.param('acdefghiklmnpqrs', 'ACDIKLMNP',
                 ['acdefghiklmnpqrs', 'ACD----IKLMNP---'], id='lowercase'),
])
def test_needle_alignment_rows(s1: str, s2: str, expected: list[str]) -> None:
    aln = needle_alignment(s1, s2)
    assert [str(rec.seq) for rec in aln] == expected
