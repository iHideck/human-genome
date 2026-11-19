from pathlib import Path

from human_genome.genome import read_records

FIXTURE = Path(__file__).parent / "fixtures" / "tiny.fna.gz"


def test_read_records_joins_wrapped_lines_per_sequence():
    records = list(read_records(FIXTURE))

    assert [r.id for r in records] == ["seq1", "seq2"]
    assert str(records[0].seq) == "ACGTNNGGCC"
    assert str(records[1].seq) == "AAAA"
