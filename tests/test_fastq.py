import gzip

import pytest

from human_genome.fastq import Read, bases_by_position, quality_by_position, read_fastq


def write_gzip(path, text: str, cut: int | None = None):
    data = gzip.compress(text.encode())
    path.write_bytes(data[:cut] if cut else data)
    return path


def test_phred_reads_quality_letters_with_offset_33():
    assert Read("r", "ACGT", "!+5I").phred == [0, 10, 20, 40]


def test_read_fastq_reads_four_lines_per_read(tmp_path):
    path = write_gzip(tmp_path / "a.fastq.gz", "@r1\nACGT\n+\nIIII\n@r2\nTTTT\n+\n!!!!\n")

    reads = list(read_fastq(path))

    assert [r.name for r in reads] == ["r1", "r2"]
    assert reads[1].phred == [0, 0, 0, 0]


def test_read_fastq_drops_the_cut_off_last_read(tmp_path):
    path = write_gzip(tmp_path / "a.fastq.gz", "@r1\nACGT\n+\nIIII\n@r2\nTTTT\n+\n!!")

    assert [r.name for r in read_fastq(path)] == ["r1"]


def test_read_fastq_survives_a_truncated_gzip(tmp_path):
    text = "".join(f"@r{i}\nACGTACGTAC\n+\nIIIIIIIIII\n" for i in range(2000))
    path = write_gzip(tmp_path / "a.fastq.gz", text, cut=200)

    reads = list(read_fastq(path))

    assert all(r.sequence == "ACGTACGTAC" for r in reads)


def test_read_fastq_stops_at_the_limit(tmp_path):
    path = write_gzip(tmp_path / "a.fastq.gz", "@r1\nA\n+\nI\n" * 5)

    assert len(list(read_fastq(path, limit=3))) == 3


def test_quality_by_position_summarizes_each_column():
    reads = [Read("r", "AA", q) for q in ["!I", "+I", "5I"]]  # 位置 1 の Q 値は 0・10・20

    table = quality_by_position(reads)

    assert table["median"].tolist() == [10, 40]
    assert table["mean"].tolist() == pytest.approx([10, 40])


def test_bases_by_position_gives_percentages():
    table = bases_by_position([Read("r", "AC", "II"), Read("r", "AN", "II")])

    assert table.loc[0, "A"] == 100
    assert table.loc[1, "C"] == 50
    assert table.loc[1, "N"] == 50
