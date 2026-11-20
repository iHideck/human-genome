import human_genome.samples as samples
from human_genome.samples import case_boundary_window, cpg_rich_window, pick


def test_cpg_rich_window_finds_the_cg_cluster():
    seq = "AT" * 100 + "CG" * 10 + "AT" * 100
    start = cpg_rich_window(seq, 0, len(seq), width=20)

    assert seq[start : start + 20].count("CG") >= 5


def test_case_boundary_window_splits_upper_and_lower_case():
    seq = "ACGT" * 10 + "acgt" * 10
    start = case_boundary_window(seq, 0, len(seq), width=8)

    assert seq[start : start + 8] == "ACGTacgt"


def test_pick_numbers_positions_from_one(monkeypatch):
    seq = "N" * 100 + "TAACCC" * 1000 + "AT" * 600 + "CG" * 50 + "ACGT" * 200 + "acgt" * 200 + "A" * 2_000_000
    monkeypatch.setattr(samples, "SEARCH_START", 0)
    monkeypatch.setattr(samples, "SEARCH_END", 10_000)
    telomere = pick(seq)[0]

    assert telomere["start"] == 71
    assert telomere["sequence"].startswith("N" * 30 + "TAACCC")
