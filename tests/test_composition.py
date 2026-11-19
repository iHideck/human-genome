import math

from human_genome.composition import chromosome_name, count_bases


def test_count_bases_counts_upper_and_lower_case_together():
    counts = count_bases("ACGTacgtNNn")

    assert (counts.a, counts.c, counts.g, counts.t, counts.n) == (2, 2, 2, 2, 3)
    assert counts.length == 11
    assert counts.soft_masked == 5


def test_gc_content_excludes_n_from_denominator():
    assert count_bases("GGCANNNN").gc_content == 0.75


def test_gc_content_is_nan_without_known_bases():
    assert math.isnan(count_bases("NNNN").gc_content)


def test_chromosome_name_from_refseq_descriptions():
    assert chromosome_name("NC_000001.11 Homo sapiens chromosome 1, GRCh38.p14 Primary Assembly") == "1"
    assert chromosome_name("NC_000023.11 Homo sapiens chromosome X, GRCh38.p14 Primary Assembly") == "X"
    assert chromosome_name("NC_012920.1 Homo sapiens mitochondrion, complete genome") == "MT"


def test_chromosome_name_skips_unlocalized_scaffolds():
    description = (
        "NT_187361.1 Homo sapiens chromosome 1 unlocalized genomic scaffold, "
        "GRCh38.p14 Primary Assembly HSCHR1_CTG1_UNLOCALIZED"
    )
    assert chromosome_name(description) is None
