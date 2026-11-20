import random

from human_genome.alignment import reverse_complement
from human_genome.mapping import Index, map_read, seed_key

random.seed(0)
REFERENCE = "".join(random.choice("ACGT") for _ in range(3000))


def test_seed_key_is_base4_and_rejects_n():
    assert seed_key("AC") == 1
    assert seed_key("TT") == 15
    assert seed_key("AN") is None


def test_index_lookup_finds_every_occurrence():
    index = Index.build("ACGTACGTNACGT", seed=4)

    assert sorted(index.lookup(seed_key("ACGT")).tolist()) == [0, 4, 9]
    assert index.lookup(seed_key("TTTT")).tolist() == []


def test_map_read_finds_an_exact_read():
    index = Index.build(REFERENCE, seed=12)
    hits, _ = map_read(REFERENCE[1000:1036], index)

    assert [(h.start, h.strand, h.mismatches) for h in hits] == [(1000, "+", ())]


def test_map_read_finds_a_reverse_strand_read_with_two_mismatches():
    index = Index.build(REFERENCE, seed=12)
    piece = list(REFERENCE[2000:2036])
    for i in (5, 30):
        piece[i] = "A" if piece[i] != "A" else "C"
    read = reverse_complement("".join(piece))

    hits, _ = map_read(read, index)

    assert [(h.start, h.strand) for h in hits] == [(2000, "-")]
    # リードの向きでは、位置 5 と 30 は 35-30=5 と 35-5=30 になる
    assert hits[0].mismatches == (5, 30)


def test_map_read_gives_up_beyond_two_mismatches():
    index = Index.build(REFERENCE, seed=12)
    piece = list(REFERENCE[500:536])
    for i in (1, 13, 25):
        piece[i] = "A" if piece[i] != "A" else "C"

    hits, _ = map_read("".join(piece), index)

    assert hits == []


def test_map_read_reports_every_equally_good_place():
    copy = REFERENCE[100:136]
    index = Index.build(REFERENCE + copy, seed=12)

    hits, _ = map_read(copy, index)

    assert [h.start for h in hits] == [100, 3000]
