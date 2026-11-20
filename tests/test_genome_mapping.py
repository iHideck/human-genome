import random

import numpy as np

import human_genome.genome_mapping as gm
from human_genome.alignment import reverse_complement
from human_genome.genome_mapping import SeedTable, best_places, scan_chromosome, summarize
from human_genome.mapping import _CODES

random.seed(1)
CHROMOSOME = "".join(random.choice("ACGT") for _ in range(5000))


def codes(seq: str) -> np.ndarray:
    return _CODES[np.frombuffer(seq.encode(), dtype=np.uint8)]


def test_seed_table_scan_finds_seeds_across_chunks():
    read = CHROMOSOME[1000:1036]
    table = SeedTable([read], seed=18)

    positions, _ = table.scan(codes(CHROMOSOME), 0, len(CHROMOSOME))
    first, _ = table.scan(codes(CHROMOSOME), 0, 1010)
    second, _ = table.scan(codes(CHROMOSOME), 1010, len(CHROMOSOME))

    assert sorted(positions.tolist()) == [1000, 1018]
    assert sorted(first.tolist() + second.tolist()) == [1000, 1018]


def test_scan_chromosome_maps_both_strands_with_one_mismatch():
    forward = CHROMOSOME[200:236]
    changed = list(CHROMOSOME[3000:3036])
    changed[7] = "A" if changed[7] != "A" else "C"
    backward = reverse_complement("".join(changed))
    reads = [forward, backward]
    table = SeedTable(reads, seed=18)
    counts = np.zeros(len(table.unique), dtype=np.int64)

    found = scan_chromosome("1", CHROMOSOME, reads, table, counts)
    best = best_places(found, counts > gm.MAX_SEED_HITS)

    assert best[0] == [("1", 200, "+", 0)]
    assert best[1] == [("1", 3000, "-", 1)]


def test_summarize_counts_unique_multi_and_unmapped():
    best = {0: [("1", 10, "+", 0)], 1: [("21", 5, "+", 1)], 2: [("1", 3, "+", 0), ("21", 9, "-", 0)]}

    genome = summarize(best, total=4)

    assert genome["outcome"] == {"unique": 2, "multi": 1, "unmapped": 1}
    assert set(genome["unique"]) == {0, 1}
