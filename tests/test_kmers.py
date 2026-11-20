from collections import Counter

import pandas as pd
import pytest

import human_genome.kmers as kmers
from human_genome.kmers import count_kmers, kmer_names, observed_expected


def naive(seq: str, k: int) -> Counter:
    upper = seq.upper()
    return Counter(upper[i : i + k] for i in range(len(upper) - k + 1) if set(upper[i : i + k]) <= set("ACGT"))


def as_counter(counts, k: int) -> Counter:
    return Counter({name: int(c) for name, c in zip(kmer_names(k), counts[k]) if c})


def test_kmer_names_are_in_base4_order():
    assert kmer_names(2)[:5] == ["AA", "AC", "AG", "AT", "CA"]
    assert len(kmer_names(3)) == 64


@pytest.mark.parametrize("seq", ["ACGTTGCA", "acgtNNacgtacgg", "NNNN", "AC", "GATTACAgattacaNNcat"])
def test_count_kmers_matches_a_naive_count(seq):
    counts = count_kmers(seq, max_k=4)

    for k in range(1, 5):
        assert as_counter(counts, k) == naive(seq, k)


def test_count_kmers_counts_across_chunk_boundaries(monkeypatch):
    monkeypatch.setattr(kmers, "_CHUNK", 5)
    seq = "ACGTACGTTTGCANACGGTCA"
    counts = count_kmers(seq, max_k=3)

    for k in range(1, 4):
        assert as_counter(counts, k) == naive(seq, k)


def test_observed_expected_is_one_without_bias():
    bases = pd.Series({"A": 1, "C": 1, "G": 1, "T": 1})
    pairs = pd.Series({a + b: 1 for a in "ACGT" for b in "ACGT"})

    assert observed_expected(pairs, bases, "CG") == pytest.approx(1)


def test_observed_expected_detects_depletion():
    bases = pd.Series({"A": 1, "C": 1, "G": 1, "T": 1})
    pairs = pd.Series({a + b: (0 if a + b == "CG" else 1) for a in "ACGT" for b in "ACGT"})

    assert observed_expected(pairs, bases, "CG") == 0
