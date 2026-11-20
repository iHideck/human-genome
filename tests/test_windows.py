from human_genome.windows import count_windows


def test_count_windows_splits_and_counts_known_bases():
    table = count_windows("GGCCAATT" + "ggNN", window=4)

    assert table["start"].tolist() == [0, 4, 8]
    assert table["length"].tolist() == [4, 4, 4]
    assert table["acgt"].tolist() == [4, 4, 2]
    assert table["gc"].tolist() == [4, 0, 2]


def test_count_windows_keeps_the_short_last_window():
    table = count_windows("ACGTA", window=4)

    assert table["length"].tolist() == [4, 1]
    assert table["acgt"].tolist() == [4, 1]
