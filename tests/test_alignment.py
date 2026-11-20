from human_genome.alignment import Scoring, align, reverse_complement, word_matches


def test_global_alignment_of_identical_sequences():
    result = align("GATTACA", "GATTACA")

    assert result.score == 7
    assert result.identity == 1


def test_global_alignment_opens_a_gap():
    result = align("GATTACA", "GATACA")

    assert result.score == 6 - 2
    assert result.top == "GATTACA"
    assert result.bottom.count("-") == 1
    assert result.bottom.replace("-", "") == "GATACA"


def test_global_alignment_scores_the_textbook_example():
    # 一致 +1・不一致 -1・ギャップ -1 の、よく使われる例
    result = align("GCATGCU", "GATTACA", Scoring(1, -1, -1))

    assert result.score == 0
    assert len(result.top) == len(result.bottom)


def test_local_alignment_finds_the_shared_core():
    result = align("TTTTGATTACATTTT", "CCGATTACACC", local=True)

    assert result.top == result.bottom == "GATTACA"
    assert result.top_range == (4, 11)
    assert result.bottom_range == (2, 9)


def test_local_alignment_never_goes_negative():
    assert align("AAAA", "TTTT", local=True).score == 0


def test_reverse_complement():
    assert reverse_complement("AACGTN") == "NACGTT"


def test_word_matches_marks_shared_words():
    assert word_matches("ACGTAC", "TACG", word=3) == [(0, 1), (3, 0)]
