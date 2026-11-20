from human_genome.debruijn import assemble, build_graph, make_reads, unitigs


def test_build_graph_links_overlapping_kmers():
    assert build_graph(["ACGTC"], 3) == {"AC": ["CG"], "CG": ["GT"], "GT": ["TC"]}


def test_unitigs_rebuild_a_sequence_without_repeats():
    assert unitigs(build_graph(["ATGGC", "GGCGTA"], 4)) == ["ATGGCGTA"]


def test_unitigs_break_at_a_repeat_shorter_than_k():
    # ATG が 2 回出るので、k=4 では ATG の後ろで枝分かれする
    contigs = unitigs(build_graph(["CCATGAAATGTT"], 4))

    assert len(contigs) > 1
    assert unitigs(build_graph(["CCATGAAATGTT"], 5)) == ["CCATGAAATGTT"]


def test_unitigs_find_a_cycle_without_branches():
    assert sorted(unitigs(build_graph(["ACGACGA"], 3))) == ["ACGAC"]  # 輪は、始まりの頂点に戻るまで書く


def test_make_reads_cover_both_ends():
    reads = make_reads("ACGT" * 50, length=10, coverage=3)

    assert reads[0] == ("ACGT" * 50)[:10]
    assert reads[1] == ("ACGT" * 50)[-10:]
    assert all(len(r) == 10 for r in reads)


def test_assemble_reports_one_contig_when_k_is_large_enough():
    seq = "TTGACCGTAGGCATCGATCCAGT"
    result = assemble(make_reads(seq, length=12, coverage=10), 8, seq)

    assert result["contigs"] == 1
    assert result["restored"]
