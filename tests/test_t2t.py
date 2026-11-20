from human_genome.t2t import t2t_chromosome_name


def test_t2t_chromosome_name_from_refseq_descriptions():
    assert t2t_chromosome_name("NC_060925.1 Homo sapiens isolate CHM13 chromosome 1, alternate assembly T2T-CHM13v2.0") == "1"
    assert t2t_chromosome_name("NC_060948.1 Homo sapiens isolate CHM13 chromosome Y, alternate assembly T2T-CHM13v2.0") == "Y"
    assert t2t_chromosome_name("NC_000001.11 Homo sapiens chromosome 1, GRCh38.p14 Primary Assembly") is None
