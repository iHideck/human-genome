from human_genome.clinvar import at_cpg, classify, read_vcf, substitution

LINE = (
    "11\t5227002\t15333\tT\tA\t.\t.\tCLNSIG=Pathogenic;CLNVC=single_nucleotide_variant;"
    "GENEINFO=HBB:3043;MC=SO:0001583|missense_variant,SO:0001623|5_prime_UTR_variant;RS=334\n"
)


def test_classify_groups_clinvar_labels():
    assert classify("Pathogenic/Likely_pathogenic") == "病的"
    assert classify("Likely_benign") == "良性"
    assert classify("Uncertain_significance") == "意味不明"
    assert classify("Conflicting_classifications_of_pathogenicity") == "判定が分かれる"
    assert classify("drug_response") == "その他"


def test_substitution_folds_the_complementary_strand():
    assert substitution("C", "T") == "C>T"
    assert substitution("G", "A") == "C>T"
    assert substitution("A", "G") == "T>C"


def test_at_cpg_checks_both_strands():
    seq = "ACGTCA"
    assert at_cpg(seq, 1)  # CG の C
    assert at_cpg(seq, 2)  # CG の G（相補鎖では C）
    assert not at_cpg(seq, 4)
    assert not at_cpg("G", 0)


def test_read_vcf_parses_info_fields():
    variant = next(read_vcf(iter(["##fileformat=VCFv4.1\n", LINE])))

    assert (variant.chromosome, variant.position, variant.ref, variant.alt) == ("11", 5227002, "T", "A")
    assert variant.significance == "病的"
    assert variant.kind == "一塩基置換"
    assert variant.genes == ["HBB"]
    assert variant.consequences == ["missense_variant", "5_prime_UTR_variant"]
