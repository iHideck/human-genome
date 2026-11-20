import pandas as pd

from human_genome.genes import density, parse_attributes, read_gff

GFF = [
    "##gff-version 3\n",
    "NC_1\tRefSeq\tgene\t100\t900\t.\t+\t.\tID=gene-A;Name=A;gene_biotype=protein_coding\n",
    "NC_1\tRefSeq\texon\t100\t200\t.\t+\t.\tID=exon-1;Parent=rna-1;product=a%2Cb\n",
    "NC_1\tRefSeq\tregion\t1\t1000\t.\t+\t.\tID=x\n",
]


def test_parse_attributes_decodes_percent_escapes():
    assert parse_attributes("ID=x;product=a%2Cb;note=c%3Bd") == {"ID": "x", "product": "a,b", "note": "c;d"}


def test_read_gff_keeps_only_requested_types_and_uses_one_based_positions():
    features = list(read_gff(iter(GFF), {"gene", "exon"}))

    assert [f.type for f in features] == ["gene", "exon"]
    assert (features[0].start, features[0].end, features[0].strand) == (100, 900, "+")
    assert features[1].attributes["product"] == "a,b"


def test_density_counts_genes_by_their_start():
    windows = pd.DataFrame({"chromosome": ["1"] * 4, "start": [0, 50, 100, 150], "acgt": [50] * 4, "gc": [10, 10, 40, 40]})
    genes = pd.DataFrame({"chromosome": ["1", "1", "1"], "start": [1, 101, 150]})

    table = density(genes, windows, size=100)

    assert table["genes"].tolist() == [1, 2]
    assert table["gc_percent"].tolist() == [20, 80]
