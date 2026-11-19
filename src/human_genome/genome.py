"""ヒト参照ゲノム GRCh38（NCBI RefSeq 版）の取得と読み込み。"""

import gzip
from collections.abc import Iterator
from pathlib import Path

import requests
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from tqdm import tqdm

GENOME_URL = (
    "https://ftp.ncbi.nlm.nih.gov/refseq/H_sapiens/annotation/GRCh38_latest/"
    "refseq_identifiers/GRCh38_latest_genomic.fna.gz"
)
GENOME_PATH = Path("data/GRCh38_latest_genomic.fna.gz")


def download(url: str = GENOME_URL, path: Path = GENOME_PATH) -> None:
    if path.exists():
        print(f"既にあります: {path}")
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_suffix(path.suffix + ".part")
    with requests.get(url, stream=True, timeout=60) as response:
        response.raise_for_status()
        total = int(response.headers.get("content-length", 0))
        with partial.open("wb") as file, tqdm(
            desc=path.name, total=total, unit="B", unit_scale=True, unit_divisor=1024
        ) as bar:
            for chunk in response.iter_content(1 << 20):
                file.write(chunk)
                bar.update(len(chunk))
    partial.rename(path)
    print(f"ダウンロードしました: {path}")


def read_records(path: Path = GENOME_PATH) -> Iterator[SeqRecord]:
    with gzip.open(path, "rt") as file:
        yield from SeqIO.parse(file, "fasta")


if __name__ == "__main__":
    download()
