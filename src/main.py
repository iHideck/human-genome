from Bio import SeqIO
import gzip
import os
import requests
from tqdm import tqdm


file_path = "data/GRCh38_latest_genomic.fna.gz"
url = "https://ftp.ncbi.nlm.nih.gov/refseq/H_sapiens/annotation/GRCh38_latest/refseq_identifiers/GRCh38_latest_genomic.fna.gz"


def main():
    if not os.path.exists(file_path):
        print("Data does not exist. so trying to start downloading.")
        response = requests.get(url, stream=True)
        if response.status_code == 200:
            total_size = int(response.headers.get('content-length', 0))
            block_size = 1024
            with open(file_path, 'wb') as file, tqdm(
                desc=file_path,
                total=total_size,
                unit='B',
                unit_scale=True,
                unit_divisor=1024,
            ) as bar:
                for data in response.iter_content(block_size):
                    bar.update(len(data))
                    file.write(data)

            print("Succeeded in downloading:", file_path)
        else:
            print("Failed to download:", url)
    else:
        print("File already exists:", file_path)

    with gzip.open(file_path, 'rt') as file:
        sequences = SeqIO.parse(file, "fasta")
        for sequence in sequences:
            print("ID:", sequence.id)


if __name__ == '__main__':
    main()
