"""本文で色分けして見せる、実際の配列の切り出し。

    python -m human_genome.samples analyze   # chr1 を読み、results/sequence_samples.json を書く
    python -m human_genome.samples draw      # figures/sample-*.html を書く
"""

import json
import sys
from pathlib import Path

from human_genome.genome import read_records

RESULT_PATH = Path("results/sequence_samples.json")
WIDTH = 120
# 染色体の端（テロメアと N）を除いた、ふつうの領域から探す
SEARCH_START, SEARCH_END = 1_000_000, 3_000_000


def cpg_rich_window(seq: str, start: int, end: int, width: int = WIDTH) -> int:
    """CG の並びが最も多い区間の始まり（0 始まり）。"""
    return max(range(start, end - width, width // 2), key=lambda i: seq[i : i + width].upper().count("CG"))


def case_boundary_window(seq: str, start: int, end: int, width: int = WIDTH) -> int:
    """前半が大文字で、後半が小文字（くり返し配列）の区間の始まり（0 始まり）。"""
    half = width // 2
    for i in range(start, end - width):
        if seq[i + half - 1].isupper() and seq[i + half].islower():
            left, right = seq[i : i + half], seq[i + half : i + width]
            if left.isupper() and right.islower() and "N" not in left:
                return i
    raise ValueError("見つかりません")


def pick(seq: str) -> list[dict]:
    first_base = next(i for i, base in enumerate(seq) if base.upper() != "N")
    starts = {
        "telomere": (first_base - 30, "N のあとに始まるテロメア"),
        "cpg-island": (cpg_rich_window(seq, SEARCH_START, SEARCH_END), "CG が多い区間（CpG アイランド）"),
        "repeat": (case_boundary_window(seq, SEARCH_START, SEARCH_END), "ふつうの配列からくり返し配列（小文字）へ"),
    }
    return [
        {"id": key, "title": title, "chromosome": "1", "start": start + 1, "end": start + WIDTH,
         "sequence": seq[start : start + WIDTH]}
        for key, (start, title) in starts.items()
    ]


def analyze() -> None:
    chr1 = str(next(read_records()).seq)
    RESULT_PATH.write_text(json.dumps(pick(chr1), ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def draw() -> None:
    for sample in json.loads(RESULT_PATH.read_text(encoding="utf-8")):
        html = (
            f'<div class="dna">{sample["sequence"]}</div>\n'
            f'<p class="dna-caption">chr{sample["chromosome"]}: '
            f'{sample["start"]:,}〜{sample["end"]:,} 番目（{sample["title"]}）</p>\n'
        )
        Path(f"figures/sample-{sample['id']}.html").write_text(html, encoding="utf-8")


if __name__ == "__main__":
    {"analyze": analyze, "draw": draw}[sys.argv[1]]()
