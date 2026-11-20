"""単元4: FASTQ の品質を、塩基の位置ごとに集計する（自作の FastQC）。

    python -m human_genome.fastq download   # DRR000031 の先頭 20MB を data/ に取る
    python -m human_genome.fastq analyze    # 先頭 20 万本を集計し、results/ に書く
    python -m human_genome.fastq draw       # figures/ に図を書く
"""

import gzip
import json
import sys
import zlib
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import requests

from human_genome.charts import BASE_COLORS, BLUE, GRAY, write_fragment

FASTQ_URL = "https://ftp.sra.ebi.ac.uk/vol1/fastq/DRR000/DRR000031/DRR000031.fastq.gz"
FASTQ_PATH = Path("data/DRR000031.head.fastq.gz")
HEAD_BYTES = 20 * 1024 * 1024
READS = 200_000
QUALITY_PATH = Path("results/fastq_quality.csv")
BASES_PATH = Path("results/fastq_bases.csv")
READ_MEANS_PATH = Path("results/fastq_read_means.csv")
EXAMPLES_PATH = Path("results/fastq_examples.json")
# Phred の Q 値を、FASTQ では Q + 33 の文字コードで書く（Sanger 形式）
OFFSET = 33


@dataclass(frozen=True)
class Read:
    name: str
    sequence: str
    quality: str

    @property
    def phred(self) -> list[int]:
        return [ord(c) - OFFSET for c in self.quality]


def download(url: str = FASTQ_URL, path: Path = FASTQ_PATH, size: int = HEAD_BYTES) -> None:
    """ファイルの先頭だけを取る。途中で切れた gzip になるので、read_fastq は最後の 1 本を捨てる。"""
    path.parent.mkdir(parents=True, exist_ok=True)
    response = requests.get(url, headers={"Range": f"bytes=0-{size - 1}"}, timeout=120)
    response.raise_for_status()
    path.write_bytes(response.content)


def _lines(path: Path) -> Iterator[str]:
    try:
        with gzip.open(path, "rt") as file:
            yield from file
    except (EOFError, zlib.error):
        return


def read_fastq(path: Path = FASTQ_PATH, limit: int | None = None) -> Iterator[Read]:
    """4 行で 1 本のリード。途中で切れた最後のリードは返さない。"""
    lines = _lines(path)
    count = 0
    while limit is None or count < limit:
        block = [line.rstrip("\n") for _, line in zip(range(4), lines)]
        if len(block) < 4 or len(block[3]) != len(block[1]) or not block[0].startswith("@"):
            return
        yield Read(block[0][1:], block[1], block[3])
        count += 1


def quality_by_position(reads: list[Read]) -> pd.DataFrame:
    """位置（1 始まり）ごとの Q 値の分布。箱ひげ図の箱は四分位、ひげは 10% と 90% の点（FastQC と同じ）。"""
    scores = np.array([r.phred for r in reads])
    quantiles = np.percentile(scores, [10, 25, 50, 75, 90], axis=0)
    return pd.DataFrame(
        {
            "position": np.arange(1, scores.shape[1] + 1),
            "p10": quantiles[0],
            "q1": quantiles[1],
            "median": quantiles[2],
            "q3": quantiles[3],
            "p90": quantiles[4],
            "mean": scores.mean(axis=0),
        }
    )


def bases_by_position(reads: list[Read]) -> pd.DataFrame:
    """位置ごとの、A・C・G・T・N の割合（%）。"""
    letters = np.array([list(r.sequence) for r in reads])
    table = pd.DataFrame({"position": np.arange(1, letters.shape[1] + 1)})
    for base in "ACGTN":
        table[base] = (letters == base).mean(axis=0) * 100
    return table


def analyze() -> None:
    reads = list(read_fastq(limit=READS))
    if len({len(r.sequence) for r in reads}) != 1:
        raise ValueError("長さの違うリードがあります")
    QUALITY_PATH.parent.mkdir(exist_ok=True)
    quality_by_position(reads).round(2).to_csv(QUALITY_PATH, index=False)
    bases_by_position(reads).round(3).to_csv(BASES_PATH, index=False)
    means = pd.Series([np.mean(r.phred) for r in reads]).round().astype(int).value_counts().sort_index()
    means.rename_axis("mean_quality").rename("reads").to_csv(READ_MEANS_PATH)
    # 品質の良いリードと悪いリードを 1 本ずつ、見本にする
    ordered = sorted(reads[:5000], key=lambda r: np.mean(r.phred))
    examples = [ordered[-1], ordered[len(ordered) // 10]]
    EXAMPLES_PATH.write_text(
        json.dumps([r.__dict__ for r in examples], ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(f"{len(reads):,} 本", file=sys.stderr)


def _zones(figure: go.Figure) -> None:
    # FastQC と同じ目安: 28 以上は良い・20〜28 はまずまず・20 未満は悪い
    for low, high, color in [(28, 41, "rgba(27,175,122,0.12)"), (20, 28, "rgba(237,161,0,0.12)"), (0, 20, "rgba(227,73,72,0.12)")]:
        figure.add_hrect(y0=low, y1=high, fillcolor=color, line_width=0, layer="below")


def draw() -> None:
    quality = pd.read_csv(QUALITY_PATH)
    boxes = go.Figure(
        go.Box(
            x=quality["position"],
            lowerfence=quality["p10"],
            q1=quality["q1"],
            median=quality["median"],
            q3=quality["q3"],
            upperfence=quality["p90"],
            mean=quality["mean"],
            marker_color=BLUE,
            line_width=1.5,
            fillcolor="rgba(54,129,226,0.35)",
            hoverinfo="x+y",
        ),
        layout=dict(
            title="塩基の位置ごとの品質（Phred の Q 値）",
            xaxis=dict(title="リードの中の位置", type="linear", dtick=5),
            yaxis=dict(title="Q 値", range=[0, 41]),
            showlegend=False,
        ),
    )
    _zones(boxes)
    write_fragment(boxes, "fastq-quality", x_title=None)

    bases = pd.read_csv(BASES_PATH)
    content = go.Figure(
        [
            go.Scatter(
                name=base,
                x=bases["position"],
                y=bases[base],
                mode="lines",
                line=dict(color=BASE_COLORS[base], width=2.5),
                hovertemplate=f"位置 %{{x}}<br>{base}: %{{y:.1f}}%<extra></extra>",
            )
            for base in "ACGTN"
        ],
        layout=dict(
            title="塩基の位置ごとの、A・C・G・T・N の割合",
            xaxis=dict(title="リードの中の位置", type="linear", dtick=5),
            yaxis=dict(title="割合（%）", rangemode="tozero"),
            legend=dict(orientation="h", y=-0.2, traceorder="normal"),
        ),
    )
    write_fragment(content, "fastq-bases", x_title=None)

    means = pd.read_csv(READ_MEANS_PATH)
    histogram = go.Figure(
        go.Bar(
            x=means["mean_quality"],
            y=means["reads"],
            marker_color=BLUE,
            hovertemplate="平均 Q %{x}<br>%{y:,} 本<extra></extra>",
        ),
        layout=dict(
            title="リードごとの平均の Q 値",
            xaxis=dict(title="リードの平均の Q 値", type="linear"),
            yaxis_title="リードの数",
            showlegend=False,
        ),
    )
    write_fragment(histogram, "fastq-read-means", x_title=None)

    for read, name, title in zip(
        [Read(**r) for r in json.loads(EXAMPLES_PATH.read_text(encoding="utf-8"))],
        ["fastq-read-good", "fastq-read-poor"],
        ["品質の良いリード", "品質の悪いリード"],
    ):
        figure = go.Figure(
            go.Bar(
                x=list(range(1, len(read.sequence) + 1)),
                y=read.phred,
                text=list(read.sequence),
                textposition="outside",
                textfont=dict(family="monospace", size=13),
                marker_color=[BASE_COLORS.get(b, GRAY) for b in read.sequence],
                customdata=list(read.quality),
                hovertemplate="位置 %{x}: %{text}<br>Q 値 %{y}（文字 %{customdata}）<extra></extra>",
            ),
            layout=dict(
                title=f"{title}（棒の高さ = Q 値、色 = 塩基）",
                xaxis=dict(title="リードの中の位置", type="linear", dtick=5),
                yaxis=dict(title="Q 値", range=[0, 46]),
                showlegend=False,
                bargap=0.15,
            ),
        )
        _zones(figure)
        write_fragment(figure, name, height=340, x_title=None)


if __name__ == "__main__":
    {"download": download, "analyze": analyze, "draw": draw}[sys.argv[1]]()
