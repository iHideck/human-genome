"""単元3: k-mer（k 塩基の並び）の数え上げと、CpG の観測値/期待値の比。

    python -m human_genome.kmers analyze   # ゲノムを読み、results/ に CSV を書く（数十分）
    python -m human_genome.kmers draw      # figures/ に図を書く
"""

import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.graph_objects as go

from human_genome.charts import BASE_COLORS, BLUE, GRAY, write_fragment
from human_genome.composition import chromosome_name
from human_genome.genome import read_records

COUNTS_PATH = Path("results/kmer_counts.csv")
BY_CHROMOSOME_PATH = Path("results/dinucleotides_by_chromosome.csv")
MAX_K = 6
NUCLEAR = [str(i) for i in range(1, 23)] + ["X", "Y"]
# 一度に数える長さ。k-mer の番号を int64 で持つので、長い染色体をまるごと扱うとメモリが足りない
_CHUNK = 8_000_000

_CODES = np.full(256, 4, dtype=np.uint8)
for _i, _base in enumerate("ACGT"):
    _CODES[ord(_base)] = _CODES[ord(_base.lower())] = _i


def kmer_names(k: int) -> list[str]:
    """番号の順の k-mer。A=0・C=1・G=2・T=3 の 4 進数で、AA…A が 0 番。"""
    return ["".join(p) for p in itertools.product("ACGT", repeat=k)]


def count_kmers(seq: str, max_k: int = MAX_K) -> dict[int, np.ndarray]:
    """k=1〜max_k の k-mer の数。N など A・C・G・T 以外を含む並びは数えない。"""
    codes = _CODES[np.frombuffer(seq.encode("ascii"), dtype=np.uint8)]
    counts = {k: np.zeros(4**k, dtype=np.int64) for k in range(1, max_k + 1)}
    n = len(codes)
    for start in range(0, n, _CHUNK):
        end = min(start + _CHUNK, n)
        chunk = codes[start : min(end + max_k - 1, n)]
        invalid = np.concatenate([[0], np.cumsum(chunk == 4, dtype=np.int64)])
        index = chunk.astype(np.int64)
        for k in range(1, max_k + 1):
            if k > 1:
                index = index[:-1] * 4 + chunk[k - 1 :]
            windows = min(end, n - k + 1) - start
            if windows <= 0:
                break
            valid = invalid[k : k + windows] == invalid[:windows]
            counts[k] += np.bincount(index[:windows][valid], minlength=4**k)
    return counts


def observed_expected(dinucleotides: pd.Series, bases: pd.Series, pair: str) -> float:
    """2 塩基の並びの、観測値/期待値の比。期待値は、2 つの塩基が独立に並んだときの数。"""
    observed = dinucleotides[pair] / dinucleotides.sum()
    expected = bases[pair[0]] / bases.sum() * bases[pair[1]] / bases.sum()
    return observed / expected


def analyze() -> None:
    total = {k: np.zeros(4**k, dtype=np.int64) for k in range(1, MAX_K + 1)}
    rows = []
    for record in read_records():
        name = chromosome_name(record.description)
        if name not in NUCLEAR:
            continue
        print(f"chr{name}", file=sys.stderr)
        counts = count_kmers(str(record.seq))
        for k in total:
            total[k] += counts[k]
        rows.append({"chromosome": name, **dict(zip(kmer_names(1) + kmer_names(2), [*counts[1], *counts[2]]))})
    COUNTS_PATH.parent.mkdir(exist_ok=True)
    pd.DataFrame(
        [{"k": k, "kmer": kmer, "count": int(c)} for k in total for kmer, c in zip(kmer_names(k), total[k])]
    ).to_csv(COUNTS_PATH, index=False)
    pd.DataFrame(rows).to_csv(BY_CHROMOSOME_PATH, index=False)


def colored(kmer: str) -> str:
    """図の目盛りで、k-mer の文字を塩基の色で書く。"""
    return "".join(f'<span style="color:{BASE_COLORS[b]}">{b}</span>' for b in kmer)


def draw() -> None:
    counts = pd.read_csv(COUNTS_PATH, keep_default_na=False)
    bases = counts[counts["k"] == 1].set_index("kmer")["count"]
    pairs = counts[counts["k"] == 2].set_index("kmer")["count"]

    ratio = [[observed_expected(pairs, bases, first + second) for second in "ACGT"] for first in "ACGT"]
    labels = [colored(b) for b in "ACGT"]
    heatmap = go.Figure(
        go.Heatmap(
            z=ratio,
            x=labels,
            y=labels,
            zmin=0,
            zmax=2,
            colorscale=[[0, "#d95926"], [0.5, "#c9c8c2"], [1, "#256abf"]],
            text=[[f"{v:.2f}" for v in row] for row in ratio],
            texttemplate="%{text}",
            textfont=dict(size=16, color="#ffffff"),
            colorbar=dict(title="観測/期待", thickness=12),
            xgap=3,
            ygap=3,
            hovertemplate="%{y}%{x}<br>観測/期待: %{z:.2f}<extra></extra>",
        ),
        layout=dict(
            title="2 塩基の並びの、観測値/期待値の比（1 より小さいと少ない）",
            xaxis=dict(title="2 番目の塩基", tickfont=dict(size=20)),
            yaxis=dict(title="1 番目の塩基", autorange="reversed", tickfont=dict(size=20)),
        ),
    )
    write_fragment(heatmap, "kmers-dinucleotides", height=480, x_title=None)

    table = pd.read_csv(BY_CHROMOSOME_PATH, dtype={"chromosome": str}, keep_default_na=False)
    cpg = table.apply(
        lambda row: observed_expected(row[kmer_names(2)].astype(float), row[kmer_names(1)].astype(float), "CG"),
        axis=1,
    )
    by_chromosome = go.Figure(
        go.Scatter(
            x=table["chromosome"],
            y=cpg,
            mode="markers",
            marker=dict(color=BLUE, size=10),
            hovertemplate="chr%{x}<br>CpG の観測/期待: %{y:.3f}<extra></extra>",
        ),
        layout=dict(
            title="染色体ごとの CpG の観測値/期待値の比",
            yaxis=dict(title="観測/期待", range=[0, 1.05]),
            showlegend=False,
        ),
    )
    by_chromosome.add_hline(
        y=1, line=dict(color=GRAY, dash="dot", width=2), annotation_text="偏りがなければ 1", annotation_position="bottom left"
    )
    write_fragment(by_chromosome, "kmers-cpg-by-chromosome")

    hexamers = counts[counts["k"] == MAX_K].sort_values("count", ascending=False)
    expected = hexamers["count"].sum() / 4**MAX_K
    for name, part, title in [
        ("kmers-top", hexamers.head(12), "最も多い 6-mer"),
        ("kmers-bottom", hexamers.tail(12), "最も少ない 6-mer"),
    ]:
        figure = go.Figure(
            go.Bar(
                x=part["count"] / expected,
                y=[colored(k) for k in part["kmer"]],
                orientation="h",
                marker_color=BLUE,
                customdata=part[["kmer", "count"]],
                hovertemplate="%{customdata[0]}<br>%{customdata[1]:,} 回（平均の %{x:.2f} 倍）<extra></extra>",
            ),
            layout=dict(
                title=f"{title}（平均を 1 とした倍率）",
                xaxis=dict(title="平均に対する倍率", type="linear"),
                yaxis=dict(autorange="reversed", tickfont=dict(family="monospace", size=15)),
                showlegend=False,
            ),
        )
        figure.add_vline(x=1, line=dict(color=GRAY, dash="dot", width=2))
        write_fragment(figure, name, height=440, x_title=None)


if __name__ == "__main__":
    {"analyze": analyze, "draw": draw}[sys.argv[1]]()
