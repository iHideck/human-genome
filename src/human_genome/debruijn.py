"""単元5: de Bruijn グラフで、短いリードから元の配列を組み立てる。

    python -m human_genome.debruijn analyze   # chr1 の一部から人工リードを作り、k ごとに組み立てる
    python -m human_genome.debruijn draw      # figures/ に図を書く
"""

import json
import random
import sys
from collections import defaultdict
from pathlib import Path

import plotly.graph_objects as go

from human_genome.charts import BLUE, GRAY, write_fragment
from human_genome.genome import read_records

RESULT_PATH = Path("results/debruijn.json")
# chr1 の、ふつうの配列からくり返し配列（Alu）に入る所。くり返しの中に、同じ短い並びが何度も出る
REGION_START, REGION_LENGTH = 1_002_119, 300
READ_LENGTH, COVERAGE, SEED = 40, 15, 1
K_VALUES = range(3, 32)


def make_reads(seq: str, length: int = READ_LENGTH, coverage: int = COVERAGE, seed: int = SEED) -> list[str]:
    """配列のでたらめな位置から、読み違いのないリードを切り出す。両端は必ず読む。"""
    rng = random.Random(seed)
    count = coverage * len(seq) // length
    starts = [0, len(seq) - length] + [rng.randrange(len(seq) - length + 1) for _ in range(count)]
    return [seq[s : s + length] for s in starts]


def build_graph(reads: list[str], k: int) -> dict[str, list[str]]:
    """k-mer を辺、その前後の (k-1)-mer を頂点にしたグラフ。同じ k-mer は 1 本の辺にまとめる。"""
    kmers = {read[i : i + k] for read in reads for i in range(len(read) - k + 1)}
    graph: dict[str, list[str]] = defaultdict(list)
    for kmer in sorted(kmers):
        graph[kmer[:-1]].append(kmer[1:])
    return dict(graph)


def unitigs(graph: dict[str, list[str]]) -> list[str]:
    """枝分かれのない道（ユニティグ）を、つないだ配列にして返す。"""
    indegree: dict[str, int] = defaultdict(int)
    for targets in graph.values():
        for target in targets:
            indegree[target] += 1
    nodes = set(graph) | set(indegree)

    def is_simple(node: str) -> bool:
        return indegree[node] == 1 and len(graph.get(node, [])) == 1

    paths, used = [], set()
    for node in sorted(nodes):
        if is_simple(node):
            continue
        for target in graph.get(node, []):
            path = node + target[-1]
            used.add((node, target))
            while is_simple(target):
                following = graph[target][0]
                used.add((target, following))
                path += following[-1]
                target = following
            paths.append(path)
    # どこにも枝分かれのない輪は、上で拾えない
    for node in sorted(nodes):
        for target in graph.get(node, []):
            if (node, target) in used:
                continue
            path, current = node, node
            while (current, graph[current][0]) not in used:
                following = graph[current][0]
                used.add((current, following))
                path += following[-1]
                current = following
            paths.append(path)
    return paths


def assemble(reads: list[str], k: int, original: str | None = None) -> dict:
    graph = build_graph(reads, k)
    contigs = unitigs(graph)
    nodes = set(graph) | {t for targets in graph.values() for t in targets}
    return {
        "k": k,
        "nodes": len(nodes),
        "edges": sum(len(t) for t in graph.values()),
        "contigs": len(contigs),
        "longest": max(len(c) for c in contigs),
        "restored": contigs == [original],
    }


def analyze() -> None:
    chr1 = str(next(read_records()).seq)
    region = chr1[REGION_START - 1 : REGION_START - 1 + REGION_LENGTH].upper()
    reads = make_reads(region)
    result = {
        "region": region,
        "start": REGION_START,
        "reads": len(reads),
        "read_length": READ_LENGTH,
        "by_k": [assemble(reads, k, region) for k in K_VALUES],
    }
    RESULT_PATH.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def draw() -> None:
    result = json.loads(RESULT_PATH.read_text(encoding="utf-8"))
    by_k = result["by_k"]
    ks = [row["k"] for row in by_k]
    contigs = go.Figure(
        go.Scatter(
            x=ks,
            y=[row["contigs"] for row in by_k],
            mode="lines+markers",
            line=dict(color=BLUE, width=2),
            marker=dict(size=8),
            customdata=[row["longest"] for row in by_k],
            hovertemplate="k = %{x}<br>コンティグ %{y} 本<br>最長 %{customdata} 塩基<extra></extra>",
        ),
        layout=dict(
            title="k を変えると、組み上がるコンティグの数が変わる",
            xaxis=dict(title="k", type="linear", dtick=2),
            yaxis=dict(title="コンティグの数（log）", type="log"),
            showlegend=False,
        ),
    )
    contigs.add_hline(y=1, line=dict(color=GRAY, dash="dot", width=2), annotation_text="1 本 = 全部つながった")
    write_fragment(contigs, "debruijn-contigs", x_title=None)

    longest = go.Figure(
        go.Bar(
            x=ks,
            y=[row["longest"] for row in by_k],
            marker_color=[BLUE if row["restored"] else GRAY for row in by_k],
            hovertemplate="k = %{x}<br>最長 %{y} 塩基<extra></extra>",
        ),
        layout=dict(
            title=f"最も長いコンティグ（元の配列は {len(result['region'])} 塩基。青は元の配列がそのまま戻った k）",
            xaxis=dict(title="k", type="linear", dtick=2),
            yaxis=dict(title="塩基"),
            showlegend=False,
        ),
    )
    write_fragment(longest, "debruijn-longest", x_title=None)
    Path("figures/debruijn-region.html").write_text(
        f'<div class="dna">{result["region"]}</div>\n'
        f'<p class="dna-caption">chr1: {result["start"]:,}〜{result["start"] + len(result["region"]) - 1:,} 番目</p>\n',
        encoding="utf-8",
    )


if __name__ == "__main__":
    {"analyze": analyze, "draw": draw}[sys.argv[1]]()
