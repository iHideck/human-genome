"""単元6: RefSeq の注釈（GFF）から遺伝子を読み、ゲノムの上の位置と形を調べる。

    python -m human_genome.genes download   # 注釈を data/ に取る（78MB）
    python -m human_genome.genes analyze    # results/ に CSV と JSON を書く
    python -m human_genome.genes draw       # figures/ に図を書く
"""

import gzip
import json
import sys
from collections import defaultdict
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path
from urllib.parse import unquote

import numpy as np
import pandas as pd
import plotly.graph_objects as go

from human_genome.charts import BASE_COLORS, BLUE, GRAY, write_fragment
from human_genome.genome import download as download_file

GFF_URL = (
    "https://ftp.ncbi.nlm.nih.gov/refseq/H_sapiens/annotation/GRCh38_latest/"
    "refseq_identifiers/GRCh38_latest_genomic.gff.gz"
)
GFF_PATH = Path("data/GRCh38_latest_genomic.gff.gz")
OVERVIEW_PATH = Path("results/chromosome_overview.csv")
WINDOWS_PATH = Path("results/gc_windows.csv")
GENES_PATH = Path("results/genes.csv")
TRANSCRIPTS_PATH = Path("results/mane_transcripts.csv")
MODELS_PATH = Path("results/gene_models.json")
NUCLEAR = [str(i) for i in range(1, 23)] + ["X", "Y"]
# 図で形を見せる遺伝子
SHOWCASE = ["INS", "HBB", "TP53", "BRCA1", "DMD"]
BIN = 1_000_000


@dataclass(frozen=True)
class Feature:
    seqid: str
    type: str
    start: int
    end: int
    strand: str
    attributes: dict[str, str]


def parse_attributes(text: str) -> dict[str, str]:
    """GFF の 9 列目（key=value;key=value）。値は % で符号化されている。"""
    pairs = (item.split("=", 1) for item in text.strip().split(";") if "=" in item)
    return {key: unquote(value) for key, value in pairs}


def read_gff(lines: Iterator[str], types: set[str]) -> Iterator[Feature]:
    for line in lines:
        if line.startswith("#"):
            continue
        columns = line.rstrip("\n").split("\t")
        if len(columns) != 9 or columns[2] not in types:
            continue
        yield Feature(
            columns[0], columns[2], int(columns[3]), int(columns[4]), columns[6], parse_attributes(columns[8])
        )


def download() -> None:
    download_file(GFF_URL, GFF_PATH)


def analyze() -> None:
    accessions = pd.read_csv(OVERVIEW_PATH, dtype={"chromosome": str}).set_index("accession")["chromosome"]
    accessions = accessions[accessions.isin(NUCLEAR)].to_dict()
    genes = []
    transcripts: dict[str, dict] = {}
    exons: dict[str, list[tuple[int, int]]] = defaultdict(list)
    cds: dict[str, list[tuple[int, int]]] = defaultdict(list)
    with gzip.open(GFF_PATH, "rt") as file:
        for f in read_gff(file, {"gene", "mRNA", "exon", "CDS"}):
            chromosome = accessions.get(f.seqid)
            if chromosome is None:
                continue
            a = f.attributes
            if f.type == "gene":
                genes.append(
                    {"chromosome": chromosome, "start": f.start, "end": f.end, "strand": f.strand,
                     "name": a.get("Name", ""), "biotype": a.get("gene_biotype", "")}
                )
            elif f.type == "mRNA" and "MANE Select" in a.get("tag", ""):
                transcripts[a["ID"]] = {"gene": a.get("gene", ""), "chromosome": chromosome, "start": f.start,
                                        "end": f.end, "strand": f.strand, "transcript": a.get("Name", "")}
            elif f.type == "exon":
                exons[a.get("Parent", "")].append((f.start, f.end))
            elif f.type == "CDS":
                cds[a.get("Parent", "")].append((f.start, f.end))

    rows, models = [], {}
    for key, t in transcripts.items():
        blocks = sorted(exons[key])
        coding = sorted(cds[key])
        rows.append({**t, "exons": len(blocks), "exon_length": sum(e - s + 1 for s, e in blocks),
                     "cds_length": sum(e - s + 1 for s, e in coding)})
        if t["gene"] in SHOWCASE:
            models[t["gene"]] = {**t, "exons": blocks, "cds": [min(s for s, _ in coding), max(e for _, e in coding)]}
    GENES_PATH.parent.mkdir(exist_ok=True)
    pd.DataFrame(genes).to_csv(GENES_PATH, index=False)
    pd.DataFrame(rows).sort_values(["chromosome", "start"]).to_csv(TRANSCRIPTS_PATH, index=False)
    MODELS_PATH.write_text(json.dumps([models[g] for g in SHOWCASE], ensure_ascii=False, indent=2) + "\n",
                           encoding="utf-8")


def density(genes: pd.DataFrame, windows: pd.DataFrame, size: int = BIN) -> pd.DataFrame:
    """size ごとの区間の、GC 含量と、始まりがその区間にある遺伝子の数。"""
    windows = windows.assign(bin=windows["start"] // size)
    table = windows.groupby(["chromosome", "bin"], sort=False)[["acgt", "gc"]].sum().reset_index()
    counts = genes.assign(bin=(genes["start"] - 1) // size).groupby(["chromosome", "bin"]).size()
    table["genes"] = [counts.get((c, b), 0) for c, b in zip(table["chromosome"], table["bin"])]
    table["gc_percent"] = table["gc"] / table["acgt"] * 100
    return table


def draw() -> None:
    genes = pd.read_csv(GENES_PATH, dtype={"chromosome": str})
    coding = genes[genes["biotype"] == "protein_coding"]
    overview = pd.read_csv(OVERVIEW_PATH, dtype={"chromosome": str}).set_index("chromosome").loc[NUCLEAR]
    acgt = overview[["a", "c", "g", "t"]].sum(axis=1)
    per_chromosome = pd.DataFrame(
        {
            "genes": coding.groupby("chromosome").size().reindex(NUCLEAR, fill_value=0),
            "gc_percent": (overview["g"] + overview["c"]) / acgt * 100,
            "mb": acgt / 1e6,
        }
    )
    per_chromosome["per_mb"] = per_chromosome["genes"] / per_chromosome["mb"]

    scatter = go.Figure(
        go.Scatter(
            x=per_chromosome["gc_percent"],
            y=per_chromosome["per_mb"],
            mode="markers+text",
            text=per_chromosome.index,
            textposition="top center",
            marker=dict(color=BLUE, size=10),
            customdata=per_chromosome["genes"],
            hovertemplate="chr%{text}<br>GC 含量 %{x:.1f}%<br>1Mb あたり %{y:.1f} 個（全部で %{customdata:,} 個）<extra></extra>",
        ),
        layout=dict(
            title="GC 含量が高い染色体ほど、遺伝子が密に並ぶ",
            xaxis=dict(title="染色体の GC 含量（%）", type="linear"),
            yaxis=dict(title="タンパク質をつくる遺伝子（1Mb あたり）"),
            showlegend=False,
        ),
    )
    write_fragment(scatter, "genes-by-chromosome", x_title=None)

    windows = pd.read_csv(WINDOWS_PATH, dtype={"chromosome": str})
    bins = density(coding, windows)
    bins = bins[bins["acgt"] >= BIN // 2]
    groups = [(f"{lo}〜{lo + 3}%", bins[(bins["gc_percent"] >= lo) & (bins["gc_percent"] < lo + 3)]) for lo in range(33, 57, 3)]
    boxes = go.Figure(
        go.Box(
            x=[label for label, part in groups for _ in range(len(part))],
            y=[v for _, part in groups for v in part["genes"]],
            marker=dict(color=BLUE, size=3),
            line_width=1.5,
            boxpoints="outliers",
            hovertemplate="%{x}<br>%{y} 個<extra></extra>",
        ),
        layout=dict(
            title="1Mb の区間ごとの遺伝子の数（区間の GC 含量で分ける）",
            xaxis=dict(title="区間の GC 含量", type="category"),
            yaxis=dict(title="タンパク質をつくる遺伝子の数"),
            showlegend=False,
        ),
    )
    write_fragment(boxes, "genes-by-gc", x_title=None)

    transcripts = pd.read_csv(TRANSCRIPTS_PATH, dtype={"chromosome": str})
    spans = np.log10(transcripts["end"] - transcripts["start"] + 1)
    edges = np.arange(2.5, 6.6, 0.1)
    counts, _ = np.histogram(spans, edges)
    span_figure = go.Figure(
        go.Bar(
            x=[float(10 ** ((a + b) / 2)) for a, b in zip(edges[:-1], edges[1:])],
            y=[int(c) for c in counts],
            width=[float(10**b - 10**a) for a, b in zip(edges[:-1], edges[1:])],
            marker_color=BLUE,
            hovertemplate="約 %{x:,.0f} 塩基<br>%{y} 遺伝子<extra></extra>",
        ),
        layout=dict(
            title="遺伝子の長さ（ゲノムの上で、始まりから終わりまで）",
            xaxis=dict(title="塩基（対数の目盛り）", type="log"),
            yaxis_title="遺伝子の数",
            showlegend=False,
        ),
    )
    write_fragment(span_figure, "genes-span", x_title=None)

    exon_counts = transcripts["exons"].clip(upper=60).value_counts().sort_index()
    exon_figure = go.Figure(
        go.Bar(
            x=[int(v) for v in exon_counts.index],
            y=[int(v) for v in exon_counts],
            marker_color=BLUE,
            hovertemplate="エキソン %{x} 個<br>%{y} 遺伝子<extra></extra>",
        ),
        layout=dict(
            title="1 つの遺伝子のエキソンの数（60 以上は 60 にまとめる）",
            xaxis=dict(title="エキソンの数", type="linear"),
            yaxis_title="遺伝子の数",
            showlegend=False,
        ),
    )
    write_fragment(exon_figure, "genes-exons", x_title=None)

    models = json.loads(MODELS_PATH.read_text(encoding="utf-8"))
    structure = go.Figure()
    for row, model in enumerate(models):
        length = model["end"] - model["start"] + 1

        def local(position: int, model: dict = model, length: int = length) -> float:
            # 転写の向きにそろえ、始まりを 0%・終わりを 100% にする
            offset = position - model["start"] if model["strand"] == "+" else model["end"] - position
            return offset / length * 100

        y = len(models) - row
        structure.add_shape(type="line", x0=0, x1=100, y0=y, y1=y, line=dict(color=GRAY, width=2))
        cds_start, cds_end = model["cds"]
        for start, end in model["exons"]:
            for lo, hi, half in [(start, end, 0.12), (max(start, cds_start), min(end, cds_end), 0.25)]:
                if lo > hi:
                    continue
                x0, x1 = sorted([local(lo), local(hi)])
                structure.add_shape(
                    type="rect", x0=x0, x1=max(x1, x0 + 0.25), y0=y - half, y1=y + half,
                    fillcolor=BASE_COLORS["C"] if half > 0.2 else GRAY, line_width=0,
                )
        structure.add_trace(
            go.Scatter(
                x=[0],
                y=[y + 0.42],
                mode="text",
                text=[f"{model['gene']}（{length / 1000:,.1f} kb・エキソン {len(model['exons'])} 個）"],
                textposition="middle right",
                hoverinfo="skip",
            )
        )
    structure.update_layout(
        title="遺伝子の形（長さをそろえて並べる）",
        xaxis=dict(title="転写の始まりから終わりまで（%）", type="linear", range=[-1, 101], showgrid=False),
        yaxis=dict(visible=False, range=[0.5, len(models) + 0.8]),
        showlegend=False,
    )
    write_fragment(structure, "genes-structure", height=380, x_title=None)

    total = transcripts["cds_length"].sum()
    Path("figures/genes-numbers.md").write_text(
        "| 数えたもの | 値 |\n|---|---|\n"
        f"| タンパク質をつくる遺伝子 | {len(coding):,} 個 |\n"
        f"| RNA として働く遺伝子（lncRNA・miRNA など） | {len(genes[genes['biotype'].str.contains('RNA')]):,} 個 |\n"
        f"| 代表の転写産物（MANE Select）の翻訳される部分の合計 | {total / 1e6:.1f} Mb（核ゲノムの {total / acgt.sum() * 100:.2f}%） |\n"
        f"| 代表の転写産物が覆う範囲（イントロンを含む）の合計 | {(transcripts['end'] - transcripts['start'] + 1).sum() / 1e6:,.0f} Mb |\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    {"download": download, "analyze": analyze, "draw": draw}[sys.argv[1]]()
