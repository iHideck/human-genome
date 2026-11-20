"""単元10: 完成版ゲノム T2T-CHM13 と、GRCh38 を比べる。

    python -m human_genome.t2t download   # T2T-CHM13 を data/ に取る（930MB）
    python -m human_genome.t2t analyze    # 染色体ごとの塩基と、100kb ごとの GC 含量を数える（数十分）
    python -m human_genome.t2t draw       # figures/ に図を書く
"""

import re
import sys
from dataclasses import asdict
from pathlib import Path

import pandas as pd
import plotly.graph_objects as go

from human_genome.charts import BLUE, GRAY, write_fragment
from human_genome.composition import count_bases
from human_genome.genome import download as download_file
from human_genome.genome import read_records
from human_genome.windows import _AT_RICH, _GC_RICH, _MIDDLE, MIN_ACGT, NUCLEAR, _values, count_windows

T2T_URL = (
    "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/009/914/755/GCF_009914755.1_T2T-CHM13v2.0/"
    "GCF_009914755.1_T2T-CHM13v2.0_genomic.fna.gz"
)
T2T_PATH = Path("data/T2T-CHM13v2.0_genomic.fna.gz")
OVERVIEW_PATH = Path("results/t2t_overview.csv")
WINDOWS_PATH = Path("results/t2t_gc_windows.csv")
GRCH38_OVERVIEW_PATH = Path("results/chromosome_overview.csv")
GRCH38_WINDOWS_PATH = Path("results/gc_windows.csv")
_CHROMOSOME = re.compile(r"Homo sapiens isolate CHM13 chromosome (\w+), alternate assembly T2T-CHM13v2\.0$")
ACROCENTRIC = ["13", "14", "15", "21", "22"]


def t2t_chromosome_name(description: str) -> str | None:
    match = _CHROMOSOME.search(description)
    return match.group(1) if match else None


def download() -> None:
    download_file(T2T_URL, T2T_PATH)


def analyze() -> None:
    rows, tables = [], []
    for record in read_records(T2T_PATH):
        name = t2t_chromosome_name(record.description)
        if name not in NUCLEAR:
            continue
        print(f"chr{name}", file=sys.stderr)
        seq = str(record.seq)
        rows.append({"chromosome": name, "accession": record.id, **asdict(count_bases(seq))})
        table = count_windows(seq)
        table.insert(0, "chromosome", name)
        tables.append(table)
    pd.DataFrame(rows).to_csv(OVERVIEW_PATH, index=False)
    pd.concat(tables).to_csv(WINDOWS_PATH, index=False)


def compare() -> pd.DataFrame:
    old = pd.read_csv(GRCH38_OVERVIEW_PATH, dtype={"chromosome": str}).set_index("chromosome").loc[NUCLEAR]
    new = pd.read_csv(OVERVIEW_PATH, dtype={"chromosome": str}).set_index("chromosome").loc[NUCLEAR]
    table = pd.DataFrame(
        {
            "grch38_length": old["length"],
            "grch38_n": old["n"],
            "t2t_length": new["length"],
            "t2t_n": new["n"],
            "grch38_acgt": old[["a", "c", "g", "t"]].sum(axis=1),
            "t2t_acgt": new[["a", "c", "g", "t"]].sum(axis=1),
        }
    )
    table["added"] = table["t2t_acgt"] - table["grch38_acgt"]
    return table


def _heatmap(path: Path, chromosomes: list[str], title: str, name: str, x_max: float) -> None:
    table = pd.read_csv(path, dtype={"chromosome": str})
    table = table[table["chromosome"].isin(chromosomes)]
    table["gc_percent"] = (table["gc"] / table["acgt"] * 100).where(table["acgt"] >= MIN_ACGT).round(1)
    grid = table.pivot(index="chromosome", columns="start", values="gc_percent").reindex(chromosomes[::-1])
    mean, low, high = 40.9, 33.0, 55.0
    figure = go.Figure(
        go.Heatmap(
            z=[_values(row) for row in grid.to_numpy()],
            x0=0,
            dx=0.1,
            y=[f"chr{c}" for c in grid.index],
            zmin=low,
            zmax=high,
            colorscale=[[0, _AT_RICH], [(mean - low) / (high - low), _MIDDLE], [1, _GC_RICH]],
            colorbar=dict(title="GC 含量（%）", thickness=12),
            hoverongaps=False,
            hovertemplate="%{y} %{x:.1f} Mb<br>GC 含量: %{z:.1f}%<extra></extra>",
        ),
        layout=dict(
            title=title,
            xaxis=dict(title="染色体の上の位置（Mb）", type="linear", range=[0, x_max], showgrid=False),
            yaxis=dict(type="category"),
        ),
    )
    write_fragment(figure, name, height=300, x_title=None)


def draw() -> None:
    table = compare()
    lengths = go.Figure(
        [
            go.Bar(
                name="GRCh38 の決まった塩基",
                x=table.index.tolist(),
                y=(table["grch38_acgt"] / 1e6).round(2).tolist(),
                marker_color=GRAY,
                hovertemplate="chr%{x}<br>GRCh38: %{y:.1f} Mb<extra></extra>",
            ),
            go.Bar(
                name="T2T-CHM13 の決まった塩基",
                x=table.index.tolist(),
                y=(table["t2t_acgt"] / 1e6).round(2).tolist(),
                marker_color=BLUE,
                hovertemplate="chr%{x}<br>T2T-CHM13: %{y:.1f} Mb<extra></extra>",
            ),
        ],
        layout=dict(
            title="染色体ごとの、決まった塩基の長さ",
            barmode="group",
            yaxis_title="Mb",
            legend=dict(orientation="h", y=-0.2, traceorder="normal"),
        ),
    )
    write_fragment(lengths, "t2t-lengths")

    added = go.Figure(
        go.Bar(
            x=table.index.tolist(),
            y=(table["added"] / 1e6).round(2).tolist(),
            marker_color=BLUE,
            hovertemplate="chr%{x}<br>%{y:.1f} Mb 増えた<extra></extra>",
        ),
        layout=dict(title="T2T-CHM13 で増えた、決まった塩基（Mb）", yaxis_title="Mb", showlegend=False),
    )
    write_fragment(added, "t2t-added")

    for path, title, name in [
        (GRCH38_WINDOWS_PATH, "GRCh38: 端部動原体型の染色体（空白は N）", "t2t-acrocentric-grch38"),
        (WINDOWS_PATH, "T2T-CHM13: 同じ染色体", "t2t-acrocentric-t2t"),
    ]:
        _heatmap(path, ACROCENTRIC, title, name, x_max=110)

    total = table.sum()
    Path("figures/t2t-numbers.md").write_text(
        "| 数えたもの | GRCh38 | T2T-CHM13 |\n|---|---|---|\n"
        f"| 染色体（1〜22・X・Y）の長さ | {total['grch38_length'] / 1e6:,.1f} Mb | {total['t2t_length'] / 1e6:,.1f} Mb |\n"
        f"| 決まった塩基 | {total['grch38_acgt'] / 1e6:,.1f} Mb | {total['t2t_acgt'] / 1e6:,.1f} Mb |\n"
        f"| N | {total['grch38_n'] / 1e6:,.1f} Mb | {int(total['t2t_n']):,} 塩基 |\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    {"download": download, "analyze": analyze, "draw": draw}[sys.argv[1]]()
