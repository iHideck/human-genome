"""単元1: 染色体ごとの長さ・GC 含量・N の割合・ソフトマスクの割合。

    python -m human_genome.overview analyze   # ゲノムを読み、results/ に CSV を書く（数分）
    python -m human_genome.overview draw      # CSV から figures/ に図を書く
"""

import sys
from dataclasses import asdict
from pathlib import Path

import pandas as pd
import plotly.graph_objects as go

from human_genome.charts import BASE_COLORS, BLUE, GRAY, write_fragment
from human_genome.composition import chromosome_name, count_bases
from human_genome.genome import read_records

RESULT_PATH = Path("results/chromosome_overview.csv")
CHROMOSOME_ORDER = [str(i) for i in range(1, 23)] + ["X", "Y", "MT"]


def analyze() -> pd.DataFrame:
    rows = []
    for record in read_records():
        name = chromosome_name(record.description)
        if name is None:
            continue
        print(f"chr{name}", file=sys.stderr)
        rows.append({"chromosome": name, "accession": record.id, **asdict(count_bases(str(record.seq)))})
    table = pd.DataFrame(rows)
    table["chromosome"] = pd.Categorical(table["chromosome"], CHROMOSOME_ORDER, ordered=True)
    table = table.sort_values("chromosome")
    RESULT_PATH.parent.mkdir(exist_ok=True)
    table.to_csv(RESULT_PATH, index=False)
    return table


def load() -> pd.DataFrame:
    table = pd.read_csv(RESULT_PATH, dtype={"chromosome": str})
    acgt = table[["a", "c", "g", "t"]].sum(axis=1)
    table["label"] = "chr" + table["chromosome"]
    table["acgt"] = acgt
    table["gc_percent"] = (table["g"] + table["c"]) / acgt * 100
    table["n_percent"] = table["n"] / table["length"] * 100
    table["soft_masked_percent"] = table["soft_masked"] / table["length"] * 100
    return table


def draw() -> None:
    table = load()
    nuclear = table[table["chromosome"] != "MT"]

    length = go.Figure(
        [
            go.Bar(
                name="決まった塩基（A・C・G・T）",
                x=nuclear["chromosome"],
                y=nuclear["acgt"] / 1e6,
                marker_color=BLUE,
                hovertemplate="chr%{x}<br>決まった塩基: %{y:.1f} Mb<extra></extra>",
            ),
            go.Bar(
                name="未決定（N）",
                x=nuclear["chromosome"],
                y=nuclear["n"] / 1e6,
                marker_color=GRAY,
                hovertemplate="chr%{x}<br>N: %{y:.1f} Mb<extra></extra>",
            ),
        ],
        layout=dict(
            title="染色体の長さ（Mb = 100 万塩基）",
            barmode="stack",
            yaxis_title="Mb",
            legend=dict(orientation="h", y=-0.2, traceorder="normal"),
        ),
    )
    write_fragment(length, "overview-length")

    genome_gc = (nuclear["g"].sum() + nuclear["c"].sum()) / nuclear["acgt"].sum() * 100
    gc = go.Figure(
        go.Scatter(
            x=nuclear["chromosome"],
            y=nuclear["gc_percent"],
            mode="markers",
            marker=dict(color=BLUE, size=10),
            hovertemplate="chr%{x}<br>GC 含量: %{y:.2f}%<extra></extra>",
        ),
        layout=dict(title="染色体ごとの GC 含量", yaxis_title="GC 含量（%）", showlegend=False),
    )
    gc.add_hline(
        y=genome_gc,
        line=dict(color=GRAY, dash="dot", width=2),
        annotation_text=f"核ゲノム全体 {genome_gc:.1f}%",
        annotation_position="top left",
    )
    write_fragment(gc, "overview-gc")

    masked = go.Figure(
        go.Scatter(
            x=nuclear["chromosome"],
            y=nuclear["soft_masked_percent"],
            mode="markers",
            marker=dict(color=BLUE, size=10),
            hovertemplate="chr%{x}<br>くり返し配列: %{y:.1f}%<extra></extra>",
        ),
        layout=dict(
            title="くり返し配列（小文字の塩基）の割合",
            yaxis_title="染色体の長さに対する割合（%）",
            showlegend=False,
        ),
    )
    write_fragment(masked, "overview-soft-masked")

    bases = go.Figure(
        [
            go.Bar(
                name=base,
                x=nuclear["chromosome"],
                y=nuclear[base.lower()] / nuclear["acgt"] * 100,
                marker_color=BASE_COLORS[base],
                hovertemplate=f"chr%{{x}}<br>{base}: %{{y:.1f}}%<extra></extra>",
            )
            for base in "ACGT"
        ],
        layout=dict(
            title="染色体ごとの塩基の割合",
            barmode="stack",
            yaxis=dict(title="決まった塩基に対する割合（%）", range=[0, 100]),
            legend=dict(orientation="h", y=-0.2, traceorder="normal"),
        ),
    )
    write_fragment(bases, "overview-bases")

    pairs = go.Figure(
        [
            go.Scatter(
                x=[0, 35],
                y=[0, 35],
                mode="lines",
                line=dict(color=GRAY, dash="dot", width=2),
                hoverinfo="skip",
                showlegend=False,
            ),
            *[
                go.Scatter(
                    name=f"{left} と {right}",
                    x=nuclear[left.lower()] / nuclear["acgt"] * 100,
                    y=nuclear[right.lower()] / nuclear["acgt"] * 100,
                    customdata=nuclear["chromosome"],
                    mode="markers",
                    marker=dict(color=BASE_COLORS[left], size=10, line=dict(color=BASE_COLORS[right], width=3)),
                    hovertemplate=f"chr%{{customdata}}<br>{left}: %{{x:.2f}}%<br>{right}: %{{y:.2f}}%<extra></extra>",
                )
                for left, right in [("A", "T"), ("G", "C")]
            ],
        ],
        layout=dict(
            title="1本の鎖の上でも A ≒ T、G ≒ C（シャルガフの第2法則）",
            xaxis=dict(title="A・G の割合（%）", range=[15, 35], type="linear"),
            yaxis=dict(title="T・C の割合（%）", range=[15, 35]),
            legend=dict(orientation="h", y=-0.2),
        ),
    )
    write_fragment(pairs, "overview-pairs", x_title=None)

    summary = table[["label", "accession", "length", "acgt", "n_percent", "gc_percent", "soft_masked_percent"]]
    summary = summary.rename(
        columns={
            "label": "染色体",
            "accession": "RefSeq の ID",
            "length": "長さ（塩基）",
            "acgt": "決まった塩基",
            "n_percent": "N（%）",
            "gc_percent": "GC 含量（%）",
            "soft_masked_percent": "くり返し配列（%）",
        }
    )
    Path("figures/overview-table.md").write_text(
        summary.to_markdown(index=False, floatfmt=".1f", intfmt=","), encoding="utf-8"
    )


if __name__ == "__main__":
    {"analyze": analyze, "draw": draw}[sys.argv[1]]()
