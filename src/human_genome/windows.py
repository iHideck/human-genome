"""単元2: 染色体を 100kb の区間に切り、区間ごとの GC 含量を数える。

    python -m human_genome.windows analyze   # ゲノムを読み、results/gc_windows.csv を書く（数十分）
    python -m human_genome.windows draw      # figures/ に図を書く
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.graph_objects as go

from human_genome.charts import GRAY, write_fragment
from human_genome.composition import chromosome_name
from human_genome.genome import read_records

RESULT_PATH = Path("results/gc_windows.csv")
WINDOW = 100_000
NUCLEAR = [str(i) for i in range(1, 23)] + ["X", "Y"]
# 決まった塩基がこれより少ない区間は、GC 含量があてにならないので空白にする
MIN_ACGT = WINDOW // 2

# AT が多い ↔ GC が多い。真ん中（ゲノム全体の平均）は灰色
_AT_RICH, _MIDDLE, _GC_RICH = "#d95926", "#c9c8c2", "#256abf"


def count_windows(seq: str, window: int = WINDOW) -> pd.DataFrame:
    """区間ごとの、決まった塩基（A・C・G・T）の数と、G・C の数。"""
    codes = np.frombuffer(seq.upper().encode("ascii"), dtype=np.uint8)
    starts = np.arange(0, len(codes), window)
    is_acgt = np.isin(codes, np.frombuffer(b"ACGT", dtype=np.uint8))
    is_gc = (codes == ord("G")) | (codes == ord("C"))
    return pd.DataFrame(
        {
            "start": starts,
            "length": np.minimum(window, len(codes) - starts),
            "acgt": np.add.reduceat(is_acgt, starts),
            "gc": np.add.reduceat(is_gc, starts),
        }
    )


def analyze() -> None:
    tables = []
    for record in read_records():
        name = chromosome_name(record.description)
        if name not in NUCLEAR:
            continue
        print(f"chr{name}", file=sys.stderr)
        table = count_windows(str(record.seq))
        table.insert(0, "chromosome", name)
        tables.append(table)
    RESULT_PATH.parent.mkdir(exist_ok=True)
    pd.concat(tables).to_csv(RESULT_PATH, index=False)


def load() -> pd.DataFrame:
    table = pd.read_csv(RESULT_PATH, dtype={"chromosome": str})
    table["gc_percent"] = (table["gc"] / table["acgt"] * 100).where(table["acgt"] >= MIN_ACGT).round(1)
    table["mb"] = table["start"] / 1e6
    return table


def _values(series) -> list[float | None]:
    # JSON を小さくするため、numpy の配列ではなく、丸めた数の並びで埋め込む
    return [None if pd.isna(v) else float(v) for v in series]


def draw() -> None:
    table = load()
    known = table[table["gc_percent"].notna()]
    mean = known["gc"].sum() / known["acgt"].sum() * 100
    low, high = 33.0, 55.0

    grid = table.pivot(index="chromosome", columns="mb", values="gc_percent").reindex(NUCLEAR[::-1])
    heatmap = go.Figure(
        go.Heatmap(
            z=[_values(row) for row in grid.to_numpy()],
            x0=0,
            dx=WINDOW / 1e6,
            y=list(grid.index),
            zmin=low,
            zmax=high,
            colorscale=[[0, _AT_RICH], [(mean - low) / (high - low), _MIDDLE], [1, _GC_RICH]],
            colorbar=dict(title="GC 含量（%）", thickness=12),
            hoverongaps=False,
            hovertemplate="chr%{y} %{x:.1f} Mb<br>GC 含量: %{z:.1f}%<extra></extra>",
        ),
        layout=dict(
            title="100kb ごとの GC 含量（青: GC が多い・橙: AT が多い・空白: N）",
            xaxis=dict(title="染色体の上の位置（Mb）", type="linear", showgrid=False),
            yaxis=dict(title="染色体", type="category"),
        ),
    )
    write_fragment(heatmap, "windows-heatmap", height=620, x_title=None)

    lines = go.Figure(
        [
            go.Scatter(
                x0=0,
                dx=WINDOW / 1e6,
                y=_values(part["gc_percent"]),
                mode="lines",
                line=dict(color=_GC_RICH, width=1.5),
                connectgaps=False,
                visible=name == "1",
                hovertemplate=f"chr{name} %{{x:.1f}} Mb<br>GC 含量: %{{y:.1f}}%<extra></extra>",
            )
            for name, part in table.groupby("chromosome", sort=False)
        ],
        layout=dict(
            title="1 本の染色体に沿った GC 含量",
            xaxis=dict(title="染色体の上の位置（Mb）", type="linear"),
            yaxis=dict(title="GC 含量（%）", range=[low - 3, high + 10]),
            showlegend=False,
            updatemenus=[
                dict(
                    buttons=[
                        dict(label=f"chr{name}", method="update", args=[{"visible": [n == name for n in NUCLEAR]}])
                        for name in NUCLEAR
                    ],
                    x=1,
                    xanchor="right",
                    y=1.15,
                    yanchor="top",
                )
            ],
        ),
    )
    lines.add_hline(y=mean, line=dict(color=GRAY, dash="dot", width=2), annotation_text=f"平均 {mean:.1f}%")
    write_fragment(lines, "windows-line", x_title=None)

    bins = known["gc_percent"].round().value_counts().sort_index()
    histogram = go.Figure(
        go.Bar(
            x=_values(bins.index),
            y=[int(v) for v in bins],
            marker_color=_GC_RICH,
            hovertemplate="GC 含量 %{x:.0f}%<br>%{y:,} 区間<extra></extra>",
        ),
        layout=dict(
            title="区間の GC 含量の分布",
            xaxis=dict(title="GC 含量（%）", type="linear"),
            yaxis_title="区間の数",
            bargap=0.05,
        ),
    )
    histogram.add_vline(x=mean, line=dict(color=GRAY, dash="dot", width=2))
    write_fragment(histogram, "windows-histogram", x_title=None)


if __name__ == "__main__":
    {"analyze": analyze, "draw": draw}[sys.argv[1]]()
