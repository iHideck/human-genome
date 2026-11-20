"""Plotly の図を、サイトのページに埋め込める HTML の断片として書き出す。"""

from pathlib import Path

import plotly.graph_objects as go

FIGURES_DIR = Path("figures")

BLUE = "#2a78d6"
GRAY = "#a3a29b"
# 塩基の色（ライトモード用）。ダークモードの色は docs/javascripts/figures.js が差し替える。
# 慣習の A 緑・C 青・G 黄・T 赤を基に、色覚の多様性を検査して決めた。docs/stylesheets/bases.css と同じ値にする。
BASE_COLORS = {"A": "#248a0f", "C": "#3681e2", "G": "#e6a100", "T": "#f25a73", "N": GRAY}
# サイトのライトとダークの両方で読める中間の灰色。背景は透明にして、ページの色に合わせる。
_INK = "#8a8984"
_GRID = "rgba(138, 137, 132, 0.25)"


def write_fragment(
    figure: go.Figure, name: str, height: int = 420, x_title: str | None = "染色体", left: int = 50
) -> Path:
    """図のデータを JSON として埋め込んだ断片を書く。描くのは docs/javascripts/figures.js。

    plotly.js はページの最後で読み込まれるので、断片の中で直接 Plotly を呼ぶと、まだ無くて描けない。
    """
    figure.update_layout(
        template="none",
        paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)",
        font=dict(color=_INK),
        margin=dict(l=left, r=20, t=50, b=40),
        bargap=0.25,
    )
    if x_title:
        figure.update_xaxes(showgrid=False, linecolor=_GRID, type="category", title_text=x_title)
    else:
        figure.update_xaxes(gridcolor=_GRID, zeroline=False)
    figure.update_yaxes(gridcolor=_GRID, zeroline=False)
    data = figure.to_json().replace("</", "<\\/")
    html = (
        f'<div class="plotly-figure" style="height:{height}px">'
        f'<script type="application/json">{data}</script></div>'
    )
    FIGURES_DIR.mkdir(exist_ok=True)
    path = FIGURES_DIR / f"{name}.html"
    path.write_text(html + "\n", encoding="utf-8")
    return path
