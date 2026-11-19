"""Plotly の図を、サイトのページに埋め込める HTML の断片として書き出す。"""

from pathlib import Path

import plotly.graph_objects as go

FIGURES_DIR = Path("figures")


def write_fragment(figure: go.Figure, name: str) -> Path:
    # plotly.js はサイト全体で一度だけ読み込む（mkdocs.yml の extra_javascript）。
    # 断片ごとに読み込むと、ページが重くなる。
    figure.update_layout(template="plotly_white", margin=dict(l=40, r=20, t=50, b=40))
    html = figure.to_html(
        full_html=False,
        include_plotlyjs=False,
        div_id=f"figure-{name}",
        config={"responsive": True, "displaylogo": False},
    )
    FIGURES_DIR.mkdir(exist_ok=True)
    path = FIGURES_DIR / f"{name}.html"
    path.write_text(html + "\n", encoding="utf-8")
    return path
