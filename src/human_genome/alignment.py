"""単元7: 配列アラインメント（動的計画法）とドットプロット。

    python -m human_genome.alignment analyze   # chr11 からグロビンの遺伝子を切り出して比べる（数分）
    python -m human_genome.alignment draw      # figures/ に図を書く
"""

import json
import sys
from dataclasses import dataclass
from pathlib import Path

import pandas as pd
import plotly.graph_objects as go

from human_genome.charts import BLUE, write_fragment
from human_genome.genome import read_records

RESULT_PATH = Path("results/globins.json")
GENES_PATH = Path("results/genes.csv")
GLOBINS = ["HBB", "HBD", "HBG1", "HBE1"]
WORD = 12
_COMPLEMENT = str.maketrans("ACGTacgtN", "TGCAtgcaN")


@dataclass(frozen=True)
class Scoring:
    match: int = 1
    mismatch: int = -1
    gap: int = -2


@dataclass(frozen=True)
class Alignment:
    score: int
    top: str
    bottom: str
    # 並べた範囲（0 始まり、終わりは含まない）
    top_range: tuple[int, int]
    bottom_range: tuple[int, int]

    @property
    def identity(self) -> float:
        same = sum(a == b for a, b in zip(self.top, self.bottom))
        return same / len(self.top) if self.top else 0.0


def reverse_complement(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def align(a: str, b: str, scoring: Scoring = Scoring(), local: bool = False) -> Alignment:
    """local=False は Needleman-Wunsch（全体）、True は Smith-Waterman（局所）。"""
    rows, cols = len(a) + 1, len(b) + 1
    score = [[0] * cols for _ in range(rows)]
    if not local:
        for i in range(rows):
            score[i][0] = i * scoring.gap
        for j in range(cols):
            score[0][j] = j * scoring.gap
    best = (0, 0, 0)
    for i in range(1, rows):
        above, here = score[i - 1], score[i]
        for j in range(1, cols):
            diagonal = above[j - 1] + (scoring.match if a[i - 1] == b[j - 1] else scoring.mismatch)
            value = max(diagonal, above[j] + scoring.gap, here[j - 1] + scoring.gap)
            if local:
                value = max(value, 0)
                if value > best[0]:
                    best = (value, i, j)
            here[j] = value
    i, j = (best[1], best[2]) if local else (rows - 1, cols - 1)
    end_i, end_j = i, j
    top, bottom = [], []
    while i > 0 or j > 0:
        if local and score[i][j] == 0:
            break
        if i > 0 and j > 0 and score[i][j] == score[i - 1][j - 1] + (
            scoring.match if a[i - 1] == b[j - 1] else scoring.mismatch
        ):
            top.append(a[i - 1]); bottom.append(b[j - 1]); i -= 1; j -= 1
        elif i > 0 and score[i][j] == score[i - 1][j] + scoring.gap:
            top.append(a[i - 1]); bottom.append("-"); i -= 1
        else:
            top.append("-"); bottom.append(b[j - 1]); j -= 1
    final = score[end_i][end_j]
    return Alignment(final, "".join(reversed(top)), "".join(reversed(bottom)), (i, end_i), (j, end_j))


def word_matches(a: str, b: str, word: int = WORD) -> list[tuple[int, int]]:
    """a と b で、長さ word の同じ並びが現れる位置の組（ドットプロットの点）。"""
    index: dict[str, list[int]] = {}
    for j in range(len(b) - word + 1):
        index.setdefault(b[j : j + word], []).append(j)
    return [(i, j) for i in range(len(a) - word + 1) for j in index.get(a[i : i + word], [])]


def analyze() -> None:
    genes = pd.read_csv(GENES_PATH, dtype={"chromosome": str})
    globins = genes[genes["name"].isin(GLOBINS) & (genes["chromosome"] == "11")].set_index("name")
    record = next(r for r in read_records() if r.id.startswith("NC_000011."))
    sequences = {}
    for name in GLOBINS:
        row = globins.loc[name]
        seq = str(record.seq[row["start"] - 1 : row["end"]]).upper()
        sequences[name] = reverse_complement(seq) if row["strand"] == "-" else seq
    pairs = []
    for other in GLOBINS[1:]:
        result = align(sequences["HBB"], sequences[other], local=True)
        pairs.append({"other": other, "score": result.score, "identity": result.identity, "length": len(result.top),
                      "top": result.top, "bottom": result.bottom})
    RESULT_PATH.write_text(json.dumps({"sequences": sequences, "pairs": pairs}, indent=2) + "\n", encoding="utf-8")


def _alignment_html(top: str, bottom: str, width: int = 36, limit: int = 144) -> str:
    def cell(base: str, same: bool) -> str:
        kind = base.lower() if base in "ACGT" else "gap"
        return f'<span class="base base-{kind}{"" if same else " diff"}">{base}</span>'

    lines = []
    for start in range(0, min(len(top), limit), width):
        t, b = top[start : start + width], bottom[start : start + width]
        same = [x == y for x, y in zip(t, b)]
        lines.append(
            '<div class="alignment-block">'
            f'<div class="alignment-row">{"".join(cell(x, s) for x, s in zip(t, same))}</div>'
            f'<div class="alignment-row marks">{"".join("<span>|</span>" if s else "<span> </span>" for s in same)}</div>'
            f'<div class="alignment-row">{"".join(cell(y, s) for y, s in zip(b, same))}</div></div>'
        )
    return '<div class="alignment">' + "".join(lines) + "</div>\n"


def draw() -> None:
    result = json.loads(RESULT_PATH.read_text(encoding="utf-8"))
    sequences, pairs = result["sequences"], result["pairs"]
    figure = go.Figure()
    for index, pair in enumerate(pairs):
        dots = word_matches(sequences["HBB"], sequences[pair["other"]])
        figure.add_trace(
            go.Scatter(
                x=[j for _, j in dots],
                y=[i for i, _ in dots],
                mode="markers",
                marker=dict(color=BLUE, size=3),
                visible=index == 0,
                hovertemplate=f"HBB %{{y}}<br>{pair['other']} %{{x}}<extra></extra>",
            )
        )
    figure.update_layout(
        title=f"ドットプロット: 同じ {WORD} 塩基の並びに点を打つ",
        xaxis=dict(title="もう一方の遺伝子の位置", type="linear", constrain="domain"),
        yaxis=dict(title="HBB の位置", autorange="reversed", scaleanchor="x"),
        showlegend=False,
        updatemenus=[
            dict(
                buttons=[
                    dict(label=f"HBB と {p['other']}", method="update",
                         args=[{"visible": [k == i for k in range(len(pairs))]}])
                    for i, p in enumerate(pairs)
                ],
                x=1, xanchor="right", y=1.15, yanchor="top",
            )
        ],
    )
    write_fragment(figure, "alignment-dotplot", height=560, x_title=None)

    Path("figures/alignment-hbb-hbd.html").write_text(
        _alignment_html(pairs[0]["top"], pairs[0]["bottom"]), encoding="utf-8"
    )
    Path("figures/alignment-table.md").write_text(
        "| 比べた遺伝子 | 並んだ長さ | 一致した割合 | 得点 |\n|---|---|---|---|\n"
        + "".join(
            f"| HBB と {p['other']} | {p['length']:,} 塩基 | {p['identity'] * 100:.1f}% | {p['score']} |\n" for p in pairs
        ),
        encoding="utf-8",
    )


if __name__ == "__main__":
    {"analyze": analyze, "draw": draw}[sys.argv[1]]()
