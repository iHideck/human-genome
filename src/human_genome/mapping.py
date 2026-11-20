"""単元8: リードを染色体に並べる（マッピング）。

    python -m human_genome.mapping analyze   # chr21 の索引を作り、単元4のリードを並べる（数分）
    python -m human_genome.mapping draw      # figures/ に図を書く
"""

import json
import sys
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.graph_objects as go

from human_genome.alignment import reverse_complement
from human_genome.charts import BLUE, GRAY, write_fragment
from human_genome.fastq import READS, read_fastq
from human_genome.genome import read_records

SUMMARY_PATH = Path("results/mapping_summary.json")
POSITIONS_PATH = Path("results/mapping_positions.csv")
MISMATCH_PATH = Path("results/mapping_mismatches.csv")
CHROMOSOME, ACCESSION = "21", "NC_000021."
SEED = 12
MAX_MISMATCHES = 2
# これより多く現れる種は、くり返し配列の中なので使わない
MAX_SEED_HITS = 200
BIN = 1_000_000

_CODES = np.full(256, 4, dtype=np.uint8)
for _i, _base in enumerate("ACGT"):
    _CODES[ord(_base)] = _CODES[ord(_base.lower())] = _i


def seed_key(seq: str) -> int | None:
    key = 0
    for base in seq:
        code = "ACGT".find(base)
        if code < 0:
            return None
        key = key * 4 + code
    return key


@dataclass
class Index:
    """参照配列のすべての位置の SEED-mer を、番号の順に並べたもの。"""

    reference: str
    keys: np.ndarray
    positions: np.ndarray

    @classmethod
    def build(cls, reference: str, seed: int = SEED) -> "Index":
        codes = _CODES[np.frombuffer(reference.encode("ascii"), dtype=np.uint8)]
        n = len(codes) - seed + 1
        keys = np.zeros(n, dtype=np.int64)
        for j in range(seed):
            keys = keys * 4 + codes[j : j + n]
        invalid = np.concatenate([[0], np.cumsum(codes == 4, dtype=np.int64)])
        valid = invalid[seed : seed + n] == invalid[:n]
        positions = np.flatnonzero(valid).astype(np.int64)
        keys = keys[valid]
        order = np.argsort(keys, kind="stable")
        return cls(reference.upper(), keys[order], positions[order])

    def lookup(self, key: int) -> np.ndarray:
        lo, hi = np.searchsorted(self.keys, [key, key + 1])
        return self.positions[lo:hi]


@dataclass(frozen=True)
class Hit:
    start: int  # 0 始まり
    strand: str
    mismatches: tuple[int, ...]  # リードの向きでの、違う位置（0 始まり）


def mismatches(read: str, reference: str) -> list[int]:
    return [i for i, (a, b) in enumerate(zip(read, reference)) if a != b or a == "N"]


def map_read(read: str, index: Index, seed: int = SEED, limit: int = MAX_MISMATCHES) -> tuple[list[Hit], bool]:
    """違いが limit 個以下で並ぶ所を、最も違いの少ないものだけ返す。2 つ目は、種がくり返しで使えなかったか。"""
    found: dict[tuple[int, str], Hit] = {}
    repetitive = False
    for strand, seq in [("+", read), ("-", reverse_complement(read))]:
        for offset in range(0, len(seq) - seed + 1, seed):
            key = seed_key(seq[offset : offset + seed])
            if key is None:
                continue
            hits = index.lookup(key)
            if len(hits) > MAX_SEED_HITS:
                repetitive = True
                continue
            for position in hits:
                start = int(position) - offset
                if (start, strand) in found or start < 0 or start + len(seq) > len(index.reference):
                    continue
                diff = mismatches(seq, index.reference[start : start + len(seq)])
                if len(diff) <= limit:
                    # 逆向きに並んだリードは、違う位置をリードの向きに戻す
                    in_read = diff if strand == "+" else [len(seq) - 1 - i for i in reversed(diff)]
                    found[(start, strand)] = Hit(start, strand, tuple(in_read))
    if not found:
        return [], repetitive
    best = min(len(h.mismatches) for h in found.values())
    return sorted((h for h in found.values() if len(h.mismatches) == best), key=lambda h: h.start), repetitive


def analyze() -> None:
    record = next(r for r in read_records() if r.id.startswith(ACCESSION))
    reference = str(record.seq)
    index = Index.build(reference)
    print(f"索引: {len(index.keys):,} 個の種", file=sys.stderr)
    outcome = Counter()
    by_mismatches = Counter()
    position_errors = Counter()
    starts = []
    examples = []
    length = 0
    for read in read_fastq(limit=READS):
        length = len(read.sequence)
        hits, repetitive = map_read(read.sequence, index)
        if not hits:
            outcome["repeat" if repetitive else "unmapped"] += 1
            continue
        if len(hits) > 1:
            outcome["multi"] += 1
            continue
        hit = hits[0]
        outcome["unique"] += 1
        by_mismatches[len(hit.mismatches)] += 1
        position_errors.update(hit.mismatches)
        starts.append(hit.start)
        if len(examples) < 8 and hit.mismatches:
            seq = read.sequence if hit.strand == "+" else reverse_complement(read.sequence)
            examples.append({"read": seq, "reference": index.reference[hit.start : hit.start + length].upper(),
                             "start": hit.start + 1, "strand": hit.strand, "quality": read.quality})
    total = sum(outcome.values())
    SUMMARY_PATH.write_text(
        json.dumps({"reads": total, "chromosome": CHROMOSOME, "reference_length": len(reference),
                    "seeds": len(index.keys), "outcome": dict(outcome),
                    "by_mismatches": {str(k): v for k, v in sorted(by_mismatches.items())},
                    "examples": examples}, indent=2) + "\n",
        encoding="utf-8",
    )
    counts = pd.Series(np.array(starts) // BIN).value_counts().sort_index()
    bins = np.arange(len(reference) // BIN + 1)
    pd.DataFrame({"start": bins * BIN, "reads": counts.reindex(bins, fill_value=0).to_numpy()}).to_csv(
        POSITIONS_PATH, index=False
    )
    pd.DataFrame({"position": np.arange(1, length + 1),
                  "mismatches": [position_errors.get(i, 0) for i in range(length)]}).to_csv(MISMATCH_PATH, index=False)


def _example_html(example: dict) -> str:
    def cell(base: str, same: bool) -> str:
        kind = base.lower() if base in "ACGT" else "n"
        return f'<span class="base base-{kind}{"" if same else " diff"}">{base}</span>'

    same = [a == b for a, b in zip(example["read"], example["reference"])]
    strand = "そのまま" if example["strand"] == "+" else "逆相補にして"
    return (
        '<div class="alignment-block">'
        f'<div class="alignment-row">{"".join(cell(b, True) for b in example["reference"])}</div>'
        f'<div class="alignment-row marks">{"".join("<span>|</span>" if s else "<span>×</span>" for s in same)}</div>'
        f'<div class="alignment-row">{"".join(cell(b, s) for b, s in zip(example["read"], same))}</div>'
        f'<p class="dna-caption">上: chr21 の {example["start"]:,} 番目から・下: リード（{strand}）</p></div>'
    )


def draw() -> None:
    summary = json.loads(SUMMARY_PATH.read_text(encoding="utf-8"))
    outcome = summary["outcome"]
    labels = {"unique": "1 か所に並んだ", "multi": "複数の場所に同じくらい並んだ", "repeat": "種がくり返し配列にしかない",
              "unmapped": "21 番には並ばない"}
    total = summary["reads"]
    Path("figures/mapping-outcome.md").write_text(
        "| 結果 | リード | 割合 |\n|---|---|---|\n"
        + "".join(f"| {labels[k]} | {outcome.get(k, 0):,} 本 | {outcome.get(k, 0) / total * 100:.2f}% |\n" for k in labels),
        encoding="utf-8",
    )

    by_count = summary["by_mismatches"]
    count_figure = go.Figure(
        go.Bar(
            x=[f"{k} 個" for k in by_count],
            y=list(by_count.values()),
            marker_color=BLUE,
            hovertemplate="違い %{x}<br>%{y:,} 本<extra></extra>",
        ),
        layout=dict(
            title="1 か所に並んだリードの、参照配列との違いの数",
            xaxis=dict(title="違いの数", type="category"),
            yaxis_title="リードの数",
            showlegend=False,
        ),
    )
    write_fragment(count_figure, "mapping-mismatch-counts", height=360, x_title=None)

    errors = pd.read_csv(MISMATCH_PATH)
    unique = outcome["unique"]
    error_figure = go.Figure(
        go.Bar(
            x=errors["position"],
            y=errors["mismatches"] / unique * 100,
            marker_color=BLUE,
            hovertemplate="位置 %{x}<br>違い %{y:.2f}%<extra></extra>",
        ),
        layout=dict(
            title="リードの中の位置ごとの、参照配列との違いの割合",
            xaxis=dict(title="リードの中の位置", type="linear", dtick=5),
            yaxis_title="違った割合（%）",
            showlegend=False,
        ),
    )
    write_fragment(error_figure, "mapping-mismatches", x_title=None)

    positions = pd.read_csv(POSITIONS_PATH)
    coverage = go.Figure(
        go.Bar(
            x=positions["start"] / 1e6,
            y=positions["reads"],
            marker_color=[BLUE if r else GRAY for r in positions["reads"]],
            hovertemplate="%{x:.0f} Mb から 1Mb<br>%{y} 本<extra></extra>",
        ),
        layout=dict(
            title="21 番染色体の 1Mb ごとに並んだリードの数",
            xaxis=dict(title="21 番染色体の上の位置（Mb）", type="linear"),
            yaxis_title="リードの数",
            showlegend=False,
            bargap=0.1,
        ),
    )
    write_fragment(coverage, "mapping-coverage", x_title=None)

    Path("figures/mapping-examples.html").write_text(
        '<div class="alignment">' + "".join(_example_html(e) for e in summary["examples"][:3]) + "</div>\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    {"analyze": analyze, "draw": draw}[sys.argv[1]]()
