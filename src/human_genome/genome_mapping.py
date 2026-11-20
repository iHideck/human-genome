"""単元8（つづき）: リードをゲノム全体に並べる。

ゲノム全体の索引は大きすぎるので、逆に、リードの種の索引を作り、ゲノムを 1 回なめて種を探す。

    python -m human_genome.genome_mapping analyze   # ゲノムを読み、results/genome_mapping.json を書く（数十分）
    python -m human_genome.genome_mapping draw      # figures/ に図を書く
"""

import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.graph_objects as go

from human_genome.alignment import reverse_complement
from human_genome.charts import BLUE, GRAY, write_fragment
from human_genome.composition import chromosome_name
from human_genome.fastq import READS, read_fastq
from human_genome.genome import read_records
from human_genome.mapping import _CODES, mismatches, seed_key

RESULT_PATH = Path("results/genome_mapping.json")
OVERVIEW_PATH = Path("results/chromosome_overview.csv")
# ゲノム全体では、12 塩基の種はどれも平均 180 回ほど現れて絞り込めない。
# 36 塩基を 18 塩基ずつ 2 つに切り、違いは 1 個まで（鳩の巣原理）にする
SEED = 18
LIMIT = 1
MAX_SEED_HITS = 50
_CHUNK = 8_000_000
CHROMOSOMES = [str(i) for i in range(1, 23)] + ["X", "Y", "MT"]


class SeedTable:
    """リードの種（両方の鎖）を、番号の順に並べた索引。"""

    def __init__(self, reads: list[str], seed: int = SEED):
        entries = []
        for read_id, read in enumerate(reads):
            for strand, seq in (("+", read), ("-", reverse_complement(read))):
                for offset in range(0, len(seq) - seed + 1, seed):
                    key = seed_key(seq[offset : offset + seed])
                    if key is not None:
                        entries.append((key, read_id, strand, offset))
        entries.sort()
        keys = np.array([e[0] for e in entries], dtype=np.int64)
        self.seed = seed
        self.sources = [e[1:] for e in entries]
        self.unique, self.first = np.unique(keys, return_index=True)
        self.last = np.append(self.first[1:], len(keys))

    def scan(self, codes: np.ndarray, start: int, end: int) -> tuple[np.ndarray, np.ndarray]:
        """codes の [start, end) から始まる窓のうち、種と同じ並びの位置と、種の番号。"""
        seed = self.seed
        n = min(end, len(codes) - seed + 1) - start
        if n <= 0:
            return np.array([], dtype=np.int64), np.array([], dtype=np.int64)
        chunk = codes[start : start + n + seed - 1]
        keys = np.zeros(n, dtype=np.int64)
        for j in range(seed):
            keys = keys * 4 + chunk[j : j + n]
        invalid = np.concatenate([[0], np.cumsum(chunk == 4, dtype=np.int64)])
        valid = invalid[seed : seed + n] == invalid[:n]
        index = np.minimum(np.searchsorted(self.unique, keys), len(self.unique) - 1)
        hit = valid & (self.unique[index] == keys)
        return np.flatnonzero(hit) + start, index[hit]


def scan_chromosome(name: str, sequence: str, reads: list[str], table: SeedTable, counts: np.ndarray) -> list[tuple]:
    """種が当たった場所で、リード全体を比べる。counts に種の当たった回数を足していく。"""
    codes = _CODES[np.frombuffer(sequence.encode("ascii"), dtype=np.uint8)]
    upper = sequence.upper()
    found = []
    for start in range(0, len(codes), _CHUNK):
        positions, seeds = table.scan(codes, start, start + _CHUNK)
        for position, seed_index in zip(positions.tolist(), seeds.tolist()):
            counts[seed_index] += 1
            if counts[seed_index] > MAX_SEED_HITS:
                continue
            for read_id, strand, offset in table.sources[table.first[seed_index] : table.last[seed_index]]:
                read = reads[read_id] if strand == "+" else reverse_complement(reads[read_id])
                begin = position - offset
                if begin < 0 or begin + len(read) > len(upper):
                    continue
                diff = mismatches(read, upper[begin : begin + len(read)])
                if len(diff) <= LIMIT:
                    found.append((read_id, name, begin, strand, len(diff), seed_index))
    return found


def best_places(found: list[tuple], dropped: np.ndarray) -> dict[int, list[tuple]]:
    """リードごとに、違いが最も少ない場所（重なりを除く）。当たりすぎた種で見つけたものは使わない。"""
    places: dict[int, dict[tuple, int]] = defaultdict(dict)
    for read_id, chromosome, begin, strand, diff, seed_index in found:
        if not dropped[seed_index]:
            places[read_id][(chromosome, begin, strand)] = diff
    best = {}
    for read_id, spots in places.items():
        least = min(spots.values())
        best[read_id] = [(c, b, s, d) for (c, b, s), d in sorted(spots.items()) if d == least]
    return best


def summarize(best: dict[int, list[tuple]], total: int) -> dict:
    outcome = Counter()
    unique = {}
    for read_id, spots in best.items():
        if len(spots) == 1:
            outcome["unique"] += 1
            unique[read_id] = spots[0]
        else:
            outcome["multi"] += 1
    outcome["unmapped"] = total - outcome["unique"] - outcome["multi"]
    return {"outcome": dict(outcome), "unique": unique}


def analyze() -> None:
    reads = [r.sequence for r in read_fastq(limit=READS)]
    table = SeedTable(reads)
    print(f"種: {len(table.unique):,} 種類", file=sys.stderr)
    counts = np.zeros(len(table.unique), dtype=np.int64)
    found = []
    for record in read_records():
        name = chromosome_name(record.description)
        if name is None:
            continue
        print(f"chr{name}", file=sys.stderr)
        found += scan_chromosome(name, str(record.seq), reads, table, counts)
    dropped = counts > MAX_SEED_HITS
    best = best_places(found, dropped)

    # 21 番だけを探したときの、各リードの最良の場所を求め直す（21 番の中で最良のもの）
    only21 = defaultdict(dict)
    for read_id, chromosome, begin, strand, diff, seed_index in found:
        if chromosome == "21" and not dropped[seed_index]:
            only21[read_id][(begin, strand)] = diff
    chr21_unique = {}
    for read_id, spots in only21.items():
        least = min(spots.values())
        hits = [k for k, d in spots.items() if d == least]
        if len(hits) == 1:
            chr21_unique[read_id] = least

    genome = summarize(best, len(reads))
    verdict = Counter()
    for read_id, diff in chr21_unique.items():
        spots = best.get(read_id, [])
        if len(spots) == 1 and spots[0][0] == "21":
            verdict[f"chr21_{diff}"] += 1
        elif len(spots) == 1:
            verdict[f"elsewhere_{diff}"] += 1
        else:
            verdict[f"multi_{diff}"] += 1
    per_chromosome = Counter(spot[0] for spot in genome["unique"].values())
    by_diff = Counter(spot[3] for spot in genome["unique"].values())
    RESULT_PATH.write_text(
        json.dumps(
            {
                "reads": len(reads),
                "seed": SEED,
                "limit": LIMIT,
                "dropped_seeds": int(dropped.sum()),
                "seeds": len(table.unique),
                "genome": genome["outcome"],
                "genome_by_mismatches": {str(k): v for k, v in sorted(by_diff.items())},
                "per_chromosome": {c: per_chromosome.get(c, 0) for c in CHROMOSOMES},
                "chr21_only": len(chr21_unique),
                "chr21_verdict": dict(verdict),
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )


def draw() -> None:
    result = json.loads(RESULT_PATH.read_text(encoding="utf-8"))
    overview = pd.read_csv(OVERVIEW_PATH, dtype={"chromosome": str}).set_index("chromosome")
    acgt = overview[["a", "c", "g", "t"]].sum(axis=1)
    nuclear = [c for c in CHROMOSOMES if c != "MT"]
    counts = pd.Series(result["per_chromosome"])
    share = counts[nuclear] / counts[nuclear].sum() * 100
    expected = acgt[nuclear] / acgt[nuclear].sum() * 100
    figure = go.Figure(
        [
            go.Bar(
                name="並んだリードの割合",
                x=nuclear,
                y=share.round(2).tolist(),
                marker_color=BLUE,
                customdata=counts[nuclear].tolist(),
                hovertemplate="chr%{x}<br>%{y:.2f}%（%{customdata:,} 本）<extra></extra>",
            ),
            go.Scatter(
                name="染色体の長さの割合（均等に読まれたときの見込み）",
                x=nuclear,
                y=expected.round(2).tolist(),
                mode="markers",
                marker=dict(color=GRAY, size=10, symbol="line-ew", line=dict(width=3, color=GRAY)),
                hovertemplate="chr%{x}<br>見込み %{y:.2f}%<extra></extra>",
            ),
        ],
        layout=dict(
            title="染色体ごとに並んだリードの割合と、長さからの見込み",
            yaxis_title="割合（%）",
            legend=dict(orientation="h", y=-0.2),
        ),
    )
    write_fragment(figure, "genome-mapping-chromosomes")

    gc = (overview["g"] + overview["c"]) / acgt * 100
    per_mb = counts[nuclear] / (acgt[nuclear] / 1e6)
    density = go.Figure(
        go.Scatter(
            x=gc[nuclear].round(2).tolist(),
            y=per_mb.round(2).tolist(),
            mode="markers+text",
            text=nuclear,
            textposition="top center",
            marker=dict(color=BLUE, size=10),
            hovertemplate="chr%{text}<br>GC 含量 %{x:.1f}%<br>1Mb あたり %{y:.1f} 本<extra></extra>",
        ),
        layout=dict(
            title="GC 含量の高い染色体ほど、リードが多く並ぶ",
            xaxis=dict(title="染色体の GC 含量（%）", type="linear"),
            yaxis=dict(title="1Mb あたりのリードの数"),
            showlegend=False,
        ),
    )
    write_fragment(density, "genome-mapping-gc", x_title=None)

    total = result["reads"]
    g = result["genome"]
    verdict = result["chr21_verdict"]
    rows = [
        ("1 か所に並んだ", g.get("unique", 0)),
        ("複数の場所に同じくらい並んだ", g.get("multi", 0)),
        ("並ばない（違いが 2 個以上・種が当たりすぎ・ゲノムにない）", g.get("unmapped", 0)),
    ]
    lines = ["| 結果 | リード | 割合 |", "|---|---|---|"]
    lines += [f"| {label} | {n:,} 本 | {n / total * 100:.1f}% |" for label, n in rows]
    Path("figures/genome-mapping-outcome.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    labels = [("chr21", "ゲノム全体でも 21 番の同じ場所"), ("elsewhere", "ゲノム全体では、ほかの染色体"), ("multi", "ゲノム全体では、場所が決まらない")]
    lines = ["| 21 番だけで探したときの違いの数 | " + " | ".join(label for _, label in labels) + " |", "|---" * 4 + "|"]
    for diff in ("0", "1"):
        cells = [verdict.get(f"{key}_{diff}", 0) for key, _ in labels]
        lines.append(f"| {diff} 個 | " + " | ".join(f"{c:,} 本" for c in cells) + " |")
    Path("figures/genome-mapping-chr21.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    {"analyze": analyze, "draw": draw}[sys.argv[1]]()
