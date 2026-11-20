"""単元9: ClinVar の変異から、個人差と病気の関係を見る。

    python -m human_genome.clinvar download   # ClinVar の VCF を data/ に取る（200MB）
    python -m human_genome.clinvar analyze    # VCF とゲノムを読み、results/ に書く（数十分）
    python -m human_genome.clinvar draw       # figures/ に図を書く
"""

import gzip
import json
import sys
from collections import Counter, defaultdict
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.graph_objects as go

from human_genome.charts import BASE_COLORS, GRAY, write_fragment
from human_genome.composition import chromosome_name
from human_genome.genome import download as download_file
from human_genome.genome import read_records

CLINVAR_URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz"
CLINVAR_PATH = Path("data/clinvar.vcf.gz")
SUMMARY_PATH = Path("results/clinvar_summary.json")
GENES_PATH = Path("results/clinvar_genes.csv")
HBB_PATH = Path("results/clinvar_hbb.csv")
KMERS_PATH = Path("results/kmer_counts.csv")
MODELS_PATH = Path("results/gene_models.json")

SIGNIFICANCE = ["病的", "良性", "意味不明", "判定が分かれる", "その他"]
SIGNIFICANCE_COLORS = {"病的": "#eb6834", "良性": "#2a78d6", "意味不明": "#a3a29b", "判定が分かれる": "#eda100", "その他": "#d3d1cb"}
TYPES = {
    "single_nucleotide_variant": "一塩基置換",
    "Deletion": "欠失",
    "Duplication": "重複",
    "Insertion": "挿入",
    "Indel": "欠失と挿入",
    "Microsatellite": "短いくり返しの伸び縮み",
}
CONSEQUENCES = {
    "missense_variant": "アミノ酸が変わる（ミスセンス）",
    "nonsense": "途中で止まる（ナンセンス）",
    "frameshift_variant": "読み枠がずれる（フレームシフト）",
    "splice_donor_variant": "スプライシングの目印が壊れる",
    "splice_acceptor_variant": "スプライシングの目印が壊れる",
    "synonymous_variant": "アミノ酸は変わらない（同義）",
    "intron_variant": "イントロンの中",
    "5_prime_UTR_variant": "翻訳されない部分",
    "3_prime_UTR_variant": "翻訳されない部分",
    "inframe_deletion": "アミノ酸がいくつか抜ける",
    "inframe_insertion": "アミノ酸がいくつか入る",
    "inframe_indel": "アミノ酸がいくつか抜ける",
}
SUBSTITUTIONS = ["C>A", "C>G", "C>T", "T>A", "T>C", "T>G"]
_COMPLEMENT = str.maketrans("ACGT", "TGCA")


@dataclass(frozen=True)
class Variant:
    chromosome: str
    position: int
    ref: str
    alt: str
    info: dict[str, str]

    @property
    def significance(self) -> str:
        return classify(self.info.get("CLNSIG", ""))

    @property
    def kind(self) -> str:
        return TYPES.get(self.info.get("CLNVC", ""), "その他")

    @property
    def genes(self) -> list[str]:
        return [item.split(":")[0] for item in self.info.get("GENEINFO", "").split("|") if item]

    @property
    def consequences(self) -> list[str]:
        return [item.split("|")[1] for item in self.info.get("MC", "").split(",") if "|" in item]


def classify(clnsig: str) -> str:
    """ClinVar の判定（Pathogenic/Likely_pathogenic など）を、5 つにまとめる。"""
    if "Conflicting" in clnsig:
        return "判定が分かれる"
    if "athogenic" in clnsig:
        return "病的"
    if "enign" in clnsig:
        return "良性"
    if "Uncertain" in clnsig:
        return "意味不明"
    return "その他"


def substitution(ref: str, alt: str) -> str:
    """一塩基置換を、C か T から始まる 6 種類にまとめる（相補鎖の G>A は C>T と同じ）。"""
    if ref in "GA":
        ref, alt = ref.translate(_COMPLEMENT), alt.translate(_COMPLEMENT)
    return f"{ref}>{alt}"


def at_cpg(sequence: str, index: int) -> bool:
    """0 始まりの index の塩基が、CpG の C または G か。"""
    base = sequence[index].upper()
    if base == "C":
        return sequence[index + 1 : index + 2].upper() == "G"
    if base == "G":
        return index > 0 and sequence[index - 1].upper() == "C"
    return False


def read_vcf(lines: Iterator[str]) -> Iterator[Variant]:
    for line in lines:
        if line.startswith("#"):
            continue
        columns = line.rstrip("\n").split("\t")
        info = dict(item.split("=", 1) for item in columns[7].split(";") if "=" in item)
        yield Variant(columns[0], int(columns[1]), columns[3], columns[4], info)


def download() -> None:
    download_file(CLINVAR_URL, CLINVAR_PATH)


def analyze() -> None:
    by_type = Counter()
    pathogenic_genes = Counter()
    consequences = Counter()
    snvs: dict[str, list[tuple[int, str, str, str]]] = defaultdict(list)
    hbb = []
    total = 0
    with gzip.open(CLINVAR_PATH, "rt") as file:
        for v in read_vcf(file):
            total += 1
            significance = v.significance
            by_type[(v.kind, significance)] += 1
            if significance == "病的":
                for gene in v.genes[:1]:
                    pathogenic_genes[gene] += 1
                for name in {CONSEQUENCES.get(c) for c in v.consequences} - {None}:
                    consequences[name] += 1
            if v.kind == "一塩基置換" and v.ref in "ACGT" and v.alt in "ACGT":
                snvs[v.chromosome].append((v.position, v.ref, v.alt, significance))
            if v.genes[:1] == ["HBB"]:
                hbb.append({"position": v.position, "ref": v.ref, "alt": v.alt, "significance": significance,
                            "kind": v.kind, "name": v.info.get("CLNHGVS", ""), "rs": v.info.get("RS", ""),
                            "disease": v.info.get("CLNDN", "").replace("_", " ")})
    print(f"{total:,} 件", file=sys.stderr)

    spectrum = Counter()
    cpg = Counter()
    mismatched = 0
    for record in read_records():
        name = chromosome_name(record.description)
        if name is None or name not in snvs:
            continue
        print(f"chr{name}", file=sys.stderr)
        sequence = str(record.seq)
        for position, ref, alt, significance in snvs.pop(name):
            if sequence[position - 1].upper() != ref:
                mismatched += 1
                continue
            kind = substitution(ref, alt)
            spectrum[(kind, significance)] += 1
            if kind == "C>T":
                cpg[(at_cpg(sequence, position - 1), significance)] += 1

    kmers = pd.read_csv(KMERS_PATH, keep_default_na=False)
    counts = kmers.set_index("kmer")["count"]
    background = 2 * counts["CG"] / (counts["C"] + counts["G"])
    SUMMARY_PATH.write_text(
        json.dumps(
            {
                "variants": total,
                "by_type": [{"kind": k, "significance": s, "count": n} for (k, s), n in sorted(by_type.items())],
                "consequences": dict(consequences.most_common()),
                "spectrum": [{"substitution": k, "significance": s, "count": n} for (k, s), n in sorted(spectrum.items())],
                "c_to_t_at_cpg": [{"cpg": c, "significance": s, "count": n} for (c, s), n in sorted(cpg.items())],
                "genome_cg_fraction": background,
                "ref_mismatched": mismatched,
            },
            ensure_ascii=False,
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    pd.DataFrame(pathogenic_genes.most_common(30), columns=["gene", "pathogenic"]).to_csv(GENES_PATH, index=False)
    pd.DataFrame(hbb).to_csv(HBB_PATH, index=False)


def draw() -> None:
    summary = json.loads(SUMMARY_PATH.read_text(encoding="utf-8"))
    by_type = pd.DataFrame(summary["by_type"]).pivot_table(index="kind", columns="significance", values="count", fill_value=0)
    order = by_type.sum(axis=1).sort_values().index
    types = go.Figure(
        [
            go.Bar(
                name=s,
                y=list(order),
                x=[int(by_type.loc[k, s]) if s in by_type else 0 for k in order],
                orientation="h",
                marker_color=SIGNIFICANCE_COLORS[s],
                hovertemplate=f"%{{y}}<br>{s}: %{{x:,}} 件<extra></extra>",
            )
            for s in SIGNIFICANCE
        ],
        layout=dict(
            title="ClinVar の変異の種類と、臨床的な意味",
            barmode="stack",
            xaxis=dict(title="変異の数", type="linear"),
            yaxis=dict(type="category"),
            legend=dict(orientation="h", y=-0.25, traceorder="normal"),
        ),
    )
    write_fragment(types, "clinvar-types", x_title=None, left=170)

    spectrum = pd.DataFrame(summary["spectrum"]).pivot_table(index="substitution", columns="significance", values="count", fill_value=0)
    spectrum_figure = go.Figure(
        [
            go.Bar(
                name=s,
                x=SUBSTITUTIONS,
                y=(spectrum[s].reindex(SUBSTITUTIONS, fill_value=0) / spectrum[s].sum() * 100).round(2).tolist(),
                marker_color=SIGNIFICANCE_COLORS[s],
                hovertemplate=f"%{{x}}<br>{s}の一塩基置換の %{{y:.1f}}%<extra></extra>",
            )
            for s in ["病的", "良性"]
        ],
        layout=dict(
            title="一塩基置換の 6 種類（相補鎖の置換はまとめる）",
            xaxis=dict(title="置換（元の塩基 > 変わった塩基）", type="category"),
            yaxis_title="一塩基置換に対する割合（%）",
            legend=dict(orientation="h", y=-0.2, traceorder="normal"),
        ),
    )
    write_fragment(spectrum_figure, "clinvar-spectrum", x_title=None)

    cpg = pd.DataFrame(summary["c_to_t_at_cpg"]).pivot_table(index="significance", columns="cpg", values="count", fill_value=0)
    shares = [("ゲノムの C・G のうち、CpG にあるもの", summary["genome_cg_fraction"] * 100)]
    shares += [(f"{s}の C>T のうち、CpG で起きたもの", cpg.loc[s, True] / cpg.loc[s].sum() * 100) for s in ["病的", "良性"]]
    cpg_figure = go.Figure(
        go.Bar(
            x=[round(v, 1) for _, v in shares],
            y=[label for label, _ in shares],
            orientation="h",
            marker_color=[GRAY, SIGNIFICANCE_COLORS["病的"], SIGNIFICANCE_COLORS["良性"]],
            text=[f"{v:.1f}%" for _, v in shares],
            textposition="outside",
            hovertemplate="%{y}<br>%{x:.1f}%<extra></extra>",
        ),
        layout=dict(
            title="C>T は CpG に集中する",
            xaxis=dict(title="割合（%）", type="linear", range=[0, 100]),
            yaxis=dict(type="category", autorange="reversed"),
            showlegend=False,
        ),
    )
    write_fragment(cpg_figure, "clinvar-cpg", height=320, x_title=None, left=270)

    consequences = pd.Series(summary["consequences"]).sort_values()
    consequence_figure = go.Figure(
        go.Bar(
            x=consequences.tolist(),
            y=consequences.index.tolist(),
            orientation="h",
            marker_color=SIGNIFICANCE_COLORS["病的"],
            hovertemplate="%{y}<br>%{x:,} 件<extra></extra>",
        ),
        layout=dict(
            title="病的な変異が、遺伝子に何を起こすか（1 つの変異が複数に数えられることがある）",
            xaxis=dict(title="変異の数", type="linear"),
            yaxis=dict(type="category"),
            showlegend=False,
        ),
    )
    write_fragment(consequence_figure, "clinvar-consequences", x_title=None, left=240)

    genes = pd.read_csv(GENES_PATH).head(20).iloc[::-1]
    gene_figure = go.Figure(
        go.Bar(
            x=genes["pathogenic"].tolist(),
            y=genes["gene"].tolist(),
            orientation="h",
            marker_color=SIGNIFICANCE_COLORS["病的"],
            hovertemplate="%{y}<br>病的な変異 %{x:,} 件<extra></extra>",
        ),
        layout=dict(
            title="病的な変異が多い遺伝子",
            xaxis=dict(title="病的な変異の数", type="linear"),
            yaxis=dict(type="category"),
            showlegend=False,
        ),
    )
    write_fragment(gene_figure, "clinvar-genes", height=520, x_title=None, left=80)

    _draw_hbb()


def _draw_hbb() -> None:
    model = next(m for m in json.loads(MODELS_PATH.read_text(encoding="utf-8")) if m["gene"] == "HBB")
    variants = pd.read_csv(HBB_PATH)
    variants = variants[(variants["position"] >= model["start"]) & (variants["position"] <= model["end"])]
    # 転写の向き（HBB は - 鎖）にそろえ、始まりを 1 にする
    variants = variants.assign(x=model["end"] - variants["position"] + 1)
    lanes = {s: i + 1 for i, s in enumerate(SIGNIFICANCE)}
    figure = go.Figure()
    for s in SIGNIFICANCE:
        part = variants[variants["significance"] == s]
        if part.empty:
            continue
        figure.add_trace(
            go.Scatter(
                name=f"{s}（{len(part)} 件）",
                x=part["x"].tolist(),
                y=[lanes[s]] * len(part),
                mode="markers",
                marker=dict(color=SIGNIFICANCE_COLORS[s], size=8, line=dict(width=1, color="rgba(0,0,0,0.25)")),
                customdata=part[["name", "disease"]].fillna("").to_numpy().tolist(),
                hovertemplate="%{customdata[0]}<br>%{customdata[1]}<extra></extra>",
            )
        )
    cds_start, cds_end = model["cds"]
    for start, end in model["exons"]:
        x0, x1 = model["end"] - end + 1, model["end"] - start + 1
        figure.add_shape(type="rect", x0=x0, x1=x1, y0=-0.35, y1=0.35, fillcolor=GRAY, line_width=0)
        lo, hi = max(start, cds_start), min(end, cds_end)
        if lo <= hi:
            figure.add_shape(type="rect", x0=model["end"] - hi + 1, x1=model["end"] - lo + 1, y0=-0.5, y1=0.5,
                             fillcolor=BASE_COLORS["C"], line_width=0)
    figure.add_shape(type="line", x0=1, x1=model["end"] - model["start"] + 1, y0=0, y1=0, line=dict(color=GRAY, width=2), layer="below")
    sickle = variants[(pd.to_numeric(variants["rs"], errors="coerce") == 334) & (variants["alt"] == "A")]
    for _, row in sickle.iterrows():
        figure.add_annotation(x=row["x"], y=lanes[row["significance"]], text="鎌状赤血球症（rs334）", showarrow=True, arrowhead=0, ax=140, ay=-18, yshift=0)
    figure.update_layout(
        title="HBB の上の ClinVar の変異（下は遺伝子の形。青: タンパク質になる部分）",
        xaxis=dict(title="HBB の転写の始まりからの位置（塩基）", type="linear", range=[0, model["end"] - model["start"] + 30]),
        yaxis=dict(tickvals=[0] + list(lanes.values()), ticktext=["遺伝子"] + list(lanes), range=[-0.8, len(lanes) + 0.8]),
        legend=dict(orientation="h", y=-0.25, traceorder="normal"),
    )
    write_fragment(figure, "clinvar-hbb", height=460, x_title=None, left=110)


if __name__ == "__main__":
    {"download": download, "analyze": analyze, "draw": draw}[sys.argv[1]]()
