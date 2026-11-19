"""塩基の数え上げ。"""

import math
import re
from dataclasses import dataclass

_CHROMOSOME = re.compile(r"Homo sapiens chromosome (\w+), GRCh38\.p\d+ Primary Assembly$")


@dataclass(frozen=True)
class BaseCounts:
    length: int
    a: int
    c: int
    g: int
    t: int
    n: int
    soft_masked: int

    @property
    def acgt(self) -> int:
        return self.a + self.c + self.g + self.t

    @property
    def gc_content(self) -> float:
        # N は塩基が分からないので、分母に入れない
        return (self.g + self.c) / self.acgt if self.acgt else math.nan


def count_bases(seq: str) -> BaseCounts:
    upper = seq.upper()
    return BaseCounts(
        length=len(seq),
        a=upper.count("A"),
        c=upper.count("C"),
        g=upper.count("G"),
        t=upper.count("T"),
        n=upper.count("N"),
        soft_masked=sum(seq.count(base) for base in "acgtn"),
    )


def chromosome_name(description: str) -> str | None:
    """FASTA の名前の行から、染色体の名前（"1"〜"22"・"X"・"Y"・"MT"）を取り出す。

    未配置の断片（NT_・NW_）など、染色体そのものでない配列は None を返す。
    """
    if "Homo sapiens mitochondrion, complete genome" in description:
        return "MT"
    match = _CHROMOSOME.search(description)
    return match.group(1) if match else None
