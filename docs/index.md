# ヒトゲノムを読む

ヒトの参照ゲノム（GRCh38）をダウンロードして自分で数え、その結果を図で確かめる学習ノートです。題材は、東京大学の[Web連携テキスト バイオインフォマティクス 第1章](https://www.iu.a.u-tokyo.ac.jp/textbook/chapter1.html)に合わせています。

## 使うデータ

| 項目 | 内容 |
|---|---|
| ゲノム | GRCh38（NCBI RefSeq 版）`GRCh38_latest_genomic.fna.gz` |
| 大きさ | 圧縮して約 1GB、塩基にして約 31 億 |
| 形式 | FASTA（`>` で始まる名前の行と、塩基 `A` `C` `G` `T` `N` の行） |

FASTA は、次のように名前の行のあとに塩基が続きます。1番染色体の先頭です。

```text
>NC_000001.11 Homo sapiens chromosome 1, GRCh38.p14 Primary Assembly
NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN
...
taaccctaaccctaaccctaaccctaaccctaaccctaaccctaaccctaaccctaaccctaaccctaaccctaacccta
```

- `N` は、まだ決まっていない塩基です
- 小文字は、くり返し配列として印を付けた塩基です（ソフトマスク）。ここの `TAACCC` のくり返しは、染色体の端を守るテロメアです

## 単元の読み方

各単元は、次の順に書いています。

1. 問い: 何を知りたいか
2. 計算: どう数えるか（`src/human_genome/` のコード）
3. 図: 数えた結果
4. 読み取れること: 図から分かること、教科書との対応
