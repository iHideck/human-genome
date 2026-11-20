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

## 塩基の色

このサイトでは、塩基をいつも同じ色で示します。

| 色 | 塩基 | 相手 |
|---|---|---|
| <span class="base-chip base-a">A</span> | アデニン | T と 2 本の水素結合で組む |
| <span class="base-chip base-c">C</span> | シトシン | G と 3 本の水素結合で組む |
| <span class="base-chip base-g">G</span> | グアニン | C と組む |
| <span class="base-chip base-t">T</span> | チミン | A と組む |
| <span class="base-chip base-n">N</span> | 未決定 | — |

1番染色体の先頭を、この色で並べるとこうなります。灰色の `N` が続いたあと、薄い色の小文字で `TAACCC` がくり返します。

--8<-- "sample-telomere.html"

## 単元

| 単元 | 何をするか |
|---|---|
| [1. ヒトゲノムの全体像](overview.md) | 染色体ごとの長さ・GC 含量・N を数え、実際の配列をのぞく |
| [2. 染色体の模様](windows.md) | 100kb ごとの GC 含量で、染色体のしま模様を描く |
| [3. k-mer と CpG](kmers.md) | 塩基の並びを数え、CG だけが少ない理由を探る。自分で数える道具つき |
| [4. FASTQ と品質](fastq.md) | シーケンサーの読み取りの確かさを、自作の FastQC で見る |
| [5. de Bruijn グラフ](debruijn.md) | 短いリードから配列を組み立てる。グラフを動かす道具つき |
| [6. 遺伝子の地図](genes.md) | 注釈から遺伝子を数え、GC 含量の地図と重ねる。遺伝子の形を比べる |
| [7. 配列アラインメント](alignment.md) | 2 本の配列を並べて比べる。得点の表を動かす道具つき |
| [8. リードのマッピング](mapping.md) | 自作の索引で、単元4のリードを染色体に並べる |
| [9. 個人差と病気の変異](clinvar.md) | ClinVar の変異を数え、CpG の変わりやすさを確かめる |
| [10. 完成版ゲノム T2T-CHM13](t2t.md) | N の穴が埋まったゲノムと、GRCh38 を比べる |

## 単元の読み方

各単元は、次の順に書いています。

1. 問い: 何を知りたいか
2. 計算: どう数えるか（`src/human_genome/` のコード）
3. 図: 数えた結果
4. 読み取れること: 図から分かること、教科書との対応
