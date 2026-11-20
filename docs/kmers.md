# 3. k-mer と CpG

## 問い

単元1では、1 塩基ずつ数えました。では、2 塩基・3 塩基…と続けて並んだもの（k-mer）は、どれも同じくらい出てくるのでしょうか。塩基がでたらめに並んでいるなら、どの並びも、塩基の割合から予想できる回数だけ出てくるはずです。

## 計算

[`kmers.py`](https://github.com/iHideck/human-genome/blob/main/src/human_genome/kmers.py) の `count_kmers` で、1〜22 番・X・Y の染色体を 1 塩基ずつずらしながら、k = 1〜6 の k-mer を数えます。N を含む並びは数えません。

2 塩基の並び XY の「観測値/期待値の比」は、実際の割合を、X と Y が独立に並んだときの割合で割ったものです。1 なら予想どおり、1 より小さければ少ない並びです。

\[
\frac{\text{観測}}{\text{期待}} = \frac{f(XY)}{f(X)\,f(Y)}
\]

## 自分で数えてみる

配列を書き換えたり、k を動かしたりしてみましょう。表の行に触れると、その k-mer が配列のどこにあるかが光ります。最初の配列は、1 番染色体の CpG アイランドの後ろに、くり返し配列をつないだものです。

<div class="kmer-playground playground" data-sequence="CGACGCGGCCGGCCAGCGCCGCCGGGACGAGCCGGGCGGGCGCCTCGCGGTGGGAGGAGCGGGGCGGCGGCGGCGCGCCGATCGTTTTTATTTATTTTTTTTTTGTAGAGATGGGGATCTCCCTATGTTGCCCAGGCTGG"></div>

## 図

--8<-- "kmers-dinucleotides.html"

--8<-- "kmers-cpg-by-chromosome.html"

--8<-- "kmers-top.html"

--8<-- "kmers-bottom.html"

## 読み取れること

- **CG だけが極端に少ない**: 16 通りの 2 塩基の並びのうち、ほとんどは 0.75〜1.24 倍なのに、CG（CpG）は 0.24 倍しかありません。CpG の C には、メチル基が付きやすく（DNA メチル化）、メチル化した C は、こわれて T に変わりやすいためです。長い進化の間に、CG が TG（相補鎖では CA）に置き換わってきました。実際、TG と CA は 1.20 倍と多めです
- **どの染色体でも CpG は少ない**: 0.21〜0.33 倍です。GC 含量の高い 19・17・22・16 番が少し高めで、CpG アイランドの多さが効いています
- **最も多い 6-mer は AAAAAA と TTTTTT**: 平均の約 14 倍です。くり返し配列の Alu の末端にある、A の長い並び（poly-A）などが、ゲノムに 100 万コピー以上あるためです
- **最も少ない 6-mer は、CG を 2 つ含むもの**: TACGCG や CGTACG は平均の 0.02 倍以下です。CG の少なさが重なると、ほとんど現れません。それでも、4,096 通りの 6-mer は、すべて 1 回以上現れました
- **相補鎖の並びは、ほぼ同じ数**: AAAAAA と TTTTTT、TACGCG と CGCGTA のように、逆相補（相補鎖を逆から読んだもの）どうしの数がそろいます。単元1のシャルガフの第2法則を、k-mer に広げたものです

!!! note "CpG アイランド"
    遺伝子の始まり（プロモーター）の近くには、CG が例外的に多い区間があり、CpG アイランドと呼ばれます。ここの C はメチル化されにくいので、CG が残っています。上の道具の最初の配列で、CpG アイランドの部分の CG を数えてみましょう。

## 練習問題

**問1** 10-mer は、何種類ありますか。

??? success "答え"
    4^10 = 1,048,576 種類です。ヒトゲノム（約 30 億塩基）なら、どの 10-mer も平均で約 3,000 回現れる計算です。

**問2** 配列 `ACGCGT` の、CpG の観測値/期待値の比はいくつですか。上の「自分で数えてみる」でも確かめてみましょう。

??? success "答え"
    3.6。2 塩基の並び 5 個のうち CG は 2 個で、割合は 0.4。C と G の割合はどちらも 6 個中 2 個で 1/3 なので、期待は 1/9。0.4 ÷ (1/9) = 3.6 です。

**問3** TG と CA が、期待より多いのはなぜですか。

??? success "答え"
    メチル化した CG の C が T に変わると、CG は TG になります。相補鎖では、同じ場所の CG が CA になります。CG が減った分だけ、TG と CA が増えています。
