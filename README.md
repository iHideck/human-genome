# ヒトゲノムを読む

ヒトの参照ゲノム（GRCh38）を自分で解析し、結果を図で解説するバイオインフォマティクスの学習サイトです。

サイト: https://ihideck.github.io/human-genome/

## できること

- NCBI からヒト参照ゲノム（圧縮して約 1GB）をダウンロードする
- ゲノムを集計し、図と解説のページを MkDocs のサイトにする
- main に入ったページ・図・集計の結果を、GitHub Pages に出す（`.github/workflows/pages.yml`）

## 準備

| 道具 | 何に使うか |
|---|---|
| Python 3.11（`python3.11` のコマンド） | 解析とサイトのビルド。`make install` がこの版を使う |
| Poetry | 依存の管理 |

`make install` が通れば、そろっています。

## 動かす・確かめる

| コマンド | 何をするか |
|---|---|
| `make help` | コマンドの一覧を表示する（`make` だけでも同じ） |
| `make install` | 依存を入れる |
| `make download-genome` | ゲノムを `data/` にダウンロードする |
| `make download-annotation` | 単元6の遺伝子の注釈（GFF、78MB）を `data/` に取る |
| `make download-clinvar` | 単元9の ClinVar の変異（VCF、200MB）を `data/` に取る |
| `make download-t2t` | 単元10の T2T-CHM13（930MB）を `data/` に取る |
| `make download-reads` | 単元4の FASTQ（DRR000031）の先頭 20MB を `data/` に取る |
| `make analyze-reads` | FASTQ の品質を集計し、`results/` に書く |
| `make analyze-genome` | ゲノム・注釈・リードを使う集計をすべて流し、`results/` に書く（1 時間ほど。先に download が要る） |
| `make draw-figures` | `results/` の結果から、`figures/` に図を書く |
| `make test` | 解析の関数をテストする |
| `make check` | CI と同じ検査（テストとサイトのビルド）を流す。PR と main への push で `.github/workflows/ci.yml` も同じものを流す |
| `make serve-site` | サイトを http://127.0.0.1:8000 で開く（止めるのは Ctrl+C） |
| `make build-site` | サイトを `site/` に書き出す |

## ファイル

| 場所 | 中身 |
|---|---|
| `src/human_genome/` | ダウンロード・集計・図の書き出し |
| `docs/` | サイトのページ。塩基の色は `docs/stylesheets/bases.css` |
| `results/` | 集計の結果（CSV・JSON）。サイトはこれだけを読み、ゲノムは読まない |
| `figures/` | ページに埋め込む図（Plotly の HTML の断片） |
