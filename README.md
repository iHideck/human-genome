# ヒトゲノムを読む

ヒトの参照ゲノム（GRCh38）を自分で解析し、結果を図で解説するバイオインフォマティクスの学習サイトです。

## できること

- NCBI からヒト参照ゲノム（圧縮して約 1GB）をダウンロードする
- ゲノムを集計し、図と解説のページを MkDocs のサイトにする

## 準備

| 道具 | 何に使うか |
|---|---|
| asdf | `.tool-versions` の版の Python 3.11 を使う |
| Python 3.11 | 解析とサイトのビルド |
| Poetry | 依存の管理 |

`make install` が通れば、そろっています。

## 動かす・確かめる

| コマンド | 何をするか |
|---|---|
| `make install` | 依存を入れる |
| `make download-genome` | ゲノムを `data/` にダウンロードする |
| `make analyze-genome` | ゲノムを集計し、`results/` に CSV を書く（数分） |
| `make draw-figures` | `results/` の CSV から、`figures/` に図を書く |
| `make test` | 解析の関数をテストする |
| `make serve-site` | サイトを http://127.0.0.1:8000 で開く（止めるのは Ctrl+C） |
| `make build-site` | サイトを `site/` に書き出す |

## ファイル

| 場所 | 中身 |
|---|---|
| `src/human_genome/` | ダウンロード・集計・図の書き出し |
| `docs/` | サイトのページ |
| `results/` | 集計の結果（CSV）。サイトはこれだけを読み、ゲノムは読まない |
| `figures/` | ページに埋め込む図（Plotly の HTML の断片） |
