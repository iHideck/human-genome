.PHONY: help
help: ## コマンドの一覧を表示する
	@grep -E '^[a-z0-9-]+:.*## ' $(MAKEFILE_LIST) | awk -F':.*## ' '{printf "  %-20s %s\n", $$1, $$2}'

.PHONY: install
install: ## 依存を入れる
	poetry env use python3.11
	poetry install

.PHONY: download-genome
download-genome: ## ゲノムを data/ にダウンロードする
	poetry run python -m human_genome.genome

.PHONY: test
test: ## 解析の関数をテストする
	poetry run pytest

.PHONY: check
check: test build-site ## CI と同じ検査（テストとサイトのビルド）を流す

.PHONY: serve-site
serve-site: ## サイトを http://127.0.0.1:8000 で開く（止めるのは Ctrl+C）
	poetry run mkdocs serve

.PHONY: build-site
build-site: ## サイトを site/ に書き出す
	poetry run mkdocs build --strict

.PHONY: download-annotation
download-annotation: ## 単元6の遺伝子の注釈（GFF、78MB）を data/ に取る
	poetry run python -m human_genome.genes download

.PHONY: download-clinvar
download-clinvar: ## 単元9の ClinVar の変異（VCF、200MB）を data/ に取る
	poetry run python -m human_genome.clinvar download

.PHONY: download-t2t
download-t2t: ## 単元10の T2T-CHM13（930MB）を data/ に取る
	poetry run python -m human_genome.t2t download

.PHONY: download-reads
download-reads: ## 単元4の FASTQ（DRR000031）の先頭 20MB を data/ に取る
	poetry run python -m human_genome.fastq download

.PHONY: analyze-reads
analyze-reads: ## FASTQ の品質を集計し、results/ に書く
	poetry run python -m human_genome.fastq analyze

.PHONY: analyze-genome
analyze-genome: ## ゲノム・注釈・リードを使う集計をすべて流し、results/ に書く（1 時間ほど。先に download が要る）
	poetry run python -m human_genome.overview analyze
	poetry run python -m human_genome.samples analyze
	poetry run python -m human_genome.windows analyze
	poetry run python -m human_genome.kmers analyze
	poetry run python -m human_genome.debruijn analyze
	poetry run python -m human_genome.genes analyze
	poetry run python -m human_genome.alignment analyze
	poetry run python -m human_genome.mapping analyze
	poetry run python -m human_genome.clinvar analyze
	poetry run python -m human_genome.t2t analyze
	poetry run python -m human_genome.genome_mapping analyze

.PHONY: draw-figures
draw-figures: ## results/ の結果から、figures/ に図を書く
	poetry run python -m human_genome.overview draw
	poetry run python -m human_genome.samples draw
	poetry run python -m human_genome.windows draw
	poetry run python -m human_genome.fastq draw
	poetry run python -m human_genome.kmers draw
	poetry run python -m human_genome.debruijn draw
	poetry run python -m human_genome.genes draw
	poetry run python -m human_genome.alignment draw
	poetry run python -m human_genome.mapping draw
	poetry run python -m human_genome.clinvar draw
	poetry run python -m human_genome.t2t draw
	poetry run python -m human_genome.genome_mapping draw
