.PHONY: install
install:
	poetry env use python3.11
	poetry install

.PHONY: download-genome
download-genome:
	poetry run python -m human_genome.genome

.PHONY: test
test:
	poetry run pytest

.PHONY: serve-site
serve-site:
	poetry run mkdocs serve

.PHONY: build-site
build-site:
	poetry run mkdocs build --strict

.PHONY: download-annotation
download-annotation:
	poetry run python -m human_genome.genes download

.PHONY: download-clinvar
download-clinvar:
	poetry run python -m human_genome.clinvar download

.PHONY: download-t2t
download-t2t:
	poetry run python -m human_genome.t2t download

.PHONY: download-reads
download-reads:
	poetry run python -m human_genome.fastq download

.PHONY: analyze-reads
analyze-reads:
	poetry run python -m human_genome.fastq analyze

.PHONY: analyze-genome
analyze-genome:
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
draw-figures:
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
