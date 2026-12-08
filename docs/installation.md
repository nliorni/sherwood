# Installation

## Requirements

- Linux or macOS, Python ≥ 3.9.
- For the cohort report: matplotlib (figures) and openpyxl (Excel). Without them, the report
  has tables only and no `.xlsx` is written.
- For the workflow: Snakemake ≥ 9, and `snakemake-executor-plugin-slurm` to submit to Slurm.
- `pigz` is used to decompress FASTQs when it is installed; otherwise Python's gzip is used.
- Memory grows with the number of locus read pairs, about 1 GB per million (80 MB for the
  88,000 pairs of a tutorial sample). Each sample uses one core, plus one for decompression.

The calling code itself uses only the Python standard library.

## Conda (recommended)

The environment file pins every version, and installs sherwood from the clone in editable mode:

```bash
git clone https://github.com/nliorni/sherwood.git
cd sherwood
conda env create -f environment.yml     # or: mamba env create -f environment.yml
conda activate sherwood
sherwood --version
```

## pip

```bash
pip install "sherwood[report] @ git+https://github.com/nliorni/sherwood.git"
```

`[report]` adds matplotlib and openpyxl; leave it out for a calling-only install. The Snakemake
workflow lives in the repository, so clone it to use the workflow.

## Check the installation

```bash
python -m pytest -q          # unit tests and an end-to-end test on simulated reads (~20 s)
sherwood loci                # built-in loci and presets
bash examples/tutorial.sh    # simulated cohort from FASTQ to HTML report (~1 min)
```

## Reference genome

sherwood reads only the locus window from the genome FASTA, which must have a `.fai` index
(`samtools faidx genome.fa`). The genome build is detected from the length of the locus
chromosome: chr13 is 115,169,878 bp in GRCh37/hg19 and 114,364,328 bp in GRCh38. Contig names
may be given with or without `chr`. Use the same build the panel's design file refers to.

Any standard GRCh37 or GRCh38 FASTA works: UCSC hg19/hg38, the GATK resource bundle, Ensembl
or NCBI. Only one chromosome is needed, so a FASTA with chr13 alone is enough for FLT3:

```bash
samtools faidx hg19.fa chr13 > chr13.fa && samtools faidx chr13.fa
```
