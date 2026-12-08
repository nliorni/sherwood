#!/usr/bin/env bash
# A whole cohort as one Slurm job. Edit the paths and resources, then: sbatch examples/slurm.sh
# Memory: about 1 GB per million locus read pairs for each sample running at once.
#SBATCH --job-name=sherwood
#SBATCH --partition=defq
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=sherwood_%j.log
set -euo pipefail

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate sherwood

# Each sample runs on one core plus a decompression process, hence cpus / 2.
sherwood run \
  --samplesheet samples.tsv \
  --reference /path/to/genome.fa \
  --panel /path/to/panel_primers.gtf \
  --locus flt3 \
  --out results \
  -j $(( SLURM_CPUS_PER_TASK / 2 > 0 ? SLURM_CPUS_PER_TASK / 2 : 1 ))
