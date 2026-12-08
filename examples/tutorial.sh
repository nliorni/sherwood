#!/usr/bin/env bash
# Tutorial: simulate a small cohort with known ITDs on a synthetic locus, run the
# workflow on it, and compare the calls with the truth. No external data needed;
# takes a few minutes on a laptop.
#
#   bash examples/tutorial.sh [workdir]        (default: sherwood_tutorial)
set -euo pipefail

WD=${1:-sherwood_tutorial}
REPO=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "$WD"
cd "$WD"

# 1. Simulated libraries: NAME:LEN@POS=AF, LEN = duplicated bases [+ non-templated bases],
#    POS = last reference base before the insertion.
sherwood simulate --synthetic --out fastq --molecules 40000 \
  --sample "POS-1:36@1450=0.30" \
  --sample "POS-2:105+3@1460=0.05" \
  --sample "POS-3:15@1470=0.38,60+3@1440=0.10" \
  --sample "POS-4:120@1470=0.20" \
  --sample "POS-5:36@1450=0.02" \
  --sample "NEG-1"

# 2. Samplesheet, with the simulated truth as the comparator column.
python - <<'PY'
import collections, csv
truth = collections.defaultdict(list)
for r in csv.DictReader(open("fastq/truth.tsv"), delimiter="\t"):
    if r["length"] != "NA":
        truth[r["sample"]].append(f"{r['length']}:{100 * float(r['af_molecules']):.2f}")
    else:
        truth[r["sample"]]
with open("samples.tsv", "w") as fh:
    fh.write("sample\tr1\tr2\tcomparator\n")
    for s, items in truth.items():
        fh.write(f"{s}\tfastq/{s}_S1_L001_R1_001.fastq.gz\tfastq/{s}_S1_L001_R2_001.fastq.gz\t{';'.join(items)}\n")
PY

# 3. Configuration for the synthetic locus.
cat > config.yaml <<YAML
samplesheet: samples.tsv
output: results
reference: fastq/synthetic.fa
panel: fastq/synthetic_panel.bed
locus: fastq/synthetic_locus.json
preset: archer_variantplex
build: synthetic
comparator_name: truth
YAML

# 4. Run.
snakemake -s "$REPO/workflow/Snakefile" --configfile config.yaml -c 4 -q

echo "Report: $WD/results/cohort/report.html"
