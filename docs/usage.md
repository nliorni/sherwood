# Usage

sherwood has four commands, and a Snakemake workflow that runs them on a cohort.

```
sherwood call       one sample: calls, allele fractions, sensitivity
sherwood cohort     all samples: tables, shared junctions, HTML report
sherwood simulate   read pairs with ITDs of known length and allele fraction
sherwood loci       list built-in loci and presets
```

## `sherwood call`

```bash
sherwood call --sample S1 \
    --r1 S1_R1_001.fastq.gz --r2 S1_R2_001.fastq.gz \
    --reference hg19.fa --panel panel_primers.gtf \
    --locus flt3 --preset archer_variantplex \
    --out results/samples
```

| Option | Default | Meaning |
|---|---|---|
| `--sample` | required | Sample name, used for the output files |
| `--r1`, `--r2` | required | Paired FASTQ files (gzipped or not). Lane-split files must be concatenated first (`cat L001 L002 > all`) |
| `--reference` | required | Genome FASTA with a `.fai` index |
| `--panel` | required | Primer design: GTF/GFF with `primer_bind` (or `primer`) features, or BED6 with the strand ([inputs](inputs.md#panel)) |
| `--locus` | `flt3` | A built-in locus, or the path of a locus JSON ([inputs](inputs.md#loci)) |
| `--preset` | `archer_variantplex` | A built-in read-structure preset, or the path of a preset JSON ([inputs](inputs.md#presets)) |
| `--build` | detected | Genome build of the locus coordinates (`GRCh37`, `GRCh38`); detected from the reference when omitted |
| `--out` | required | Output folder |
| `--min-molecules` | 2 | Unique molecules needed for a `PASS` call |
| `-k` | 16 | k-mer length for placement. Raise it (e.g. 20) when `unique_kmers` is much lower than `window_kmers` because of repeats in the window |
| `--max-pairs` | 0 (all) | Stop after this many read pairs: for a quick trial on a new panel |

It prints a summary to stderr and writes `<sample>.sherwood.json`, `<sample>.calls.tsv`,
`<sample>.events.tsv` and `<sample>.vcf` ([outputs](outputs.md)).

Runtime is about one minute per million locus read pairs on one core (6 s for the 88,000
pairs of a tutorial sample). Pairs whose R2 does not start with a locus primer are skipped
after one lookup.

## `sherwood cohort`

```bash
sherwood cohort results/samples/*.sherwood.json --out results/cohort \
    --samplesheet samples.tsv --comparator-name vendor
```

| Option | Meaning |
|---|---|
| inputs | The `<sample>.sherwood.json` files of the cohort |
| `--out` | Output folder |
| `--samplesheet` | Optional TSV/CSV with columns `sample` and `comparator`. The comparator holds another method's allele fractions, in percent, per ITD length: `36:12.5` or `48:20.1;72:3.4`. They appear next to sherwood's calls; a comparator ITD that sherwood did not call is listed as `NOT_FOUND` |
| `--comparator-name` | Label for the comparator column (default `comparator`), e.g. `fragment_analysis` |

It writes `itd_calls.tsv`, `itd_calls.xlsx`, `sensitivity.tsv`, `shared_junctions.tsv` and
`report.html`.

## `sherwood simulate`

Simulates libraries with known ITDs, for validation and for testing a new panel or locus
before real data arrive.

```bash
# on the real FLT3 locus of a reference, with a real panel
sherwood simulate --reference hg19.fa --panel panel_primers.gtf --locus flt3 --out sim \
    --sample "A:36@28608250=0.10" --sample "B:105+3@28608300=0.02" --sample "NEG"

# on a synthetic locus, with no external files
sherwood simulate --synthetic --out sim --sample "A:36@1450=0.30"
```

A sample is `NAME` (wild type only) or `NAME:LEN@POS=AF[,LEN@POS=AF...]`:

- `LEN`: duplicated bases, optionally `+N` non-templated bases between the copies (`105+3`);
- `POS`: the last reference base before the insertion; the duplicated segment is
  `POS-LEN+1 .. POS`;
- `AF`: the allele fraction over molecules.

The library model is set by `--molecules`, `--fragment-median`, `--fragment-sigma`,
`--read-length`, `--error-rate` and `--reads-per-molecule`. The last one is the mean of a
Poisson draw per molecule, and sets how saturated the library is. The simulator writes
`<NAME>_S1_L001_R{1,2}_001.fastq.gz` and `truth.tsv`, which holds the realized allele
fraction over molecules. With `--synthetic` it also writes a reference, a panel and a locus
JSON.

## `sherwood loci`

Lists the built-in loci with their builds, and the presets.

## The Snakemake workflow

`workflow/Snakefile` runs `sherwood call` per sample and `sherwood cohort` once.

**1. Samplesheet** (TSV or CSV). FASTQ paths are relative to the samplesheet:

```
sample   r1                          r2                          comparator
S1       fastq/S1_R1_001.fastq.gz    fastq/S1_R2_001.fastq.gz    36:12.5
S2       fastq/S2_R1_001.fastq.gz    fastq/S2_R2_001.fastq.gz
```

**2. Configuration**: copy `config/config.yaml` and set the samplesheet, output folder,
reference and panel:

```yaml
samplesheet: config/samples.tsv
output: results
reference: /data/ref/hg19.fa
panel: /data/panel/panel_primers.gtf
locus: flt3
preset: archer_variantplex
build:                         # empty: detect from the reference
comparator_name: comparator
call:
  min_molecules: 2
  k: 16
```

**3. Run**:

```bash
# dry run: check the samplesheet and inputs
snakemake -s workflow/Snakefile --configfile my_config.yaml -n

# locally, 8 cores
snakemake -s workflow/Snakefile --configfile my_config.yaml -c 8

# one Slurm job per sample (edit the partition in workflow/profiles/slurm/config.yaml)
snakemake -s workflow/Snakefile --configfile my_config.yaml --profile workflow/profiles/slurm
```

On a cluster, run Snakemake itself from a login node inside `tmux`/`screen`, or submit it as
a small long-running job. Failed jobs are retried twice, each time with more memory and
walltime.

Outputs land in `<output>/samples/`, `<output>/cohort/` and `<output>/logs/`.
