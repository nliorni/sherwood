<h1 align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/logo-dark.svg">
    <img alt="sherwood" src="docs/images/logo.svg" width="420">
  </picture>
</h1>

<p align="center">
  <em>Size and quantify tandem duplications, such as FLT3-ITD, from primer-anchored amplicon reads, without the length bias.</em>
</p>

<p align="center">
  <a href="https://github.com/nliorni/sherwood/actions/workflows/ci.yml"><img alt="CI" src="https://github.com/nliorni/sherwood/actions/workflows/ci.yml/badge.svg"></a>
  <a href="https://nliorni.github.io/sherwood"><img alt="Docs" src="https://img.shields.io/badge/docs-github%20pages-2E6B3F"></a>
  <img alt="Python" src="https://img.shields.io/badge/python-%E2%89%A53.9-2E6B3F">
  <img alt="Snakemake" src="https://img.shields.io/badge/snakemake-9.16-3C4B9A">
  <img alt="Reference" src="https://img.shields.io/badge/reference-GRCh37%20%7C%20GRCh38-3C4B9A">
  <img alt="License" src="https://img.shields.io/badge/license-MIT-green">
</p>

---

**sherwood** finds tandem duplications at a chosen locus in targeted DNA sequencing made with
**primer-anchored (anchored multiplex) PCR**, the chemistry where every read pair starts at a
gene-specific primer and ends at a random fragmentation point, tagged with a UMI. It was built
for **FLT3 internal tandem duplications (FLT3-ITD)** in acute myeloid leukaemia, and works for
any locus described in its catalog.

It reads the FASTQ files directly, without a genome aligner, and reports for each duplication:

- its **exact length and junction**, as fragment analysis (capillary electrophoresis) would size it;
- its **allele fraction twice**: the *naive* estimate most pipelines report, and a
  **reach-matched** estimate that corrects the bias against long duplications, with a 95%
  confidence interval;
- the **evidence**: unique molecules, PCR stutter, and which primers saw it.

For each sample it also reports how saturated the library is and the lowest allele fraction it
could detect. Those two numbers answer a practical question: would more sequencing lower the
detection limit, or only more input DNA?

<p align="center">
  <img alt="Naive and reach-matched allele fractions against the simulated truth" src="docs/images/af_comparison.png" width="640">
</p>
<p align="center"><sub>Tutorial cohort (simulated): the naive allele fraction (grey) falls further
below the truth (orange) as the duplication gets longer; the reach-matched estimate (blue, 95% CI)
recovers it.</sub></p>

## Why another ITD caller

Long duplications are hard for short reads. A read that ends inside the duplicated segment, or
starts in its second copy, is identical to wild type. Short reads therefore over-count the
wild-type allele, by more the longer the duplication. Aligners add to the problem by
soft-clipping or dropping reads that carry long insertions. Dedicated ITD tools (for example
getITD) recover the insertion itself well. sherwood is built around three further points:

1. **An unbiased allele fraction.** Only sequences anchored at a primer are used. A wild-type
   molecule counts only if an ITD molecule of the same length, from the same primer, would have
   shown the junction. The two alleles then face the same length requirement, and the fraction
   no longer depends on fragment length ([Methods](docs/methods.md#6-the-reach-matched-allele-fraction)).
2. **Molecules, not reads.** Read pairs are collapsed to molecules (primer, random end and
   error-corrected UMI), so PCR duplicates do not inflate the evidence and the confidence
   interval reflects the number of genomes actually sampled.
3. **Sensitivity per sample.** A saturation curve, the Good–Turing new-molecule rate and a
   Poisson detection limit at three ITD lengths.

## Features

| Command | What it does |
|---|---|
| `sherwood call` | One sample: read structure, k-mer placement, pair merging, molecules, events, both allele fractions, filters, saturation, detection limit, in-silico fragment-analysis trace. Writes JSON, TSV and VCF. |
| `sherwood cohort` | All samples: one calls table (TSV and Excel), a sensitivity table, junctions shared between samples, and a self-contained HTML report. Optionally lists another method's allele fractions next to each call. |
| `sherwood simulate` | Read pairs with ITDs of known length and allele fraction, in the read structure of a preset, on a real locus or a synthetic one. Used by the tests and the tutorial. |
| `sherwood loci` | Lists the built-in loci and read-structure presets. |
| `workflow/Snakefile` | Runs `call` on every sample of a samplesheet, then `cohort`, locally or one Slurm job per sample. |

- **No aligner, no BAM.** Reads are placed on a ~2 kb window with k-mers that occur once in it.
  Duplications of any length up to the fragment size are found, including ones with
  non-templated bases between the copies.
- **Panel-aware.** Primers come from the panel's design file (GTF `primer_bind` features or
  BED6). Primers inside the duplicated segment bind both copies; they are left out of the
  allele fraction automatically.
- **Loci and chemistries as data.** A locus is a JSON entry with coordinates for each genome
  build: GRCh37 or GRCh38 is detected from the reference. A preset describes the read
  structure: UMI, linker, adapters. FLT3 and an Archer VariantPlex-compatible preset are built in.
- **Checks for cross-sample contamination.** Identical junctions in different samples are flagged,
  with a note when the samples share a flowcell.
- **Pure Python, standard library only** for calling. matplotlib and openpyxl are optional, for
  report figures and Excel output.

## Quick start

```bash
# 1. Environment (Python, Snakemake, the Slurm executor plugin, report libraries) and sherwood itself
git clone https://github.com/nliorni/sherwood.git && cd sherwood
conda env create -f environment.yml
conda activate sherwood

# 2. Try it on simulated data: no downloads, a few minutes on a laptop
bash examples/tutorial.sh            # report in sherwood_tutorial/results/cohort/report.html

# 3. One sample
sherwood call --sample S1 --r1 S1_R1.fastq.gz --r2 S1_R2.fastq.gz \
    --reference hg19.fa --panel panel_primers.gtf --locus flt3 --out results/

# 4. A cohort: fill in config/samples.tsv and config/config.yaml, then
snakemake -s workflow/Snakefile --configfile config/config.yaml -c 8
# ...or one Slurm job per sample
snakemake -s workflow/Snakefile --configfile config/config.yaml --profile workflow/profiles/slurm
```

## How it works

```
R1: UMI · linker · insert ← random end        R2: gene-specific primer · insert →
  │
  ├─ read structure .. primer at the start of R2 → locus pair; UMI + linker from R1;
  │                    read-through into linker/adapter trimmed (fragment shorter than the read)
  ├─ placement ....... unique 16-mers on the locus window; a jump back by d = a d-bp tandem
  │                    duplication; the reads, and the merged fragment where they overlap
  ├─ molecules ....... primer + random end + UMI (directional clustering)
  ├─ events .......... junctions grouped per length; PCR stutter (±1–2 bp) folded into its parent
  ├─ allele fraction . naive: any read covering the insertion point
  │                    reach-matched: primer-anchored sequences held to the same reach on both
  │                    alleles; molecule majority vote; Wilson 95% interval
  ├─ filters ......... in frame · inside the hotspot · duplication · max length · min molecules
  └─ sensitivity ..... saturation curve, Good–Turing new-molecule rate, detection limit,
                       fragment lengths per primer, in-silico fragment-analysis trace
```

## Documentation

Also published as a website: **https://nliorni.github.io/sherwood**

| Document | Contents |
|---|---|
| [docs/installation.md](docs/installation.md) | Requirements, conda environment, pip install, reference genome |
| [docs/usage.md](docs/usage.md) | Every command and option, the Snakemake workflow, Slurm |
| [docs/inputs.md](docs/inputs.md) | FASTQ read structure, panel files, presets, the locus catalog, adding a locus |
| [docs/outputs.md](docs/outputs.md) | Every output file and column, and how to read them |
| [docs/methods.md](docs/methods.md) | The algorithm, the reach-matched estimator and its derivation, saturation, detection limit, limitations, references |
| [docs/tutorial.md](docs/tutorial.md) | A simulated cohort from FASTQ to report, with the truth to compare against |
| [docs/faq.md](docs/faq.md) | Common questions and problems |

## Status

Version 0.1. The method is validated on simulated libraries (see [tutorial](docs/tutorial.md)
and `tests/`). Results on clinical material should be compared with an established method, such
as fragment analysis or the panel vendor's software, before sherwood is used for any decision.
sherwood is research software and is not a medical device.

## Citation

If you use sherwood, please cite it via [CITATION.cff](CITATION.cff), together with the methods
listed in [docs/methods.md](docs/methods.md#references).

## License

MIT - see [LICENSE](LICENSE).
