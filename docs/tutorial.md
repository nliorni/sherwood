# Tutorial: a simulated cohort

This tutorial runs the whole tool, from FASTQ to report, on six simulated samples with known
ITDs. No downloads are needed, and it takes about a minute.

```bash
conda activate sherwood
bash examples/tutorial.sh sherwood_tutorial
```

The script does four things.

**1. Simulates the libraries** on a synthetic 3 kb locus with eight primers, four on each strand,
in the read structure of the `archer_variantplex` preset. Fragments have a log-normal length
with a median of 130 bp, and each of 40,000 molecules per sample is read a Poisson(2) number of
times, with 0.3% substitution errors:

| Sample | ITDs (length @ insertion point = allele fraction) |
|---|---|
| POS-1 | 36 bp @ 1450 = 30% |
| POS-2 | 105 bp + 3 non-templated @ 1460 = 5% |
| POS-3 | 15 bp @ 1470 = 38%, and 60 + 3 bp @ 1440 = 10% |
| POS-4 | 120 bp @ 1470 = 20% |
| POS-5 | 36 bp @ 1450 = 2% (the same junction as POS-1) |
| NEG-1 | none |

**2. Writes a samplesheet** whose `comparator` column holds the simulated truth: the allele
fraction actually realized over molecules, in `fastq/truth.tsv`.

**3. Runs `sherwood run`** on the samplesheet, with the synthetic reference, panel and locus:
`sherwood call` on each sample, four at a time, then `sherwood cohort`.

## Results

`sherwood_tutorial/results/cohort/itd_calls.tsv` (also in `examples/output/`):

| Sample | Length | Truth | Naive | Matched (95% CI) |
|---|---|---|---|---|
| POS-1 | 36 | 30.3% | 17.5% | **30.0%** (28.0–32.0) |
| POS-2 | 108 | 4.7% | 1.8% | **5.5%** (4.2–7.1) |
| POS-3 | 15 | 37.8% | 32.1% | **39.2%** (37.4–41.0) |
| POS-3 | 63 | 10.1% | 5.2% | **9.9%** (8.4–11.5) |
| POS-4 | 120 | 20.3% | 6.5% | **21.6%** (18.9–24.4) |
| POS-5 | 36 | 2.1% | 1.0% | **1.6%** (1.1–2.3) |
| NEG-1 | – | – | – | no call |

<p align="center"><img alt="Naive and matched allele fractions against the truth" src="images/af_comparison.png" width="640"></p>

What to notice:

- **Every ITD is found with its exact length**, including the two with non-templated bases
  (reported as 108 and 63 bp, with `extra_bases` = 3), and the negative sample has no call.
- **The naive estimate falls with length**: about 85% of the truth at 15 bp, 60% at 36 bp,
  50% at 63 bp and 30–40% at 108–120 bp. This is the read-length bias.
- **The matched estimate recovers the truth** at every length. Each 95% interval contains it.
- **The price is precision.** For the 120 bp ITD, only 673 wild-type molecules are
  informative under the matched rules, against 4,064 for the naive estimate, so the interval
  is wider.
- **POS-1 and POS-5 share a junction**. They are flagged in `shared_with` and
  `shared_junctions.tsv`, with a note that they were on the same flowcell. In real data, this
  would prompt a check for the same patient, contamination or index hopping.

## Sensitivity

`sensitivity.tsv` shows, for each sample, about 34,000 molecules at the locus and ~2.3 read
pairs per molecule. The simulator draws Poisson(2) reads per molecule, so 1 − e⁻² ≈ 86% of the
library is seen. The sensitivity columns agree:

- `new_molecule_rate` ≈ 0.14: one more read has a 14% chance of finding a new molecule;
- `gain_last_10pct_reads` ≈ 0.04 and `projected_gain_2x_reads` ≈ 0.14: doubling the reads would
  add about 14% more molecules, matching the exact value for this library,
  (1 − e⁻⁴)/(1 − e⁻²) − 1 = 0.135;
- `lod_15bp` ≈ 0.17%, `lod_60bp` ≈ 0.3%, `lod_120bp` ≈ 0.6%: longer ITDs need longer fragments
  to be decided, so the detection limit rises with length.

To see a saturated library, add `--reads-per-molecule 8` to the `sherwood simulate` command in
`examples/tutorial.sh` and run it again. All three gain measures drop to 0, and the detection
limits improve only by the ~14% of molecules that were not seen before. Past that point, only
more molecules (more input DNA) lower them.

## The in-silico trace

The report shows, for each sample, the sequenced length across the trace window: a wild-type
peak at 0 and one peak per ITD at +length. This is the equivalent of a capillary
electrophoresis trace. For POS-3:

<p align="center"><img alt="In-silico fragment analysis of POS-3" src="images/trace_example.png" width="600"></p>

## Your own panel and locus

To check a real panel before real data arrive, simulate on the real locus:

```bash
sherwood simulate --reference hg19.fa --panel panel_primers.gtf --locus flt3 --out sim \
    --sample "A:36@28608250=0.10" --sample "B:150@28608300=0.05" --sample "NEG" \
    --fragment-median 150
```

Then run `sherwood call` on the output. Set `--fragment-median` to what `fragment_length`
reports for your libraries.
