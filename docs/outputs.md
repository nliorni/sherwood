# Outputs

```
results/
├── samples/
│   ├── <sample>.sherwood.json    everything, machine-readable
│   ├── <sample>.calls.tsv        PASS calls
│   ├── <sample>.events.tsv       every event, with its filters
│   └── <sample>.vcf              every event, VCF 4.2
├── cohort/
│   ├── report.html               self-contained report (figures embedded)
│   ├── itd_calls.tsv / .xlsx     PASS calls of every sample, with the comparator
│   ├── sensitivity.tsv           molecules, saturation, detection limits per sample
│   └── shared_junctions.tsv      ITDs found in more than one sample
└── logs/
    └── <sample>.log              summary or error of each sample
```

This is the layout `sherwood run` writes; `sherwood call` and `sherwood cohort` write into the
folder given with `--out`.

Examples from the [tutorial](tutorial.md) are in `examples/output/`.

## Calls (`calls.tsv`, `events.tsv`, `itd_calls.tsv`)

One row per event. Allele fractions are fractions (0–1), not percentages.

| Column | Meaning |
|---|---|
| `id` | `LOCUS:insert_after:length` + `dup`/`ins` |
| `kind` | `dup` (tandem duplication) or `ins` (novel insertion) |
| `length` | Inserted length *d*: duplicated segment plus non-templated bases. The size fragment analysis reports |
| `dup_start`, `insert_after` | The duplicated segment is `dup_start..insert_after`, and the insertion follows `insert_after` (right-aligned; see below) |
| `extra_bases` | Non-templated bases between the copies |
| `region` | Locus region label (exon, domain) of the insertion point |
| `in_frame` | Length is a multiple of 3 |
| `reads`, `molecules` | Read pairs and unique molecules showing the event (any read) |
| `stutter_lengths`, `stutter_molecules` | PCR stutter folded into this event |
| `naive_itd_molecules`, `naive_wt_molecules`, `af_naive` | Naive estimate: any read; wild type = covers the insertion point |
| `matched_itd_molecules`, `matched_wt_molecules`, `af_matched` | Reach-matched estimate ([methods](methods.md#6-the-reach-matched-allele-fraction)); `NA` when no molecule reaches far enough |
| `af_matched_ci_low`, `af_matched_ci_high` | 95% Wilson interval of `af_matched` |
| `allelic_ratio` | ITD / wild type = `af_matched / (1 - af_matched)` |
| `filter` | `PASS`, or the failed filters ([methods](methods.md#7-filters)) |
| `<name>_af_pct` | (cohort) the comparator's allele fraction in percent, from the samplesheet |
| `shared_with` | (cohort) other samples with the identical junction |

**Coordinates.** Duplications are right-aligned. The inserted sequence follows reference base
`insert_after`, and the duplicated segment is the `length - extra_bases` bases ending at
`insert_after`, starting at `dup_start`. For FLT3, which is on the minus strand, transcript (c.)
coordinates run the other way.

**Which allele fraction to report.** `af_matched`, with its interval. `af_naive` is the
definition most pipelines use and is kept for comparison. It is a lower bound that falls
further below the truth as the ITD gets longer relative to the fragments. When the two are
close, the call is short relative to the fragments. When `af_matched` is `NA` or its interval
is very wide, the library has few fragments long enough for this ITD. See
`detection_limit` and `fragment_length` in the JSON.

Rows that sherwood adds in the cohort table:

- `filter = NOT_FOUND`: an ITD in the comparator column that sherwood did not call;
- `id = none`, `filter = NO_CALL`: a sample with no call and no comparator ITD.

## VCF

Every event, `PASS` or not, as a VCF 4.2 record:

- `POS` = `insert_after`, `REF` = that base, `ALT` = `REF` + inserted sequence (or `<INS>` if
  no read covered the whole insertion);
- `INFO`: `SVTYPE` (DUP/INS), `SVLEN`, `DUPSTART`, `MOL`, `AFN` (naive), `AFM` (matched),
  `AFMCI` (interval).

The ALT allele is literal sequence, so the records can be normalized (`bcftools norm`) and
annotated like any indel.

## `sensitivity.tsv`

| Column | Meaning |
|---|---|
| `pairs`, `locus_pairs` | Read pairs in the FASTQ, and those starting with a locus primer |
| `molecules`, `reads_per_molecule` | Unique molecules at the locus, and locus pairs per molecule |
| `hotspot_molecules`, `hotspot_reads_per_molecule` | The same, for molecules covering the reference site `lod_site` |
| `new_molecule_rate` | Good–Turing: probability that one more read at the site finds a new molecule |
| `gain_last_10pct_reads` | Molecules first seen in the last 10% of reads, as a fraction |
| `projected_gain_2x_reads` | Projected gain from twice the reads, assuming equal sampling; a lower bound |
| `informative_molecules_<L>bp` | Molecules that could decide an ITD of length *L* at `lod_site` |
| `lod_<L>bp` | Allele fraction detected with 95% probability, for an ITD of length *L* |

**Reading it.** If `new_molecule_rate` and `gain_last_10pct_reads` are close to 0, the
library is saturated. Deeper sequencing would re-read the same molecules, and only more input
DNA (more genome copies) can lower `lod_*`. If they are high, more reads would still add
molecules. In both cases `lod_<L>bp` grows with *L*, because fewer fragments are long enough
to decide longer ITDs.

## `shared_junctions.tsv`

One row per sample for every junction (locus, position, length, sequence) found in more than
one sample, with molecules, allele fractions, flowcell and index. See
[methods](methods.md#9-cross-sample-checks) for how to read it.

## `report.html`

A single self-contained file to open in any browser:

- **Calls**: naive and matched allele fraction of every call, with the comparator if given,
  as a figure and a table;
- **Sensitivity**: the table above;
- **Junctions shared between samples**, when there are any;
- **Per sample**: read and molecule counts, the in-silico fragment-analysis trace, the
  saturation curve, and fragment lengths per primer.

## `<sample>.sherwood.json`

Everything above for one sample, plus:

| Key | Contents |
|---|---|
| `inputs` | Paths and parameters of the run |
| `locus`, `run_info` | Locus coordinates used; instrument, run, flowcell, lane and index from the first read header |
| `counts` | Pairs, locus pairs, `linker_missing`, `readthrough_pairs`, `merged_pairs`, `merge_ambiguous`, `merge_resolved`, molecules, primer offsets, `unique_kmers`/`window_kmers` |
| `primers`, `per_primer` | Locus primers found in the panel, with reads and molecules per primer |
| `fragment_length` | Per primer: quantiles of molecule length and the fractions ≥ 120/150/200/250 bp |
| `saturation` | The full saturation curve and its summaries |
| `detection_limit` | Per ITD length: informative molecules and LOD |
| `trace` | In-silico fragment-analysis histogram |
| `calls`, `events` | As in the TSVs, plus `sequence` and `primers_used` |
