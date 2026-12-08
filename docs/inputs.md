# Inputs

sherwood needs four things for a sample: the paired FASTQs, a reference genome, the panel's
primer design, and a description of the locus. A fifth, the read-structure preset, is built in
for the supported chemistry.

## FASTQ

Paired, demultiplexed reads as they come off the sequencer, **untrimmed**. sherwood reads the
UMI and linker from R1 and the primer from R2 itself, and trims read-through into the linker
and adapter. If the reads were already trimmed or the UMI moved into the header, the preset no
longer matches and no pair is assigned to the locus.

Lane-split files must be concatenated first. Read names must be identical in R1 and R2, which
sherwood checks as it reads. The flowcell, lane and index are taken from the first read header
(Illumina format) and used to flag shared junctions within a flowcell.

## Reference

A genome FASTA with a `.fai` index; see [installation](installation.md#reference-genome).

## Panel

The gene-specific primers, from the panel's design file. Only primers inside the locus window
are used.

**GTF/GFF**: features of type `primer_bind` or `primer`, with the strand in column 7.
The name is taken from a `name`, `Name` or `ID` attribute:

```
chr13  design  primer_bind  28608300  28608324  .  -  .  name "FLT3_ex14_r1";
```

**BED6**: 0-based start, end, name, score and **strand** (required):

```
chr13  28608299  28608324  FLT3_ex14_r1  0  -
```

The strand is the direction in which the primer extends. A `+` primer reads towards
increasing coordinates, so R2 starts at the primer and runs right. A `−` primer runs left.
sherwood takes the primer sequence from the reference, so the file needs coordinates only.
Primer design files often come with the panel from its vendor. They may be confidential, so
keep them out of public repositories (the `.gitignore` here excludes `*.gtf`).

## Presets

A preset describes the read structure. Built in:

| Preset | Chemistry |
|---|---|
| `archer_variantplex` | Anchored multiplex PCR as in Archer VariantPlex panels: R1 = 8-nt UMI + 13-nt linker + insert; R2 = gene-specific primer + insert |

A preset is a JSON file; pass its path to `--preset` to use your own:

```json
{
  "name": "archer_variantplex",
  "description": "...",
  "umi_read": "R1",
  "umi_length": 8,
  "linker": "AACCGCCAGGAGT",
  "primer_read": "R2",
  "adapter_r1": "AGATCGGAAGAGC",
  "readthrough_r2": "ACTCCTGGCGGTT",
  "primer_seed": 14,
  "max_primer_offset": 4
}
```

| Key | Meaning |
|---|---|
| `umi_read`, `umi_length` | Read and length of the UMI at the read start (`umi_length: 0` for no UMI; molecules are then primer + random end) |
| `linker` | Fixed sequence after the UMI; checked with ≤ 1 mismatch |
| `primer_read` | Read that starts with the gene-specific primer. Only `R2` is supported in this version |
| `adapter_r1` | Where R1 is cut when the fragment is shorter than the read |
| `readthrough_r2` | Where R2 is cut when the fragment is shorter than the read: the reverse-complemented linker, or the adapter if there is no linker |
| `primer_seed` | Primer bases matched exactly at the start of R2 |
| `max_primer_offset` | Extra bases allowed before the primer (staggered designs) |

## Loci

A locus is a region where tandem duplications are expected, with coordinates per genome
build. Built in:

| Locus | Builds | Region |
|---|---|---|
| `flt3` | GRCh37, GRCh38 | FLT3 juxtamembrane domain (exon 14) and first tyrosine-kinase domain (exon 15), NM_004119.3 |

The FLT3 coordinates were set on GRCh37, where they are validated. The GRCh38 entry is the
same region lifted over and has not yet been validated on GRCh38 data.

A locus JSON:

```json
{
  "name": "FLT3",
  "description": "...",
  "transcript": "NM_004119.3",
  "gene_strand": "-",
  "event_types": ["dup"],
  "require_in_frame": true,
  "max_insertion": 500,
  "lod_lengths": [15, 60, 120],
  "builds": {
    "GRCh37": {
      "chrom": "chr13",
      "chrom_length": 115169878,
      "window": [28607400, 28609200],
      "hotspot": [28608000, 28608360],
      "trace_window": [28608210, 28608360],
      "lod_site": 28608285,
      "regions": [
        {"name": "exon 15 (TKD1)", "start": 28608024, "end": 28608128},
        {"name": "exon 14 (JMD)",  "start": 28608219, "end": 28608351}
      ]
    }
  }
}
```

All coordinates are 1-based and inclusive.

| Key | Meaning |
|---|---|
| `event_types` | Event types that may pass: `dup` (tandem duplication), `ins` (novel insertion), or both |
| `require_in_frame` | Only lengths that are multiples of 3 pass |
| `max_insertion` | Longest event that passes |
| `lod_lengths` | ITD lengths at which the detection limit is reported |
| `chrom`, `chrom_length` | Contig and its length; the length identifies the build |
| `window` | Region indexed for placement. Make it cover every primer of the locus plus the longest expected fragment on either side, about 2 kb |
| `hotspot` | Insertion points outside it fail with `outside_hotspot` |
| `trace_window` | Flanks of the in-silico fragment-analysis trace. Choose them so that primer-anchored sequences span the window |
| `lod_site` | Reference insertion point for the detection limit and the saturation curve |
| `regions` | Optional labels (exons, domains) reported in the `region` column |

### Adding a locus

1. Pick the window, hotspot and trace window in the build of your reference. Check that the
   window holds the locus primers of your panel (`sherwood call --max-pairs 100000` reports
   the primers it found in the JSON).
2. Save the JSON and pass it with `--locus my_locus.json`.
3. Simulate ITDs of the lengths you expect on it with `sherwood simulate --locus
   my_locus.json`, and check that `sherwood call` recovers them.
4. Look at `unique_kmers` against `window_kmers` in the result. Repeats in the window lower
   the fraction of unique k-mers; if it falls well below ~95%, try `-k 20`.

Contributions of new loci (with a simulation check) are welcome; see `CONTRIBUTING.md`.
