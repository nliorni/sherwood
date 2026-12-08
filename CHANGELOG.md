# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the project uses
[Semantic Versioning](https://semver.org/).

## [0.1.0] - 2026-12-08

### Added
- `sherwood call`: alignment-free placement of primer-anchored read pairs on a locus window
  with unique k-mers; tandem duplications and insertions of any length up to the fragment
  size, including non-templated bases between the copies; read-pair merging with resolution of
  duplication-induced ambiguity; molecules from primer, random end and directional UMI
  clustering; PCR stutter folding.
- Naive and reach-matched allele fractions over molecules, with a 95% Wilson interval and the
  allelic ratio.
- Filters for reading frame, hotspot, event type, maximum length and minimum molecules.
- Per-sample sensitivity: saturation curve, Good–Turing new-molecule rate, projected gain from
  twice the reads, Poisson detection limit at several ITD lengths, fragment lengths per primer
  and an in-silico fragment-analysis trace.
- Outputs per sample: JSON, calls and events TSV, VCF 4.2.
- `sherwood cohort`: cohort calls (TSV and Excel) with an optional comparator column,
  sensitivity table, junctions shared between samples, self-contained HTML report.
- `sherwood simulate`: read pairs with ITDs of known length and allele fraction, on a real or
  synthetic locus.
- Built-in FLT3 locus (GRCh37; GRCh38 lifted over, not yet validated) and a read-structure
  preset compatible with Archer VariantPlex.
- `sherwood run`: a whole cohort from a samplesheet, samples in parallel, resumable; example
  Slurm script; tutorial on a simulated cohort; unit and end-to-end tests; documentation site.
