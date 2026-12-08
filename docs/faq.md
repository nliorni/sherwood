# FAQ

### `no read pair starts with a FLT3 primer`

The primer at the start of R2 was not found. Check, in order:

1. **The panel file and the locus build agree.** Primer coordinates must be in the same
   build as the reference. sherwood prints which build it detected.
2. **The panel has the locus primers with strands.** GTF features must be `primer_bind` or
   `primer`; BED files need the strand in column 6. The error message lists the window that
   was searched.
3. **The reads are raw.** Trimmed reads, or reads whose UMI was moved to the header, do not
   match the preset.
4. **The chemistry matches the preset.** This version supports only the gene-specific primer
   at the start of R2.

### Many pairs are counted as `linker_missing`

R1 does not carry the preset's linker after the UMI. The preset is wrong for this
chemistry (UMI length or linker sequence), or R1 was trimmed.

### `af_matched` is `NA`, or its interval is very wide

No molecule, or only a few, reaches far enough from a usable primer to decide this ITD. This is
typical for ITDs that are long relative to the fragments. `fragment_length` in the JSON shows
how many molecules per primer reach 150, 200 or 250 bp. `af_naive` is still a valid lower
bound.

### Why is `af_matched` higher than the panel software's allele fraction?

Most pipelines report the naive fraction, or something close to it, which falls further
below the truth the longer the ITD ([methods](methods.md#why-the-naive-estimate-is-biased)).
Compare with sherwood's `af_naive` first: if that agrees with the other pipeline, the
difference is the length bias.

### Will deeper sequencing lower the detection limit?

Look at `new_molecule_rate` and `gain_last_10pct_reads` in `sensitivity.tsv`. If both are near
0, the library is saturated. More reads would re-sequence the same molecules, and only more
input DNA (more genome copies per reaction, or replicate libraries) can lower `lod_*`. See
[outputs](outputs.md#sensitivitytsv).

### Two samples share a junction

An ITD junction is practically unique to a patient's clone. If the samples come from the same
patient (for example diagnosis and follow-up), this is expected. Otherwise, a low-level
occurrence in one sample next to a high-level one on the same flowcell suggests index
hopping. If they are on different flowcells, check for contamination.

### Can it find ITDs outside FLT3?

Yes, if the locus is described in a locus JSON and the panel has primers there; see
[adding a locus](inputs.md#adding-a-locus). Other tandem duplications studied in myeloid
neoplasms, for example in *KMT2A* (partial tandem duplications span exons and are larger than
one amplicon) or *UBTF* exon 13, differ in size and structure. Check with
`sherwood simulate` that the event lengths you expect fit in your fragments.

### Does it work without UMIs?

Set `umi_length` to 0 in the preset. Molecules are then defined by primer and random end
alone. PCR duplicates of one molecule are still merged, but distinct molecules that share
both ends are merged too.

### Does it work on hybrid-capture or plain amplicon data?

Not in this version. The reach-matched estimator relies on every read pair being anchored at
a known primer, with the other end random. Plain amplicon reads have both ends fixed, and
capture reads have both ends random.

### Is sherwood validated for diagnostics?

No. It is research software, validated on simulated data. Compare its calls with an
established method on your own samples before using them for any clinical purpose.
