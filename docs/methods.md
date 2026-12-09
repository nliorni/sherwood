# Methods

What sherwood does, step by step, and why. Section numbers follow the order of the
computation in `sherwood/call.py`.

## Summary

Read pairs from primer-anchored amplicon sequencing are assigned to the locus by the
gene-specific primer at the start of R2. The UMI and linker are read from R1, and read-through
into the linker or adapter is trimmed. Each read, and the merged fragment where the two reads
overlap, is placed on a window of about 2 kb around the locus using k-mers (k = 16) that occur
once in that window. When consecutive placed k-mers jump back on the reference, the read
carries a tandem duplication whose length is the size of the jump. Read pairs are collapsed
into molecules by primer, random fragment end and UMI, with UMIs corrected by directional
clustering. Junctions are grouped into events, and PCR stutter is folded into the event it
derives from.

For each event the allele fraction is estimated over molecules twice. The **naive** estimate
counts any read that covers the insertion point. The **reach-matched** estimate uses only
primer-anchored sequences and holds wild-type sequences to the reach an ITD sequence would
need to show its junction. Only the reach-matched estimate is unbiased with respect to
duplication length. Calls are filtered by reading frame, position, type, length and support.
For each sample, sherwood also reports library saturation, a Poisson detection limit, fragment
lengths per primer and an in-silico fragment-analysis trace.

## 1. Read structure

sherwood assumes anchored multiplex PCR: adapters are ligated to randomly fragmented DNA,
and the locus is amplified between a gene-specific primer and the adapter. A preset
([inputs](inputs.md#presets)) describes the reads. In the built-in `archer_variantplex`
preset:

```
R1   [UMI 8 nt][linker 13 nt][insert, from the random end towards the primer ...][adapter]
R2   [gene-specific primer][insert, away from the primer ...][rc linker][rc UMI][adapter]
```

- A pair belongs to the locus when R2 begins with one of the panel's primers in the locus
  window. The first `primer_seed` (14) bases are matched exactly, at an offset of up to
  `max_primer_offset` (4) bases. The seeds of all primers in the window must be distinct;
  sherwood checks this when it loads the panel.
- R1 must carry the linker after the UMI, with at most one mismatch. Pairs without it are
  counted (`linker_missing`) and skipped.
- If R2 contains the reverse-complemented linker, the fragment is shorter than the read. R2 is
  trimmed there and then holds the **whole fragment** (a *read-through* pair). R1 is trimmed at
  the adapter.

Both reads are then put in **primer orientation**: R2 as read, and R1 reverse-complemented,
so that it ends at the random end. Both are also put in genome-forward orientation for
placement.

## 2. Alignment-free placement

The locus window (for example 1.8 kb around FLT3 exons 14–15) is indexed by every k-mer
that occurs **exactly once** in it. For a read, each k-mer is looked up. Consecutive placed
k-mers at read positions *i* < *j* and reference positions *p*, *p′* should satisfy
*p′* − *p* = *j* − *i*. If instead

    d = p + (j − i) − p′  ≥  3,

the read carries *d* bases that the reference does not have between them: an insertion of
*d* bp. If the read jumps **back** into sequence it has just covered, the insertion is a
**tandem duplication**, and *d* is its full length: the duplicated segment plus any
non-templated bases between the two copies. This is the length fragment analysis measures,
and the one reported. An event is classed as a duplication when the copies overlap on the
reference by at least min(*d*, 6) bases. A novel insertion can overlap only by chance
homology at its edges, a base or two.

Two coordinates describe the junction: *e*, the end of the last placed k-mer before it, and
*q*, the start of the first placed k-mer after it. Sequencing errors next to the junction
remove k-mers and move *e* left and *q* right. Bases that the insertion shares with the
reference after it move *e* right. Every equivalent insertion point lies in the interval
[*e*, *q* + *d* − 1]. Duplications are reported **right-aligned**:

- `insert_after` = *e*, the rightmost equivalent insertion point;
- `dup_start` = *e* − *D* + 1, where *D* = min(*e* − *q* + 1, *d*) is the duplicated segment;
- `extra_bases` = *d* − *D*, the non-templated bases.

A k-mer approach has two advantages here. First, a 300 bp duplication in a 300 bp fragment is
found as easily as a 15 bp one, because no aligner has to accept a large gap. Second, the k-mer
uniqueness condition makes placement fast enough to process every read pair in pure Python.
Repeats longer than k inside the window leave gaps in the index; sherwood reports
`unique_kmers` against `window_kmers` so the coverage of the index can be checked.

## 3. Merging the two reads

When R2 and R1 overlap (fragment shorter than the two reads together), they are merged into
the whole fragment. Candidate overlaps come from two 12-nt seeds at the start of R1, and each
is verified with at most 4% mismatches over at least 20 bases.

A tandem duplication makes merging ambiguous. If both reads end inside the duplicated
segment, their overlap fits in either copy, and the candidates differ by one copy (*d*
bases). Merging the wrong way would create or erase an ITD. sherwood keeps only the
candidates that preserve every duplication junction either read shows on its own, then the one
with the fewest junctions. If candidates of different lengths remain, the pair is left
unmerged. `merge_resolved` and `merge_ambiguous` count these cases.

For the allele fraction, a merged fragment is used only when it can be **trusted** for the
event in question (§6).

## 4. Molecules

Each read pair is assigned to a molecule by three keys:

- **the primer**;
- **the random end**: the reference coordinate of the last base of R1 in primer orientation,
  extrapolated from the nearest placed k-mer so that a sequencing error near the read end does
  not move it;
- **the UMI**, corrected within each (primer, end) group by the directional method of
  UMI-tools. A UMI with *n* reads is merged into a neighbour one mismatch away that has at
  least 2*n* − 1 reads, the signature of a PCR or sequencing error.

Unique molecules, not reads, are the unit of every count that follows. They approximate the
number of genome copies sampled, and so set the statistical precision.

## 5. Events

Junctions are collected from every read and merged fragment. For each length *d*, junctions
whose intervals [*e*, *q* + *d* − 1] overlap (with 3 bp of slack) form one event. The inserted
sequence reported is the most frequent complete one among the event's reads.

PCR slippage on a duplication produces minor products one or two bases longer or shorter,
and sequencing errors next to a junction can make a few reads place the same duplication a
few bases away. An event is folded into a larger one when its length differs by ≤ 2 bp
(including 0), its junction lies within 10 bp, and it has at most a fifth of the larger
event's read pairs. Folded events of a different length are reported as **stutter**.
Stutter lengths and molecules are reported with the parent; when testing whether a read
carries the parent event, the stutter junctions count too.

## 6. The reach-matched allele fraction

### Why the naive estimate is biased

The usual allele fraction is ITD molecules / (ITD + wild-type molecules), where a wild-type
molecule is one with a read that covers the insertion point. The wild-type side needs only a
few bases on each side of that point (sherwood uses 10). The ITD side needs far more: a read
must cross the whole duplicated segment plus *k* bases into the other copy before the
junction becomes visible. A read from an ITD allele that lies within one copy and its flank is
identical to wild type, and is counted as wild type.

Two read types cause the bias. **R1**, which starts at a random point, often starts in the
second copy. **R2** from a primer *downstream* of the duplication crosses the second copy and
continues into the first. The longer the duplication relative to the fragments, the larger
the share of ITD molecules counted as wild type. In the tutorial cohort, the naive estimate
recovers ~85% of the true allele fraction at 15 bp, ~60% at 36 bp, ~50% at 63 bp and
30–40% at 108–120 bp ([tutorial](tutorial.md)).

### The estimator

Consider a duplication inserted after reference base *e*, of total length *d*, with
duplicated segment [*q*, *e*]. For each read pair whose primer lies outside the duplicated
segment:

1. **Choose the primer-anchored sequence** *S*: the merged fragment if it is trusted for this
   event (below), otherwise R2. Both start at the primer, so where they end depends only on the
   fragment length, never on where a random read happens to start.
2. **Classify the pair**:
   - **ITD** if *S* shows the event's junction;
   - **wild type** if *S* does not, but reaches the *decision point*, the reference
     coordinate that a sequence of the same length would reach on an ITD allele exactly when
     it shows the junction:

     | primer | runs | decision point (wild-type *S* must reach) |
     |---|---|---|
     | upstream (+) | rightward, through *e* | *S*.hi ≥ *e* + *k* |
     | downstream (−) | leftward, through the second copy, then the first | *S*.lo ≤ *e* − *d* − *k* + 1 |

   - otherwise **uninformative**, and not counted.
3. **Vote per molecule.** Each molecule is ITD or wild type by the majority of its pairs;
   ties are dropped.
4. **Estimate**: AF = ITD / (ITD + wild type) over molecules, with a 95% Wilson score
   interval. The allelic ratio ITD / wild type is AF / (1 − AF).

**Why it is unbiased.** From a given primer, a sequence must contain the same number of
bases to be classified on either allele. For an upstream primer, that is the distance to *e*
plus *k* (plus any non-templated bases). For a downstream primer, it is the distance to *e*
plus *d* + *k*. Whether a molecule is informative therefore depends only on its fragment
length. Fragment length comes from random shearing, so it is independent of the allele. The
informative molecules are a random sample of both alleles, and their ITD fraction estimates
the allele fraction without the length bias. The price is a smaller denominator: molecules too
short to decide are dropped instead of being counted as wild type.

**Details that keep the selection fair:**

- **Primers inside the duplicated segment are excluded.** On the ITD allele such a primer
  has two binding sites, one in each copy, so ITD molecules are over-represented among its
  reads.
- **Other ITDs count in the denominator.** In a sample with two ITDs, a sequence that
  carries the other one is not wild type, but it is informative for this one: it counts as
  "not this ITD".
- **When a merged fragment is trusted.** Read-through fragments are complete and always
  trusted. An overlap-merged fragment is trusted when the overlap is anchored outside the
  duplicated segment, or when R2, R1 or the overlap itself already shows the junction.
  A wild-type pair is held to the same geometry, in its own coordinates. For an upstream
  primer, R1 must cover the insertion point *e* with *k* bases on each side, because this is
  where an ITD R1 would show the junction. For a downstream primer, R1 must cover *e* − *d*,
  since every position right of the junction is shifted by *d* on the ITD allele. Pairs that
  fail fall back to R2 on both alleles alike.

`naive_*` and `matched_*` molecule counts are both reported, so the size of the correction
and the cost in precision can be seen for every call.

### Assumptions

- Fragmentation is independent of the allele, and the gene-specific primers amplify both
  alleles equally (true for primers outside the duplicated segment, unless a
  polymorphism sits under a primer).
- Fragments long enough to reach the decision point exist. For a 300 bp ITD read from an
  upstream primer, they need to be at least ~300 bp + *k*. If none are, the matched estimate
  is `NA` and only the naive (lower-bound) estimate is available. `fragment_length` in the
  JSON shows, for every primer, how many molecules reach 120, 150, 200 and 250 bp.

## 7. Filters

A call is `PASS` when all of the following hold. Otherwise the failed filters are listed in
`filter`, and the event stays in `events.tsv` and the VCF.

| Filter | Fails when |
|---|---|
| `not_dup` | the locus allows only tandem duplications (`event_types`) and the event is a novel insertion |
| `frameshift` | the locus requires in-frame events (`require_in_frame`) and *d* is not a multiple of 3 |
| `outside_hotspot` | the insertion point is outside the locus hotspot |
| `too_long` | *d* exceeds the locus `max_insertion` |
| `low_support` | fewer unique molecules than `--min-molecules` (default 2) show the junction itself, or carry the event |

## 8. Sensitivity

### Library saturation

Every read pair gets a uniform value in [0, 1) from a hash of its read name (BLAKE2b).
Keeping the pairs below *f* subsamples the library to a fraction *f* of its reads, and the
number of molecules seen at the reference site is computed at *f* = 0.1, 0.2, …, 1. Three
summaries are reported:

- **`new_molecule_rate`**: the fraction of reads at the site whose molecule was seen only
  once. By the Good–Turing estimate, this is the probability that one more read finds a
  molecule not seen yet. Near 0 means further reads only re-sequence known molecules.
- **`gain_last_10pct_reads`**: the fraction of molecules first seen in the last 10% of reads.
- **`projected_gain_2x_reads`**: if every molecule were equally likely to be sequenced, the
  number seen after a fraction *f* of the reads would be *M*(*f*) = *M*∞ (1 − e<sup>−*cf*</sup>).
  It then follows that *M*(2)/*M*(1) − 1 = (*M*(1)/*M*(0.5) − 1)². Uneven PCR amplification
  makes rarely amplified molecules keep turning up, so the real gain is larger: read this
  as a lower bound.

Together they tell whether deeper sequencing of the same library would find more molecules.
If it would not, only more input DNA (more genome copies) can lower the detection limit.

### Detection limit

For ITDs of each length *L* in the locus `lod_lengths` (default 15, 60 and 120 bp), inserted
at the locus `lod_site`, sherwood counts the molecules that are **informative** under the
reach-matched rules: *n*<sub>*L*</sub>. An ITD at allele fraction *f* is expected in
*f*·*n*<sub>*L*</sub> of them, a Poisson count. It is detected with 95% probability when
P(*X* ≥ `min_molecules`) ≥ 0.95, which needs a mean λ = 4.74 for 2 molecules (λ = 3.00 for
1). The detection limit is

    LOD(L) = λ / n_L.

This is a sampling limit. It assumes that every ITD molecule present is recognized, and
it ignores errors that could create false ITD molecules, which are rare for in-frame
duplications with an exact junction but should be checked on negative samples.

### Fragment lengths and the in-silico trace

For each primer, the lengths of unique molecules from the primer's 5′ end to the random end are
summarized as quantiles and as fractions ≥ 120/150/200/250 bp. These show directly how far the
library reaches, and so which ITD lengths can be quantified.

The **trace** is an in-silico fragment analysis. For each molecule with a primer-anchored
sequence that spans the whole `trace_window`, the sequenced length between the two window
flanks is recorded. The histogram has the wild-type peak at the window length and ITD peaks at
+*d*, like a capillary electrophoresis trace. It is a visual check that the calls and their
sizes are consistent.

## 9. Cross-sample checks

`sherwood cohort` groups calls by locus, insertion point, length and inserted sequence.
ITD junctions are highly patient-specific, so the same junction in two samples means they come
from the same patient, or that reads moved between samples. When the samples share a
flowcell, read movement can come from index hopping (barcode misassignment); otherwise it
points to contamination. These cases are listed in `shared_junctions.tsv` and in the
`shared_with` column, with the flowcell and index from the read headers.

## Limitations

- **One locus window, one chemistry.** Reads are placed on the locus window only. Events
  that leave it (translocations, very large insertions longer than the fragments) are not
  seen. Presets currently need the gene-specific primer at the start of R2.
- **Ambiguous merges are left unmerged.** Long ITDs in short fragments may then have few
  informative molecules and a wide interval, or a matched estimate of `NA`.
- **Allele fraction is over DNA molecules.** It is not corrected for blast percentage,
  ploidy, or copy-neutral loss of heterozygosity, which can push it above 50%.
- **Simulation-validated.** The estimators are validated on simulated libraries that model
  fragmentation, read-through, PCR duplicates and sequencing errors. They do not model PCR
  amplification bias between alleles, or primer polymorphisms. Compare with an established
  method on real samples before relying on the numbers.
- **Not a medical device.** sherwood is research software.

## References

- Zheng Z, Liebers M, Zhelyazkova B, et al. Anchored multiplex PCR for targeted
  next-generation sequencing. *Nat Med*. 2014;20:1479–1484.
- Smith T, Heger A, Sudbery I. UMI-tools: modeling sequencing errors in Unique Molecular
  Identifiers to improve quantification accuracy. *Genome Res*. 2017;27:491–499.
  (directional UMI clustering)
- Wilson EB. Probable inference, the law of succession, and statistical inference.
  *J Am Stat Assoc*. 1927;22:209–212. (score interval)
- Good IJ. The population frequencies of species and the estimation of population
  parameters. *Biometrika*. 1953;40:237–264. (new-molecule rate)
- Spencer DH, Abel HJ, Lockwood CM, et al. Detection of FLT3 internal tandem duplication in
  targeted, short-read-length, next-generation sequencing data. *J Mol Diagn*.
  2013;15:81–93.
- Blätte TJ, Schmalbrock LK, Skambraks S, et al. getITD for FLT3-ITD-based MRD monitoring in
  AML. *Leukemia*. 2019;33:2535–2539.
- Levis MJ, Perl AE, Altman JK, et al. A next-generation sequencing–based assay for minimal
  residual disease assessment in AML patients with FLT3-ITD mutations. *Blood Adv*.
  2018;2:825–831.
- Döhner H, Wei AH, Appelbaum FR, et al. Diagnosis and management of AML in adults: 2022
  recommendations from an international expert panel on behalf of the ELN. *Blood*.
  2022;140:1345–1377.
