"""sherwood simulate: read pairs with tandem duplications of known length and
allele fraction, in the read structure of a preset (anchored multiplex PCR:
gene-specific primer at the start of R2, UMI + linker at the start of R1).

Molecules are drawn from wild-type and ITD alleles at the requested fractions.
Each molecule is a fragment starting at a random primer of the panel and
running away from it for a log-normal length, so long ITDs are under-sampled
by short fragments exactly as in real libraries. Each molecule is sequenced a
Poisson number of times (mean --reads-per-molecule; molecules drawn zero times
stay unseen, as in a real library) with substitution errors; read-through into the
linker and adapters is written when the fragment is shorter than the read.

--synthetic writes a random locus with its own reference, panel and catalog
entry, so the whole tool can be tested without any external data.
"""

import json
import math
import os
import random

from sherwood.catalog import load_locus, load_preset
from sherwood.panel import load_primers
from sherwood.seqio import fetch, rc, read_fai

BASES = "ACGT"


def _poisson(rng, lam):
    """Reads for one molecule: sequencing samples a library, so some molecules
    get none (they stay unseen) and a few get many."""
    k, p, threshold = 0, 1.0, math.exp(-lam)
    while True:
        p *= rng.random()
        if p <= threshold:
            return k
        k += 1


def parse_sample(spec):
    """'NAME' or 'NAME:LEN@POS=AF[,LEN@POS=AF...]', LEN being D or D+N (N
    non-templated bases between the copies), POS the last reference base before
    the insertion (the duplicated segment is POS-D+1..POS)."""
    name, _, rest = spec.partition(":")
    itds = []
    for item in filter(None, rest.split(",")):
        length, _, tail = item.partition("@")
        pos, _, af = tail.partition("=")
        dup, _, extra = length.partition("+")
        itds.append({"dup": int(dup), "extra": int(extra or 0), "pos": int(pos), "af": float(af)})
    if sum(i["af"] for i in itds) >= 1:
        raise SystemExit(f"{name}: allele fractions must sum to less than 1")
    return name, itds


def write_synthetic(out, seed=1):
    """A 3 kb random contig with a hotspot in the middle and eight primers around
    it, laid out like a real anchored-PCR design: primers on both strands, some
    close to the hotspot and some 100-300 bp away."""
    rng = random.Random(seed)
    os.makedirs(out, exist_ok=True)
    length = 3000
    seq = "".join(rng.choice(BASES) for _ in range(length))
    fa = os.path.join(out, "synthetic.fa")
    with open(fa, "w") as fh:
        fh.write(">chrS\n")
        for i in range(0, length, 60):
            fh.write(seq[i:i + 60] + "\n")
    with open(fa + ".fai", "w") as fh:
        fh.write(f"chrS\t{length}\t6\t60\t61\n")
    primers = [(1010, "+"), (1160, "+"), (1290, "+"), (1720, "+"),
               (1380, "-"), (1530, "-"), (1700, "-"), (1900, "-")]
    bed = os.path.join(out, "synthetic_panel.bed")
    with open(bed, "w") as fh:
        for i, (s, strand) in enumerate(primers):
            fh.write(f"chrS\t{s - 1}\t{s + 24}\tSYN_{i + 1}_{strand}\t0\t{strand}\n")
    locus = {
        "name": "SYN", "description": "Synthetic locus for tests and the tutorial",
        "event_types": ["dup"], "require_in_frame": True, "max_insertion": 400,
        "lod_lengths": [15, 60, 120],
        "builds": {"synthetic": {
            "chrom": "chrS", "chrom_length": length, "window": [601, 2400],
            "hotspot": [1320, 1690], "trace_window": [1395, 1520], "lod_site": 1460,
            "regions": [{"name": "hotspot", "start": 1320, "end": 1690}]}},
    }
    js = os.path.join(out, "synthetic_locus.json")
    with open(js, "w") as fh:
        json.dump(locus, fh, indent=1)
    return fa, bed, js


def simulate(out, samples, reference, panel, locus, preset="archer_variantplex", build=None,
             molecules=40000, fragment_median=130, fragment_sigma=0.5, read_length=151,
             error_rate=0.003, offtarget=0.2, seed=7, reads_per_molecule=2.0):
    rng = random.Random(seed)
    fai = read_fai(reference)
    loc = load_locus(locus, build, fai)
    pre = load_preset(preset)
    ws, we = loc["window"]
    window = fetch(reference, fai, loc["contig"], ws, we)
    primers = load_primers(panel, loc, window, pre["primer_seed"])
    umi_len, linker = pre["umi_length"] or 0, pre["linker"] or ""
    adapter = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"
    tail = "ATCTCGTATGCCGTCTTCTGCTTG" * 3
    os.makedirs(out, exist_ok=True)
    truth = []

    def mutate(s):
        if not error_rate:
            return s
        return "".join(c if rng.random() > error_rate else rng.choice(BASES) for c in s)

    for spec in samples:
        name, itds = parse_sample(spec) if isinstance(spec, str) else spec
        alleles = []
        for it in itds:
            q, e = it["pos"] - it["dup"] + 1, it["pos"]
            extra = "".join(rng.choice(BASES) for _ in range(it["extra"]))
            ins = extra + window[q - ws:e - ws + 1]
            seq = window[:e - ws + 1] + ins + window[e - ws + 1:]
            alleles.append((it, e, len(ins), seq))
        counts = [0] * (len(alleles) + 1)
        p1 = os.path.join(out, f"{name}_S1_L001_R1_001.fastq.gz")
        p2 = os.path.join(out, f"{name}_S1_L001_R2_001.fastq.gz")
        import gzip
        n = 0
        with gzip.open(p1, "wt", compresslevel=1) as f1, gzip.open(p2, "wt", compresslevel=1) as f2:
            for _ in range(molecules):
                r, acc, which = rng.random(), 0.0, None
                for j, a in enumerate(alleles):
                    acc += a[0]["af"]
                    if r < acc:
                        which = j
                        break
                if which is None:
                    seq, shift_at, shift = window, None, 0
                    counts[0] += 1
                else:
                    _, shift_at, shift, seq = alleles[which]
                    counts[which + 1] += 1
                pr = rng.choice(primers)

                def allele_pos(g):   # reference coordinate -> index in this allele
                    i = g - ws
                    return i + shift if shift_at is not None and g > shift_at else i

                length = max(40, int(rng.lognormvariate(math.log(fragment_median), fragment_sigma)))
                if pr.strand == "+":
                    a = allele_pos(pr.start)
                    frag = seq[a:a + length]
                else:
                    b = allele_pos(pr.end)
                    frag = rc(seq[max(0, b - length + 1):b + 1])
                umi = "".join(rng.choice(BASES) for _ in range(umi_len))
                for _ in range(_poisson(rng, reads_per_molecule)):
                    r2 = mutate((frag + rc(linker) + rc(umi) + adapter + tail)[:read_length])
                    r1 = mutate((umi + linker + rc(frag) + adapter + tail)[:read_length])
                    h = f"@SIM:1:FCSIM:1:1101:{n}:1"
                    f1.write(f"{h} 1:N:0:ACGTACGT+TGCATGCA\n{r1}\n+\n{'F' * len(r1)}\n")
                    f2.write(f"{h} 2:N:0:ACGTACGT+TGCATGCA\n{r2}\n+\n{'F' * len(r2)}\n")
                    n += 1
                if rng.random() < offtarget:
                    junk = "".join(rng.choice(BASES) for _ in range(read_length))
                    h = f"@SIM:1:FCSIM:1:1101:{n}:2"
                    f1.write(f"{h} 1:N:0:ACGTACGT+TGCATGCA\n{junk}\n+\n{'F' * read_length}\n")
                    f2.write(f"{h} 2:N:0:ACGTACGT+TGCATGCA\n{rc(junk)}\n+\n{'F' * read_length}\n")
                    n += 1
        for j, a in enumerate(alleles):
            it = a[0]
            truth.append({"sample": name, "length": it["dup"] + it["extra"], "dup": it["dup"],
                          "extra": it["extra"], "insert_after": it["pos"],
                          "dup_start": it["pos"] - it["dup"] + 1, "af_requested": it["af"],
                          "af_molecules": counts[j + 1] / molecules})
        if not alleles:
            truth.append({"sample": name, "length": None, "dup": None, "extra": None,
                          "insert_after": None, "dup_start": None, "af_requested": 0.0,
                          "af_molecules": 0.0})
    cols = ["sample", "length", "dup", "extra", "dup_start", "insert_after", "af_requested", "af_molecules"]
    with open(os.path.join(out, "truth.tsv"), "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for t in truth:
            fh.write("\t".join("NA" if t[c] is None else (f"{t[c]:.5f}" if isinstance(t[c], float) else str(t[c]))
                               for c in cols) + "\n")
    return truth
