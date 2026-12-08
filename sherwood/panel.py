"""Gene-specific primers from a panel design file (GTF/GFF primer_bind features,
or BED6), restricted to the locus window."""

import gzip
import re

from sherwood.seqio import rc


class Primer:
    __slots__ = ("name", "start", "end", "strand", "seq", "five", "label", "index")

    def __init__(self, name, start, end, strand, seq, index):
        self.name, self.start, self.end, self.strand = name, start, end, strand
        self.seq = seq
        self.five = start if strand == "+" else end   # where the primer-side read starts
        self.label = f"{strand}{start}"
        self.index = index

    def as_dict(self):
        return {"name": self.name, "start": self.start, "end": self.end, "strand": self.strand,
                "five_prime": self.five, "label": self.label}


def _bare(chrom):
    return chrom[3:] if chrom.startswith("chr") else chrom


def read_panel(path, chrom, wstart, wend):
    """(name, start, end, strand), 1-based inclusive, for primers in the window."""
    out = []
    plain = path[:-3] if path.endswith(".gz") else path
    gtf = plain.endswith((".gtf", ".gff", ".gff3"))
    with (gzip.open(path, "rt") if path.endswith(".gz") else open(path)) as handle:
        for line in handle:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if gtf:
                if len(f) < 9 or f[2] not in ("primer_bind", "primer"):
                    continue
                c, s, e, strand = f[0], int(f[3]), int(f[4]), f[6]
                m = re.search(r'(?:name|ID|Name)[ =]"?([^";]+)"?', f[8])
                name = m.group(1) if m else f"{c}:{s}-{e}{strand}"
            else:
                if len(f) < 6:
                    raise SystemExit(f"{path}: BED panels need 6 columns (strand in column 6)")
                c, s, e, name, strand = f[0], int(f[1]) + 1, int(f[2]), f[3], f[5]
            if _bare(c) != _bare(chrom) or strand not in "+-":
                continue
            if s >= wstart and e <= wend:
                out.append((name, s, e, strand))
    return out


def load_primers(path, locus, window_seq, seed_len):
    wstart, wend = locus["window"]
    primers = []
    for i, (name, s, e, strand) in enumerate(sorted(read_panel(path, locus["chrom"], wstart, wend),
                                                    key=lambda x: (x[1], x[3]))):
        seq = window_seq[s - wstart:e - wstart + 1]
        primers.append(Primer(name, s, e, strand, seq if strand == "+" else rc(seq), i))
    if not primers:
        raise SystemExit(f"no primers of {path} fall in the {locus['name']} window "
                         f"{locus['chrom']}:{wstart}-{wend} ({locus['build']})")
    seeds = {}
    for p in primers:
        if len(p.seq) < seed_len:
            raise SystemExit(f"primer {p.name} is shorter than the primer seed ({seed_len})")
        seed = p.seq[:seed_len]
        if seed in seeds:
            raise SystemExit(f"primers {seeds[seed].name} and {p.name} share their first {seed_len} "
                             f"bases: raise primer_seed in the preset")
        seeds[seed] = p
    return primers
