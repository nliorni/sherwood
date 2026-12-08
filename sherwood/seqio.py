"""Sequence input: reverse complement, indexed FASTA access, paired FASTQ reading."""

import gzip
import shutil
import subprocess

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(seq):
    return seq.translate(_COMP)[::-1]


def read_fai(fasta):
    """{contig: (length, offset, line_bases, line_width)} from <fasta>.fai."""
    index = {}
    try:
        with open(fasta + ".fai") as handle:
            for line in handle:
                f = line.rstrip("\n").split("\t")
                index[f[0]] = (int(f[1]), int(f[2]), int(f[3]), int(f[4]))
    except FileNotFoundError:
        raise SystemExit(f"{fasta}.fai not found: index the reference with `samtools faidx {fasta}`")
    return index


def resolve_contig(fai, chrom):
    """The reference's name for chrom, accepting both 'chr13' and '13' styles."""
    bare = chrom[3:] if chrom.startswith("chr") else chrom
    for name in (chrom, bare, "chr" + bare):
        if name in fai:
            return name
    raise SystemExit(f"contig {chrom} not found in the reference index")


def fetch(fasta, fai, contig, start, end):
    """Sequence of contig:start-end, 1-based inclusive, upper case."""
    _, offset, lb, lw = fai[contig]

    def pos(p0):
        return offset + (p0 // lb) * lw + p0 % lb

    with open(fasta, "rb") as handle:
        handle.seek(pos(start - 1))
        raw = handle.read(pos(end - 1) - pos(start - 1) + 1)
    seq = raw.decode().replace("\n", "").replace("\r", "").upper()
    if len(seq) != end - start + 1:
        raise SystemExit(f"could not read {contig}:{start}-{end} from {fasta}")
    return seq


def open_text(path):
    """Text handle on a plain or gzipped file; pigz decompresses in a separate
    process when available, which roughly halves wall time on large FASTQs."""
    if path.endswith(".gz"):
        if shutil.which("pigz"):
            proc = subprocess.Popen(["pigz", "-dc", path], stdout=subprocess.PIPE,
                                    text=True, bufsize=1 << 20)
            return proc.stdout
        return gzip.open(path, "rt")
    return open(path)


def _read_name(header):
    name = header[1:].split()[0]
    if name.endswith("/1") or name.endswith("/2"):
        name = name[:-2]
    return name


def read_pairs(r1_path, r2_path):
    """Yield (header_r1, seq_r1, seq_r2) for each read pair, checking that the
    two files stay in step."""
    f1, f2 = open_text(r1_path), open_text(r2_path)
    n = 0
    try:
        while True:
            h1 = f1.readline()
            if not h1:
                if f2.readline():
                    raise SystemExit(f"{r2_path} has more reads than {r1_path}")
                break
            s1 = f1.readline().rstrip()
            f1.readline()
            f1.readline()
            h2 = f2.readline()
            s2 = f2.readline().rstrip()
            f2.readline()
            f2.readline()
            if not h2:
                raise SystemExit(f"{r1_path} has more reads than {r2_path}")
            n += 1
            # Name check on a sample of pairs: cheap, and catches unsorted or mismatched files.
            if n <= 1000 or n % 100000 == 0:
                if _read_name(h1) != _read_name(h2):
                    raise SystemExit(f"read pair {n}: names differ between R1 and R2 "
                                     f"({_read_name(h1)} vs {_read_name(h2)})")
            yield h1, s1, s2
    finally:
        f1.close()
        f2.close()


def run_info(header):
    """Instrument, run, flowcell, lane and index read from an Illumina header."""
    fields = header[1:].split()
    name = fields[0].split(":")
    info = {"instrument": None, "run": None, "flowcell": None, "lane": None, "index": None}
    if len(name) >= 4:
        info.update(instrument=name[0], run=name[1], flowcell=name[2], lane=name[3])
    if len(fields) > 1 and fields[1].count(":") >= 3:
        info["index"] = fields[1].split(":")[3]
    return info
