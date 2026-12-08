"""Alignment-free placement of reads on the locus window.

Every k-mer of a read is looked up among the k-mers that occur exactly once in
the window. Consecutive placed k-mers of a wild-type read advance on the
reference by their distance in the read. When the next placed k-mer lies d
bases short of where it should, the read carries d bases that the reference
does not have at that point: an insertion of d bases. If the read jumps back
into sequence it has just covered, the insertion is a tandem duplication, and
d is its full length (duplicated segment plus any non-templated bases between
the copies), the number fragment analysis reports.
"""


class Event:
    """An insertion seen in one read."""
    __slots__ = ("d", "q", "e", "back", "seq")

    def __init__(self, d, q, e, back, seq):
        self.d = d          # inserted length
        self.q = q          # reference start of the first placed k-mer after the junction
        self.e = e          # reference end of the last placed k-mer before it. Bases the
                            # insertion shares with the reference after it extend e to
                            # the right, so e is the 3'-most (rightmost) insertion point
        self.back = back    # True when the read jumped back: a duplication
        self.seq = seq      # the inserted bases as read (may be shorter near a read end)


class Placement:
    """lo/hi: reference span of the placed k-mers. first/last: reference
    coordinates of the read's first and last base, extrapolated from the nearest
    placed k-mer, so a sequencing error near a read end does not move them."""
    __slots__ = ("lo", "hi", "events", "first", "last")

    def __init__(self, lo, hi, events, first=None, last=None):
        self.lo, self.hi, self.events = lo, hi, events
        self.first, self.last = first, last


class LocusIndex:
    def __init__(self, window_seq, window_start, k=16, min_insertion=3):
        self.k = k
        self.start = window_start
        self.seq = window_seq
        self.min_insertion = min_insertion
        counts = {}
        for i in range(len(window_seq) - k + 1):
            kmer = window_seq[i:i + k]
            counts[kmer] = counts.get(kmer, 0) + 1
        self.index = {}
        for i in range(len(window_seq) - k + 1):
            kmer = window_seq[i:i + k]
            if counts[kmer] == 1 and "N" not in kmer:
                self.index[kmer] = window_start + i
        self.n_kmers = len(window_seq) - k + 1

    def place(self, seq):
        """Placement of a genome-forward read, or None if no k-mer is placed."""
        k, index = self.k, self.index
        lo = hi = None
        events = []
        prev_i = prev_p = None
        first = None
        for i in range(len(seq) - k + 1):
            p = index.get(seq[i:i + k])
            if p is None:
                continue
            if prev_i is not None:
                d = prev_p + (i - prev_i) - p
                if d >= self.min_insertion:
                    e = prev_p + k - 1
                    start = prev_i + k
                    # Reads of a duplication jump back over the duplicated segment;
                    # a novel insertion can only overlap by chance homology at its
                    # edges, a base or two.
                    overlap = e - p + 1
                    events.append(Event(d, p, e, overlap >= min(d, 6), seq[start:start + d]))
            if first is None:
                first = p - i
            prev_i, prev_p = i, p
            if lo is None or p < lo:
                lo = p
            if hi is None or p + k - 1 > hi:
                hi = p + k - 1
        if lo is None:
            return None
        return Placement(lo, hi, tuple(events), first, prev_p + len(seq) - 1 - prev_i)

    def span(self, seq, t0, t1):
        """Length of the read between reference bases t0 and t1 (inclusive), as
        sequenced: t1 - t0 + 1 on a wild-type allele, plus d on an allele with
        a d-bp insertion between them. None if the read does not cover both."""
        k, index = self.k, self.index
        pos0 = pos1 = None
        for i in range(len(seq) - k + 1):
            p = index.get(seq[i:i + k])
            if p is None:
                continue
            if pos0 is None and p <= t0 <= p + k - 1:
                pos0 = i + (t0 - p)
            if p <= t1 <= p + k - 1:
                pos1 = i + (t1 - p)
        if pos0 is None or pos1 is None or pos1 <= pos0:
            return None
        return pos1 - pos0 + 1
