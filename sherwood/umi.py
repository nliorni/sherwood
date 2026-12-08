"""UMI error correction: the directional adjacency method of UMI-tools
(Smith, Heger & Sudbery 2017). Within one group of reads that share a primer
and a random end, a UMI b is merged into a neighbour a one mismatch away when
count(a) >= 2 * count(b) - 1, the signature of a PCR or sequencing error."""

_BASES = "ACGTN"


def _neighbours(umi):
    for i, base in enumerate(umi):
        for alt in _BASES:
            if alt != base:
                yield umi[:i] + alt + umi[i + 1:]


def directional(counts):
    """{umi: representative umi} for one group's {umi: read count}."""
    rep = {}
    for umi in sorted(counts, key=lambda u: (-counts[u], u)):
        if umi in rep:
            continue
        rep[umi] = umi
        queue = [umi]
        while queue:
            a = queue.pop()
            for b in _neighbours(a):
                if b in counts and b not in rep and counts[a] >= 2 * counts[b] - 1:
                    rep[b] = umi
                    queue.append(b)
    return rep
