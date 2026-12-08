"""Overlap merging of read pairs into whole primer-anchored fragments.

Both reads are given in primer orientation: s2 starts at the primer, s1 is the
reverse complement of the random-end read and ends at the fragment's random
end. Candidate overlaps are found from two seeds and verified with a small
mismatch allowance. A tandem duplication can make more than one overlap fit
equally well (the overlap can be placed in either copy); the caller resolves
that with the junctions the individual reads show (see call.py).
"""

SEED = 12


def candidates(s2, s1, min_overlap=20, mismatch_rate=0.04):
    """[(overlap, merged)] for every overlap of the end of s2 with the start of s1."""
    if len(s2) < min_overlap or len(s1) < min_overlap:
        return []
    overlaps = set()
    for offset in (0, SEED):
        seed = s1[offset:offset + SEED]
        if len(seed) < SEED:
            continue
        pos = s2.find(seed)
        while pos >= 0:
            ov = len(s2) - pos + offset
            if min_overlap <= ov <= min(len(s1), len(s2)):
                overlaps.add(ov)
            pos = s2.find(seed, pos + 1)
    out = []
    for ov in sorted(overlaps, reverse=True):
        a, b = s2[len(s2) - ov:], s1[:ov]
        allowed = int(ov * mismatch_rate)
        mismatches = 0
        for x, y in zip(a, b):
            if x != y:
                mismatches += 1
                if mismatches > allowed:
                    break
        if mismatches <= allowed:
            out.append((ov, s2 + s1[ov:]))
    return out
