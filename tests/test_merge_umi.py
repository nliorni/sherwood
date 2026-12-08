import random

from sherwood import merge
from sherwood.umi import directional


def test_merge_simple_overlap():
    rng = random.Random(1)
    frag = "".join(rng.choice("ACGT") for _ in range(220))
    cands = merge.candidates(frag[:151], frag[220 - 130:])
    assert [m for _, m in cands] == [frag]


def test_overlap_inside_a_duplication_is_ambiguous():
    # x + dup + dup + y (320 bp). R2 ends in the second copy and R1 starts in the
    # first, so the overlap also fits one copy (80 bp) shorter: one candidate is
    # the true fragment, the other adds a third copy. call.py resolves this with
    # the junctions the reads show, or leaves the pair unmerged.
    rng = random.Random(2)
    x, dup, y = ("".join(rng.choice("ACGT") for _ in range(n)) for n in (60, 80, 100))
    frag = x + dup + dup + y
    s2, s1 = frag[:200], frag[70:]
    assert {len(m) for _, m in merge.candidates(s2, s1)} == {320, 400}


def test_directional_umi_clustering():
    counts = {"AAAAAAAA": 50, "AAAAAAAT": 3, "CCCCCCCC": 20, "CCCCCCCA": 20}
    rep = directional(counts)
    assert rep["AAAAAAAT"] == "AAAAAAAA"   # error of a much larger family
    assert rep["CCCCCCCA"] == "CCCCCCCA"   # equal counts: a distinct molecule
