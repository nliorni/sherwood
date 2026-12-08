import random

from sherwood.kmers import LocusIndex


def window(n=1500, seed=3):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


W0 = 1001
SEQ = window()
IDX = LocusIndex(SEQ, W0, k=16)


def ref(a, b):
    return SEQ[a - W0:b - W0 + 1]


def test_wild_type_read_has_no_event():
    pl = IDX.place(ref(1200, 1350))
    assert pl.events == ()
    assert (pl.lo, pl.hi) == (1200, 1350)


def test_tandem_duplication_length_and_junction():
    q, e = 1265, 1300                      # 36 bp duplicated, inserted after 1300
    read = ref(1200, e) + ref(q, e) + ref(e + 1, 1400)
    (ev,) = IDX.place(read).events
    assert ev.d == 36 and ev.back
    # the junction is reported at its rightmost equivalent position: e moves right
    # by the bases the reference repeats after it (2 in this random window)
    h = ev.e - e
    assert h >= 0 and ev.q == q and ev.seq == ref(q + h, e + h)
    allele = ref(1200, ev.e) + ev.seq + ref(ev.e + 1, 1400)
    assert allele == read


def test_non_templated_bases_count_in_the_length():
    q, e = 1265, 1300
    read = ref(1200, e) + "GTC" + ref(q, e) + ref(e + 1, 1400)
    (ev,) = IDX.place(read).events
    assert ev.d == 39 and ev.back


def test_errors_next_to_the_junction_keep_the_length():
    q, e = 1265, 1300
    read = list(ref(1200, e) + ref(q, e) + ref(e + 1, 1400))
    for i in (100, 103, 108):              # errors in the last bases before the junction
        read[i] = "A" if read[i] != "A" else "C"
    (ev,) = IDX.place("".join(read)).events
    assert ev.d == 36 and ev.e <= e and ev.q + ev.d - 1 >= e


def test_novel_insertion_is_not_a_duplication():
    read = ref(1200, 1300) + "ACGTTGCA" + ref(1301, 1400)
    (ev,) = IDX.place(read).events
    assert ev.d == 8 and not ev.back
    assert ref(1200, ev.e) + ev.seq + ref(ev.e + 1, 1400) == read


def test_span_adds_the_insertion():
    q, e = 1265, 1300
    wt = ref(1200, 1400)
    itd = ref(1200, e) + ref(q, e) + ref(e + 1, 1400)
    assert IDX.span(wt, 1220, 1380) == 161
    assert IDX.span(itd, 1220, 1380) == 161 + 36
