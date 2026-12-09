"""sherwood call: tandem duplications at one locus in one sample.

Pass 1 reads every pair once. A pair belongs to the locus when R2 starts with
one of the panel's primers in the locus window. Its UMI and linker are taken
from R1, read-through is trimmed from both reads, and the reads (and, where the
two reads overlap, the merged fragment) are placed on the window with unique
k-mers (kmers.py), which also reports every insertion each read carries.

Pass 2 groups pairs into molecules (primer + random end + error-corrected UMI),
collects insertion events, folds PCR stutter into its parent event, and for
each event estimates the allele fraction twice over unique molecules:

  naive    ITD molecules over ITD + wild-type molecules covering the insertion
           point, from any read: the usual definition. Biased low when reads
           are short against the ITD: a read that ends inside the duplicated
           segment, or starts in the second copy, looks wild type.

  matched  only primer-anchored sequences (R2, or the merged fragment when it
           is trustworthy for this event), from primers outside the duplicated
           segment, and a wild-type sequence is counted only when an ITD
           sequence from the same primer, as long, would have shown the
           junction. Both alleles then face the same length requirement, so
           the estimate is not biased by fragment or read length.

See docs/methods.md for the derivation.
"""

import collections
import hashlib
import json
import math
import os

from sherwood import __version__
from sherwood import merge, umi as umi_mod
from sherwood.catalog import load_locus, load_preset
from sherwood.kmers import LocusIndex
from sherwood.panel import load_primers
from sherwood.seqio import fetch, rc, read_fai, read_pairs, run_info

ANCHOR = 10          # bases each side of the insertion point for the naive denominator
JUNCTION_TOL = 3     # slack when matching a read's junction interval to an event's
STUTTER_DLEN = 2     # |length difference| for an event to fold into a larger one
STUTTER_DPOS = 10
STUTTER_RATIO = 5    # the parent must have >= 5x the stutter's pairs
FRACTIONS = [i / 10 for i in range(1, 11)]


class Pair:
    __slots__ = ("primer", "umi", "end", "u", "r2", "r1", "frag", "ov", "fraglen", "span", "mol")


def _hamming_le1(a, b):
    if len(a) != len(b):
        return False
    return sum(x != y for x, y in zip(a, b)) <= 1


def _n_back(pl):
    return sum(1 for ev in pl.events if ev.back) if pl else 0


def wilson(k, n, z=1.96):
    if n == 0:
        return (None, None)
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (max(0.0, c - h), min(1.0, c + h))


def poisson_lambda_for(k, power=0.95):
    """Smallest Poisson mean giving P(X >= k) >= power."""
    lo, hi = 0.0, 100.0
    for _ in range(60):
        lam = (lo + hi) / 2
        term = math.exp(-lam)
        cdf = term
        for i in range(1, k):
            term *= lam / i
            cdf += term
        if 1 - cdf >= power:
            hi = lam
        else:
            lo = lam
    return hi


def quantiles(values, qs=(0.1, 0.25, 0.5, 0.75, 0.9)):
    if not values:
        return [None] * len(qs)
    v = sorted(values)
    return [v[min(len(v) - 1, int(q * len(v)))] for q in qs]


class Caller:
    def __init__(self, reference, panel, locus, preset, build=None, k=16, min_molecules=2):
        self.fai = read_fai(reference)
        self.locus = load_locus(locus, build, self.fai)
        self.preset = load_preset(preset)
        ws, we = self.locus["window"]
        self.window = fetch(reference, self.fai, self.locus["contig"], ws, we)
        self.k = k
        self.index = LocusIndex(self.window, ws, k=k)
        self.primers = load_primers(panel, self.locus, self.window, self.preset["primer_seed"])
        self.seed = {p.seq[:self.preset["primer_seed"]]: p for p in self.primers}
        self.min_molecules = min_molecules

    # ------------------------------------------------------------------ pass 1
    def read(self, r1, r2, max_pairs=0):
        pr = self.preset
        seed_len, max_off = pr["primer_seed"], pr["max_primer_offset"]
        umi_len, linker = pr["umi_length"] or 0, pr["linker"] or ""
        skip = umi_len + len(linker)
        ad1, rt2 = pr["adapter_r1"], pr["readthrough_r2"]
        k, place = self.k, self.index.place
        t0, t1 = self.locus["trace_window"]
        stats = collections.Counter()
        offsets = collections.Counter()
        pairs, info = [], None
        for h1, s1, s2 in read_pairs(r1, r2):
            stats["pairs"] += 1
            if info is None:
                info = run_info(h1)
            if max_pairs and stats["pairs"] > max_pairs:
                stats["pairs"] -= 1
                break
            primer = None
            for o in range(max_off + 1):
                primer = self.seed.get(s2[o:o + seed_len])
                if primer:
                    break
            if primer is None:
                continue
            stats["locus_pairs"] += 1
            offsets[o] += 1
            if umi_len and linker and not _hamming_le1(s1[umi_len:skip], linker):
                stats["linker_missing"] += 1
                continue
            p = Pair()
            p.primer = primer.index
            p.umi = s1[:umi_len] if umi_len else ""
            a = s1[skip:]
            x = a.find(ad1)
            if x >= 0:
                a = a[:x]
            b = s2[o:]
            x = b.find(rt2)
            complete = x >= 0
            if complete:
                b = b[:x]
            a_p = rc(a)                       # random-end read, in primer orientation
            fwd = (lambda s: s) if primer.strand == "+" else rc
            p.r2 = place(fwd(b)) if len(b) >= k else None
            p.r1 = place(fwd(a_p)) if len(a) >= k else None
            p.frag, p.ov = None, None
            if complete:
                p.frag, p.ov = p.r2, True     # R2 holds the whole fragment
                fragseq = b
            else:
                fragseq = None
                cands = merge.candidates(b, a_p)
                if len(cands) > 1:
                    # Several overlaps fit: a tandem duplication lets the overlap sit in
                    # either copy. Keep the merges that do not lose a junction either read
                    # shows, then the one with fewest junctions; if lengths still differ,
                    # the pair stays unmerged.
                    need = max(_n_back(p.r2), _n_back(p.r1))
                    scored = []
                    for ov, m in cands:
                        pl = place(fwd(m))
                        scored.append((_n_back(pl), ov, m, pl))
                    ok = [s for s in scored if s[0] >= need] or scored
                    best = min(s[0] for s in ok)
                    top = [s for s in ok if s[0] == best]
                    if len({len(s[2]) for s in top}) == 1:
                        cands = [(top[0][1], top[0][2])]
                        stats["merge_resolved"] += 1
                    else:
                        cands = []
                        stats["merge_ambiguous"] += 1
                if cands:
                    ov, fragseq = cands[0]
                    p.frag = place(fwd(fragseq))
                    p.ov = place(fwd(b[len(b) - ov:]))
                    stats["merged"] += 1
            if complete:
                stats["readthrough"] += 1
            # Random end: where R1 lands; the identity of the molecule's far end.
            if p.r1 is not None:
                p.end = p.r1.last if primer.strand == "+" else p.r1.first
            else:
                p.end = "s:" + a[:20]
            # Fragment length in allele coordinates.
            if fragseq is not None:
                p.fraglen = len(fragseq)
            elif p.r1 is not None:
                extra = sum({(ev.d, ev.e): ev.d for pl in (p.r1, p.r2) if pl for ev in pl.events}.values())
                span = (p.r1.hi - primer.five + 1) if primer.strand == "+" else (primer.five - p.r1.lo + 1)
                p.fraglen = span + extra if span > 0 else None
            else:
                p.fraglen = None
            # Allele length across the trace window (in-silico fragment analysis).
            p.span = None
            src = p.frag if p.frag is not None else p.r2
            if src is not None and src.lo <= t0 and src.hi >= t1:
                seq = fwd(fragseq) if fragseq is not None else fwd(b)
                p.span = self.index.span(seq, t0, t1)
            # Read subsampling for the saturation curve: a uniform value per read name.
            # (A real hash: CRC32 is affine, so names that differ in a few characters,
            # such as consecutive reads, get correlated values.)
            p.u = int.from_bytes(hashlib.blake2b(h1.split()[0].encode(), digest_size=8).digest(), "big") / 2.0 ** 64
            pairs.append(p)
        self.stats, self.offsets, self.info, self.pairs = stats, offsets, info or {}, pairs
        return pairs

    # ------------------------------------------------------------------ molecules
    def molecules(self):
        groups = collections.defaultdict(collections.Counter)
        for p in self.pairs:
            groups[(p.primer, p.end)][p.umi] += 1
        ids = {}
        for key, counts in groups.items():
            rep = umi_mod.directional(counts) if self.preset["umi_length"] else {u: u for u in counts}
            for u, r in rep.items():
                ids.setdefault((key, r), len(ids))
            groups[key] = rep
        for p in self.pairs:
            p.mol = ids[((p.primer, p.end), groups[(p.primer, p.end)][p.umi])]
        self.n_molecules = len(ids)
        return self.n_molecules

    # ------------------------------------------------------------------ events
    def events(self):
        # A read places a junction at e (end of the last k-mer before it) and q (start of
        # the first after it). Errors next to the junction move both outwards, but the
        # true insertion point always lies in [e, q + d - 1], so reads of one event are
        # grouped by overlapping intervals, not by e alone.
        by_d = collections.defaultdict(collections.Counter)
        detail = collections.defaultdict(lambda: {"back": 0, "n": 0,
                                                  "seq": collections.Counter(), "pairs": set()})
        for i, p in enumerate(self.pairs):
            seen = set()
            for pl in (p.r2, p.r1, p.frag):
                if pl is None:
                    continue
                for ev in pl.events:
                    key = (ev.d, ev.e, ev.q)
                    if key in seen:
                        continue
                    seen.add(key)
                    by_d[ev.d][(ev.e, ev.q)] += 1
                    dd = detail[key]
                    dd["back"] += ev.back
                    dd["n"] += 1
                    if len(ev.seq) == ev.d:
                        dd["seq"][ev.seq] += 1
                    dd["pairs"].add(i)
        events = []
        t = JUNCTION_TOL
        for d, eq_counts in by_d.items():
            clusters = []
            for (e, q), _ in eq_counts.most_common():
                lo, hi = e, q + d - 1
                for c in clusters:
                    if lo <= c["hi"] + t and hi >= c["lo"] - t:
                        c["keys"].append((e, q))
                        break
                else:
                    clusters.append({"e": e, "q": q, "lo": lo, "hi": hi, "keys": [(e, q)]})
            for c in clusters:
                seq, back, n, prs = collections.Counter(), 0, 0, set()
                for e, q in c["keys"]:
                    dd = detail[(d, e, q)]
                    seq.update(dd["seq"])
                    back += dd["back"]
                    n += dd["n"]
                    prs |= dd["pairs"]
                events.append({
                    "d": d, "e": c["e"], "q": c["q"], "back": back / n,
                    "seq": seq.most_common(1)[0][0] if seq else None,
                    "pairs": prs, "members": [(d, c["lo"], c["hi"])], "stutter": [],
                })
        events.sort(key=lambda ev: -len(ev["pairs"]))
        families = []
        for ev in events:
            parent = None
            for f in families:
                # PCR stutter (length +-1-2 bp) and junctions displaced by sequencing
                # errors (same length, a few bp away) of a much larger event belong to it.
                if (abs(ev["d"] - f["d"]) <= STUTTER_DLEN
                        and abs(ev["e"] - f["e"]) <= STUTTER_DPOS
                        and len(f["pairs"]) >= STUTTER_RATIO * len(ev["pairs"])):
                    parent = f
                    break
            if parent:
                parent["members"].extend(ev["members"])
                parent["stutter"].append(ev)
            else:
                families.append(ev)
        self.families = families
        return families

    # ------------------------------------------------------------------ quantification
    @staticmethod
    def _has(pl, members):
        if pl is None:
            return False
        t = JUNCTION_TOL
        for ev in pl.events:
            for d, lo, hi in members:
                if ev.d == d and ev.e <= hi + t and ev.q + d - 1 >= lo - t:
                    return True
        return False

    def _trusted(self, p, strand, q0, e0, d0, members):
        """Whether the merged fragment can stand for the molecule for this event.

        Read-through fragments are complete. Otherwise an overlap can be placed in
        either copy of a duplication, and the merge is only trusted when the
        geometry settles it: the overlap reaches outside the duplicated segment,
        or one read already shows the junction. A wild-type pair is held to the
        same geometry, read through its own coordinates: for a + primer the
        random-end read must cover the insertion point (it sits where an ITD
        read would show the junction); for a - primer every position right of
        the junction is shifted by d on the ITD allele, so it must cover e - d.
        Pairs that fail fall back to R2 on both alleles alike."""
        k = self.k
        if p.ov is True:
            return True
        if p.ov is None:
            return False
        if self._has(p.ov, members) or self._has(p.r2, members) or self._has(p.r1, members):
            return True
        if p.ov.lo <= q0 - k or p.ov.hi >= e0 + k:
            return True
        r1 = p.r1
        if r1 is None:
            return False
        c = e0 if strand == "+" else e0 - d0
        return r1.lo <= c - k + 1 and r1.hi >= c + k

    def quantify(self, fam):
        d0, e0, q0, members = fam["d"], fam["e"], fam["q"], fam["members"]
        k = self.k
        naive = collections.defaultdict(lambda: [0, 0])
        matched = collections.defaultdict(lambda: [0, 0])
        used = collections.Counter()
        for p in self.pairs:
            pls = (p.r2, p.r1, p.frag)
            itd = any(self._has(pl, members) for pl in pls)
            if itd:
                naive[p.mol][0] += 1
            elif any(pl is not None and pl.lo <= e0 - ANCHOR and pl.hi >= e0 + ANCHOR for pl in pls):
                naive[p.mol][1] += 1
            pr = self.primers[p.primer]
            if pr.strand == "+":
                if pr.end >= q0:
                    continue
            elif pr.start <= e0:
                continue
            pas = p.frag if (p.frag is not None and self._trusted(p, pr.strand, q0, e0, d0, members)) else p.r2
            if pas is None:
                continue
            if self._has(pas, members):
                matched[p.mol][0] += 1
                used[pr.label] += 1
            elif (pr.strand == "+" and pas.hi >= e0 + k) or (pr.strand == "-" and pas.lo <= e0 - d0 - k + 1):
                matched[p.mol][1] += 1
                used[pr.label] += 1

        def vote(table):
            itd = sum(1 for a, b in table.values() if a > b)
            wt = sum(1 for a, b in table.values() if b > a)
            return itd, wt

        n_itd, n_wt = vote(naive)
        m_itd, m_wt = vote(matched)
        af_n = n_itd / (n_itd + n_wt) if n_itd + n_wt else None
        af_m = m_itd / (m_itd + m_wt) if m_itd + m_wt else None
        lo, hi = wilson(m_itd, m_itd + m_wt)
        stutter_mols = set()
        for st in fam["stutter"]:
            stutter_mols |= {self.pairs[i].mol for i in st["pairs"]}
        region = next((r["name"] for r in self.locus["regions"] if r["start"] <= e0 <= r["end"]), "")
        # A duplication is reported right-aligned: inserted after e0, the rightmost
        # equivalent position. When the copies overlap by more than d (homology at
        # the junction), the duplicated segment is the d bases ending at e0; when
        # they overlap by less, the rest are non-templated bases between the copies.
        is_dup = fam["back"] >= 0.5
        dup_len = min(e0 - q0 + 1, d0) if is_dup else 0
        return {
            "length": d0, "kind": "dup" if is_dup else "ins",
            "dup_start": e0 - dup_len + 1 if is_dup else None, "insert_after": e0,
            "extra_bases": d0 - dup_len if is_dup else None,
            "region": region, "in_frame": d0 % 3 == 0, "sequence": fam["seq"],
            "reads": len(fam["pairs"]), "molecules": len({self.pairs[i].mol for i in fam["pairs"]}),
            "stutter_lengths": sorted({st["d"] for st in fam["stutter"] if st["d"] != d0}),
            "stutter_molecules": len(stutter_mols),
            "naive_itd_molecules": n_itd, "naive_wt_molecules": n_wt, "af_naive": af_n,
            "matched_itd_molecules": m_itd, "matched_wt_molecules": m_wt, "af_matched": af_m,
            "af_matched_ci": [lo, hi],
            "allelic_ratio": (af_m / (1 - af_m)) if af_m is not None and af_m < 1 else None,
            "primers_used": dict(used),
        }

    def filters(self, call):
        loc, reasons = self.locus, []
        if call["kind"] not in loc["event_types"]:
            reasons.append("not_" + "_or_".join(loc["event_types"]))
        if loc["require_in_frame"] and not call["in_frame"]:
            reasons.append("frameshift")
        h0, h1 = loc["hotspot"]
        if not h0 <= call["insert_after"] <= h1:
            reasons.append("outside_hotspot")
        if call["length"] > loc["max_insertion"]:
            reasons.append("too_long")
        # the junction itself must be seen in enough molecules, not only reads that
        # match it within the tolerance (those can belong to a larger nearby event)
        if min(call["naive_itd_molecules"], call["molecules"]) < self.min_molecules:
            reasons.append("low_support")
        return reasons or ["PASS"]

    # ------------------------------------------------------------------ sensitivity
    def saturation(self):
        site = self.locus["lod_site"]
        first_u = {}
        hot = set()
        for p in self.pairs:
            if p.u < first_u.get(p.mol, 2.0):
                first_u[p.mol] = p.u
            if any(pl is not None and pl.lo <= site - ANCHOR and pl.hi >= site + ANCHOR
                   for pl in (p.r2, p.r1, p.frag)):
                hot.add(p.mol)
        curve = []
        for f in FRACTIONS:
            curve.append({"fraction": f,
                          "molecules": sum(1 for u in first_u.values() if u < f),
                          "hotspot_molecules": sum(1 for m in hot if first_u[m] < f)})
        full, half = curve[-1]["hotspot_molecules"], curve[4]["hotspot_molecules"]
        # Equal-rate Poisson sampling of a fixed library: M(f) = M_max (1 - exp(-c f)),
        # so M(2)/M(1) - 1 = (M(1)/M(0.5) - 1)^2. With PCR skew, rarely amplified
        # molecules keep turning up and this underestimates the gain: read it as a
        # lower bound, beside the two model-free measures below.
        gain2x = (full / half - 1) ** 2 if half else None
        last10 = (full - curve[8]["hotspot_molecules"]) / curve[8]["hotspot_molecules"] if curve[8]["hotspot_molecules"] else None
        # Good-Turing: the chance that the next hotspot read comes from a molecule not
        # seen yet is estimated by the fraction of hotspot reads whose molecule was
        # seen exactly once (Good 1953). No model of the library needed.
        reads_per = collections.Counter(p.mol for p in self.pairs if p.mol in hot)
        n_reads = sum(reads_per.values())
        singles = sum(1 for v in reads_per.values() if v == 1)
        return {"curve": curve, "gain_last_10pct_reads": last10, "projected_gain_2x_reads": gain2x,
                "new_molecule_rate": singles / n_reads if n_reads else None,
                "hotspot_reads_per_molecule": n_reads / len(reads_per) if reads_per else None}

    def detection_limit(self):
        c, k = self.locus["lod_site"], self.k
        lam = poisson_lambda_for(self.min_molecules)
        out = []
        for L in self.locus["lod_lengths"]:
            q = c - L + 1
            mols = set()
            for p in self.pairs:
                pr = self.primers[p.primer]
                if (pr.strand == "+" and pr.end >= q) or (pr.strand == "-" and pr.start <= c):
                    continue
                pas = p.frag if (p.frag is not None and self._trusted(p, pr.strand, q, c, L, [])) else p.r2
                if pas is None:
                    continue
                if (pr.strand == "+" and pas.hi >= c + k) or (pr.strand == "-" and pas.lo <= c - L - k + 1):
                    mols.add(p.mol)
            n = len(mols)
            out.append({"length": L, "informative_molecules": n,
                        "lod": (lam / n) if n else None, "min_molecules": self.min_molecules})
        return out

    def fragment_lengths(self):
        by_primer = collections.defaultdict(dict)
        for p in self.pairs:
            if p.fraglen and p.mol not in by_primer[p.primer]:
                by_primer[p.primer][p.mol] = p.fraglen
        out = {}
        for pr in self.primers:
            v = list(by_primer[pr.index].values())
            if not v:
                continue
            q = quantiles(v)
            out[pr.label] = {"n": len(v), "q10": q[0], "q25": q[1], "q50": q[2], "q75": q[3], "q90": q[4],
                             **{f"ge{t}": sum(x >= t for x in v) / len(v) for t in (120, 150, 200, 250)}}
        return out

    def trace(self):
        per_mol = collections.defaultdict(collections.Counter)
        for p in self.pairs:
            if p.span:
                per_mol[p.mol][p.span] += 1
        hist = collections.Counter(c.most_common(1)[0][0] for c in per_mol.values())
        t0, t1 = self.locus["trace_window"]
        return {"window": [t0, t1], "wild_type_length": t1 - t0 + 1,
                "lengths": {str(k): v for k, v in sorted(hist.items())}}

    def per_primer(self):
        reads, mols = collections.Counter(), collections.defaultdict(set)
        for p in self.pairs:
            reads[p.primer] += 1
            mols[p.primer].add(p.mol)
        return {pr.label: {"name": pr.name, "reads": reads[pr.index], "molecules": len(mols[pr.index])}
                for pr in self.primers}


def run(sample, r1, r2, reference, panel, locus, preset, out, build=None, k=16,
        min_molecules=2, max_pairs=0):
    caller = Caller(reference, panel, locus, preset, build=build, k=k, min_molecules=min_molecules)
    caller.read(r1, r2, max_pairs=max_pairs)
    st = caller.stats
    if st["locus_pairs"] == 0:
        raise SystemExit(f"{sample}: no read pair starts with a {caller.locus['name']} primer "
                         f"({len(caller.primers)} primers in the {caller.locus['build']} window "
                         f"{caller.locus['contig']}:{caller.locus['window'][0]}-{caller.locus['window'][1]}). "
                         f"Check --panel, --build and the preset's read structure (primer at the start of R2).")
    caller.molecules()
    calls, events = [], []
    for fam in caller.events():
        c = caller.quantify(fam)
        c["filter"] = caller.filters(c)
        c["id"] = f"{caller.locus['name']}:{c['insert_after']}:{c['length']}{c['kind']}"
        events.append(c)
        if c["filter"] == ["PASS"]:
            calls.append(c)
    calls.sort(key=lambda c: -(c["af_matched"] if c["af_matched"] is not None else c["af_naive"] or 0))
    result = {
        "sherwood_version": __version__, "sample": sample,
        "inputs": {"r1": os.path.abspath(r1), "r2": os.path.abspath(r2),
                   "reference": os.path.abspath(reference), "panel": os.path.abspath(panel),
                   "preset": caller.preset.get("name", preset), "k": k, "min_molecules": min_molecules,
                   "max_pairs": max_pairs},
        "locus": {key: caller.locus[key] for key in ("name", "build", "contig", "window", "hotspot",
                                                       "trace_window", "lod_site") if key in caller.locus},
        "run_info": caller.info,
        "counts": {"pairs": st["pairs"], "locus_pairs": st["locus_pairs"],
                   "linker_missing": st["linker_missing"], "analysed_pairs": len(caller.pairs),
                   "readthrough_pairs": st["readthrough"], "merged_pairs": st["merged"],
                   "merge_ambiguous": st["merge_ambiguous"], "merge_resolved": st["merge_resolved"],
                   "molecules": caller.n_molecules,
                   "reads_per_molecule": len(caller.pairs) / caller.n_molecules if caller.n_molecules else None,
                   "primer_offsets": dict(caller.offsets),
                   "unique_kmers": len(caller.index.index), "window_kmers": caller.index.n_kmers},
        "primers": [p.as_dict() for p in caller.primers],
        "per_primer": caller.per_primer(),
        "fragment_length": caller.fragment_lengths(),
        "saturation": caller.saturation(),
        "detection_limit": caller.detection_limit(),
        "trace": caller.trace(),
        "calls": calls,
        "events": events,
    }
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, f"{sample}.sherwood.json"), "w") as fh:
        json.dump(result, fh, indent=1)
    write_tsv(os.path.join(out, f"{sample}.calls.tsv"), sample, caller.locus, calls)
    write_tsv(os.path.join(out, f"{sample}.events.tsv"), sample, caller.locus, events)
    write_vcf(os.path.join(out, f"{sample}.vcf"), sample, caller, events)
    return result


CALL_COLUMNS = ["sample", "locus", "build", "id", "kind", "length", "dup_start", "insert_after",
                "extra_bases", "region", "in_frame", "reads", "molecules", "stutter_lengths",
                "stutter_molecules", "naive_itd_molecules", "naive_wt_molecules", "af_naive",
                "matched_itd_molecules", "matched_wt_molecules", "af_matched", "af_matched_ci_low",
                "af_matched_ci_high", "allelic_ratio", "filter"]


def call_row(sample, locus, c):
    row = dict(c, sample=sample, locus=locus["name"], build=locus["build"],
               af_matched_ci_low=c["af_matched_ci"][0], af_matched_ci_high=c["af_matched_ci"][1])
    out = []
    for col in CALL_COLUMNS:
        v = row.get(col)
        if isinstance(v, float):
            v = f"{v:.5g}"
        elif isinstance(v, (list, tuple)):
            v = ",".join(map(str, v))
        elif v is None:
            v = "NA"
        out.append(str(v))
    return out


def write_tsv(path, sample, locus, calls):
    with open(path, "w") as fh:
        fh.write("\t".join(CALL_COLUMNS) + "\n")
        for c in calls:
            fh.write("\t".join(call_row(sample, locus, c)) + "\n")


def write_vcf(path, sample, caller, events):
    loc = caller.locus
    ws = loc["window"][0]
    with open(path, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write(f"##source=sherwood {__version__}\n")
        fh.write(f"##reference={loc['build']}\n")
        fh.write(f"##contig=<ID={loc['contig']},length={loc['chrom_length']}>\n")
        for flt, desc in [("frameshift", "Insertion length not a multiple of 3"),
                          ("outside_hotspot", "Insertion point outside the locus hotspot"),
                          ("too_long", "Longer than the locus maximum"),
                          ("low_support", "Fewer molecules than --min-molecules"),
                          ("not_dup", "Not a tandem duplication"), ("not_dup_or_ins", "Neither duplication nor insertion")]:
            fh.write(f'##FILTER=<ID={flt},Description="{desc}">\n')
        for key, num, typ, desc in [
                ("SVTYPE", 1, "String", "DUP (tandem duplication) or INS"),
                ("SVLEN", 1, "Integer", "Inserted length: duplicated segment plus non-templated bases"),
                ("DUPSTART", 1, "Integer", "First reference base of the duplicated segment"),
                ("MOL", 1, "Integer", "Unique molecules carrying the event"),
                ("AFN", 1, "Float", "Naive allele fraction over molecules"),
                ("AFM", 1, "Float", "Reach-matched allele fraction over molecules"),
                ("AFMCI", 2, "Float", "95% Wilson interval of AFM")]:
            fh.write(f'##INFO=<ID={key},Number={num},Type={typ},Description="{desc}">\n')
        fh.write("##ALT=<ID=INS,Description=\"Insertion of unresolved sequence\">\n")
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for c in sorted(events, key=lambda c: c["insert_after"]):
            pos = c["insert_after"]
            ref = caller.window[pos - ws]
            alt = ref + c["sequence"] if c["sequence"] else "<INS>"
            info = [f"SVTYPE={c['kind'].upper()}", f"SVLEN={c['length']}", f"MOL={c['molecules']}"]
            if c["dup_start"]:
                info.append(f"DUPSTART={c['dup_start']}")
            if c["af_naive"] is not None:
                info.append(f"AFN={c['af_naive']:.5g}")
            if c["af_matched"] is not None:
                lo, hi = c["af_matched_ci"]
                info.append(f"AFM={c['af_matched']:.5g}")
                info.append(f"AFMCI={lo:.5g},{hi:.5g}")
            fh.write(f"{loc['contig']}\t{pos}\t{c['id']}\t{ref}\t{alt}\t.\t{';'.join(c['filter'])}\t{';'.join(info)}\n")
