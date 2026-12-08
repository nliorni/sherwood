"""Check the tutorial cohort table against the simulated truth: every true ITD
is called with its length, each 95% interval of the matched allele fraction
contains the truth (with 1 percentage point of slack), and the negative sample
has no call."""

import csv
import sys

rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
failures = []
for r in rows:
    if r["sample"] == "NEG-1":
        if r["filter"] != "NO_CALL":
            failures.append(f"NEG-1 has a call: {r['id']}")
        continue
    if r["filter"] != "PASS":
        failures.append(f"{r['sample']} {r['length']} bp: {r['filter']}")
        continue
    truth = float(r["truth_af_pct"]) / 100
    lo, hi = float(r["af_matched_ci_low"]), float(r["af_matched_ci_high"])
    if not lo - 0.01 <= truth <= hi + 0.01:
        failures.append(f"{r['sample']} {r['length']} bp: truth {truth:.4f} outside [{lo:.4f}, {hi:.4f}]")
expected = {("POS-1", "36"), ("POS-2", "108"), ("POS-3", "15"), ("POS-3", "63"), ("POS-4", "120"), ("POS-5", "36")}
found = {(r["sample"], r["length"]) for r in rows if r["filter"] == "PASS"}
if found != expected:
    failures.append(f"calls {sorted(found)} != expected {sorted(expected)}")
print("\n".join(failures) or f"tutorial: {len(found)} calls, all within their intervals")
sys.exit(1 if failures else 0)
