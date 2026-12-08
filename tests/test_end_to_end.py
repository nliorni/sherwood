"""Simulated libraries with known ITDs: the matched allele fraction must recover
the truth, the naive one must show the length bias, and a negative stays clean."""

import csv

import pytest

from sherwood.call import run
from sherwood.cohort import run as cohort
from sherwood.simulate import simulate, write_synthetic

SAMPLES = ["A:36@1450=0.30", "B:105+3@1460=0.10", "NEG"]


@pytest.fixture(scope="module")
def sim(tmp_path_factory):
    d = tmp_path_factory.mktemp("sim")
    ref, panel, locus = write_synthetic(str(d))
    truth = simulate(str(d), SAMPLES, ref, panel, locus, build="synthetic", molecules=20000, seed=5)
    out = {}
    for name in ("A", "B", "NEG"):
        out[name] = run(name, str(d / f"{name}_S1_L001_R1_001.fastq.gz"),
                        str(d / f"{name}_S1_L001_R2_001.fastq.gz"), ref, panel, locus,
                        "archer_variantplex", str(d / "out"), build="synthetic")
    return d, truth, out


def _truth(truth, sample):
    return next(t for t in truth if t["sample"] == sample)


@pytest.mark.parametrize("sample,length", [("A", 36), ("B", 108)])
def test_matched_af_recovers_truth(sim, sample, length):
    _, truth, out = sim
    (call,) = [c for c in out[sample]["calls"] if c["length"] == length]
    t = _truth(truth, sample)["af_molecules"]
    lo, hi = call["af_matched_ci"]
    # the 95% interval should hold the truth; allow a little slack for one seed
    assert lo - 0.01 <= t <= hi + 0.01, (call["af_matched"], t)


def test_naive_af_is_biased_low_for_a_long_itd(sim):
    _, truth, out = sim
    (call,) = [c for c in out["B"]["calls"] if c["length"] == 108]
    assert call["af_naive"] < 0.6 * _truth(truth, "B")["af_molecules"]


def test_negative_has_no_call(sim):
    assert sim[2]["NEG"]["calls"] == []


def test_duplication_coordinates(sim):
    (call,) = sim[2]["A"]["calls"]
    assert (call["kind"], call["dup_start"], call["insert_after"]) == ("dup", 1415, 1450)


def test_cohort_tables(sim):
    d, _, _ = sim
    cohort([str(d / "out" / f"{s}.sherwood.json") for s in ("A", "B", "NEG")], str(d / "cohort"))
    with open(d / "cohort" / "itd_calls.tsv") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert {r["sample"] for r in rows} == {"A", "B", "NEG"}
    assert (d / "cohort" / "report.html").stat().st_size > 1000


def test_run_whole_cohort_and_resume(sim, capsys):
    from sherwood.runner import run as run_cohort
    d, _, _ = sim
    sheet = d / "samples.tsv"
    sheet.write_text("sample\tr1\tr2\tcomparator\n" + "".join(
        f"{s}\t{s}_S1_L001_R1_001.fastq.gz\t{s}_S1_L001_R2_001.fastq.gz\t\n" for s in ("A", "NEG")))
    ref, panel, locus = (str(d / f) for f in ("synthetic.fa", "synthetic_panel.bed", "synthetic_locus.json"))
    out = d / "run"
    run_cohort(str(sheet), str(out), ref, panel, locus=locus, build="synthetic", jobs=2)
    assert (out / "samples" / "A.sherwood.json").exists()
    assert (out / "logs" / "NEG.log").exists()
    assert (out / "cohort" / "itd_calls.tsv").exists()
    capsys.readouterr()
    run_cohort(str(sheet), str(out), ref, panel, locus=locus, build="synthetic", jobs=2)
    assert "0 to call (2 already done" in capsys.readouterr().err
