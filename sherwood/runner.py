"""sherwood run: a whole cohort from a samplesheet.

Runs `sherwood call` on every sample, several at a time, then `sherwood
cohort` on the results. A sample whose <sample>.sherwood.json already exists
is not called again (use --force to redo it), so an interrupted run picks up
where it stopped. A sample that fails is reported and left out of the cohort;
the others go on.

  out/samples/   per-sample results (as `sherwood call`)
  out/cohort/    cohort tables and report (as `sherwood cohort`)
  out/logs/      one log per sample
"""

import concurrent.futures as cf
import csv
import os
import sys
import time
import traceback


def read_samplesheet(path):
    """[(sample, r1, r2)] from a TSV/CSV with columns sample, r1, r2 [, comparator].
    Relative FASTQ paths are taken relative to the samplesheet's folder."""
    with open(path) as fh:
        dialect = "excel-tab" if "\t" in fh.readline() else "excel"
        fh.seek(0)
        reader = csv.DictReader(fh, dialect=dialect)
        missing = {"sample", "r1", "r2"} - set(reader.fieldnames or [])
        if missing:
            raise SystemExit(f"{path}: missing column(s) {', '.join(sorted(missing))}")
        rows = [r for r in reader if (r.get("sample") or "").strip()]
    base = os.path.dirname(os.path.abspath(path))
    samples, seen, problems = [], set(), []
    for r in rows:
        name = r["sample"].strip()
        if name in seen:
            problems.append(f"sample {name} appears twice")
        if os.sep in name or name.startswith("."):
            problems.append(f"sample name {name!r} cannot be used as a file name")
        seen.add(name)
        paths = []
        for key in ("r1", "r2"):
            p = os.path.join(base, (r[key] or "").strip())
            if not os.path.isfile(p):
                problems.append(f"{name}: {key} not found: {p}")
            paths.append(p)
        samples.append((name, *paths))
    if not samples:
        problems.append("no samples")
    if problems:
        raise SystemExit(f"{path}:\n  " + "\n  ".join(problems))
    return samples


def summary(res):
    c = res["counts"]
    lines = [f"{res['sample']}: {res['locus']['name']} ({res['locus']['build']}): {c['locus_pairs']} locus pairs "
             f"of {c['pairs']}, {c['molecules']} molecules, {len(res['calls'])} call(s)"]
    for call in res["calls"]:
        afm = "NA" if call["af_matched"] is None else f"{100 * call['af_matched']:.2f}%"
        lines.append(f"  {call['id']}  {call['region']}  molecules={call['molecules']}  "
                     f"AF naive={100 * call['af_naive']:.2f}%  matched={afm}")
    return "\n".join(lines)


def _call_one(sample, r1, r2, opts, out_dir, log_path):
    """Worker: one sample. Returns (sample, ok, message)."""
    from sherwood.call import run
    t0 = time.time()
    with open(log_path, "w") as log:
        try:
            res = run(sample, r1, r2, opts["reference"], opts["panel"], opts["locus"], opts["preset"],
                      out_dir, build=opts["build"], k=opts["k"], min_molecules=opts["min_molecules"])
        except SystemExit as e:          # input problems: a clear message, no traceback
            log.write(f"{e}\n")
            return sample, False, str(e)
        except Exception as e:           # noqa: BLE001 - reported, the other samples go on
            log.write(traceback.format_exc())
            return sample, False, f"{type(e).__name__}: {e} (see {log_path})"
        text = summary(res)
        log.write(text + f"\n{time.time() - t0:.0f} s\n")
        return sample, True, text


def run(samplesheet, out, reference, panel, locus="flt3", preset="archer_variantplex", build=None,
        k=16, min_molecules=2, jobs=1, force=False, comparator_name="comparator"):
    samples = read_samplesheet(samplesheet)
    sample_dir, cohort_dir, log_dir = (os.path.join(out, d) for d in ("samples", "cohort", "logs"))
    for d in (sample_dir, log_dir):
        os.makedirs(d, exist_ok=True)
    opts = {"reference": reference, "panel": panel, "locus": locus, "preset": preset, "build": build,
            "k": k, "min_molecules": min_molecules}

    def result(name):
        return os.path.join(sample_dir, f"{name}.sherwood.json")

    todo = [s for s in samples if force or not os.path.exists(result(s[0]))]
    done = len(samples) - len(todo)
    say = lambda msg: print(msg, file=sys.stderr, flush=True)  # noqa: E731
    say(f"sherwood run: {len(samples)} sample(s), {len(todo)} to call"
        + (f" ({done} already done; --force to redo)" if done else "") + f", {jobs} at a time")

    failed = []
    if todo:
        with cf.ProcessPoolExecutor(max_workers=max(1, min(jobs, len(todo)))) as pool:
            futures = [pool.submit(_call_one, name, r1, r2, opts, sample_dir,
                                   os.path.join(log_dir, f"{name}.log")) for name, r1, r2 in todo]
            for n, fut in enumerate(cf.as_completed(futures), 1):
                sample, ok, msg = fut.result()
                say(f"[{n}/{len(todo)}] " + (msg if ok else f"{sample} FAILED: {msg}"))
                if not ok:
                    failed.append(sample)

    results = [result(name) for name, _, _ in samples if name not in failed and os.path.exists(result(name))]
    if results:
        from sherwood.cohort import run as cohort
        cohort(results, cohort_dir, samplesheet=samplesheet, comparator_name=comparator_name)
    if failed:
        raise SystemExit(f"{len(failed)} sample(s) failed: {', '.join(failed)}; logs in {log_dir}. "
                         f"Fix them and run again: finished samples are not redone.")
