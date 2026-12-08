"""sherwood cohort: combine per-sample results into cohort tables and a report.

Writes itd_calls.tsv (every PASS call, one row per sample and ITD, with the
comparator value when a samplesheet gives one), sensitivity.tsv (molecules,
library saturation and detection limits per sample), shared_junctions.tsv
(ITDs with an identical junction in more than one sample), itd_calls.xlsx
(when openpyxl is installed) and report.html.
"""

import collections
import csv
import json
import os

from sherwood.call import CALL_COLUMNS, call_row


def parse_comparator(text):
    """'36:37.1;48:20.3' -> {36: 37.1, 48: 20.3} (allele fractions in %)."""
    out = {}
    for item in filter(None, (text or "").replace(",", ";").split(";")):
        length, _, af = item.partition(":")
        if length.strip():
            out[int(length)] = float(af) if af.strip() else None
    return out


def read_samplesheet(path):
    if not path:
        return {}
    with open(path) as fh:
        dialect = "excel-tab" if "\t" in fh.readline() else "excel"
        fh.seek(0)
        rows = list(csv.DictReader(fh, dialect=dialect))
    return {r["sample"]: parse_comparator(r.get("comparator", "")) for r in rows if r.get("sample")}


def sensitivity_row(res):
    c, sat = res["counts"], res["saturation"]
    row = {"sample": res["sample"], "pairs": c["pairs"], "locus_pairs": c["locus_pairs"],
           "molecules": c["molecules"], "reads_per_molecule": c["reads_per_molecule"],
           "hotspot_molecules": sat["curve"][-1]["hotspot_molecules"],
           "hotspot_reads_per_molecule": sat.get("hotspot_reads_per_molecule"),
           "new_molecule_rate": sat.get("new_molecule_rate"),
           "gain_last_10pct_reads": sat["gain_last_10pct_reads"],
           "projected_gain_2x_reads": sat["projected_gain_2x_reads"]}
    for lod in res["detection_limit"]:
        row[f"informative_molecules_{lod['length']}bp"] = lod["informative_molecules"]
        row[f"lod_{lod['length']}bp"] = lod["lod"]
    return row


def _fmt(v):
    if isinstance(v, float):
        return f"{v:.5g}"
    return "NA" if v is None else str(v)


def write_rows(path, rows):
    if not rows:
        with open(path, "w") as fh:
            fh.write("")
        return
    cols = list(rows[0])
    for r in rows[1:]:
        cols += [c for c in r if c not in cols]
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(_fmt(r.get(c)) for c in cols) + "\n")


def run(inputs, out, samplesheet=None, comparator_name="comparator"):
    results = []
    for path in inputs:
        with open(path) as fh:
            results.append(json.load(fh))
    results.sort(key=lambda r: r["sample"])
    comparators = read_samplesheet(samplesheet)
    os.makedirs(out, exist_ok=True)

    # Identical junctions across samples: same locus, insertion point, length and
    # inserted sequence. Two samples rarely share an ITD by chance; when they do,
    # they come from the same patient, or reads moved between them (index
    # hopping on the same flowcell, or contamination).
    junctions = collections.defaultdict(list)
    for res in results:
        for c in res["calls"]:
            key = (res["locus"]["name"], c["insert_after"], c["length"], c["sequence"])
            junctions[key].append((res["sample"], c, res["run_info"]))
    shared = []
    for (locus, pos, length, _), members in junctions.items():
        if len(members) < 2:
            continue
        for sample, c, info in members:
            others = [m for m in members if m[0] != sample]
            c["shared_with"] = ",".join(
                f"{s}{' (same flowcell)' if info.get('flowcell') and i.get('flowcell') == info.get('flowcell') else ''}"
                for s, _, i in others)
        for sample, c, info in members:
            shared.append({"locus": locus, "insert_after": pos, "length": length, "sample": sample,
                           "molecules": c["molecules"], "af_matched": c["af_matched"],
                           "af_naive": c["af_naive"], "flowcell": info.get("flowcell"),
                           "index": info.get("index")})

    rows = []
    for res in results:
        comp = comparators.get(res["sample"], {})
        loc = {"name": res["locus"]["name"], "build": res["locus"]["build"]}
        calls = res["calls"]
        for c in calls:
            row = dict(zip(CALL_COLUMNS, call_row(res["sample"], loc, c)))
            row[f"{comparator_name}_af_pct"] = _fmt(comp.get(c["length"])) if comp else "NA"
            row["shared_with"] = c.get("shared_with", "")
            rows.append(row)
        for length, af in comp.items():
            if not any(c["length"] == length for c in calls):
                rows.append({"sample": res["sample"], "locus": loc["name"], "build": loc["build"],
                             "id": f"{loc['name']}:?:{length}", "length": length, "filter": "NOT_FOUND",
                             f"{comparator_name}_af_pct": _fmt(af)})
        if not calls and not comp:
            rows.append({"sample": res["sample"], "locus": loc["name"], "build": loc["build"],
                         "id": "none", "filter": "NO_CALL"})
    write_rows(os.path.join(out, "itd_calls.tsv"), rows)
    sens = [sensitivity_row(r) for r in results]
    write_rows(os.path.join(out, "sensitivity.tsv"), sens)
    write_rows(os.path.join(out, "shared_junctions.tsv"), shared)
    _write_xlsx(os.path.join(out, "itd_calls.xlsx"), rows, sens, results)

    from sherwood.report import write_report
    write_report(os.path.join(out, "report.html"), results, rows, sens, shared, comparator_name)
    print(f"cohort of {len(results)} sample(s): {sum(len(r['calls']) for r in results)} call(s); "
          f"report at {os.path.join(out, 'report.html')}")


def _write_xlsx(path, rows, sens, results):
    try:
        from openpyxl import Workbook
        from openpyxl.styles import Font
    except ImportError:
        return
    wb = Workbook()
    for title, data in (("calls", rows), ("sensitivity", sens),
                        ("all_events", [dict(zip(CALL_COLUMNS, call_row(r["sample"],
                                        {"name": r["locus"]["name"], "build": r["locus"]["build"]}, e)))
                                        for r in results for e in r["events"]])):
        ws = wb.active if title == "calls" else wb.create_sheet(title)
        ws.title = title
        if not data:
            continue
        cols = list(data[0])
        for r in data[1:]:
            cols += [c for c in r if c not in cols]
        ws.append(cols)
        for cell in ws[1]:
            cell.font = Font(bold=True)
        for r in data:
            vals = []
            for c in cols:
                v = r.get(c)
                if isinstance(v, str):
                    try:
                        v = float(v) if any(ch in v for ch in ".e") else int(v)
                    except ValueError:
                        pass
                vals.append("" if v in (None, "NA") else v)
            ws.append(vals)
        ws.freeze_panes = "A2"
    wb.save(path)
