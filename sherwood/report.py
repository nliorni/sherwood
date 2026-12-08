"""Self-contained HTML report: calls, sensitivity, and per-sample figures (static
PNGs drawn with matplotlib when it is installed; tables are always present)."""

import base64
import html
import io

from sherwood import __version__

MATCHED = "#257de0"   # categorical slot 1
COMPARATOR = "#f47230"  # categorical slot 2
NAIVE = "#8c8c8c"     # neutral: the reference estimate, not a series of its own
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"


def _plt():
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return None
    plt.rcParams.update({
        "font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
        "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
        "figure.dpi": 110, "savefig.bbox": "tight"})
    return plt


def _png(fig, plt):
    buf = io.BytesIO()
    fig.savefig(buf, format="png")
    plt.close(fig)
    return f'<img alt="" src="data:image/png;base64,{base64.b64encode(buf.getvalue()).decode()}">'


def _pct(v):
    try:
        return f"{100 * float(v):.2f}%"
    except (TypeError, ValueError):
        return "NA"


def af_figure(results, comparator_name, comparators, plt):
    calls = [(r["sample"], c) for r in results for c in r["calls"]]
    if not calls or plt is None:
        return ""
    fig, ax = plt.subplots(figsize=(7, 0.42 * len(calls) + 1.1))
    labels = []
    for i, (sample, c) in enumerate(calls):
        y = len(calls) - 1 - i
        labels.append(f"{sample}  {c['length']} bp")
        ax.scatter([100 * c["af_naive"]], [y], s=36, color=NAIVE, zorder=3,
                   label="naive" if i == 0 else None)
        if c["af_matched"] is not None:
            lo, hi = c["af_matched_ci"]
            ax.plot([100 * lo, 100 * hi], [y, y], color=MATCHED, lw=2, solid_capstyle="round", zorder=2)
            ax.scatter([100 * c["af_matched"]], [y], s=44, color=MATCHED, edgecolor="white",
                       linewidth=1.5, zorder=4, label="matched (95% CI)" if i == 0 else None)
        comp = comparators.get(sample, {}).get(c["length"])
        if comp is not None:
            ax.scatter([comp], [y - 0.22], s=40, marker="D", color=COMPARATOR, edgecolor="white", linewidth=1.5,
                       zorder=5, label=comparator_name if not any(
                           h.get_label() == comparator_name for h in ax.collections) else None)
    ax.set_yticks(range(len(calls)))
    ax.set_yticklabels(labels[::-1])
    ax.set_xlabel("ITD allele fraction (%)")
    ax.set_xlim(left=0)
    ax.grid(axis="y", visible=False)
    ax.legend(loc="lower right", frameon=False, fontsize=8)
    return _png(fig, plt)


def trace_figure(res, plt):
    tr = res["trace"]
    lengths = {int(k): v for k, v in tr["lengths"].items()}
    if not lengths or plt is None:
        return ""
    wt = tr["wild_type_length"]
    fig, ax = plt.subplots(figsize=(6.4, 2.2))
    xs = sorted(lengths)
    ax.bar([x - wt for x in xs], [lengths[x] for x in xs], width=1.6, color=MATCHED)
    ax.set_yscale("log")
    ax.set_ylim(bottom=0.8)
    ax.yaxis.set_major_formatter(plt.matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.set_xlabel(f"length between trace flanks minus wild type ({wt} bp)")
    ax.set_ylabel("molecules")
    ax.grid(axis="x", visible=False)
    for c in res["calls"]:
        n = lengths.get(wt + c["length"])
        if n:
            ax.annotate(f"+{c['length']}", (c["length"], n), textcoords="offset points", xytext=(0, 4),
                        ha="center", fontsize=8, color=INK)
    return _png(fig, plt)


def saturation_figure(res, plt):
    curve = res["saturation"]["curve"]
    if plt is None:
        return ""
    fig, ax = plt.subplots(figsize=(3.2, 2.2))
    ax.plot([100 * p["fraction"] for p in curve], [p["hotspot_molecules"] for p in curve],
            color=MATCHED, lw=2, marker="o", ms=3)
    ax.set_xlabel("reads used (%)")
    ax.set_ylabel("molecules at hotspot")
    ax.set_ylim(bottom=0)
    return _png(fig, plt)


def table(rows, cols, labels=None):
    head = "".join(f"<th>{html.escape(labels.get(c, c) if labels else c)}</th>" for c in cols)
    body = "".join("<tr>" + "".join(f"<td>{html.escape(str(r.get(c, '')))}</td>" for c in cols) + "</tr>"
                   for r in rows)
    return f'<div class="scroll"><table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>'


CSS = """
body{font:14px/1.5 -apple-system,Segoe UI,Helvetica,Arial,sans-serif;color:#191919;margin:0;background:#fff}
main{max-width:1100px;margin:0 auto;padding:24px}
h1{font-size:22px;margin:0 0 4px} h2{font-size:17px;margin:32px 0 8px;border-bottom:1px solid #e6e6e6;padding-bottom:4px}
h3{font-size:15px;margin:20px 0 6px} .muted{color:#666} img{max-width:100%}
table{border-collapse:collapse;font-size:12px;font-variant-numeric:tabular-nums}
th,td{padding:4px 8px;border-bottom:1px solid #eee;text-align:left;white-space:nowrap}
th{background:#f6f6f6;position:sticky;top:0} .scroll{overflow-x:auto;max-height:520px}
.row{display:flex;gap:24px;flex-wrap:wrap;align-items:flex-start} .note{font-size:12px;color:#666;max-width:760px}
code{background:#f3f3f3;padding:0 3px;border-radius:3px}
"""


def write_report(path, results, rows, sens, shared, comparator_name):
    plt = _plt()
    comparators = {}
    for r in rows:
        key = f"{comparator_name}_af_pct"
        if r.get(key) not in (None, "NA", "") and r.get("length") not in (None, "NA"):
            comparators.setdefault(r["sample"], {})[int(r["length"])] = float(r[key])
    call_cols = ["sample", "id", "region", "length", "extra_bases", "molecules", "af_naive", "af_matched",
                 "af_matched_ci_low", "af_matched_ci_high", "allelic_ratio", f"{comparator_name}_af_pct",
                 "stutter_lengths", "shared_with", "filter"]
    parts = [f"<h1>Sherwood report</h1><p class='muted'>sherwood {__version__} · "
             f"{len(results)} sample(s) · locus {html.escape(results[0]['locus']['name'])} "
             f"({html.escape(results[0]['locus']['build'])})</p>" if results else "<h1>Sherwood report</h1>"]
    parts.append("<h2>Calls</h2>")
    parts.append(af_figure(results, comparator_name, comparators, plt))
    parts.append("<p class='note'><b>naive</b>: ITD molecules over all molecules covering the insertion point, "
                 "the usual definition; biased low for ITDs that are long relative to the fragments. "
                 "<b>matched</b>: primer-anchored sequences held to the same reach on both alleles, "
                 "with a 95% Wilson interval. See the documentation, Methods.</p>")
    parts.append(table(rows, call_cols))
    parts.append("<h2>Sensitivity</h2>")
    parts.append("<p class='note'>Molecules are unique primer + random end + UMI combinations. "
                 "<code>new_molecule_rate</code>: fraction of hotspot reads whose molecule was seen only once, "
                 "the Good-Turing estimate of the chance that one more read finds a new molecule. "
                 "<code>gain_last_10pct_reads</code>: new hotspot molecules found by the last 10% of reads. "
                 "<code>projected_gain_2x_reads</code>: gain from doubling the reads if every molecule were "
                 "equally likely to be sequenced; PCR skew makes the real gain larger, so read it as a lower "
                 "bound. When all three are near 0 the library is saturated and only more input DNA lowers "
                 "the detection limit. <code>lod_*</code>: allele fraction detectable with 95% probability for "
                 "an ITD of that length at the reference site.</p>")
    sens_cols = list(sens[0]) if sens else []
    parts.append(table([{k: (f"{v:.4g}" if isinstance(v, float) else v) for k, v in s.items()} for s in sens],
                       sens_cols))
    if shared:
        parts.append("<h2>Junctions shared between samples</h2><p class='note'>Identical ITDs in different "
                     "samples come from the same patient, or from reads moving between samples (index hopping "
                     "within a flowcell, or contamination).</p>")
        parts.append(table(shared, list(shared[0])))
    parts.append("<h2>Samples</h2>")
    for res in results:
        c = res["counts"]
        parts.append(f"<h3>{html.escape(res['sample'])}</h3><p class='muted'>"
                     f"{c['locus_pairs']:,} locus pairs of {c['pairs']:,} · {c['molecules']:,} molecules · "
                     f"{c['reads_per_molecule']:.1f} reads per molecule · flowcell "
                     f"{html.escape(str(res['run_info'].get('flowcell')))}</p>")
        parts.append("<div class='row'><div>" + trace_figure(res, plt) +
                     "<div class='note'>In-silico fragment analysis: molecules by sequenced length across "
                     "the trace window; ITD alleles appear at +length.</div></div><div>" +
                     saturation_figure(res, plt) + "</div></div>")
        fl = [{"primer": k, **{kk: (f"{vv:.2f}" if isinstance(vv, float) else vv) for kk, vv in v.items()}}
              for k, v in res["fragment_length"].items()]
        if fl:
            parts.append("<p class='note'>Fragment length per primer (unique molecules): quantiles and the "
                         "fraction at or above 120/150/200/250 bp.</p>")
            parts.append(table(fl, list(fl[0])))
    doc = (f"<!doctype html><html><head><meta charset='utf-8'><meta name='viewport' "
           f"content='width=device-width,initial-scale=1'><title>Sherwood report</title><style>{CSS}</style>"
           f"</head><body><main>{''.join(parts)}</main></body></html>")
    with open(path, "w") as fh:
        fh.write(doc)
