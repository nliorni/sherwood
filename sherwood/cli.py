"""Command-line interface: sherwood {run,call,cohort,simulate,loci}."""

import argparse
import sys

from sherwood import __version__


def _call(a):
    from sherwood.call import run
    from sherwood.runner import summary
    res = run(a.sample, a.r1, a.r2, a.reference, a.panel, a.locus, a.preset, a.out,
              build=a.build, k=a.k, min_molecules=a.min_molecules, max_pairs=a.max_pairs)
    print(summary(res), file=sys.stderr)


def _run(a):
    from sherwood.runner import run
    run(a.samplesheet, a.out, a.reference, a.panel, locus=a.locus, preset=a.preset, build=a.build,
        k=a.k, min_molecules=a.min_molecules, jobs=a.jobs, force=a.force,
        comparator_name=a.comparator_name)


def _cohort(a):
    from sherwood.cohort import run
    run(a.inputs, a.out, samplesheet=a.samplesheet, comparator_name=a.comparator_name)


def _simulate(a):
    from sherwood.simulate import simulate, write_synthetic
    reference, panel, locus, build = a.reference, a.panel, a.locus, a.build
    if a.synthetic:
        reference, panel, locus = write_synthetic(a.out)
        build = "synthetic"
    elif not (reference and panel):
        raise SystemExit("give --reference and --panel, or --synthetic")
    truth = simulate(a.out, a.sample, reference, panel, locus, preset=a.preset, build=build,
                     molecules=a.molecules, fragment_median=a.fragment_median,
                     fragment_sigma=a.fragment_sigma, read_length=a.read_length,
                     error_rate=a.error_rate, seed=a.seed, reads_per_molecule=a.reads_per_molecule)
    print(f"wrote {len(a.sample)} sample(s) and truth.tsv to {a.out}", file=sys.stderr)
    if a.synthetic:
        print(f"reference: {reference}\npanel: {panel}\nlocus: {locus}", file=sys.stderr)
    return truth


def _loci(a):
    import json
    import os

    from sherwood.catalog import DATA, list_builtin, load_preset
    for name in list_builtin("loci"):
        with open(os.path.join(DATA, "loci", name + ".json")) as fh:
            spec = json.load(fh)
        print(f"locus  {name:<20} {', '.join(spec['builds']):<16} {spec['description'][:80]}")
    for name in list_builtin("presets"):
        print(f"preset {name:<20} {load_preset(name)['description'][:90]}")


def build_parser():
    ap = argparse.ArgumentParser(
        prog="sherwood",
        description="Alignment-free sizing and fair quantification of tandem duplications "
                    "in primer-anchored amplicon sequencing.")
    ap.add_argument("--version", action="version", version=f"sherwood {__version__}")
    sub = ap.add_subparsers(dest="command", required=True)

    r = sub.add_parser("run", help="a whole cohort from a samplesheet: call every sample, then cohort")
    r.add_argument("--samplesheet", required=True,
                   help="TSV/CSV with columns sample, r1, r2 [, comparator]; FASTQ paths relative to it")
    r.add_argument("--reference", required=True, help="genome FASTA with a .fai index")
    r.add_argument("--panel", required=True, help="primer design: GTF/GFF primer_bind features, or BED6")
    r.add_argument("--out", required=True, help="output folder (samples/, cohort/, logs/)")
    r.add_argument("--locus", default="flt3", help="built-in locus (see `sherwood loci`) or a locus JSON")
    r.add_argument("--preset", default="archer_variantplex", help="read-structure preset or a preset JSON")
    r.add_argument("--build", help="genome build of the locus catalog; detected from the reference if omitted")
    r.add_argument("-j", "--jobs", type=int, default=1,
                   help="samples called at a time (default 1; each needs ~1 GB per million locus pairs)")
    r.add_argument("--force", action="store_true", help="call samples again even if their results exist")
    r.add_argument("--min-molecules", type=int, default=2, help="molecules needed for a call (default 2)")
    r.add_argument("-k", type=int, default=16, help="k-mer length for read placement (default 16)")
    r.add_argument("--comparator-name", default="comparator",
                   help="label for the samplesheet's comparator column (default comparator)")
    r.set_defaults(func=_run)

    c = sub.add_parser("call", help="call and quantify tandem duplications in one sample")
    c.add_argument("--sample", required=True, help="sample name, used for output files")
    c.add_argument("--r1", required=True, help="R1 FASTQ (.gz): UMI + linker + insert")
    c.add_argument("--r2", required=True, help="R2 FASTQ (.gz): gene-specific primer + insert")
    c.add_argument("--reference", required=True, help="genome FASTA with a .fai index")
    c.add_argument("--panel", required=True, help="primer design: GTF/GFF primer_bind features, or BED6")
    c.add_argument("--locus", default="flt3", help="built-in locus (see `sherwood loci`) or a locus JSON")
    c.add_argument("--preset", default="archer_variantplex", help="read-structure preset or a preset JSON")
    c.add_argument("--build", help="genome build of the locus catalog; detected from the reference if omitted")
    c.add_argument("--out", required=True, help="output folder")
    c.add_argument("--min-molecules", type=int, default=2, help="molecules needed for a call (default 2)")
    c.add_argument("-k", type=int, default=16, help="k-mer length for read placement (default 16)")
    c.add_argument("--max-pairs", type=int, default=0, help="stop after N read pairs (0 = all; for trials)")
    c.set_defaults(func=_call)

    h = sub.add_parser("cohort", help="combine sample results into tables and an HTML report")
    h.add_argument("inputs", nargs="+", help="<sample>.sherwood.json files from `sherwood call`")
    h.add_argument("--out", required=True, help="output folder")
    h.add_argument("--samplesheet", help="optional TSV/CSV with columns sample and comparator: another method's "
                                         "allele fractions as LEN:AF_PCT[;LEN:AF_PCT], shown beside the calls")
    h.add_argument("--comparator-name", default="comparator", help="label for the comparator values")
    h.set_defaults(func=_cohort)

    s = sub.add_parser("simulate", help="simulate read pairs with ITDs of known length and AF")
    s.add_argument("--out", required=True, help="output folder for FASTQs and truth.tsv")
    s.add_argument("--sample", action="append", required=True,
                   help="NAME or NAME:LEN@POS=AF[,...]; LEN may be D+N for N non-templated bases; repeatable")
    s.add_argument("--synthetic", action="store_true", help="simulate on a random synthetic locus")
    s.add_argument("--reference", help="genome FASTA (.fai indexed), unless --synthetic")
    s.add_argument("--panel", help="primer design file, unless --synthetic")
    s.add_argument("--locus", default="flt3", help="locus to simulate (default flt3)")
    s.add_argument("--build", help="genome build; detected from the reference if omitted")
    s.add_argument("--preset", default="archer_variantplex", help="read-structure preset")
    s.add_argument("--molecules", type=int, default=40000, help="library molecules per sample (default 40000)")
    s.add_argument("--fragment-median", type=float, default=130,
                   help="median fragment length from the primer, bp (log-normal; default 130)")
    s.add_argument("--fragment-sigma", type=float, default=0.5, help="log-normal sigma (default 0.5)")
    s.add_argument("--read-length", type=int, default=151, help="default 151")
    s.add_argument("--error-rate", type=float, default=0.003, help="substitution rate per base (default 0.003)")
    s.add_argument("--reads-per-molecule", type=float, default=2.0,
                   help="mean reads per library molecule (Poisson); sets library saturation")
    s.add_argument("--seed", type=int, default=7, help="random seed (default 7)")
    s.set_defaults(func=_simulate)

    lo = sub.add_parser("loci", help="list built-in loci and presets")
    lo.set_defaults(func=_loci)
    return ap


def main(argv=None):
    args = build_parser().parse_args(argv)
    args.func(args)
