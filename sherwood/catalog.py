"""Locus catalog and library presets.

A locus describes where tandem duplications are expected and which events are
biologically plausible there. A preset describes the read structure of a
library chemistry. Both ship as JSON in sherwood/data, and both can be given as
a path to a user's own JSON file instead of a built-in name.
"""

import json
import os

DATA = os.path.join(os.path.dirname(__file__), "data")


def _load(kind, name_or_path):
    if os.path.isfile(name_or_path):
        path = name_or_path
    else:
        path = os.path.join(DATA, kind, name_or_path.lower() + ".json")
        if not os.path.isfile(path):
            raise SystemExit(f"unknown {kind[:-1]} '{name_or_path}': built-in ones are "
                             f"{', '.join(list_builtin(kind))}, or give a JSON file")
    with open(path) as handle:
        return json.load(handle)


def list_builtin(kind):
    return sorted(f[:-5] for f in os.listdir(os.path.join(DATA, kind)) if f.endswith(".json"))


LOCUS_KEYS = ("chrom", "chrom_length", "window", "hotspot", "trace_window", "lod_site")


def load_locus(name_or_path, build=None, fai=None):
    """The locus definition for one genome build. With build=None the build is
    chosen by matching the reference's contig length to the catalog."""
    locus = _load("loci", name_or_path)
    builds = locus["builds"]
    if build is None:
        if fai is None:
            raise SystemExit("give --build, or a reference to detect it from")
        for b, spec in builds.items():
            chrom = spec["chrom"]
            bare = chrom[3:] if chrom.startswith("chr") else chrom
            for name in (chrom, bare, "chr" + bare):
                if name in fai and fai[name][0] == spec["chrom_length"]:
                    build = b
                    break
            if build:
                break
        if build is None:
            raise SystemExit(f"the reference matches none of the builds of locus {locus['name']} "
                             f"({', '.join(builds)}): give --build, or a locus JSON for your reference")
    if build not in builds:
        raise SystemExit(f"locus {locus['name']} has no coordinates for build {build} "
                         f"(available: {', '.join(builds)})")
    spec = dict(builds[build])
    for key in LOCUS_KEYS:
        if key not in spec:
            raise SystemExit(f"locus {locus['name']} build {build}: missing '{key}'")
    out = {k: v for k, v in locus.items() if k != "builds"}
    out.update(spec)
    out["build"] = build
    out.setdefault("event_types", ["dup"])
    out.setdefault("require_in_frame", False)
    out.setdefault("max_insertion", 500)
    out.setdefault("regions", [])
    out.setdefault("lod_lengths", [15, 60, 120])
    if fai is not None:
        chrom = spec["chrom"]
        bare = chrom[3:] if chrom.startswith("chr") else chrom
        name = next((n for n in (chrom, bare, "chr" + bare) if n in fai), None)
        if name is None:
            raise SystemExit(f"contig {chrom} not in the reference")
        if fai[name][0] != spec["chrom_length"]:
            raise SystemExit(f"{name} is {fai[name][0]} bp in the reference but {spec['chrom_length']} bp "
                             f"in {build}: wrong --build, or a reference of another assembly")
        out["contig"] = name
    return out


PRESET_DEFAULTS = {
    "umi_read": "R1",          # read carrying the UMI at its 5' end, or null
    "umi_length": 0,
    "linker": "",              # constant sequence right after the UMI
    "primer_read": "R2",       # read starting at the gene-specific primer
    "adapter_r1": "AGATCGGAAGAGC",
    "readthrough_r2": "AGATCGGAAGAGC",
    "primer_seed": 14,
    "max_primer_offset": 4,
}


def load_preset(name_or_path):
    preset = dict(PRESET_DEFAULTS)
    preset.update(_load("presets", name_or_path))
    if preset["primer_read"] != "R2" or preset["umi_read"] not in ("R1", None):
        raise SystemExit("this version supports presets with the primer at the start of R2 "
                         "and an optional UMI at the start of R1")
    return preset
