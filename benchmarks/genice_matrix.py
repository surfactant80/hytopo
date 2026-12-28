"""Generate deterministic GenIce2 fixtures and check HyTopo's production frame path.

Run from the source root: python -m benchmarks.genice_matrix OUTPUT_DIRECTORY
Use a new directory. GenIce2 is optional, not a HyTopo runtime dependency.
"""

import argparse
import json
import os
import subprocess
from importlib.metadata import version
from pathlib import Path

from hytopo.cli import build_parser, make_config
from hytopo.config import COMPLETE_TYPES
from hytopo.runner import analyze_frame_payload, make_frame_payload
from hytopo.trajectory import create_context, read_frame

D, T, P, H = "5^12", "5^12_6^2", "5^12_6^3", "5^12_6^4"
SII = {D: 16, H: 8}
HS1 = {D: 6, T: 4, P: 4}
SH = {D: 24, "4^3_5^6_6^3": 16, "5^12_6^8": 8}
TS1 = {D: 20, T: 32, P: 8}
BR = ["--framework-br", "name Br", "--br-o-cutoff", "3.6"]
TBA = "HS1 -c 0=N -a 2=Br -H 0=Bu:0 -H 9=Bu:0 -H 2=Bu:0 -H 7=Bu:0 --depol=optimal"
# name, GenIce arguments, HyTopo selections, sites, closed, unmatched, partial
CASES = [
    (
        "sI_mix",
        "sI -r 2 2 2 -g 12=me -g 14=co2",
        ["-guest", "resname Me CO2"],
        64,
        {D: 16, T: 48},
        {},
        0,
    ),
    ("sII_empty", "sII", [], 0, SII, SII, 0),
    ("sII_thf", "sII -g 16=thf", ["-guest", "resname THF"], 8, SII, {D: 16}, 0),
    ("sII_cp", "sII -g 16=hycp", ["-guest", "resname CP"], 8, SII, {D: 16}, 0),
    (
        "sII_three_species",
        "sII -g 16=thf -G 0=ch4 -G 1=co2",
        ["-guest", "resname CH4 CO2 THF"],
        10,
        SII,
        {D: 14},
        0,
    ),
    (
        "sII_mix",
        "sII -g 12=ch4 -g 16=thf",
        ["-guest", "resname CH4 THF"],
        24,
        SII,
        {},
        0,
    ),
    ("sH", "sH -r 2 1 2", [], 0, SH, SH, 0),
    ("TS1", "TS1 -r 1 1 2", [], 0, TS1, TS1, 0),
    ("HS1", "HS1", [], 0, HS1, HS1, 0),
    (
        "HS1_tba",
        TBA,
        BR + ["--guest-site", "resname G0 and name C2 C3 C4"],
        4,
        {D: 4, T: 2, P: 4},
        {D: 4, T: 2, P: 4},
        4,
    ),
    ("HS1_no_sites", TBA, BR, 0, {D: 4, T: 2, P: 4}, {D: 4, T: 2, P: 4}, 0),
    ("ice_Ih", "1h -r 3 3 3", [], 0, {}, {}, 0),
]


def generate(directory, name, arguments):
    path = directory / (name + ".gro")
    env = os.environ.copy()
    plugins = Path(__file__).resolve().parent / "genice_plugins"
    env["PYTHONPATH"] = str(plugins) + os.pathsep + env.get("PYTHONPATH", "")
    with path.open("wb") as output, path.with_suffix(".log").open("wb") as log:
        subprocess.run(
            ["genice2", *arguments.split(), "--seed", "1000", "-f", "gromacs"],
            stdout=output,
            stderr=log,
            check=True,
            env=env,
        )
    return path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    directory = parser.parse_args().out
    directory.mkdir(parents=True, exist_ok=False)
    report = {"genice2": version("genice2"), "cases": {}}
    paths = {}
    for name, arguments, selections, n_sites, expected, empty, n_partial in CASES:
        if arguments not in paths:
            paths[arguments] = generate(directory, name, arguments)
        path = paths[arguments]
        flags = [
            "-top",
            str(path),
            "-oxygen",
            "name O",
            "--find-cages",
            "--serial",
            "--quiet",
            *selections,
        ]
        cfg = make_config(build_parser().parse_args(flags))
        cfg.validate()
        ctx = create_context(cfg)
        payload = make_frame_payload(read_frame(ctx, 0))
        result = analyze_frame_payload(payload, cfg)
        r = result.cage_result
        closed = {k: v for k, v in r.counts.items() if k in COMPLETE_TYPES}
        part = [c for c in r.cages if c.cage_type not in COMPLETE_TYPES]
        br = sum(c.n_bromide > 0 for c in r.cages)
        ok = (
            r.n_guest == n_sites
            and closed == expected
            and r.empty_counts == empty
            and len(part) == n_partial
            and len(set(c.guest_id for c in part)) == n_partial
            and all(0 <= c.guest_id < n_sites for c in part)
            and len(result.hop_result.labels) == ctx.n_oxygen
            and (not cfg.trajectory.framework_br or br > 0)
        )
        if name in ("sII_mix", "sII_three_species", "sI_mix"):
            species = {
                "sII_mix": {H: ["THF"], D: ["CH4"]},
                "sII_three_species": {H: ["THF"], D: ["CH4", "CO2"]},
                "sI_mix": {T: ["CO2"], D: ["Me"]},
            }[name]
            ok &= all(
                ctx.guest_atoms.residues[c.guest_id].resname in species[c.cage_type]
                for c in r.cages
                if c.guest_id >= 0
            )
        ok &= sorted(i for c in r.cages for i in c.occupant_ids) == list(range(n_sites))
        report["cases"][name] = dict(
            passed=ok,
            structure=path.name,
            arguments=arguments,
            selections=selections,
            waters=ctx.n_oxygen,
            sites=r.n_guest,
            counts=dict(r.counts),
            empty=dict(r.empty_counts),
            br_containing=br,
        )
        print(
            name,
            "PASS" if ok else "FAIL",
            r.n_guest,
            sum(closed.values()),
            sum(r.empty_counts.values()),
            len(part),
            flush=True,
        )
    (directory / "results.json").write_text(json.dumps(report, indent=2) + "\n")
    if not all(item["passed"] for item in report["cases"].values()):
        raise SystemExit("GenIce regression failed: see results.json")


if __name__ == "__main__":
    main()
