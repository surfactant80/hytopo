"""GROMACS configurational shooting and first-passage statistics.

Preparation never starts MD. One directory = one configuration and one fixed
basin definition. Production runs are opt-in and independent, not continuations.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import re
from pathlib import Path
import shutil
import subprocess

import numpy as np
from scipy.stats import beta


def estimate(a, b, censored):
    """Conditional estimate, exact binomial interval and censoring bounds."""
    n = a + b
    total = n + censored
    if min(a, b, censored) < 0:
        raise ValueError("Invalid outcome counts")
    result = dict(
        A=a,
        B=b,
        unresolved=censored,
        decided=n,
        q_B_decided=b / n if n else None,
        exact_95_decided=(
            [
                float(beta.ppf(0.025, b, a + 1)) if b else 0.0,
                float(beta.ppf(0.975, b + 1, a)) if a else 1.0,
            ]
            if n
            else None
        ),
        observed_bounds=[b / total, (b + censored) / total] if total else None,
    )
    interval = result["exact_95_decided"]
    result["classification"] = (
        "unresolved"
        if censored or not n
        else (
            "near_half"
            if interval[0] >= 0.4 and interval[1] <= 0.6
            else (
                "below_half"
                if interval[1] < 0.5
                else "above_half" if interval[0] > 0.5 else "inconclusive"
            )
        )
    )
    return result


def passage(samples, low, high, hold):
    """First continuous observed residence in either basin (no interpolation)."""
    previous = None
    start = None
    state = None
    for time, value in samples:
        if not np.isfinite(time) or (previous is not None and time <= previous):
            raise ValueError("Shot times must increase")
        previous = time
        current = "A" if value <= low else "B" if value >= high else None
        if current != state:
            start = time
            state = current
        if current and time - start >= hold - 1e-6:
            return current, start, time
    return "unresolved", None, previous


def read_mdp(path):
    result = {}
    for line in path.read_bytes().decode("latin1").split("\n"):
        line = line.split(";", 1)[0].strip()
        if not line:
            continue
        key, sep, value = line.partition("=")
        if not sep:
            raise ValueError(f"Invalid MDP entry: {line}")
        result[key.strip().lower().replace("_", "-")] = value.strip()
    return result


def shot_mdp(base, duration, interval, seed):
    mdp = base.copy()
    if (
        mdp.get("integrator", "md").lower() != "md"
        or mdp.get("tcoupl", "no").lower() == "no"
    ):
        raise ValueError("This workflow requires thermostatted MD")
    temps = set(map(float, mdp["ref-t"].split()))
    if len(temps) != 1 or not min(temps) > 0:
        raise ValueError("Expected one common positive ref-t")
    for k in (
        "pull",
        "annealing",
        "free-energy",
        "awh",
        "simulated-tempering",
        "accelerate",
        "define",
        "deform",
        "rotation",
    ):
        if mdp.get(k, "").lower() not in ("", "no", "none", "off"):
            raise ValueError(
                f"Review nonstandard or biased MDP setting {k} before shooting"
            )
    dt = float(mdp["dt"])
    if not 0 < dt <= interval <= duration:
        raise ValueError("Require dt <= interval <= duration")
    n = round(duration / dt)
    stride = round(interval / dt)
    if (
        n % stride
        or not math.isclose(stride * dt, interval)
        or not math.isclose(n * dt, duration)
    ):
        raise ValueError("Duration and sample interval must be commensurate with dt")
    mdp.update(
        {
            "gen-vel": "yes",
            "gen-temp": str(temps.pop()),
            "gen-seed": str(seed),
            "ld-seed": str(seed + 1),
            "continuation": "no",
            "nsteps": str(n),
            "init-step": "0",
            "tinit": "0",
            "nstxout": "0",
            "nstvout": "0",
            "nstfout": "0",
            "nstxout-compressed": str(stride),
            "compressed-x-grps": "",
            "nstlog": str(stride),
            "nstenergy": str(stride),
        }
    )
    return "".join(f"{k} = {v}\n" for k, v in mdp.items())


def gmx_call(folder, *args, stdin=""):
    exe = shutil.which("gmx") or shutil.which("gmx_mpi") or shutil.which("gmx.exe")
    if not exe:
        raise RuntimeError("GROMACS not on PATH")

    def path(p):
        if not isinstance(p, Path):
            return p
        if os.name != "nt" and exe.lower().endswith(".exe"):
            return subprocess.check_output(
                ["wslpath", "-w", str(p.resolve())], text=True
            ).strip()
        return str(p.resolve())

    log = folder / (args[0] + ".log")
    with log.open("wb") as handle:
        result = subprocess.run(
            [exe, *map(path, args)],
            cwd=folder,
            input=stdin.encode(),
            stdout=handle,
            stderr=subprocess.STDOUT,
        )
    if result.returncode and args[0] == "grompp" and "-maxwarn" not in args:
        # Production shooting, not equilibration. Never permit a generic
        # warning allowance or switch barostats to bypass preprocessing.
        text = log.read_text(errors="replace")
        if (
            text.count("WARNING 1 [") == 1
            and "There was 1 WARNING" in text
            and "You are generating velocities" in text
            and "Parrinello-Rahman pressure coupling" in text
            and "Too many warnings (1)" in text
        ):
            log.rename(folder / "grompp.pr-check.log")
            print(
                "GROMACS flagged PR for equilibration; preserving production pressure coupling for shooting."
            )
            return gmx_call(folder, *args, "-maxwarn", "1")
    if result.returncode:
        raise RuntimeError(f"GROMACS failed; see {log}")


def inspect_source(u, prefix, base, tpr_dump, water="resname SOL", oxygen="name OW"):
    """Cross-check time/step, dynamics and rigid geometry before shooting."""
    from .geometry import pbc_delta

    errors = []

    def value(text, key):
        m = re.search(r"^\s*" + re.escape(key) + r"\s*(?:=|:)\s*([^\s]+)", text, re.M)
        return m[1] if m else None

    dt = float(value(tpr_dump, "dt"))
    temp = float(value(tpr_dump, "ref-t"))
    thermostat = value(tpr_dump, "tcoupl")
    report = dict(
        prefix=prefix.name,
        tpr_dt_ps=dt,
        tpr_K=temp,
        tpr_thermostat=thermostat,
        errors=errors,
    )
    if not math.isclose(float(base["dt"]), dt) or set(
        map(float, base["ref-t"].split())
    ) != {temp}:
        errors.append("MDP dt/ref-t disagrees with TPR")
    if base.get("tcoupl", "").lower() != thermostat.lower():
        errors.append("MDP thermostat disagrees with TPR")
    log = Path(str(prefix) + ".log")
    if log.is_file():
        with log.open(encoding="utf8", errors="replace") as h:
            text = h.read(160000)
        for key, target in [("dt", dt), ("ref-t", temp), ("tcoupl", thermostat)]:
            actual = value(text, key)
            if actual is None:
                continue
            report["log_" + key] = actual
            if (
                actual.lower() != target.lower()
                if isinstance(target, str)
                else not math.isclose(float(actual), target)
            ):
                errors.append(f"Log {key}={actual} differs from TPR {target}")
    tr = u.trajectory
    ts = tr[0]
    t0 = float(ts.time)
    s0 = ts.data.get("step")
    ts = tr[-1]
    s1 = ts.data.get("step")
    if s0 is not None and s1 is not None and s1 > s0:
        observed = (float(ts.time) - t0) / (s1 - s0)
        report["xtc_dt_ps"] = observed
        if not math.isclose(observed, dt, rel_tol=1e-4):
            errors.append(f"XTC time/step={observed:g} ps vs TPR {dt:g} ps")
    oxy = u.select_atoms(f"({water}) and ({oxygen})")
    if not len(oxy):
        errors.append("No selected water oxygen atoms")
    explicit = set(
        re.findall(r"SETTLE,\s*doh=\s*([\d.eE+-]+),\s*dhh=\s*([\d.eE+-]+)", tpr_dump)
    )
    h = u.select_atoms(f"({water}) and name H*")
    if len(explicit) == 1 and len(oxy):
        oh, hh = map(float, next(iter(explicit)))
        report.update(tpr_OH_nm=oh, tpr_HH_nm=hh)
        if not np.array_equal(h.resindices, np.repeat(oxy.resindices, 2)):
            errors.append(
                "Could not align two water H atoms per selected SETTLE oxygen"
            )
        else:
            samples = []
            for j in sorted({0, len(tr) // 2, len(tr) - 1}):
                tr[j]
                H = h.positions.reshape(-1, 2, 3)
                lengths = lambda x: float(
                    np.median(np.linalg.norm(pbc_delta(x, u.dimensions), axis=-1)) * 0.1
                )
                samples.append(
                    [
                        j,
                        lengths(H - oxy.positions[:, None, :]),
                        lengths(H[:, 0] - H[:, 1]),
                    ]
                )
            report["xtc_frame_OH_HH_nm"] = samples
            if any(abs(a - oh) > 0.002 or abs(b - hh) > 0.002 for _, a, b in samples):
                errors.append(
                    "Water geometry differs from TPR SETTLE lengths by >0.002 nm"
                )
    elif len(explicit) > 1:
        errors.append(
            "Multiple SETTLE geometries require manual system-specific validation"
        )
    else:
        report["geometry_notice"] = (
            "No unique SETTLE record; check constraint lengths separately."
        )
    report["status"] = "blocked" if errors else "consistency_checks_passed"
    return report


def check_source(u, prefix, base, water, oxygen):
    import tempfile

    with tempfile.TemporaryDirectory(dir=Path.cwd()) as temp:
        folder = Path(temp)
        gmx_call(folder, "dump", "-s", Path(str(prefix) + ".tpr"))
        dump = (folder / "dump.log").read_text(errors="replace")
    return inspect_source(u, prefix, base, dump, water, oxygen)


def check(args):
    import MDAnalysis as mda

    prefix = Path(args.prefix).resolve()
    if prefix.suffix.lower() in (".xtc", ".tpr"):
        prefix = prefix.with_suffix("")
    u = mda.Universe(str(prefix) + ".tpr", str(prefix) + ".xtc")
    report = check_source(
        u, prefix, read_mdp(Path(str(prefix) + ".mdp")), args.water, args.oxygen
    )
    print(json.dumps(report, indent=2))
    return 1 if report["errors"] else 0


def prepare(args):
    import MDAnalysis as mda

    prefix = Path(args.prefix).resolve()
    if prefix.suffix.lower() in (".tpr", ".xtc"):
        prefix = prefix.with_suffix("")
    tpr, xtc, mdp = [Path(str(prefix) + ext) for ext in (".tpr", ".xtc", ".mdp")]
    top = Path(args.topology).resolve() if args.topology else Path(str(prefix) + ".top")
    if not top.exists() and not args.topology:
        options = list(prefix.parent.glob("*.top"))
        if len(options) == 1:
            top = options[0]
    for f in (tpr, xtc, mdp, top):
        if not f.is_file():
            raise FileNotFoundError(
                f"Expected {f}; use --topology for a different .top"
            )
    if not (
        0 <= args.a_max < args.b_min
        and 0 < args.shots <= 10000
        and args.interval <= args.hold <= args.ps
        and 0 < args.seed < 2**31 - 2 * args.shots
    ):
        raise ValueError(
            "Check basins, seeds, number of shots and interval <= hold <= ps"
        )
    base = read_mdp(mdp)
    shot_mdp(base, args.ps, args.interval, args.seed)
    u = mda.Universe(str(tpr), str(xtc))
    source_check = check_source(u, prefix, base, args.water, args.oxygen)
    if source_check["errors"]:
        raise ValueError("Shooting blocked: " + "; ".join(source_check["errors"]))
    seed_atoms = []
    if args.members:
        with open(args.members, encoding="utf-8-sig") as source:
            rows = list(csv.DictReader(source, delimiter="\t"))
        if not rows or len({row["frame"] for row in rows}) != 1:
            raise ValueError("Expected a single HyTopo landmark membership table")
        frame = int(rows[0]["frame"])
        if args.frame is not None and args.frame != frame:
            raise ValueError("Frame and membership table disagree")
        args.frame = frame
        seed_atoms = sorted(
            {
                int(i)
                for row in rows
                for i in row["framework_atoms_1based"].split(",")
                if i
            }
        )
        waters = set(u.select_atoms(f"({args.water}) and ({args.oxygen})").indices + 1)
        if not set(seed_atoms) <= waters or len(seed_atoms) < 8:
            raise ValueError(
                "Local scoring requires >=8 water O indices from the same topology"
            )
    if args.frame is None:
        raise ValueError("Supply --frame or --members")
    if not 0 <= args.frame < len(u.trajectory):
        raise ValueError("Frame outside source trajectory")
    ts = u.trajectory[args.frame]
    if args.members and not np.isclose(
        ts.time, float(rows[0]["time_ps"]), atol=0.001, rtol=0
    ):
        raise ValueError("Source time differs from membership table")
    out = Path(args.out or f"shots_{prefix.name}_{args.frame}").resolve()
    out.mkdir(parents=True, exist_ok=False)
    # Extract the full system, never the visualization PDB. Confirm frame identity.
    gmx_call(
        out,
        "trjconv",
        "-s",
        tpr,
        "-f",
        xtc,
        "-dump",
        str(ts.time),
        "-ndec",
        "6",
        "-o",
        "start.gro",
        stdin="0\n",
    )
    gro = mda.Universe(str(out / "start.gro"))
    if (
        len(gro.atoms) != len(u.atoms)
        or not np.allclose(gro.atoms.positions, u.atoms.positions, atol=0.006, rtol=0)
        or not np.allclose(gro.dimensions, ts.dimensions, atol=0.002)
    ):
        raise ValueError("Extracted coordinates or box do not match requested frame")
    manifest = dict(
        frame=args.frame,
        time_ps=float(ts.time),
        source=str(prefix),
        topology=str(top),
        shots=args.shots,
        seed=args.seed,
        ps=args.ps,
        interval=args.interval,
        hold=args.hold,
        a_max=args.a_max,
        b_min=args.b_min,
        oxygen=args.oxygen,
        water=args.water,
        temperature_K=float(base["ref-t"].split()[0]),
        observable="largest shared-face component of closed cages (HOP filtered)",
        seed_water_atoms=seed_atoms,
        source_check=source_check,
        start_sha256=hashlib.sha256((out / "start.gro").read_bytes()).hexdigest(),
    )
    for i in range(args.shots):
        d = out / f"shot_{i:04d}"
        d.mkdir()
        (d / "shot.mdp").write_text(
            shot_mdp(base, args.ps, args.interval, args.seed + 2 * i)
        )
        gmx_call(
            d,
            "grompp",
            "-f",
            "shot.mdp",
            "-c",
            out / "start.gro",
            "-p",
            top,
            "-o",
            "shot.tpr",
        )
        if i == 0:
            # Newer GROMACS can write TPR versions unsupported by MDAnalysis.
            # Compare topology and dynamical settings using GROMACS itself.
            gmx_call(d, "check", "-s1", tpr, "-s2", "shot.tpr")
            text = (d / "check.log").read_text(errors="replace")
            _, sep, tail = text.partition("comparing mtop topology")
            section, end, _ = tail.partition("comparing flags")
            differences = [
                line
                for line in section.splitlines()
                if line.strip() and not line.startswith("comparing ")
            ]
            allowed = {
                "nsteps",
                "nstxout",
                "nstvout",
                "nstfout",
                "nstlog",
                "nstenergy",
                "nstxout_compressed",
                "nstxout-compressed",
                "ld_seed",
                "ld-seed",
                "rlist",
                "init-step",
                "tinit",
                "continuation",
            }
            for line in text.splitlines():
                if (
                    line.startswith("inputrec->")
                    and line.split("->")[1].split()[0] not in allowed
                ):
                    differences.append(line)
            if not sep or not end or differences:
                raise ValueError(
                    f"Review input differences in {d}/check.log: {differences[:3]}"
                )
            shutil.copyfile(tpr, out / "reference.tpr")
            manifest["reference_sha256"] = hashlib.sha256(tpr.read_bytes()).hexdigest()
        manifest.setdefault("tpr_sha256", []).append(
            hashlib.sha256((d / "shot.tpr").read_bytes()).hexdigest()
        )
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2))
    print(
        f"Prepared {args.shots} shots in {out}; no MD started. Check grompp logs and calibrate basins before running."
    )


def shot_samples(folder, info):
    from .config import (
        AnalysisConfig,
        CageParameters,
        TrajectoryConfig,
        NucleationParameters,
    )
    from .trajectory import create_context, read_frame
    from .runner import analyze_frame_payload, make_frame_payload
    from .embryo import components

    cfg = AnalysisConfig(
        trajectory=TrajectoryConfig(
            top=str(folder.parent / "reference.tpr"),
            traj=str(folder / "shot.xtc"),
            water_selection=info["water"],
            oxygen_selection=info["oxygen"],
        ),
        find_cages=True,
        cage=CageParameters(search="water"),
        nucleation=NucleationParameters(nucleus_path=True),
    )
    ctx = create_context(cfg)
    anchor = set(info.get("seed_water_atoms", []))
    local = {i for i, v in enumerate(ctx.oxygen_atoms.indices) if int(v) + 1 in anchor}
    if anchor and len(local) != len(anchor):
        raise ValueError("Invalid local water selection")
    if not np.isclose(
        (len(ctx.frames) - 1) * info["interval"], info["ps"], atol=1e-3, rtol=0
    ):
        raise ValueError(f"Truncated or extended shot: {folder}")
    for i in ctx.frames:
        p = make_frame_payload(read_frame(ctx, i))
        if abs(p.time_ps - i * info["interval"]) > 1e-3:
            raise ValueError(f"Unexpected frame cadence: {folder}")
        f = analyze_frame_payload(p, cfg)
        yield p.time_ps, max(
            (
                c.point.closed
                for c in components(f, 0.45)
                if not anchor or len(local & c.waters) >= 8
            ),
            default=0,
        )


def process(args):
    folder = Path(args.folder).resolve()
    info = json.loads((folder / "manifest.json").read_text())
    if info.get("source_check", {}).get("status") != "consistency_checks_passed":
        raise ValueError(
            "Unverified source dynamics. Re-prepare this campaign after running committor check."
        )
    if (
        hashlib.sha256((folder / "reference.tpr").read_bytes()).hexdigest()
        != info["reference_sha256"]
    ):
        raise ValueError("Reference topology changed")
    rows = []
    started = 0
    if (
        hashlib.sha256((folder / "start.gro").read_bytes()).hexdigest()
        != info["start_sha256"]
    ):
        raise ValueError("Starting coordinates changed")
    seen = set()
    for i in range(info["shots"]):
        d = folder / f"shot_{i:04d}"
        if (
            hashlib.sha256((d / "shot.tpr").read_bytes()).hexdigest()
            != info["tpr_sha256"][i]
        ):
            raise ValueError(f"TPR changed: {d}")
        if args.action == "run":
            if (d / "completed").exists():
                continue
            if args.limit is not None and started >= args.limit:
                break
            if (d / "shot.xtc").exists() or (d / "shot.cpt").exists():
                raise ValueError(f"Review unfinished trajectory in {d}")
            gmx_call(
                d,
                "mdrun",
                "-deffnm",
                "shot",
                "-ntomp",
                str(args.threads),
                "-ntmpi",
                "1",
            )
            (d / "completed").touch()
            started += 1
        else:
            result = ("missing", None, None)
            if (d / "shot.xtc").is_file() and (d / "completed").exists():
                digest = hashlib.sha256()
                with (d / "shot.xtc").open("rb") as trajectory:
                    for data in iter(lambda: trajectory.read(1024 * 1024), b""):
                        digest.update(data)
                if digest.digest() in seen:
                    raise ValueError(
                        "Duplicate shooting trajectories are not independent"
                    )
                seen.add(digest.digest())
                result = passage(
                    shot_samples(d, info), info["a_max"], info["b_min"], info["hold"]
                )
            rows.append([i, info["seed"] + 2 * i, *result])
    if args.action == "run":
        return
    with (folder / "outcomes.tsv").open("w", newline="") as out:
        w = csv.writer(out, delimiter="\t")
        w.writerow(["shot", "seed", "state", "entry_ps", "confirmed_or_last_ps"])
        w.writerows(rows)
    states = [r[2] for r in rows]
    a, b = states.count("A"), states.count("B")
    summary = estimate(a, b, len(rows) - a - b)
    summary.update(
        missing=states.count("missing"),
        frame=info["frame"],
        scope=(
            "material overlap >= 8 original water oxygens"
            if info.get("seed_water_atoms")
            else "system-wide"
        ),
        criterion="near_half requires all trials decided and the exact 95% interval inside [0.40,0.60]",
        warning="Conditional on decisions. Unresolved shots are NOT failures. A 50% point estimate alone does not establish criticality.",
    )
    (folder / "committor.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


def main(argv):
    parser = argparse.ArgumentParser(prog="hytopo committor")
    sub = parser.add_subparsers(dest="action", required=True)
    audit = sub.add_parser(
        "check",
        help="Audit TPR, MDP, XTC and optional log without starting simulations",
    )
    audit.add_argument("prefix")
    audit.add_argument("--water", default="resname SOL")
    audit.add_argument("--oxygen", default="name OW")
    p = sub.add_parser("prepare")
    p.add_argument("prefix")
    p.add_argument("--frame", type=int)
    p.add_argument(
        "--members",
        help="HyTopo *_members.tsv; infer frame and restrict the order parameter to domains sharing >=8 original water O atoms",
    )
    p.add_argument("--topology")
    p.add_argument("--out")
    p.add_argument("--shots", type=int, default=120, help="Fixed sample size (120 by default); prepare does not run MD.")
    from secrets import randbelow

    p.add_argument("--seed", type=int, default=1 + randbelow(2**30))
    p.add_argument("--ps", type=float, default=5000)
    p.add_argument("--interval", type=float, default=20)
    p.add_argument("--hold", type=float, default=500)
    p.add_argument("--a-max", type=int, default=0)
    p.add_argument("--b-min", type=int, default=8)
    p.add_argument("--water", default="resname SOL")
    p.add_argument("--oxygen", default="name OW")
    r = sub.add_parser("run")
    r.add_argument("folder")
    r.add_argument("--limit", type=int)
    r.add_argument("--threads", type=int, default=4)
    sub.add_parser("score").add_argument("folder")
    args = parser.parse_args(argv)
    try:
        if args.action == "check":
            return check(args)
        if args.action == "prepare":
            prepare(args)
        else:
            process(args)
    except (ValueError, OSError, RuntimeError, KeyError, TypeError) as exc:
        parser.error(str(exc))
    return 0
