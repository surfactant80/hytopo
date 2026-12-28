"""Sampling-aware closed-cage runs. Never impute unobserved frame intervals."""

from array import array
from collections import Counter, defaultdict, deque
import math
import csv
import json
from pathlib import Path

import numpy as np
from .config import COMPLETE_TYPES


LAGS = (1, 2, 3, 4, 5, 8, 10, 16, 20, 32, 50, 100)


def _triples():
    return array("q")


class ClosedRuns:
    """Consecutive observations of identical type and framework membership.

    Keep only current identities plus three integer indices per completed run.
    Reappearance after one missed observation always starts a new run.
    """

    def __init__(self):
        self.active = {}
        self.finished = defaultdict(_triples)
        self.frames = []
        self.times = []
        self.history = deque(maxlen=max(LAGS))
        self.risk = defaultdict(Counter)
        self.survived = defaultdict(Counter)
        self.returned = defaultdict(Counter)

    def update(self, frame):
        index = len(self.times)
        self.frames.append(int(frame.frame_index))
        self.times.append(float(frame.time_ps))
        current = {}
        for number, cage in enumerate(frame.cage_result.cages, 1):
            if cage.cage_type not in COMPLETE_TYPES:
                continue
            key = (cage.cage_type, tuple(sorted(cage.nodes)))
            if key not in current:
                current[key] = self.active.pop(key, (index, number))
        for (kind, _), (start, number) in self.active.items():
            self.finished[kind].extend((start, index - 1, number))
        # Origin weighting. A continuous segment has the same start index at
        # both ends. An endpoint match alone also accepts closure after a gap.
        for lag in LAGS:
            if lag > index:
                break
            origin = self.history[-lag]
            self.risk[lag].update(origin[1])
            for key in origin[0].intersection(current.keys()):
                self.returned[lag][key[0]] += 1
                if current[key][0] <= index - lag:
                    self.survived[lag][key[0]] += 1
        self.history.append((set(current), Counter(k[0] for k in current)))
        self.active = current

    def intervals(self):
        for kind, records in self.finished.items():
            for k in range(0, len(records), 3):
                yield kind, *records[k : k + 3]
        for (kind, _), (start, number) in self.active.items():
            yield kind, start, len(self.times) - 1, number

    def resolution(self, folder, delta, summary):
        # Average over all offsets of an s-fold subsample. A run of m
        # observations is hit by exactly min(m,s) of the s possible offsets.
        dt = summary["median_dt_ps"]
        regular = dt is not None and np.allclose(delta, dt, rtol=1e-4, atol=1e-5)
        summary["regular"] = bool(regular)
        hist = defaultdict(Counter)
        for kind, a, b, _ in self.intervals():
            hist[kind][b - a + 1] += 1
            hist["all"][b - a + 1] += 1
        rows = []
        for lag, risk in self.risk.items():
            for name in ["all"] + sorted(hist.keys() - {"all"}):

                def count(values):
                    return sum(values.values()) if name == "all" else values[name]

                n = count(risk)
                if not n:
                    continue
                continuous = count(self.survived[lag]) / n
                intermittent = count(self.returned[lag]) / n
                miss = sum(max(0, lag - m) * k for m, k in hist[name].items()) / (
                    lag * sum(hist[name].values())
                )
                tau = (
                    -lag * dt / math.log(continuous)
                    if regular and 0 < continuous < 1
                    else None
                )
                rows.append(
                    dict(
                        type=name,
                        steps=lag,
                        lag_ps=lag * dt if regular else None,
                        origins=n,
                        continuous=continuous,
                        intermittent=intermittent,
                        reclosed=intermittent - continuous,
                        miss_fraction=miss,
                        exponential_scale_ps=tau,
                    )
                )
        if rows:
            with (folder / "cage_persistence.tsv").open(
                "w", newline="", encoding="utf8"
            ) as fh:
                writer = csv.DictWriter(
                    fh, fieldnames=rows[0].keys(), delimiter="\t", lineterminator="\n"
                )
                writer.writeheader()
                writer.writerows(rows)
        summary["persistence"] = [r for r in rows if r["type"] == "all"]

    def write(self, folder, config=None):
        folder = Path(folder)
        folder.mkdir(parents=True, exist_ok=True)
        delta = np.diff(self.times)
        valid = bool(len(delta) and np.all(np.isfinite(delta)) and np.all(delta > 0))
        stats = defaultdict(Counter)
        with (folder / "closed_cage_runs.tsv").open(
            "w", newline="", encoding="utf8"
        ) as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(
                [
                    "type",
                    "start_frame",
                    "start_cage_1based",
                    "end_frame",
                    "observations",
                    "span_ps",
                    "conditional_lower_ps",
                    "conditional_upper_ps",
                    "left_censored",
                    "right_censored",
                    "single_sample",
                ]
            )
            for kind, start, end, number in self.intervals():
                left = start == 0
                right = end == len(self.times) - 1
                span = self.times[end] - self.times[start] if valid else "NA"
                upper = (
                    self.times[end + 1] - self.times[start - 1]
                    if valid and not (left or right)
                    else "NA"
                )
                w.writerow(
                    [
                        kind,
                        self.frames[start],
                        number,
                        self.frames[end],
                        end - start + 1,
                        span,
                        span,
                        upper,
                        int(left),
                        int(right),
                        int(start == end),
                    ]
                )
                c = stats[kind]
                c["runs"] += 1
                c["one"] += int(start == end)
                c["boundary"] += int(left or right)
        total = sum(stats.values(), Counter())
        summary = dict(
            runs=total["runs"],
            single_sample=total["one"],
            boundary=total["boundary"],
            median_dt_ps=float(np.median(delta)) if valid else None,
            min_dt_ps=float(delta.min()) if valid else None,
            max_dt_ps=float(delta.max()) if valid else None,
            by_type={k: dict(v) for k, v in stats.items()},
            interpretation="Conditional on one uninterrupted episode and error-free classification. Sub-frame events may be entirely missed. NA means unbounded or invalid sampling times.",
        )
        self.resolution(folder, delta, summary)
        if config is not None:
            target = config.output.lifetime_target_ps
            mdstep = config.output.md_step_ps
            if target:
                interval = target / 10.0
                stride = config.trajectory.stride
                raw = summary["max_dt_ps"] / stride if summary["regular"] else None
                plan = dict(
                    target_ps=target,
                    recommended_max_interval_ps=interval,
                    raw_ps=raw,
                    action=(
                        "verify timestamps"
                        if raw is None
                        else (
                            "current cadence meets target"
                            if summary["max_dt_ps"] <= interval
                            else (
                                "rerun analysis with --stride 1"
                                if raw <= interval
                                else "save a new high-cadence trajectory"
                            )
                        )
                    ),
                )
                if mdstep:
                    steps = math.floor(interval / mdstep + 1e-9)
                    if steps > 0:
                        plan["nstxout-compressed"] = steps
                        (folder / "sampling_override.mdp").write_text(
                            f"; Output cadence only; merge into a verified production MDP. Not a simulation input by itself.\n"
                            f"; dt = {mdstep:g} ps, interval = {steps*mdstep:g} ps\n"
                            f"nstxout-compressed = {steps}\n",
                            encoding="utf8",
                        )
                    else:
                        plan["action"] = (
                            "requested interval is shorter than one MD step"
                        )
                summary["plan"] = plan
                print("Lifetime sampling:", plan)
            if config.output.make_plots and len(summary["persistence"]) >= 2:
                from .figures import persistence_plot

                persistence_plot(summary, config.output.path("cage_persistence.png"))
        (folder / "lifetime_sampling.json").write_text(
            json.dumps(summary, indent=2) + "\n", encoding="utf8"
        )
        return summary


def sampling_summary(config):
    path = Path(config.output.outdir) / "03_tracking" / "lifetime_sampling.json"
    if config.find_cages and path.is_file():
        return json.loads(path.read_text(encoding="utf8"))
    return None
