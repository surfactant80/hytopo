"""Local, retrospective embryo lineages. No committor inference from one path."""

from __future__ import annotations

from array import array
from collections import Counter, defaultdict
from dataclasses import dataclass, fields
from itertools import combinations
from pathlib import Path
import csv
import json

import numpy as np

from .cage_lattice import _batch_face_geometry
from .config import CAGE_TYPES, COMPLETE_TYPES, LABEL_HYD, LABEL_PRE
from .geometry import pbc_delta, wrap_point
from .output_layout import NUCLEATION


CORE_HEADER = [
    "type",
    "first_frame",
    "last_frame",
    "observations",
    "longest_run_samples",
    "persistent_start_frame",
    "horizon_fraction",
    "framework_atoms_1based",
]


@dataclass(slots=True)
class Point:
    frame: int
    time_ps: float
    component: int
    sites: int
    closed: int
    empty: int
    small: int
    large_si: int
    large_sii: int
    waters: int
    hyd: int
    pre: int
    guest_sites: int
    links: int
    x_A: float
    y_A: float
    z_A: float
    rg_A: float
    wrapping: bool
    track: int = 0
    shared_waters: int = 0
    shared_guests: int = 0
    gap_steps: int = 0


@dataclass
class Component:
    point: Point
    waters: set
    guests: set
    members: list


def components(frame, closure):
    """One graph node per complete cage or connected, guest-bound open shell.

    An identical ordered ring ID is meaningful only within a single frame.
    Reject same-side contacts; neither a common vertex nor proximity suffices.
    """
    result = frame.cage_result
    eligible = {
        r.guest_id
        for r in result.guest_results
        if r.shell
        and r.shell.connected
        and r.shell.n_faces >= 6
        and r.shell.closure >= closure
        and r.status == "partial"
    }
    cages = [
        c
        for c in result.cages
        if c.cage_type in COMPLETE_TYPES or (c.guest_id >= 0 and c.guest_id in eligible)
    ]
    if not cages:
        return []
    box = frame.box
    xyz = frame.oxygen_positions
    labels = frame.hop_result.labels
    centers = np.asarray([c.center for c in cages], dtype=float)
    rings = defaultdict(list)
    for i, c in enumerate(cages):
        for face in c.rings:
            rings[face].append(i)
    contacts = [
        (f, i, j) for f, owners in rings.items() for i, j in combinations(owners, 2)
    ]
    adj = [{} for _ in cages]
    if contacts:
        faces, left, right = zip(*contacts)
        sides = _batch_face_geometry(
            [result.face_nodes[f] for f in faces],
            xyz,
            box,
            centers,
            left,
            right,
            bool(np.all(box[3:] == 90)),
        )
        displacements = pbc_delta(centers[list(right)] - centers[list(left)], box)
        for i, j, (a, b), delta in zip(left, right, sides, displacements):
            if a is not None and a * b < 0:
                adj[i][j] = delta
                adj[j][i] = -delta
    # Unwrap along shared faces, not relative to one arbitrary reference.
    # Nonzero winding makes the centre of a finite nucleus undefined.
    groups = []
    seen = set()
    for root in range(len(cages)):
        if root in seen:
            continue
        connected = {root: centers[root]}
        todo = [root]
        winding = False
        while todo:
            i = todo.pop()
            seen.add(i)
            for j in sorted(adj[i]):
                coord = connected[i] + adj[i][j]
                if j not in connected:
                    connected[j] = coord
                    todo.append(j)
                elif np.sum((coord - connected[j]) ** 2) > 1e-6:
                    winding = True
        members = [cages[k] for k in connected]
        waters = {v for c in members for v in c.nodes if v < len(labels)}
        guests = {
            g for c in members for g in (c.occupant_ids or (c.guest_id,)) if g >= 0
        }
        counts = Counter(c.cage_type for c in members)
        coords = np.asarray(list(connected.values()))
        center = coords.mean(axis=0)
        rg = float(np.sqrt(np.sum((coords - center) ** 2) / len(coords)))
        center = wrap_point(center, box).tolist()
        if winding:
            center = [float("nan")] * 3
            rg = float("nan")
        local = labels[list(waters)]
        p = Point(
            frame.frame_index,
            float(frame.time_ps),
            len(groups),
            len(members),
            sum(counts[t] for t in COMPLETE_TYPES),
            sum(c.guest_id < 0 for c in members),
            counts["5^12"],
            counts["5^12_6^2"],
            counts["5^12_6^4"],
            len(waters),
            int(np.count_nonzero(local == LABEL_HYD)),
            int(np.count_nonzero(local == LABEL_PRE)),
            len(guests),
            sum(len(adj[k]) for k in connected) // 2,
            *center,
            rg,
            winding,
        )
        groups.append(Component(p, waters, guests, members))
    return groups


class NucleusPath:
    def __init__(self, params):
        self.params = params
        self.times = []
        self.frames = []
        self.tracks = defaultdict(list)
        self.active = {}
        self.events = []
        self.site_history = []
        self.cores = defaultdict(_samples)

    def update(self, frame):
        groups = components(frame, self.params.shell_closure)
        self.observe(frame.frame_index, float(frame.time_ps), groups)
        # Small integer IDs rather than per-frame copies of the shells.
        # Include weak guest shells too, even when they fail the graph gate.
        n = frame.cage_result.n_guest
        states = np.zeros(n, dtype=np.uint8)
        tracks = np.zeros(n, dtype=np.int32)
        codes = {name: i + 1 for i, name in enumerate(CAGE_TYPES)}
        for c in frame.cage_result.cages:
            if c.cage_type in COMPLETE_TYPES:
                self.cores[c.cage_type, c.nodes].append(len(self.frames) - 1)
            for site in c.occupant_ids or (c.guest_id,):
                if site >= 0:
                    states[site] = codes[c.cage_type]
        for group in groups:
            for site in group.guests:
                tracks[site] = group.point.track
        self.site_history.append((states, tracks))

    def observe(self, frame, time, groups):
        if not np.isfinite(time) or (
            self.times and (time <= self.times[-1] or frame <= self.frames[-1])
        ):
            raise ValueError(
                "Nucleus path requires strictly increasing trajectory time in ps"
            )
        step = len(self.times)
        self.frames.append(frame)
        self.times.append(time)
        # Missing duration starts at the first missed sample. Never count a
        # missing sample as evidence of persistence or growth.
        active = {
            k: v
            for k, v in self.active.items()
            if v[0] == step - 1
            or time - self.times[v[0] + 1] <= self.params.gap_ps + 1e-6
        }
        inverted = defaultdict(list)
        for tid, (_, old, _) in active.items():
            for atom in old:
                inverted[atom].append(tid)
        edges = []
        for i, group in enumerate(groups):
            shared = Counter(t for v in group.waters for t in inverted[v])
            for tid, n in shared.items():
                last, old, sites = active[tid]
                if n < 8 or n < self.params.overlap * min(len(old), len(group.waters)):
                    continue
                common = len(group.guests & sites)
                dice = 2 * n / (len(old) + len(group.waters))
                edges.append((step - last - 1, -dice, -common, -n, tid, i))
        # One continuation per parent/child. Record competing split/merge
        # links separately rather than counting both as continuous survival.
        assigned = set()
        used = set()
        for gap, _, neg_common, neg_n, tid, i in sorted(edges):
            if tid in used or i in assigned:
                continue
            used.add(tid)
            assigned.add(i)
            p = groups[i].point
            p.track = tid
            p.shared_waters = -neg_n
            p.shared_guests = -neg_common
            p.gap_steps = gap
        for i, g in enumerate(groups):
            p = g.point
            if i not in assigned:
                p.track = len(self.tracks) + 1
            self.tracks[p.track].append(p)
            active[p.track] = (step, g.waters, g.guests)
        for gap, _, _, neg_n, tid, i in edges:
            child = groups[i].point.track
            if gap == 0 and child != tid:
                self.events.append(
                    (
                        frame,
                        time,
                        tid,
                        child,
                        -neg_n,
                        "split_link" if tid in used else "merge_link",
                    )
                )
                if tid not in used:
                    active.pop(tid, None)
        self.active = active

    def _guest_paths(self, out, decisions):
        """Follow the same guests before/after the candidate, even across a split."""
        if not self.site_history:
            return
        names = ["none"] + list(CAGE_TYPES)
        for rank, (pt, *_) in enumerate(decisions, 1):
            j = self.frames.index(pt.frame)
            selected = np.flatnonzero(self.site_history[j][1] == pt.track)
            if not len(selected):
                continue
            rows = []
            for frame, t, (states, tracks) in zip(
                self.frames, self.times, self.site_history
            ):
                if abs(t - pt.time_ps) > 2 * self.params.horizon_ps:
                    continue
                for g in selected:
                    rows.append((frame, t, g, names[states[g]], tracks[g]))
            table(
                out / f"site_{rank}_guests.tsv",
                ["frame", "time_ps", "site_id_0based", "shell", "track_or_zero"],
                rows,
            )

    def decisions(self, minimum=None, horizon=None):
        """Validate two physical-time windows on the SAME material lineage."""
        p = self.params
        minimum = minimum if minimum is not None else p.min_cages
        horizon = horizon if horizon is not None else p.horizon_ps
        times = np.asarray(self.times)
        index = {f: i for i, f in enumerate(self.frames)}
        decisions = []
        for tid, track in self.tracks.items():
            if track[-1].time_ps - track[0].time_ps < horizon - 1e-6:
                continue
            base = index[track[0].frame]
            end = index[track[-1].frame] + 1
            size = np.zeros(end - base, dtype=int)
            closed = np.zeros_like(size)
            for pt in track:
                j = index[pt.frame] - base
                size[j], closed[j] = pt.sites, pt.closed
            good = (size >= minimum) & (closed >= 1)
            grown = (size >= minimum + 2) & (closed >= 2)
            for pt in track:
                j = index[pt.frame] - base
                if not good[j] or pt.wrapping:
                    continue
                if pt.time_ps + horizon > track[-1].time_ps + 1e-6:
                    break
                stop, a, b = (
                    np.searchsorted(
                        times,
                        [
                            pt.time_ps + p.window_ps,
                            pt.time_ps + horizon - p.window_ps,
                            pt.time_ps + horizon,
                        ],
                    )
                    - base
                )
                if min(stop - j, b - a) < 2:
                    continue
                first = float(good[j:stop].mean())
                if first < p.support:
                    continue
                last = float(grown[a:b].mean())
                if last < p.support or np.mean(size[j:b] > 0) < p.support:
                    continue
                delta = float(np.median(size[a:b]) - np.median(size[j:stop]))
                if delta >= 2:
                    decisions.append((pt, first, last, delta))
                    break
        return sorted(
            decisions, key=lambda x: (x[0].frame, -x[0].closed, -x[0].sites, x[0].track)
        )

    def _cores(self, out, context, summary, config):
        """Find recurring closed skeletons even when their host cluster splits.

        A cage key is its type and exact framework atom set. Missing detections
        count against support. This is not a continuous bond lifetime.
        """
        if not self.cores:
            table(out / "recurring_cores.tsv", CORE_HEADER, [])
            return None
        p = self.params
        times = np.asarray(self.times)
        end = np.searchsorted(times, times + p.horizon_ps)
        early = np.searchsorted(times, times + p.window_ps)
        late = np.searchsorted(times, times + p.horizon_ps - p.window_ps)
        ids = framework_indices(context)
        rows = []
        best = None
        for (kind, nodes), hits in self.cores.items():
            if len(hits) < 2:
                continue
            steps = np.frombuffer(hits, dtype=np.int32)
            intervals = np.diff(
                np.r_[-1, np.flatnonzero(np.diff(steps) > 1), len(steps) - 1]
            )
            stable = -1
            frac = 0.0
            if times[-1] - times[steps[0]] >= p.horizon_ps:
                valid = steps[
                    (end[steps] < len(times))
                    & (early[steps] - steps >= 2)
                    & (end[steps] - late[steps] >= 2)
                ]
                if len(valid):
                    finish = end[valid]
                    lengths = np.searchsorted(steps, finish)
                    support = (lengths - np.searchsorted(steps, valid)) / (
                        finish - valid
                    )
                    head = (
                        np.searchsorted(steps, early[valid])
                        - np.searchsorted(steps, valid)
                    ) / (early[valid] - valid)
                    tail = (lengths - np.searchsorted(steps, late[valid])) / (
                        finish - late[valid]
                    )
                    good = np.flatnonzero(
                        np.minimum(np.minimum(head, tail), support) >= p.support
                    )
                    if len(good):
                        pos = good[0]
                        stable = int(valid[pos])
                        frac = float(support[pos])
                        if best is None or stable < best[0]:
                            best = (stable, kind, nodes, frac)
            rows.append(
                (
                    kind,
                    self.frames[steps[0]],
                    self.frames[steps[-1]],
                    len(steps),
                    int(intervals.max()),
                    self.frames[stable] if stable >= 0 else -1,
                    frac,
                    ",".join(str(ids[v] + 1) for v in nodes),
                )
            )
        table(out / "recurring_cores.tsv", CORE_HEADER, rows)
        if best is None:
            return None
        step, kind, nodes, frac = best
        frame = replay(config=config, context=context, index=self.frames[step])
        for g in components(frame, p.shell_closure):
            for c in g.members:
                if c.nodes == nodes and c.cage_type == kind:
                    core = dict(
                        frame=frame.frame_index,
                        time_ps=float(frame.time_ps),
                        type=kind,
                        center_A=list(c.center),
                        guest_site=c.guest_id,
                        window_fraction=frac,
                        first_detection_frame=self.frames[self.cores[kind, nodes][0]],
                        framework_atoms_1based=[int(ids[v]) + 1 for v in nodes],
                    )
                    summary["first_recurring_core"] = core
                    return g.point
        raise RuntimeError("Recurring cage did not reproduce on replay")

    def write(self, config, context, hop_frame=None):
        out = Path(config.output.outdir) / NUCLEATION
        out.mkdir(parents=True, exist_ok=True)
        p = self.params
        points = sorted(
            (pt for track in self.tracks.values() for pt in track),
            key=lambda z: (z.frame, z.component),
        )
        columns = [f.name for f in fields(Point)]

        def write_points(name, rows):
            table(out / name, columns, ([getattr(r, k) for k in columns] for r in rows))

        write_points("embryos.tsv", points)
        table(
            out / "lineage_links.tsv",
            ["frame", "time_ps", "parent", "child", "shared_waters", "event"],
            self.events,
        )
        decisions = self.decisions()
        self._guest_paths(out, decisions)
        chosen = {d[0].track: d for d in decisions}
        table(
            out / "lineages.tsv",
            [
                "track",
                "start_frame",
                "end_frame",
                "start_ps",
                "end_ps",
                "samples",
                "max_sites",
                "max_closed",
                "candidate_frame",
                "state",
            ],
            (
                (
                    tid,
                    seq[0].frame,
                    seq[-1].frame,
                    seq[0].time_ps,
                    seq[-1].time_ps,
                    len(seq),
                    max(x.sites for x in seq),
                    max(x.closed for x in seq),
                    chosen[tid][0].frame if tid in chosen else -1,
                    (
                        "growth_candidate"
                        if tid in chosen
                        else (
                            "right_censored"
                            if self.times[-1] - seq[-1].time_ps <= p.gap_ps
                            else "not_confirmed"
                        )
                    ),
                )
                for tid, seq in self.tracks.items()
            ),
        )
        table(
            out / "growth_candidates.tsv",
            columns + ["initial_support", "late_support", "median_growth"],
            (
                [getattr(row, k) for k in columns] + [s, t, d]
                for row, s, t, d in decisions
            ),
        )
        sensitivity = []
        for minimum in sorted({max(2, p.min_cages - 1), p.min_cages, p.min_cages + 1}):
            for horizon in sorted(
                {
                    max(2 * p.window_ps, p.horizon_ps * 0.6),
                    p.horizon_ps,
                    p.horizon_ps * 1.4,
                }
            ):
                runs = self.decisions(minimum, horizon)
                first = runs[0][0] if runs else None
                sensitivity.append(
                    (
                        minimum,
                        horizon,
                        len(runs),
                        first.track if first else -1,
                        first.frame if first else -1,
                        first.time_ps if first else -1,
                    )
                )
        table(
            out / "sensitivity.tsv",
            ["min_sites", "horizon_ps", "tracks", "track", "frame", "time_ps"],
            sensitivity,
        )
        summary = dict(
            status="no_confirmed_growth",
            frames=len(self.frames),
            lineages=len(self.tracks),
            candidates=len(decisions),
            min_sites=p.min_cages,
            window_ps=p.window_ps,
            horizon_ps=p.horizon_ps,
            support=p.support,
            gap_ps=p.gap_ps,
            overlap=p.overlap,
            min_closure=p.shell_closure,
            interpretation="Retrospective local growth proxy; not a 50% committor or thermodynamic critical size.",
        )
        if len(self.times) < 2 or self.times[-1] - self.times[0] < p.horizon_ps:
            summary["status"] = "insufficient_duration"
        elif np.median(np.diff(self.times)) * 2 > p.window_ps:
            summary["status"] = "insufficient_sampling"
        landmarks = {}
        anchor = self._cores(out, context, summary, config)
        if anchor and not anchor.wrapping:
            landmarks["recurring_core_cluster"] = snapshot(
                out, "recurring_core_cluster", anchor, config, context
            )
        if hop_frame is not None:
            summary["global_hop"] = hop_landmark(
                out, config, context, hop_frame, summary.get("first_recurring_core")
            )
        seq = []
        if decisions:
            point, initial, late, growth = decisions[0]
            seq = self.tracks[point.track]
            summary.update(
                status="growth_candidate",
                track=point.track,
                frame=point.frame,
                time_ps=point.time_ps,
                center_A=[point.x_A, point.y_A, point.z_A],
                waters=point.waters,
                closed=point.closed,
                partial=point.sites - point.closed,
                empty=point.empty,
                rg_A=point.rg_A,
                initial_support=initial,
                late_support=late,
                median_growth=growth,
                lineage_start=seq[0].frame,
                lineage_end=seq[-1].frame,
                left_censored=seq[0].frame == self.frames[0],
            )
            milestones = {
                "first_observed": seq[0],
                "first_closed": next(x for x in seq if x.closed),
                "candidate": point,
                "followup": next(
                    x for x in seq if x.time_ps >= point.time_ps + p.horizon_ps - 1e-6
                ),
            }
            summary["milestones"] = {key: x.frame for key, x in milestones.items()}
            for key, pt in milestones.items():
                if not pt.wrapping:
                    landmarks[key] = snapshot(out, key, pt, config, context)
            for rank, (pt, *_) in enumerate(decisions[1:], 2):
                key = f"site_{rank}"
                landmarks[key] = snapshot(out, key, pt, config, context)
        landmark_overlap(out, landmarks)
        write_points("candidate_path.tsv", seq)
        by_frame = defaultdict(list)
        for pt in points:
            by_frame[pt.frame].append(pt)
        main = {pt.frame: pt for pt in seq}
        series = []
        for i, t in zip(self.frames, self.times):
            group = by_frame[i]
            row = main.get(i)
            series.append(
                (
                    i,
                    t,
                    len(group),
                    max((g.sites for g in group), default=0),
                    max((g.closed for g in group), default=0),
                    row.sites if row else 0,
                    row.closed if row else 0,
                    row.waters if row else 0,
                )
            )
        table(
            out / "embryo_timeseries.tsv",
            [
                "frame",
                "time_ps",
                "components",
                "max_sites",
                "max_closed",
                "path_sites",
                "path_closed",
                "path_waters",
            ],
            series,
        )
        (out / "nucleus_site.json").write_text(
            json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf8"
        )
        if config.output.make_plots and series:
            plot_path(out, series, summary)
        return summary


def table(path, header, rows):
    with path.open("w", encoding="utf8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def _samples():
    return array("i")


def framework_indices(context):
    ids = (
        context.oxygen_atoms.indices
        if context.oxygen_atoms is not None
        else context.extxyz_oxygen_indices
    )
    if context.bromide_atoms is not None:
        ids = np.concatenate([ids, context.bromide_atoms.indices])
    return ids


def replay(config, context, index):
    from .trajectory import read_frame
    from .runner import analyze_frame_payload, make_frame_payload

    return analyze_frame_payload(make_frame_payload(read_frame(context, index)), config)


def snapshot(out, key, pt, config, context):
    """Replay only landmark frames; retain no trajectory-sized coordinate history."""
    from .output import format_pdb_atom_line

    frame = replay(config, context, pt.frame)
    comp = components(frame, config.nucleation.shell_closure)[pt.component]
    if comp.point.waters != pt.waters or comp.point.closed != pt.closed:
        raise RuntimeError("Nucleus landmark did not reproduce on replay")
    center = np.array([pt.x_A, pt.y_A, pt.z_A])
    water_ids = (
        context.oxygen_atoms.indices
        if context.oxygen_atoms is not None
        else context.extxyz_oxygen_indices
    )
    guest_ids = (
        context.guest_atoms.indices
        if context.guest_atoms is not None
        else context.extxyz_guest_indices
    )
    grouping = context.guest_grouping

    def atoms(g):
        if grouping is None:
            return [int(guest_ids[g]) + 1]
        selection = grouping.order[grouping.offsets[g] : grouping.offsets[g + 1]]
        return (guest_ids[selection] + 1).tolist()

    def node_id(v):
        if v < len(water_ids):
            return int(water_ids[v]) + 1
        return int(context.bromide_atoms.indices[v - len(water_ids)]) + 1

    oxygen = sorted(comp.waters)
    br = sorted({v for c in comp.members for v in c.nodes if v >= len(water_ids)})
    sites = sorted(comp.guests)
    with (out / f"{key}.ndx").open("w") as handle:
        for name, ids in [
            ("water_O", list(map(node_id, oxygen))),
            ("guest_selection", [a for g in sites for a in atoms(g)]),
            ("framework_Br", list(map(node_id, br))),
        ]:
            if ids:
                handle.write(f"[ {name} ]\n")
                for k in range(0, len(ids), 15):
                    handle.write(" ".join(map(str, ids[k : k + 15])) + "\n")
    rows = []
    for c in comp.members:
        guest = (
            c.occupant_ids
            if c.occupant_ids is not None
            else (() if c.guest_id < 0 else (c.guest_id,))
        )
        rows.append(
            (
                pt.frame,
                pt.time_ps,
                c.cage_type,
                c.status,
                c.closure,
                len(c.rings),
                *c.center,
                ",".join(map(str, guest)),
                ",".join(str(a) for g in guest for a in atoms(g)),
                ",".join(str(node_id(v)) for v in c.nodes),
            )
        )
    table(
        out / f"{key}_members.tsv",
        [
            "frame",
            "time_ps",
            "type",
            "status",
            "closure",
            "faces",
            "x_A",
            "y_A",
            "z_A",
            "site_ids_0based",
            "guest_atoms_1based",
            "framework_atoms_1based",
        ],
        rows,
    )
    ids = oxygen + br
    xyz = np.vstack([frame.oxygen_positions[ids], frame.guest_positions[sites]])
    coords = center + pbc_delta(xyz - center, frame.box)
    serial = {v: i + 1 for i, v in enumerate(ids)}
    edges = sorted({tuple(sorted(e)) for c in comp.members for e in c.edges})
    with (out / f"{key}.pdb").open("w") as handle:
        handle.write(
            f"REMARK frame {pt.frame} time_ps {pt.time_ps} | water O, Br and guest site proxies only\n"
        )
        for i, pos in enumerate(coords):
            element, res = (
                ("O", "SOL")
                if i < len(oxygen)
                else ("Br", "BR") if i < len(ids) else ("C", "GST")
            )
            handle.write(
                format_pdb_atom_line(
                    i + 1, element, res, i + 1, element, pos, 1.0, 0.0, True
                )
            )
        for a, b in edges:
            handle.write(f"CONECT{serial[a]:5d}{serial[b]:5d}\n")
        handle.write("END\n")
    return comp.waters, comp.guests


def landmark_overlap(out, landmarks):
    """Different track IDs do not imply independent nucleation sites."""

    def rows():
        for a, b in combinations(landmarks, 2):
            w1, g1 = landmarks[a]
            w2, g2 = landmarks[b]
            shared = len(w1 & w2)
            yield a, b, len(w1), len(w2), shared, shared / max(1, len(w1 | w2)), len(
                g1 & g2
            )

    table(
        out / "landmark_overlap.tsv",
        [
            "a",
            "b",
            "waters_a",
            "waters_b",
            "common_waters",
            "water_jaccard",
            "common_guest_sites",
        ],
        rows(),
    )


def hop_landmark(out, config, context, index, core):
    """Recover oxygen identities of the weighted HOP maximum at its onset."""
    from .neighbor import build_oo_graph

    frame = replay(config, context, index)
    prob = frame.hop_result.probabilities.P_hyd_total
    xyz = frame.oxygen_positions[: len(prob)]
    graph = build_oo_graph(xyz, frame.box, config.hop.oo_cutoff)
    unseen = set(np.flatnonzero(prob > config.hop.pc_hyd).tolist())
    score = 0.0
    best = []
    for seed in sorted(unseen):
        if seed not in unseen:
            continue
        unseen.remove(seed)
        queue = [seed]
        total = 0.0
        for i in queue:
            total += float(prob[i])
            for j in graph.indices[graph.indptr[i] : graph.indptr[i + 1]]:
                if j in unseen:
                    unseen.remove(j)
                    queue.append(int(j))
        if total > score:
            best, score = queue, total
    if not np.isclose(frame.hop_result.stats.Nmax_hyd, score):
        raise RuntimeError("Could not reproduce the weighted HOP maximum")
    atoms = (framework_indices(context)[best] + 1).tolist()
    shared = set(core["framework_atoms_1based"]) & set(atoms) if core else set()
    table(
        out / "hop_onset_waters.tsv",
        ["atom_1based", "P_hyd", "x_A", "y_A", "z_A", "in_recurring_core"],
        ((atom, prob[v], *xyz[v], int(atom in shared)) for atom, v in zip(atoms, best)),
    )
    return dict(
        frame=index,
        time_ps=float(frame.time_ps),
        weighted_size=score,
        waters=len(best),
        common_with_recurring_core=len(shared) if core else None,
    )


def plot_path(out,series,summary):
    from .figures import nucleus
    nucleus(out/'nucleus_path.png',series,summary)
