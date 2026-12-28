"""Initial-state control and reversible guest-site pathway statistics."""

from dataclasses import replace
from collections import Counter
from pathlib import Path
import json

import numpy as np

from .config import COMPLETE_TYPES
from .embryo import components, table
from .output_layout import NUCLEATION


def time_warning(trajectory, context):
    """Nonblocking check for structural runs; no external MD tools required."""
    if context.universe is None or not trajectory.traj:
        return ""
    mdp = Path(trajectory.traj).with_suffix(".mdp")
    if not mdp.is_file():
        return ""
    from .committor import read_mdp

    try:
        step = float(read_mdp(mdp)["dt"])
        tr = context.universe.trajectory
        first = tr[0]
        t0, s0 = float(first.time), first.data.get("step")
        last = tr[-1]
        s1 = last.data.get("step")
        if s0 is not None and s1 is not None and s1 > s0:
            actual = (last.time - t0) / (s1 - s0)
            if not np.isclose(step, actual, rtol=1e-4):
                return (
                    f"XTC time/step is {actual:g} ps but {mdp.name} specifies {step:g} ps. "
                    "Check the production files before shooting."
                )
    except (OSError, KeyError, ValueError):
        pass
    return ""


def resolve_selections(config):
    """Restrict shortcut guesses to known residue names; do not infer ions."""
    from .trajectory import is_extxyz_input, load_universe

    t = config.trajectory
    if not t.infer_selections or is_extxyz_input(t):
        return config
    u = load_universe(t)
    try:
        if t.water_selection == "resname SOL" and t.oxygen_selection == "name OW":
            water = "resname SOL HOH WAT TIP3 TIP4 TIP4P"
            if len(u.select_atoms(water)):
                t = replace(t, water_selection=water, oxygen_selection="name OW O OH2")
        if not t.guest_selection and not t.guest_sites and not t.framework_br:
            known = set(u.residues.resnames) & {
                "CH4",
                "THF",
                "CP",
                "CO2",
                "Me",
                "CYC5",
                "C5H10",
            }
            if known:
                t = replace(t, guest_selection="resname " + " ".join(sorted(known)))
            elif not config.runtime.quiet:
                print(
                    "No recognized guest residues; reporting unmatched closed cages only."
                )
    finally:
        u.trajectory.close()
    return replace(config, trajectory=replace(t, infer_selections=False))


def check_template(config, context):
    """Check the source beginning, never just the selected analysis window."""
    from .runner import analyze_frame_payload, make_frame_payload
    from .trajectory import read_frame

    nuc = config.nucleation
    if not config.run_hop or not nuc.enabled:
        return config
    forced = nuc.template
    observations = []
    seeded = forced == "present"
    if forced == "auto":
        probe = replace(
            config,
            find_cages=True,
            cage=replace(config.cage, search="water"),
            nucleation=replace(nuc, nucleus_path=True),
        )
        length = (
            len(context.extxyz_reader)
            if context.extxyz_reader is not None
            else len(context.universe.trajectory)
        )
        for index in range(min(3, length)):
            data = read_frame(context, index)
            f = analyze_frame_payload(make_frame_payload(data), probe)
            largest = max(
                components(f, 0.0), key=lambda c: c.point.closed, default=None
            )
            n = largest.point.closed if largest else 0
            observations.append(n)
            if n < 8:
                break
            if index == 0:
                original = largest.waters
            elif len(original & largest.waters) < 0.5 * len(original):
                break
        else:
            seeded = True
    msg = ""
    if seeded:
        msg = (
            "Template specified by user."
            if forced == "present"
            else f"Pre-existing hydrate indicated: initial largest connected domains {observations} closed cages."
        )
        msg += " Skipping spontaneous nucleation; growth and loss remain enabled."
        if not config.runtime.quiet:
            print(msg)
    control = dict(
        policy=forced,
        skipped=seeded,
        initial_domains=observations,
        reason=msg
        or (
            "Template screening overridden"
            if forced == "absent"
            else "No persistent initial domain above screening threshold"
        ),
        criterion=">=8 face-connected complete cages at each of the first up to 3 source frames, retaining >=50% of initial waters",
    )
    directory = Path(config.output.outdir) / NUCLEATION
    directory.mkdir(exist_ok=True, parents=True)
    (directory / "template_check.json").write_text(json.dumps(control, indent=2) + "\n")
    if seeded:
        return replace(
            config,
            nucleation=replace(
                nuc, enabled=False, nucleus_path=False, template_message=msg
            ),
        )
    return config


STATES = ("Unassigned", "Incipient", "Partial", "Half", "Open", "Distorted", "Closed")


def state(name):
    if name in COMPLETE_TYPES:
        return 6
    if name.startswith("half_"):
        return 3
    return {"incipient_cage": 1, "open_cage": 4, "distorted_cage": 5}.get(name, 2)


class SiteFlux:
    """Raw frame-to-frame guest-site changes, not a free energy or rate model."""

    def __init__(self):
        from .lifetimes import ClosedRuns

        self.closed_runs = ClosedRuns()
        self.previous = None
        self.last_types = None
        self.type_counts = Counter()
        self.transitions = np.zeros((len(STATES), len(STATES)), dtype=np.int64)
        self.rows = []

    def update(self, frame):
        self.closed_runs.update(frame)
        r = frame.cage_result
        values = np.zeros(r.n_guest, dtype=np.int64)
        kinds = ["Unassigned"] * r.n_guest
        for c in r.cages:
            for g in c.occupant_ids or (c.guest_id,):
                if g >= 0:
                    category = state(c.cage_type)
                    if category > values[g]:
                        values[g] = category
                        kinds[g] = c.cage_type
        if self.last_types is not None:
            self.type_counts.update(
                (a, b) for a, b in zip(self.last_types, kinds) if a != b
            )
        self.last_types = kinds
        formed = lost = 0
        if self.previous is not None:
            n = len(STATES)
            counts = np.bincount(self.previous * n + values, minlength=n * n).reshape(
                n, n
            )
            np.fill_diagonal(counts, 0)
            self.transitions += counts
            formed = int(counts[:-1, -1].sum())
            lost = int(counts[-1, :-1].sum())
        self.previous = values
        self.rows.append(
            (
                frame.frame_index,
                frame.time_ps,
                formed,
                lost,
                int(np.count_nonzero(values == 6)),
            )
        )

    def write(self, config):
        self.closed_runs.write(Path(config.output.outdir) / "03_tracking", config)
        if self.previous is None or not len(self.previous):
            return
        folder = Path(config.output.cage_stat_path).parent
        duration = (self.rows[-1][1] - self.rows[0][1]) / 1000 if self.rows else 0.0
        table(
            folder / "site_transition_frequency.tsv",
            ["from_type", "to_type", "count", "rate_per_ns"],
            (
                (a, b, n, n / duration if duration > 0 else float("nan"))
                for (a, b), n in self.type_counts.most_common()
            ),
        )
        table(
            folder / "site_flux.tsv",
            ["frame", "time_ps", "to_closed", "from_closed", "closed_sites"],
            self.rows,
        )
        table(
            folder / "site_transitions.tsv",
            ["from", "to", "count"],
            (
                (STATES[i], STATES[j], int(self.transitions[i, j]))
                for i, j in zip(*np.nonzero(self.transitions))
            ),
        )
        if config.output.make_plots and len(self.rows) > 1:
            from .figures import flux_plot

            if not config.tracking.enabled and self.type_counts:
                from .pathway_plot import draw

                draw(
                    self.type_counts,
                    duration,
                    config.output.path("cage_transition_pathways.png", "08_plots"),
                    "guest sites",
                )

            flux_plot(
                self.rows,
                self.transitions,
                STATES,
                config.output.path("site_pathways.png", "08_plots"),
            )
