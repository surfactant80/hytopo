from __future__ import annotations

"""One-page HTML summary report and output manifest.

The report is a single self-contained file: plots are embedded as base64 PNGs
and every number is read back from the tables that were just written, so the
page can be shared as-is.  The raw data stays in the categorised directories.
"""

from html import escape
import base64
import os
import time
from typing import Any, Optional

import numpy as np

from .output_layout import CATEGORY_ORDER, CATEGORY_TITLES
from .visualize import get_column, load_table


def _read_png_base64(path: Optional[str]) -> Optional[str]:
    if not path or not os.path.exists(path):
        return None

    try:
        with open(path, "rb") as handle:
            return base64.b64encode(handle.read()).decode("ascii")
    except OSError:
        return None


def _table_rows(path: Optional[str], limit: int = 40):
    if not path or not os.path.exists(path):
        return [], np.empty((0, 0))

    try:
        return load_table(path)
    except Exception:
        return [], np.empty((0, 0))


def _format_number(value: float, digits: int = 3) -> str:
    if value is None or not np.isfinite(value):
        return "-"
    return f"{value:.{digits}f}"


def _plot_phase(path, phase_path):
    from .figures import phase

    names, data = _table_rows(phase_path)
    if data.size and "time_ps" in names:
        return phase(names, data, path)


def _plot_nucleation(path, nucleation_path, result):
    from .figures import hop

    names, data = _table_rows(nucleation_path)
    if data.size and "time" in names:
        return hop(names, data, path, result)


def _cage_table(cage_stat_path: str) -> tuple[list[str], list[list[str]]]:
    names, data = _table_rows(cage_stat_path)

    if data.size == 0:
        return [], []

    last = data[-1]
    skip = {
        "frame",
        "n_oxygen",
        "n_guest",
        "br_containing",
        "complete_total",
        "partial_total",
    }
    show_empty = "empty_total" in names
    by_name = dict(zip(names, last))
    rows = []

    for index, name in enumerate(names):
        if name in skip or name.startswith("empty_"):
            continue

        value = float(last[index])

        if name != "total" and value <= 0:
            continue

        row = [name, f"{int(round(value))}"]
        if show_empty:
            row.append(str(int(by_name.get("empty_" + name, 0))))
        rows.append(row)

    rows.sort(key=lambda item: int(item[1]), reverse=True)
    header = ["Cage type", "Count (last frame)"]
    if show_empty:
        header.append("No selected guest")
    return header, rows


def _lifetime_table(lifetime_path: str) -> tuple[list[str], list[list[str]]]:
    if not os.path.exists(lifetime_path):
        return [], []

    # load_table only returns numeric columns; lifetimes are read directly.
    buckets: dict[str, list[float]] = {}
    header: list[str] = []

    with open(lifetime_path, "r", encoding="utf-8") as handle:
        for line in handle:
            stripped = line.strip()

            if not stripped or stripped.startswith("#"):
                continue

            if not header:
                header = stripped.split("\t")
                continue

            parts = stripped.split("\t")

            if len(parts) != len(header):
                continue

            row = dict(zip(header, parts))

            try:
                lifetime = float(row.get("lifetime_time", "nan"))
            except ValueError:
                continue

            if np.isfinite(lifetime):
                buckets.setdefault(row.get("dominant_type", "other"), []).append(
                    lifetime
                )

    rows = []

    for cage_type, values in sorted(buckets.items(), key=lambda item: -len(item[1])):
        rows.append(
            [
                cage_type,
                str(len(values)),
                f"{np.mean(values):.2f}",
                f"{np.max(values):.2f}",
            ]
        )

    return [
        "Dominant cage type",
        "Tracks",
        "Mean observed span (ps)",
        "Max observed span (ps)",
    ], rows


def _file_tree(outdir: str) -> str:
    lines = []

    for category in CATEGORY_ORDER:
        directory = os.path.join(outdir, category)

        if not os.path.isdir(directory):
            continue

        entries = sorted(
            name for name in os.listdir(directory) if not name.startswith(".")
        )

        if not entries:
            continue

        lines.append(f"<h4>{category} &mdash; {CATEGORY_TITLES[category]}</h4>")
        lines.append("<ul>")

        for name in entries[:60]:
            size = os.path.getsize(os.path.join(directory, name))
            lines.append(
                f"<li><code>{category}/{escape(name)}</code> &middot; {size:,} B</li>"
            )

        if len(entries) > 60:
            lines.append(f"<li>{len(entries) - 60} more files</li>")

        lines.append("</ul>")

    return "\n".join(lines)


def _html_table(header: list[str], rows: list[list[str]]) -> str:
    if not header:
        return "<p class='muted'>No data.</p>"

    head = "".join(f"<th>{cell}</th>" for cell in header)
    body = "".join(
        "<tr>" + "".join(f"<td>{escape(str(cell))}</td>" for cell in row) + "</tr>"
        for row in rows
    )

    return f"<table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table>"


def _cage_quality_section(outdir: str) -> tuple[str, str]:
    """Mean sphericity per cage type and guest escape/recapture counts."""
    quality_path = os.path.join(outdir, "03_tracking", "cage_quality.dat")
    events_path = os.path.join(outdir, "03_tracking", "guest_events.dat")

    quality_rows: list[list[str]] = []
    buckets: dict[str, list[float]] = {}

    if os.path.exists(quality_path):
        header = None

        with open(quality_path, "r", encoding="utf-8") as handle:
            for line in handle:
                stripped = line.strip()

                if not stripped or stripped.startswith("#"):
                    continue

                if header is None:
                    header = stripped.split("\t")
                    continue

                parts = stripped.split("\t")

                if len(parts) != len(header):
                    continue

                row = dict(zip(header, parts))

                try:
                    buckets.setdefault(row["cage_type"], []).append(
                        float(row["sphericity"])
                    )
                    buckets.setdefault(row["cage_type"] + "#radius", []).append(
                        float(row["radius_mean"])
                    )
                except (KeyError, ValueError):
                    continue

    for cage_type, values in sorted(buckets.items(), key=lambda item: -len(item[1])):
        if cage_type.endswith("#radius"):
            continue
        radii = buckets.get(cage_type + "#radius", [])
        quality_rows.append(
            [
                cage_type,
                str(len(values)),
                f"{np.mean(values):.3f}",
                f"{np.mean(radii):.2f}" if radii else "-",
            ]
        )

    escape = 0
    recapture = 0

    if os.path.exists(events_path):
        with open(events_path, "r", encoding="utf-8") as handle:
            for line in handle:
                if line.startswith("#") or line.startswith("frame"):
                    continue
                parts = line.split("\t")
                if len(parts) < 4:
                    continue
                if parts[3] == "escape":
                    escape += 1
                elif parts[3] == "recapture":
                    recapture += 1

    quality_table = _html_table(
        ["Cage type", "Observations", "Mean sphericity", "Mean radius (Å)"],
        quality_rows[:12],
    )

    summary = (
        f"<p class='note'>Guest escape events: <b>{escape}</b> &middot; "
        f"recapture events: <b>{recapture}</b> (a cage reforming around the same "
        "guest within a few frames).</p>"
    )

    return quality_table, summary


def generate_html_report(
    config: Any,
    tracker: Optional[Any] = None,
    nucleation_res: Optional[Any] = None,
    phase_tracker: Optional[Any] = None,
    total_frames: int = 0,
    elapsed_time: float = 0.0,
) -> Optional[str]:
    """Write ``report.html`` and the output manifest; return the report path."""
    outdir = config.output.outdir
    os.makedirs(outdir, exist_ok=True)

    plot_dir = os.path.join(outdir, "08_plots")
    os.makedirs(plot_dir, exist_ok=True)

    from .output_layout import NUCLEATION

    plotting = config.output.make_plots
    phase_png = (
        _plot_phase(
            os.path.join(plot_dir, "hydrate_phase_domains.png"),
            config.output.path("hydrate_phase_timeseries.dat"),
        )
        if plotting and phase_tracker
        else None
    )
    nucleation_png = (
        _plot_nucleation(
            os.path.join(plot_dir, "nucleation.png"),
            config.output.path(config.nucleation.timeseries_name, NUCLEATION),
            nucleation_res,
        )
        if plotting and nucleation_res and config.nucleation.write_timeseries
        else None
    )
    images = [
        (
            "Water classification, order and weighted cluster size",
            os.path.join(plot_dir, "hydrate_timeseries.png"),
        ),
        (
            "Cage population by type",
            os.path.join(plot_dir, "cage_counts.png") if config.find_cages else None,
        ),
        ("Phase confidence, domain size and interface fraction", phase_png),
        (
            "Global HOP screening: a weighted size threshold, not a critical nucleus",
            nucleation_png,
        ),
        (
            "Transitions between tracked states",
            (
                os.path.join(plot_dir, "cage_transition_network.png")
                if tracker and (tracker.transitions or tracker.environment_transitions)
                else None
            ),
        ),
        (
            "Guest-site changes between saved samples. Entry is positive, exit negative. These counts include flicker; they are not reaction rates.",
            (
                os.path.join(plot_dir, "site_pathways.png")
                if config.find_cages
                and total_frames > 1
                and (config.trajectory.guest_selection or config.trajectory.guest_sites)
                else None
            ),
        ),
    ]
    images.append(
        (
            ("Tracked transitions" if tracker else "Guest-site transitions")
            + ". Each band starts in its source colour and points to its destination. Width shows count. Paired values are observed frequencies per ns, not rate constants.",
            (
                os.path.join(plot_dir, "cage_transition_pathways.png")
                if config.find_cages and total_frames > 1
                else None
            ),
        )
    )
    cards = []
    message = config.nucleation.template_message
    names, data = _table_rows(config.output.timeseries_path)
    overview = ""
    if len(data):
        first, last = dict(zip(names, data[0])), dict(zip(names, data[-1]))
        cards.append(
            ("Time range", f"{first['Time(ps)']/1000:g}–{last['Time(ps)']/1000:g} ns")
        )
        if config.run_hop:
            cards.append(
                (
                    "Hydrate-like waters",
                    f"{first['H_total']:.1%} → {last['H_total']:.1%}",
                )
            )
        if config.find_cages:
            from .config import COMPLETE_TYPES

            start, end = [
                int(sum(row.get(k, 0) for k in COMPLETE_TYPES)) for row in (first, last)
            ]
            cards.append(("Closed cages", f"{start} → {end}"))
            overview = f"Closed-cage change: {end-start:+d}. Counts include unmatched cages; a count difference is not a kinetic rate."
    if message:
        cards.append(("Initial state", "Pre-existing hydrate"))
    if phase_tracker is not None and phase_tracker.points:
        last = phase_tracker.points[-1]
        cards.append(("Dominant phase", phase_tracker.dominant_phase.upper()))
        cards.append(("Confidence (last frame)", _format_number(last.confidence)))
        cards.append(("Domain size (cages)", str(last.domain_size)))
        cards.append(("Domain radius (A)", _format_number(last.domain_radius, 1)))
        cards.append(("Outside domain", _format_number(last.interface_fraction)))

    if nucleation_res is not None:
        status = "detected" if nucleation_res.nucleated else "not detected"

        if nucleation_res.nucleated:
            cards.append(
                (
                    "Global HOP threshold",
                    f"{status} @ {nucleation_res.nucleation_time:.0f} ps",
                )
            )
        else:
            cards.append(("Global HOP threshold", status))

    if tracker is not None and tracker.tracks:
        cards.append(("Tracked cages", str(len(tracker.tracks))))

    cards.append(("Frames analysed", str(total_frames)))
    cards.append(("Analysis time", f"{elapsed_time:.1f} s"))

    cage_header, cage_rows = (
        _cage_table(config.output.cage_stat_path) if config.find_cages else ([], [])
    )
    water_search = config.cage.search != "guest"
    cage_method = (
        "Trivalent water-ring assembly with edge and Euler closure checks. "
        f"Closed occupancy: selected centres inside the face planes within {config.cage.occupancy_radius:g} Å. "
        "Auto mode also classifies incomplete shells at unmatched selected sites unless complete-only."
        if water_search
        else "Guest-centred ring assembly by beam search with Euler and connectivity checks."
    )
    lifetime_header, lifetime_rows = (
        _lifetime_table(config.output.path(config.tracking.lifetime_name))
        if tracker
        else ([], [])
    )

    quality_table, quality_summary = (
        _cage_quality_section(outdir) if tracker else ("", "")
    )

    phase_transitions = []

    if phase_tracker is not None:
        for transition in phase_tracker.transitions:
            phase_transitions.append(
                [
                    str(transition.frame),
                    _format_number(transition.time_ps, 1),
                    transition.from_phase,
                    transition.to_phase,
                    _format_number(transition.confidence),
                ]
            )

    path_note = f"<p class='notice'>{escape(message)}</p>" if message else ""
    site = getattr(nucleation_res, "path_summary", None)
    if site:
        path_note = (
            f"<p>Local embryo analysis: {site['status']}. {site['interpretation']}</p>"
        )
        core = site.get("first_recurring_core")
        if core:
            path_note += (
                f"<p>First recurrent {core['type']} framework: frame {core['frame']}, "
                f"{core['time_ps']/1000:.3f} ns. Exact water membership recovered in "
                f"{100*core['window_fraction']:.1f}% of the {site['horizon_ps']/1000:g} ns window.</p>"
            )
        if "frame" in site:
            cards.append(("Local growth candidate", f"{site['time_ps']/1000:.3f} ns"))
            xyz = ", ".join(f"{x:.2f}" for x in site["center_A"])
            path_note += (
                f"<p>Frame {site['frame']}, centre ({xyz}) Å. "
                f"{site['closed']} closed + {site['partial']} partial; {site['waters']} waters. "
                "See 05_nucleation for members, snapshots and threshold sensitivity.</p>"
            )
        if config.output.make_plots:
            png = _read_png_base64(
                os.path.join(outdir, "05_nucleation", "nucleus_path.png")
            )
            if png:
                path_note += f"<figure><img src='data:image/png;base64,{png}' alt='Embryo lineage'></figure>"
    from .lifetimes import sampling_summary

    obs = sampling_summary(config)
    sampling_note = ""
    if obs and obs["runs"]:
        spacing = (
            f"{obs['median_dt_ps']:g} ps"
            if obs["median_dt_ps"] is not None
            else "unavailable"
        )
        sampling_note = (
            f"<p class='notice'>Median sample interval: {spacing}. "
            f"{obs['single_sample']:,} of {obs['runs']:,} exact closed-cage runs "
            f"({obs['single_sample']/obs['runs']:.1%}) appear only once; {obs['boundary']:,} touch a boundary. "
            "Single detections are unresolved, not zero lifetimes. See 03_tracking/closed_cage_runs.tsv for conditional bounds.</p>"
        )
        if plotting and len(obs.get("persistence", [])) >= 2:
            png = _read_png_base64(os.path.join(plot_dir, "cage_persistence.png"))
            if png:
                sampling_note += f"<figure><img src='data:image/png;base64,{png}' alt='Sampling sensitivity'/><figcaption>Continuous and endpoint persistence, and loss of detected runs if sampled more sparsely. The missing fraction is relative to the current trajectory only.</figcaption></figure>"
    image_blocks = []

    for title, path in images:
        encoded = _read_png_base64(path) if plotting else None

        if encoded:
            image_blocks.append(
                f"<figure><img src='data:image/png;base64,{encoded}' alt='{title}'/>"
                f"<figcaption>{title}</figcaption></figure>"
            )
        else:
            image_blocks.append("")

    card_html = "".join(
        f"<div class='card'><div class='k'>{label}</div><div class='v'>{value}</div></div>"
        for label, value in cards
    )

    generated = time.strftime("%Y-%m-%d %H:%M:%S")
    from .summary import overview

    _, chinese = overview(
        config, nucleation_res, phase_tracker, tracker, total_frames, elapsed_time
    )
    zh = escape(chinese).replace("## ", "").replace("# ", "").replace("`", "")
    top_name = escape(os.path.basename(str(config.trajectory.top)))

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<meta name="viewport" content="width=device-width, initial-scale=1"/>
<title>hytopo report &mdash; {top_name}</title>
<style>
:root {{ color-scheme: light; }}
body {{ margin: 0; padding: 28px; background: #f6f8fb; color: #16202e;
       font-family: "Segoe UI", "Helvetica Neue", Arial, sans-serif; line-height: 1.45; }}
h1 {{ font-size: 22px; margin: 0 0 4px; }}
h2 {{ font-size: 16px; margin: 30px 0 10px; padding-bottom: 5px;
      border-bottom: 2px solid #dbe4f0; }}
h4 {{ font-size: 13px; margin: 14px 0 4px; color: #334155; }}
.sub {{ color: #64748b; font-size: 13px; }}
.cards {{ display: flex; flex-wrap: wrap; gap: 10px; margin: 16px 0 4px; }}
.card {{ flex: 1 1 150px; background: #fff; border: 1px solid #e2e8f0; border-radius: 10px;
         padding: 10px 12px; }}
.card .k {{ font-size: 11px; text-transform: uppercase; letter-spacing: .06em; color: #64748b; }}
.card .v {{ font-size: 19px; font-weight: 650; margin-top: 2px; }}
figure {{ margin: 12px 0; background: #fff; border: 1px solid #e2e8f0; border-radius: 10px;
          padding: 10px; }}
figure img {{ width: 100%; height: auto; display: block; }}
figcaption {{ font-size: 12px; color: #64748b; margin-top: 6px; text-align: center; }}
table {{ border-collapse: collapse; width: 100%; background: #fff; font-size: 13px;
         border: 1px solid #e2e8f0; border-radius: 8px; overflow: hidden; }}
th, td {{ padding: 6px 10px; border-bottom: 1px solid #eef2f7; text-align: left; }}
th {{ background: #eef3fa; font-weight: 600; }}
tr:last-child td {{ border-bottom: none; }}
code {{ font-size: 12px; }}
ul {{ margin: 2px 0 8px; padding-left: 20px; font-size: 12px; color: #475569; }}
.muted {{ color: #94a3b8; font-size: 13px; }}
.note {{ font-size: 12px; color: #64748b; }}
body {{ max-width:1040px; margin:0 auto; padding:32px; color:#182d39; background:#fafbfb; font-family:system-ui,sans-serif; }}
h1 {{font-size:29px;letter-spacing:-.7px}} h2 {{border-color:#86ada8;font-size:19px}} .card {{border-radius:4px;border-top:3px solid #3B6E9E}} .card .v {{font-size:17px}}
.notice {{padding:14px 18px;background:#eef5f3;border-left:4px solid #427b6b}} nav {{margin:15px 0;display:flex;gap:15px;flex-wrap:wrap}} a {{color:#245a81}} figure, table {{break-inside:avoid}} summary {{cursor:pointer}} .note,figcaption {{font-size:13px;color:#405662}} td:not(:first-child) {{font-variant-numeric:tabular-nums}} @media print {{body {{background:white;padding:0}} nav {{display:none}}}}
</style>
</head>
<body>
<h1>HyTopo · Hydrate evolution</h1>
<div class="sub">{top_name} &middot; generated {generated} &middot; <a href="https://doi.org/10.1021/acs.energyfuels.6c04935">Cite HyTopo · Energy &amp; Fuels</a></div>

<nav><a href="#time">Time evolution</a><a href="#path">Formation &amp; loss</a><a href="#nuc">Nucleation</a><a href="#types">Cage counts</a><a href="#files">Data</a></nav>
<div class="cards">{card_html}</div>
<details open><summary>中文结果摘要</summary><pre style="white-space:pre-wrap;line-height:1.65;font-family:inherit">{zh}</pre></details>
<p class="notice">{escape(message or 'Local growth markers and global order thresholds are not committor estimates.')} {overview}</p>

<h2 id="time">1. Time evolution</h2>
{''.join(block for block in image_blocks[:2])}

<h2 id="path">Formation and loss of closed cages</h2>
{image_blocks[6]}
{image_blocks[5] or '<p class="note">No guest-site plot available for this selection.</p>'}
{image_blocks[4]}
<details {"open" if phase_tracker else ""}><summary>2. Hydrate phase and crystal domains</summary>
<p class="note">Phase is assigned from the cage-centre spatial association:
cages are linked when they share a validated face, the largest connected
component is the crystal domain, and the composition is taken over that domain.
Cages outside the domain are reported as interface / amorphous.</p>
{image_blocks[2] or '<p class="muted">No phase plot for this run.</p>'}</details>

<h2 id="nuc">3. Nucleation</h2>
{path_note}
{image_blocks[3] if len(image_blocks) > 3 else '<p class="muted">No nucleation data.</p>'}

<h2 id="types">4. Cage population (last frame)</h2>
{_html_table(cage_header, cage_rows)}

{sampling_note}
<details {"open" if tracker else ""}><summary>5–6. Observed track spans, quality and exchange</summary>
{_html_table(lifetime_header, lifetime_rows)}

<h2>6. Cage shape quality and guest exchange</h2>
{quality_summary}
{quality_table}</details>

<h2>7. Confirmed phase transitions</h2>
{_html_table(["Frame", "Time (ps)", "From", "To", "Confidence"], phase_transitions)}

<h2 id="files">8. Output files</h2>
<p class="note">Raw data is kept in the categorised directories below.
Tables are tab separated with <code>#</code> comment lines and one header line.</p>
<details><summary>Show files and sizes</summary>{_file_tree(outdir)}</details>

<h2>9. Method notes</h2>
<ul>
<li>Guest: one molecule per centre (residue grouping with topology, covalent-bond
grouping without), see <code>-guest-grouping</code>.</li>
<li>HOP: local orientational order with a smoothed six-phase probability spectrum.</li>
<li>Cage: {cage_method}</li>
<li>Phase: cage-centre lattice coherence, domain size and interface fraction.</li>
</ul>
</body>
</html>
"""

    report_path = os.path.join(outdir, "report.html")

    with open(report_path, "w", encoding="utf-8") as handle:
        handle.write(html)

    write_manifest(config, outdir, total_frames, elapsed_time)
    return report_path


def write_manifest(
    config: Any,
    outdir: str,
    total_frames: int = 0,
    elapsed_time: float = 0.0,
) -> str:
    lines = [
        "hytopo output",
        "=============",
        f"top            : {config.trajectory.top}",
        f"traj           : {config.trajectory.traj or '(topology only)'}",
        f"frames analysed: {total_frames}",
        f"wall time      : {elapsed_time:.2f} s",
        f"generated      : {time.strftime('%Y-%m-%d %H:%M:%S')}",
        "",
        "Output layout (all tables are tab separated, '#' marks comments):",
        "",
    ]

    for category in CATEGORY_ORDER:
        directory = os.path.join(outdir, category)
        lines.append(f"  {category}/  - {CATEGORY_TITLES[category]}")

        if not os.path.isdir(directory):
            continue

        for name in sorted(os.listdir(directory)):
            if name.startswith("."):
                continue
            lines.append(f"      {name}")

        lines.append("")

    lines.extend(
        [
            "start here: report.html",
            "",
        ]
    )

    path = os.path.join(outdir, "README.txt")

    with open(path, "w", encoding="utf-8") as handle:
        handle.write("\n".join(lines))

    return path
