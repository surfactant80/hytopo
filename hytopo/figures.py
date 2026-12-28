"""Publication figures: one visual scale per panel, physical time when available."""

import re
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from . import figstyle as fs

RED, BLUE, GREEN = fs.SERIES
GRAY = fs.NEUTRAL["mid"]
COLORS = [BLUE, RED, GREEN, fs.ACCENT["violet"], fs.ACCENT["gold"], GRAY]


def label(name):
    name = (
        name.replace("half_", "Half ")
        .replace("partial_", "Partial ")
        .replace("_cage", "")
        .replace("_", " ")
    )
    return re.sub(
        r"\^(\d+)",
        lambda m: m[1].translate(str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")),
        name,
    )


def panels(n, height=None):
    fs.set_style()
    fig, ax = plt.subplots(
        n, 1, figsize=(fs.COL_DOUBLE, (height or (48 * n + 8)) * fs.MM), squeeze=False
    )
    fig.subplots_adjust(
        left=0.132, right=0.973, top=1 - 0.068 / n, bottom=0.235 / n, hspace=0.50
    )
    for i, a in enumerate(ax[:, 0]):
        fs.boxed(a)
        a.margins(x=0.01, y=0.08)
        a.yaxis.set_major_locator(MaxNLocator(4))
        if n > 1:
            fs.add_panel_label(a, chr(97 + i), dx=-38, dy=4, fontsize=9)
    return fig, ax[:, 0]


def finish(fig, path):
    try:
        fs.save_figure(fig, str(path), dpi=400)
    finally:
        plt.close(fig)
    return str(path)


def lines(ax, x, curves, ylabel):
    for i, (title, y) in enumerate(curves):
        ax.plot(
            x,
            y,
            label=title,
            color=COLORS[i % len(COLORS)],
            lw=0.65 if len(x) > 300 else 1.1,
            linestyle="--" if i in (2, 5) else "-",
            marker="o" if len(x) == 1 else None,
        )
    ax.set_ylabel(ylabel)
    if curves:
        ax.legend(
            loc="lower left",
            bbox_to_anchor=(0.0, 1.012),
            ncol=min(6, len(curves)),
            fontsize=7.5,
            borderaxespad=0,
        )
    if len(x) == 1:
        ax.set_xticks(x)


def time_axis(ps):
    return (ps / 1000, "Time (ns)") if np.max(np.abs(ps)) >= 1000 else (ps, "Time (ps)")


def timeseries(names, data, path):
    d = dict(zip(names, data.T))
    x, xlabel = time_axis(d.get("Time(ps)", data[:, 0]))
    fig, axes = panels(3)
    for ax, keys, unit in zip(
        axes,
        [
            {
                "H_total": "Hydrate-like",
                "H_crys": "Crystalline",
                "H_pre": "Precursor",
                "Ice": "Ice",
            },
            {
                "Hyd_order": "Hydrate order",
                "O_total": "Total order",
                "Delta": "Difference",
            },
            {"Nmax_hyd": "Hydrate", "Nmax_ice": "Ice"},
        ],
        ["Water fraction", "Order parameter", "Weighted size"],
    ):
        lines(ax, x, [(title, d[k]) for k, title in keys.items() if k in d], unit)
    axes[-1].set_xlabel(xlabel)
    return finish(fig, path)


def cages(names, data, path, ps):
    from .config import COMPLETE_TYPES, CAGE_TYPES

    d = dict(zip(names, data.T))
    x, xlabel = time_axis(ps) if ps is not None else (data[:, 0], "Frame")
    fig, axes = panels(3)
    closed = sum((d[k] for k in COMPLETE_TYPES if k in d), np.zeros_like(x))
    curves = [("Complete", closed), ("Incomplete", d["total"] - closed)]
    if "empty_total" in d:
        curves.append(("Unmatched complete", d["empty_total"]))
    lines(axes[0], x, curves, "Cages / shells")
    for ax, complete, title in [
        (axes[1], True, "Complete"),
        (axes[2], False, "Incomplete"),
    ]:
        keys = [
            k
            for k in CAGE_TYPES
            if k in d and (k in COMPLETE_TYPES) == complete and d[k].max() > 0
        ]
        keys.sort(key=lambda k: -d[k].sum())
        series = [(label(k), d[k]) for k in keys[:4]]
        if len(keys) > 4:
            series.append(("Remaining", sum(d[k] for k in keys[4:])))
        if not series:
            series = [("None detected", np.zeros_like(x))]
        lines(ax, x, series, title)
    axes[-1].set_xlabel(xlabel)
    return finish(fig, path)


def phase(names, data, path):
    d = dict(zip(names, data.T))
    x, xlabel = time_axis(d["time_ps"])
    fig, axes = panels(3)
    for ax, key, name in zip(
        axes,
        ["confidence", "domain_size", "interface_fraction"],
        ["Phase confidence", "Largest domain (cages)", "Outside fraction"],
    ):
        lines(ax, x, [(name, d[key])], "Cages" if key == "domain_size" else "Fraction")
        if key != "domain_size":
            ax.set_ylim(-0.02, 1.02)
    axes[-1].set_xlabel(xlabel)
    return finish(fig, path)


def hop(names, data, path, result):
    d = dict(zip(names, data.T))
    x, xlabel = time_axis(d["time"])
    fig, (ax,) = panels(1, 68)
    lines(ax, x, [("Largest hydrate cluster", d["nmax_hyd"])], "Weighted size")
    ax.axhline(result.effective_threshold, color=GRAY, ls=":", lw=1, label="Threshold")
    if result.nucleated:
        t = result.nucleation_time / (1000 if "ns" in xlabel else 1)
        ax.axvline(t, color=RED, ls="--", lw=1, label=f"First qualified run ({t:g})")
    ax.legend(
        loc="lower left",
        bbox_to_anchor=(0, 1.01),
        ncol=3,
        borderaxespad=0,
        fontsize=7.5,
    )
    ax.set_xlabel(xlabel)
    return finish(fig, path)


def nucleus(path, series, summary):
    _, t, _, largest, _, sites, closed, waters = np.asarray(series).T
    t = t / 1000
    if "frame" not in summary:
        fig, (ax,) = panels(1, 65)
        lines(ax, t, [("Largest component", largest)], "Sites")
        ax.set_xlabel("Time (ns)")
        return finish(fig, path)
    fig, axes = panels(3, 165)
    axes[0].plot(t, largest, color=GRAY, lw=0.6, label="Largest component")
    axes[0].set_ylabel("Sites")
    for key, c, title in [
        ("global_hop", GREEN, "Global HOP"),
        ("first_recurring_core", BLUE, "Recurrent core"),
    ]:
        if key in summary:
            axes[0].axvline(
                summary[key]["time_ps"] / 1000, color=c, label=title, ls=":", lw=1.2
            )
    start = summary["time_ps"] / 1000
    axes[0].axvline(start, color=RED, lw=1, ls="--", label=f"Candidate ({start:g} ns)")
    axes[0].legend(
        loc="lower left",
        bbox_to_anchor=(0, 1.01),
        ncol=4,
        fontsize=7.4,
        borderaxespad=0,
    )
    if np.any(sites):
        keep = (t >= t[sites > 0].min()) & (t <= t[sites > 0].max())

        def observed(y):
            return np.where(sites[keep] > 0, y[keep], np.nan)

        lines(
            axes[1],
            t[keep],
            [("All sites in lineage", observed(sites)), ("Closed", observed(closed))],
            "Sites",
        )
        lines(
            axes[2],
            t[keep],
            [("Distinct waters in lineage", observed(waters))],
            "Water molecules",
        )
        for ax in axes[1:]:
            ax.axvline(start, color=RED, lw=0.95, ls="--")
            ax.axvline(
                start + summary["horizon_ps"] / 1000, color=GRAY, ls=":", lw=0.95
            )
    for ax in axes:
        ax.set_ylim(bottom=0)
    axes[-1].set_xlabel("Time (ns)")
    return finish(fig, path)


def flux_plot(rows, matrix, states, path):
    _, ps, entry, exit_, population = np.asarray(rows).T
    t, xlabel = time_axis(ps)
    if t[-1] <= t[0]:
        t = np.arange(len(t))
        xlabel = "Sample index"
    fig, axes = panels(3, 165)
    lines(axes[0], t, [("Guest sites in closed cages", population)], "Occupied sites")
    # Preserve the count of observed switches; binning is for display only.
    bins = np.linspace(t[0], t[-1], min(80, len(t) - 1) + 1)
    for y, c, sign, title in [
        (entry, BLUE, 1, "Entry into closed"),
        (exit_, RED, -1, "Exit from closed"),
    ]:
        freq = np.histogram(t[1:], bins, weights=y[1:])[0]
        axes[1].bar(
            bins[:-1],
            sign * freq,
            width=0.92 * np.diff(bins),
            align="edge",
            color=c,
            label=title,
        )
    axes[1].axhline(0, color="k", lw=0.65)
    axes[1].set_ylabel(
        f"Events / {bins[1]-bins[0]:.3g} {xlabel[6:-1] if xlabel.startswith('Time') else 'step'}"
    )
    axes[1].legend(loc="lower left", bbox_to_anchor=(0, 1.01), ncol=2, borderaxespad=0)
    for ax in axes[:2]:
        ax.set_xlabel(xlabel)
    idx = np.arange(len(states) - 1)
    ax = axes[2]
    ax.barh(idx + 0.18, matrix[:-1, -1], height=0.34, color=BLUE)
    ax.barh(idx - 0.18, matrix[-1, :-1], height=0.34, color=RED)
    ax.set_yticks(idx, states[:-1], fontsize=7.5)
    ax.invert_yaxis()
    ax.set_xlabel("Transitions to / from closed cages (count)")
    return finish(fig, path)


def transitions(counts, path):
    keys = sorted({x for pair in counts for x in pair})
    if not keys:
        return
    values = np.array([[counts.get((a, b), 0) for b in keys] for a in keys])
    fs.set_style()
    fig, ax = plt.subplots(figsize=(fs.COL_DOUBLE, fs.COL_DOUBLE))
    im = ax.imshow(
        np.log10(1 + values), cmap=fs.CMAP_SEQ, vmin=0, interpolation="nearest"
    )
    size = max(5.5, min(8, 100 / len(keys)))
    ax.set_xticks(
        range(len(keys)), list(map(label, keys)), rotation=60, ha="right", fontsize=size
    )
    ax.set_yticks(range(len(keys)), list(map(label, keys)), fontsize=size)
    ax.set_xlabel("Destination")
    ax.set_ylabel("Origin")
    fs.boxed(ax)
    cb = fig.colorbar(im, ax=ax, shrink=0.65, pad=0.035)
    cb.set_label("log₁₀ (1 + transitions)")
    if len(keys) <= 16:
        for i, j in zip(*np.nonzero(values)):
            ax.text(
                j,
                i,
                str(values[i, j]),
                ha="center",
                va="center",
                fontsize=6,
                color=(
                    "white"
                    if np.log10(1 + values[i, j]) > im.norm.vmax * 0.72
                    else "black"
                ),
            )
    return finish(fig, path)


def persistence_plot(summary, path):
    rows = summary["persistence"]
    fig, axes = panels(2, 115)
    x = np.array([r["lag_ps"] if summary["regular"] else r["steps"] for r in rows])
    for name, color, title, marker in [
        ("intermittent", BLUE, "Same at both endpoints", "o"),
        ("continuous", RED, "Same at every sample", "s"),
    ]:
        axes[0].plot(
            x, [r[name] for r in rows], marker=marker, label=title, color=color
        )
    axes[1].plot(
        x,
        [100 * r["miss_fraction"] for r in rows],
        marker="o",
        label="Detected runs missed after thinning",
        color=GREEN,
    )
    for ax in axes:
        ax.set_xscale("log")
        ax.set_xticks(x, [f"{v:g}" for v in x], fontsize=7)
        ax.minorticks_off()
        ax.legend(loc="lower left", bbox_to_anchor=(0, 1.025), ncol=2, borderaxespad=0)
    axes[0].set_ylabel("Probability")
    axes[0].set_ylim(-0.02, 1.02)
    axes[1].set_ylabel("Missed runs (%)")
    axes[1].set_ylim(-2, 102)
    unit = "ps" if summary["regular"] else "samples"
    axes[0].set_xlabel(f"Lag ({unit})")
    axes[1].set_xlabel(f"Coarser sampling interval ({unit})")
    return finish(fig, path)
