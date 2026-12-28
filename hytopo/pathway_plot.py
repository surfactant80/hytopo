"""Directed chord diagram and matched bidirectional frequency comparison."""

from collections import Counter, defaultdict
import math

import numpy as np
from matplotlib.patches import Wedge, PathPatch
from matplotlib.path import Path

from .figures import fs, finish, label as _label, plt


def label(name):
    text=_label(name)
    return text[:1].upper()+text[1:]


def pairs(counts, limit=10, max_nodes=9):
    """Rank by combined traffic without folding the two directions together."""
    totals = Counter()
    for (a, b), n in counts.items():
        if a != b and n > 0:
            totals[tuple(sorted((a, b)))] += n
    result = []
    nodes = set()
    for a, b in sorted(totals, key=lambda k: (-totals[k], k)):
        if len(nodes | {a, b}) > max_nodes:
            continue
        nodes.update((a, b))
        if counts.get((a, b), 0) < counts.get((b, a), 0):
            a, b = b, a
        result.append((a, b, counts.get((a, b), 0), counts.get((b, a), 0)))
        if len(result) == limit:
            break
    return result


def _order(links):
    """Greedy circular seriation, then improve weighted chord lengths by swaps."""
    weights = Counter()
    traffic = Counter()
    for a, b, f, r in links:
        weights[a, b] = weights[b, a] = f + r
        traffic[a] += f + r
        traffic[b] += f + r
    remaining = set(traffic)
    order = []
    while remaining:
        previous = order[-1] if order else None
        v = max(remaining, key=lambda n: (weights[previous, n], traffic[n], n))
        order.append(v)
        remaining.remove(v)

    def cost(names):
        return sum(
            (f + r)
            * math.sin(math.pi * abs(names.index(a) - names.index(b)) / len(names))
            for a, b, f, r in links
        )

    best = cost(order)
    for _ in range(len(order)):
        changed = False
        for i in range(1, len(order)):
            for j in range(i + 1, len(order)):
                proposal = order[:]
                proposal[i], proposal[j] = proposal[j], proposal[i]
                new = cost(proposal)
                if new < best - 1e-8:
                    order, best, changed = proposal, new, True
        if not changed:
            break
    return order, traffic


def _p(angle, radius=1.0):
    return np.array([math.cos(angle), math.sin(angle)]) * radius


def _ribbon(ax, base, tip, color):
    """Two cubic splines, an arc at the source and a pointed destination."""
    a, b = base
    c, d = tip
    head = min(0.14, max(0.055, (d - c) * 0.6))
    radius = 0.975 - head
    start = _p(a, 0.975)
    end = _p(d, radius)
    pts = [
        start,
        0.44 * start,
        0.44 * end,
        end,
        _p((c + d) / 2, 0.979),
        _p(c, radius),
        0.44 * _p(c, radius),
        0.44 * _p(b),
        _p(b, 0.975),
    ]
    codes = [Path.MOVETO] + [Path.CURVE4] * 3 + [Path.LINETO] * 2 + [Path.CURVE4] * 3
    for angle in np.linspace(b, a, 18)[1:]:
        pts.append(_p(angle, 0.975))
        codes.append(Path.LINETO)
    pts.append(start)
    codes.append(Path.CLOSEPOLY)
    ax.add_patch(
        PathPatch(
            Path(pts, codes), facecolor=color, edgecolor="white", lw=0.38, alpha=0.78
        )
    )


def _wheel(ax, links):
    names, traffic = _order(links)
    palette = [
        "#20577A",
        "#398F8C",
        "#DB8751",
        "#925477",
        "#6685AB",
        "#B95649",
        "#8A9B60",
        "#736498",
        "#C79B42",
    ]
    colors = dict(zip(names, palette))
    pad = 0.045
    scale = (math.tau - pad * len(names)) / sum(traffic.values())
    angle = 0.48 - 0.5 * scale * traffic[names[0]]
    endpoints = {}
    labels = defaultdict(list)
    data = [
        (u, v, k) for a, b, f, r in links for u, v, k in ((a, b, f), (b, a, r)) if k
    ]
    for i, name in enumerate(names):
        start = angle

        def neighbor(edge):
            other = edge[1] if edge[0] == name else edge[0]
            return -((names.index(other) - i) % len(names)), edge[0] == name

        for u, v, k in sorted((e for e in data if name in e[:2]), key=neighbor):
            endpoints[name, u, v] = (
                angle + 0.004 * k * scale,
                angle + 0.996 * k * scale,
            )
            angle += k * scale
        ax.add_patch(
            Wedge(
                (0, 0),
                1.08,
                math.degrees(start),
                math.degrees(angle),
                width=0.085,
                color=colors[name],
                lw=0,
            )
        )
        point = _p((angle + start) / 2, 1.095)
        side = 1 if point[0] >= 0 else -1
        labels[side].append((point[1], point, name))
        angle += pad
    for u, v, k in sorted(data, key=lambda x: -x[2]):
        _ribbon(ax, endpoints[u, u, v], endpoints[v, u, v], colors[u])
    for side, items in labels.items():
        items.sort(key=lambda item: item[0])
        y = np.array([item[0] * 1.08 for item in items])
        for i in range(1, len(y)):
            y[i] = max(y[i], y[i - 1] + 0.17)
        y[-1] = min(1.14, y[-1])
        for i in range(len(y) - 2, -1, -1):
            y[i] = min(y[i], y[i + 1] - 0.17)
        for (_, point, name), yy in zip(items, y):
            ax.plot(
                [point[0], point[0] * 1.075, side * 1.2],
                [point[1], yy, yy],
                color=colors[name],
                lw=0.8,
            )
            ax.scatter([side * 1.2], [yy], s=10, color=colors[name], lw=0)
            ax.text(
                side * 1.26,
                yy,
                label(name),
                ha="left" if side > 0 else "right",
                va="center",
                fontsize=8.3,
            )
    ax.set(xlim=(-2.17, 2.17), ylim=(-1.25, 1.25))
    ax.set_aspect("equal")
    ax.axis("off")


def draw(counts, duration, path, source):
    links = pairs(counts)
    if not links:
        return
    fs.set_style()
    known = np.isfinite(duration) and duration > 0
    divisor = duration if known else 1.0
    unit = "events ns⁻¹" if known else "events"
    blue, red = "#20577A", "#BD5944"
    fig = plt.figure(figsize=(fs.COL_DOUBLE, (123 + 6.3 * len(links)) * fs.MM))
    grid = fig.add_gridspec(
        2,
        1,
        height_ratios=[100, 11 + 6.3 * len(links)],
        hspace=0.14,
        left=0.035,
        right=0.965,
        top=0.932,
        bottom=0.04,
    )
    ax = fig.add_subplot(grid[0])
    rank = fig.add_subplot(grid[1])
    fig.text(
        0.035, 0.978, "a   Cage-state exchange", fontsize=10, weight="bold", va="top"
    )
    fig.text(
        0.965,
        0.977,
        source.capitalize() + ("   /   " + f"{duration:g} ns" if known else ""),
        fontsize=8,
        ha="right",
        va="top",
    )
    fig.text(
        0.035,
        0.948,
        "Band colour identifies the source. The tapered end points to the destination. Width encodes count.",
        fontsize=7.3,
        va="top",
    )
    _wheel(ax, links)
    rank.set_xlim(-1, 1)
    rank.set_ylim(len(links) - 0.4, -1.55)
    rank.axis("off")
    rank.set_title(
        "b   Directional frequencies" if known else "b   Directional counts",
        loc="left",
        fontsize=10,
        pad=2,
        weight="bold",
    )
    rank.set_title(unit, loc="right", fontsize=8, pad=2)
    peak = max(f for _, _, f, _ in links)
    for x, text in (
        (-0.66, "A → B"),
        (-0.14, "State A"),
        (0.14, "State B"),
        (0.66, "B → A"),
    ):
        rank.text(x, -0.88, text, ha="center", va="center", fontsize=7.5, weight="bold")
    for i, (a, b, f, r) in enumerate(links):
        rank.text(-0.035, i, label(a), ha="right", va="center", fontsize=7.6)
        rank.text(0.035, i, label(b), ha="left", va="center", fontsize=7.6)
        rank.text(0, i, "⇄" if r else "→", ha="center", va="center", fontsize=8)
        for side, n, color in ((-1, f, blue), (1, r, red)):
            x = side * 0.31
            end = x + side * 0.54 * n / peak
            rank.plot([x, side * 0.85], [i, i], color="#E3E8EB", lw=0.65, zorder=0)
            if n:
                rank.plot([x, end], [i, i], color=color, lw=2.5, solid_capstyle="round")
                rank.scatter([end], [i], color=color, s=19, lw=0, zorder=4)
            rank.text(
                side * 0.995,
                i,
                f"{n/divisor:.4g}" if known else str(n),
                ha="right" if side > 0 else "left",
                va="center",
                fontsize=7.5,
            )
    for y in (-0.43, len(links) - 0.48):
        rank.axhline(y, lw=0.58, color="#5D727A")
    return finish(fig, path)
