"""Guest-only open shells on the same ring network as the closed search."""

import numpy as np

from .cage import (
    GuestCageResult,
    GuestShell,
    nearest_cage_target,
    classify_partial_shell,
    build_partial_cage,
    print_guest_result,
    shell_row_from_guest_result,
)
from .config import TARGETS, TYPE_PRIORITY
from .neighbor import njit
from .rings import fit_ring_arrays
from .geometry import pbc_delta
from .water_cages import _unique


@njit(cache=True)
def _local_faces(nodes, sizes, n_atoms, pairs):
    # Invert oxygen -> nearby unmatched sites, then intersect over each face.
    head = np.full(n_atoms, -1, np.int64)
    link = np.empty(len(pairs), np.int64)
    for p in range(len(pairs)):
        v = pairs[p, 1]
        link[p] = head[v]
        head[v] = p
    hits = []
    for f in range(len(nodes)):
        p = head[nodes[f, 0]]
        while p >= 0:
            site = pairs[p, 0]
            for j in range(1, sizes[f]):
                q = head[nodes[f, j]]
                while q >= 0 and pairs[q, 0] != site:
                    q = link[q]
                if q < 0:
                    break
            else:
                hits.append((site, f))
            p = link[p]
    return hits


def _closed_result(site, center, cage):
    # For matched sites report the actual closed surface, not a second
    # guest-centred search. Several sites can belong to the same cage.
    signature = next(sig for sig, name in TARGETS if name == cage.cage_type)
    shell = GuestShell(
        site,
        tuple(center.tolist()),
        cage.rings,
        *signature,
        len(cage.rings),
        cage.closure,
        0,
        cage.euler,
        True,
        1.0,
        cage.cage_type,
        0,
        cage.nodes,
        cage.edges
    )
    return GuestCageResult(
        site,
        cage,
        shell,
        cage.cage_type,
        "complete",
        len(cage.nodes),
        len(cage.rings),
        len(cage.rings),
    )


def _append_unique(run, cages, results, n_atoms, threshold):
    # Always keep the closed search intact, even when a partial overlaps it.
    partials = [r for r in results if r.cage is not None and r.status != "complete"]
    if not partials:
        return
    partials.sort(
        key=lambda r: (
            TYPE_PRIORITY.get(r.assigned, 0),
            r.cage.closure,
            len(r.cage.rings),
            len(r.cage.nodes),
        ),
        reverse=True,
    )
    all_cages = cages + [r.cage for r in partials]
    lengths = np.array([len(c.nodes) for c in all_cages])
    vertices = np.empty((len(lengths), lengths.max()), np.int64)
    for i, c in enumerate(all_cages):
        vertices[i, : lengths[i]] = c.nodes
    keep = run(_unique, vertices, lengths, np.arange(len(lengths)), n_atoms, threshold)
    for r, retain in zip(partials, keep[len(cages) :]):
        if retain:
            r.cage.occupant_ids = (r.guest_id,)
            cages.append(r.cage)
        else:
            r.cage, r.assigned, r.status = None, "none", "duplicate"


@njit(cache=True)
def _shell_topology(nodes, sizes, ids, directions):
    """Edge multiplicities and face connectivity for one bounded shell."""
    parent = np.arange(len(ids))
    vertices = set()
    first = {}
    occurrences = {}
    seen = np.zeros((2, 3), np.bool_)
    counts = np.zeros(3, np.int64)
    total = 0
    for i in range(len(ids)):
        f = ids[i]
        n = sizes[f]
        counts[n - 4] += 1
        total += n
        for k in range(3):
            if directions[i, k] > 0.45:
                seen[0, k] = True
            if directions[i, k] < -0.45:
                seen[1, k] = True
        for k in range(n):
            a, b = nodes[f, k], nodes[f, (k + 1) % n]
            vertices.add(a)
            edge = (min(a, b), max(a, b))
            if edge not in first:
                first[edge] = i
                occurrences[edge] = 1
            else:
                occurrences[edge] += 1
                left, right = i, first[edge]
                while parent[left] != left:
                    left = parent[left]
                while parent[right] != right:
                    right = parent[right]
                parent[left] = right
    boundary, shared = 0, 0
    for value in occurrences.values():
        boundary += value == 1
        shared += value == 2
    connected = np.sum(parent == np.arange(len(ids))) == 1
    return (
        sorted(vertices),
        sorted(list(first.keys())),
        counts,
        2.0 * shared / total,
        boundary,
        connected,
        np.sum(seen) / 6.0,
    )


def _partial_results(
    run,
    frame,
    oxygen,
    guests,
    box,
    params,
    nodes,
    sizes,
    pending,
    counts,
    hits,
    results,
):
    """Vectorize ring fitting and guest-facing scores over all pending sites."""
    pairs = np.asarray(hits, dtype=np.int64).reshape(-1, 2)
    local = np.bincount(pairs[:, 0], minlength=len(pending))
    for i, site in enumerate(pending):
        results[site] = GuestCageResult(
            site,
            None,
            None,
            "none",
            "too_few_faces",
            int(counts[i]),
            int(local[i]),
            int(local[i]),
        )
    pairs = pairs[local[pairs[:, 0]] >= params.partial_min_faces]
    if not len(pairs):
        return
    selected, lookup = np.unique(pairs[:, 1], return_inverse=True)
    valid = np.arange(nodes.shape[1]) < sizes[selected, None]
    centers, normals, errors = fit_ring_arrays(nodes[selected], valid, oxygen, box)
    vec = pbc_delta(centers[lookup] - guests[np.asarray(pending)[pairs[:, 0]]], box)
    dist = np.linalg.norm(vec, axis=1)
    direction = vec / np.maximum(dist[:, None], 1e-8)
    align = np.abs(np.einsum("ij,ij->i", normals[lookup], direction))
    keep = (
        (dist > 1e-8) & (dist <= params.face_radius) & (align >= params.face_normal_cut)
    )
    score = 2.0 * align - 0.15 * errors[lookup] - 0.025 * dist
    order = np.lexsort((-score, pairs[:, 0]))
    order = order[keep[order]]
    ends = np.cumsum(np.bincount(pairs[order, 0], minlength=len(pending)))
    start = 0
    for i, end in enumerate(ends):
        which = order[start : min(end, start + params.max_rings_per_guest)]
        start = end
        if not len(which):
            continue
        site = pending[i]
        ids = pairs[which, 1]
        vertices, edges, sig, closure, boundary, connected, coverage = run(
            _shell_topology, nodes, sizes, ids, direction[which]
        )
        sig = tuple(sig.tolist())
        target, distance = nearest_cage_target(sig)
        shell = GuestShell(
            site,
            tuple(guests[site].tolist()),
            tuple(ids.tolist()),
            *sig,
            len(ids),
            closure,
            boundary,
            len(vertices) - len(edges) + len(ids),
            connected,
            coverage,
            target,
            distance,
            tuple(vertices),
            tuple(edges)
        )
        r = results[site]
        r.shell = shell
        kind = classify_partial_shell(shell, params)
        if kind not in ("none", "other"):
            r.assigned, r.status = kind, "partial"
            r.cage = build_partial_cage(shell, kind, guests[site], site, frame)


def add_guest_partials(
    run,
    frame,
    oxygen,
    guests,
    box,
    mask,
    params,
    nodes,
    sizes,
    matched,
    pending,
    pairs,
    cages,
    quiet,
):
    results = [None] * len(guests)
    for site, index in matched.items():
        results[site] = _closed_result(site, guests[site], cages[index])
    if pending:
        pairs = pairs[mask[pairs[:, 1]]]
        counts = np.bincount(pairs[:, 0], minlength=len(pending))
        hits = run(_local_faces, nodes, sizes, len(oxygen), pairs)
        _partial_results(
            run,
            frame,
            oxygen,
            guests,
            box,
            params,
            nodes,
            sizes,
            pending,
            counts,
            hits,
            results,
        )
        _append_unique(run, cages, results, len(oxygen), params.dedup_water_overlap)
    if not quiet:
        for result in results:
            print_guest_result(result)
    return results, [shell_row_from_guest_result(frame, r) for r in results]
