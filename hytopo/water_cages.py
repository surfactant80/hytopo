"""Guest-independent search for closed, trivalent hydrate polyhedra."""

from collections import Counter

import numpy as np
from MDAnalysis.lib.distances import capped_distance

from . import neighbor
from .config import TARGETS, TYPE_PRIORITY
from .geometry import pbc_delta, wrap_point
from .neighbor import njit
from .rings import fit_ring_arrays


@njit(cache=True)
def _cycles(ptr, adj, mask, lo, hi, cap, min_degree=3):
    # Complete shells survive 3-core peeling; open rims need the 2-core.
    active = mask.copy()
    degree = np.zeros(len(mask), np.int64)
    queue = np.empty(len(mask), np.int64)
    tail = 0
    for u in range(len(mask)):
        if active[u]:
            for j in range(ptr[u], ptr[u + 1]):
                degree[u] += active[adj[j]]
            if degree[u] < min_degree:
                queue[tail] = u
                tail += 1
    head = 0
    while head < tail:
        u = queue[head]
        head += 1
        active[u] = False
        for j in range(ptr[u], ptr[u + 1]):
            v = adj[j]
            degree[v] -= 1
            if active[v] and degree[v] == min_degree - 1:
                queue[tail] = v
                tail += 1

    # Stop at the first root neighbour: extending would introduce a chord.
    nodes = np.zeros((cap, hi), np.int64)
    sizes = np.zeros(cap, np.int64)
    path = np.empty(hi, np.int64)
    cursor = np.empty(hi, np.int64)
    root_neighbor = np.full(len(mask), -1, np.int64)
    count = 0
    for root in range(len(mask)):
        if not active[root]:
            continue
        for j in range(ptr[root], ptr[root + 1]):
            root_neighbor[adj[j]] = root
        path[0] = root
        cursor[0] = ptr[root]
        d = 0
        while d >= 0:
            if cursor[d] == ptr[path[d] + 1]:
                d -= 1
                continue
            v = adj[cursor[d]]
            cursor[d] += 1
            if v <= root or not active[v]:
                continue
            closes = d > 0 and root_neighbor[v] == root
            if d + 2 == hi and not closes:
                continue
            valid = True
            for k in range(1, d):
                if path[k] == v:
                    valid = False
                    break
                for j in range(ptr[path[k]], ptr[path[k] + 1]):
                    if adj[j] == v:
                        valid = False
                        break
            if not valid:
                continue
            path[d + 1] = v
            if closes:
                if d + 2 >= lo and path[1] < v:
                    for i in range(d + 2):
                        nodes[count, i] = path[i]
                    sizes[count] = d + 2
                    count += 1
                    if count == cap:
                        break
            elif d + 2 < hi:
                d += 1
                cursor[d] = ptr[v]
        if count == cap:
            break
    return nodes[:count], sizes[:count]


@njit(cache=True)
def _assemble(ptr, adj, nodes, sizes, targets):
    # Use the smaller endpoint's CSR slot as an undirected edge ID.
    # Each incidence links to the next face containing that edge.
    width = nodes.shape[1]
    edges = np.empty_like(nodes)
    first = np.full(len(adj), -1, np.int64)
    link = np.empty(nodes.size, np.int64)
    for f in range(len(nodes)):
        for i in range(sizes[f]):
            a, b = nodes[f, (i - 1) % sizes[f]], nodes[f, i]
            for e in range(ptr[min(a, b)], ptr[min(a, b) + 1]):
                if adj[e] == max(a, b):
                    edges[f, i] = e
                    link[f * width + i] = first[e]
                    first[e] = f * width + i
                    break

    limit = np.max(np.sum(targets, axis=1))
    stack = np.empty(limit, np.int64)
    cursor = np.empty(limit + 1, np.int64)
    used = np.zeros(len(nodes), np.bool_)
    incidence = np.zeros(len(adj), np.int64)
    visits = np.zeros(len(ptr), np.int64)
    counts = np.zeros(3, np.int64)
    found = []
    for seed in range(len(nodes)):
        depth = 0
        cursor[0] = seed * width
        vertices = 0
        edge_count = 0
        while depth >= 0:
            pos = cursor[depth]
            if pos < 0:
                depth -= 1
                if depth < 0:
                    break
                f = stack[depth]
                used[f] = False
                counts[sizes[f] - 4] -= 1
                for i in range(sizes[f]):
                    v, e = nodes[f, i], edges[f, i]
                    visits[v] -= 1
                    vertices -= visits[v] == 0
                    incidence[e] -= 1
                    edge_count -= incidence[e] == 0
                continue
            cursor[depth] = link[pos] if depth else -1
            f = pos // width
            if f < seed or used[f]:
                continue
            n = sizes[f]
            valid = True
            for i in range(n):
                left = incidence[edges[f, i]]
                right = incidence[edges[f, (i + 1) % n]]
                # At a trivalent vertex each pair of incident faces shares
                # exactly one incident edge. No edge accepts a third face.
                if left == 2 or visits[nodes[f, i]] != left + right:
                    valid = False
                    break
            if not valid:
                continue
            counts[n - 4] += 1
            feasible = False
            for t in range(len(targets)):
                if (
                    counts[0] <= targets[t, 0]
                    and counts[1] <= targets[t, 1]
                    and counts[2] <= targets[t, 2]
                ):
                    feasible = True
                    break
            if not feasible:
                counts[n - 4] -= 1
                continue
            used[f] = True
            stack[depth] = f
            depth += 1
            for i in range(n):
                v, e = nodes[f, i], edges[f, i]
                vertices += visits[v] == 0
                visits[v] += 1
                edge_count += incidence[e] == 0
                incidence[e] += 1
            # Deterministic boundary edge + least face seed eliminates
            # permutations without storing a global set of partial shells.
            boundary = -1
            for k in range(depth - 1, -1, -1):
                g = stack[k]
                for i in range(sizes[g]):
                    e = edges[g, i]
                    if incidence[e] == 1:
                        boundary = e
                        if visits[nodes[g, i]] == 2:
                            break
                if boundary >= 0:
                    break
            if boundary < 0 and vertices - edge_count + depth == 2:
                for t in range(len(targets)):
                    if (
                        counts[0] == targets[t, 0]
                        and counts[1] == targets[t, 1]
                        and counts[2] == targets[t, 2]
                    ):
                        # Emit each vertex and edge once using temporary marks.
                        waters = np.empty(vertices, np.int64)
                        ends = np.empty((2, edge_count), np.int64)
                        nv, ne = 0, 0
                        for k in range(depth):
                            g = stack[k]
                            for i in range(sizes[g]):
                                v, e = nodes[g, i], edges[g, i]
                                if visits[v] > 0:
                                    visits[v] = -visits[v]
                                    waters[nv] = v
                                    nv += 1
                                if incidence[e] > 0:
                                    incidence[e] = -2
                                    u = nodes[g, (i - 1) % sizes[g]]
                                    ends[0, ne], ends[1, ne] = min(u, v), max(u, v)
                                    ne += 1
                        for v in waters:
                            visits[v] = -visits[v]
                        for k in range(depth):
                            g = stack[k]
                            for i in range(sizes[g]):
                                incidence[edges[g, i]] = 2
                        waters.sort()
                        found.append((t, stack[:depth].copy(), waters, ends))
                        break
            cursor[depth] = first[boundary] if boundary >= 0 and depth < limit else -1
    return found


@njit(cache=True)
def _certified(nodes, sizes, oxygen, lengths, tol):
    """Cheap sufficient planarity test for orthogonal cells.

    The best-fit plane's largest residual is bounded by the L2 norm of
    residuals for ANY plane. Test a plane through three spaced vertices;
    ambiguous cases still go through the original eigenvalue fit.
    """
    ok = np.zeros(len(nodes), np.bool_)
    xyz = np.empty((6, 3))
    for f in range(len(nodes)):
        n = sizes[f]
        for i in range(n):
            for j in range(3):
                x = oxygen[nodes[f, i], j] - oxygen[nodes[f, 0], j]
                xyz[i, j] = x - lengths[j] * np.rint(x / lengths[j])
        a, b, c = xyz[n // 3]
        d, e, g = xyz[2 * n // 3]
        x, y, z = b * g - c * e, c * d - a * g, a * e - b * d
        norm2 = x * x + y * y + z * z
        rss = 0.0
        for i in range(n):
            rss += (xyz[i, 0] * x + xyz[i, 1] * y + xyz[i, 2] * z) ** 2
        ok[f] = rss < tol * tol * norm2
    return ok


@njit(cache=True)
def _unique(waters, lengths, order, n_atoms, threshold):
    """Count shared vertices by inverted index, in legacy priority order."""
    first = np.full(n_atoms, -1, np.int64)
    link = np.empty(waters.size, np.int64)
    width = waters.shape[1]
    shared = np.zeros(len(order), np.int64)
    stamp = np.full(len(order), -1, np.int64)
    keep = np.ones(len(order), np.bool_)
    for i in order:
        for k in range(lengths[i]):
            pos = first[waters[i, k]]
            while pos >= 0:
                j = pos // width
                if stamp[j] != i:
                    stamp[j] = i
                    shared[j] = 0
                shared[j] += 1
                if shared[j] / (lengths[i] + lengths[j] - shared[j]) >= threshold:
                    keep[i] = False
                    break
                pos = link[pos]
            if not keep[i]:
                break
        if keep[i]:
            for k in range(lengths[i]):
                v = waters[i, k]
                link[i * width + k] = first[v]
                first[v] = i * width + k
    return keep


@njit(cache=True)
def _environment_counts(guests, oxygen, lengths, radius, groups, cells, pending):
    """Share the cell list with partial search. Only save unmatched pairs."""
    pairs = np.empty((max(1, 32 * len(guests)), 2), np.int64)
    n_pairs = 0
    nx, ny, nz = cells
    first = np.full(nx * ny * nz, -1, np.int64)
    link = np.empty(len(oxygen), np.int64)
    scale = cells / lengths
    for i in range(len(oxygen)):
        x = int(np.floor(oxygen[i, 0] * scale[0])) % nx
        y = int(np.floor(oxygen[i, 1] * scale[1])) % ny
        z = int(np.floor(oxygen[i, 2] * scale[2])) % nz
        cell = (x * ny + y) * nz + z
        link[i] = first[cell]
        first[cell] = i
    counts = np.zeros((len(guests), 4), np.int64)
    for i in range(len(guests)):
        x = int(np.floor(guests[i, 0] * scale[0]))
        y = int(np.floor(guests[i, 1] * scale[1]))
        z = int(np.floor(guests[i, 2] * scale[2]))
        for a in range(x - 1, x + 2):
            for b in range(y - 1, y + 2):
                for c in range(z - 1, z + 2):
                    j = first[((a % nx) * ny + b % ny) * nz + c % nz]
                    while j >= 0:
                        r2 = 0.0
                        for k in range(3):
                            v = oxygen[j, k] - guests[i, k]
                            r2 += (v - lengths[k] * np.rint(v / lengths[k])) ** 2
                        if r2 <= radius * radius:
                            if j < len(groups):
                                counts[i, groups[j]] += 1
                            if pending[i] >= 0:
                                if n_pairs == len(pairs):
                                    larger = np.empty((2 * n_pairs, 2), np.int64)
                                    larger[:n_pairs] = pairs
                                    pairs = larger
                                pairs[n_pairs, 0] = pending[i]
                                pairs[n_pairs, 1] = j
                                n_pairs += 1
                        j = link[j]
    return counts, pairs[:n_pairs]


def _environments(run, guests, oxygen, box, radius, labels, min_waters, pending):
    from .config import LABEL_PRE, LABEL_UNK, LABEL_LIQ
    from .cage import ENV_INTERFACE, ENV_LIQUID, ENV_UNKNOWN

    if not len(guests) or not len(oxygen) or (labels is None and not pending):
        return [ENV_UNKNOWN] * len(guests), np.empty((0, 2), np.int64)
    site_index = np.full(len(guests), -1, np.int64)
    site_index[pending] = np.arange(len(pending))
    # Same tie order as classify_guest_environment: crystal, precursor,
    # unknown, liquid. The first three all map to interface.
    group = np.zeros(6, np.int64)
    group[[LABEL_PRE, LABEL_UNK, LABEL_LIQ]] = [1, 2, 3]
    groups = group[labels] if labels is not None else np.empty(0, np.int64)
    cells = np.floor(box[:3] / radius)
    if (
        (len(box) == 3 or np.all(box[3:] == 90))
        and cells.min() >= 3
        and cells.prod() <= 8 * len(oxygen)
    ):
        counts, local = run(
            _environment_counts,
            guests,
            oxygen,
            box[:3],
            radius,
            groups,
            cells.astype(np.int64),
            site_index,
        )
    else:
        pairs = capped_distance(guests, oxygen, radius, box=box, return_distances=False)
        local = pairs[site_index[pairs[:, 0]] >= 0]
        local[:, 0] = site_index[local[:, 0]]
        water = pairs[pairs[:, 1] < len(groups)]
        bins = 4 * water[:, 0] + groups[water[:, 1]]
        counts = np.bincount(bins, minlength=4 * len(guests)).reshape(-1, 4)
    result = np.where(counts.argmax(axis=1) == 3, ENV_LIQUID, ENV_INTERFACE)
    return (
        np.where(counts.sum(axis=1) < min_waters, ENV_UNKNOWN, result).tolist(),
        local,
    )


def _small_cell_centers(oxygen, box, shells, selected):
    """Follow actual edges: opposite vertices can be over half a box apart."""
    centers = []
    for idx in selected:
        _, _, vertices, ends = shells[idx]
        delta = pbc_delta(oxygen[ends[1]] - oxygen[ends[0]], box)
        neighbors = {v: [] for v in vertices}
        for (a, b), d in zip(ends.T, delta):
            neighbors[a].append((b, d))
            neighbors[b].append((a, -d))
        root = vertices[0]
        coords = {root: oxygen[root]}
        stack = [root]
        while stack:
            u = stack.pop()
            for v, d in neighbors[u]:
                if v not in coords:
                    coords[v] = coords[u] + d
                    stack.append(v)
        centers.append(np.mean(list(coords.values()), axis=0))
    return wrap_point(np.asarray(centers), box)


def _occupants(centers, guests, box, radius, nodes, sizes, oxygen, shells, selected):
    """Radius is a prefilter. A site must be on the inside of every face.

    Orient the polygon area vector relative to the cage centroid. This is
    a convex-shell approximation for thermally puckered faces. A site goes
    to at most one cage, while one cage may contain multiple sites.
    """
    occupants = [[] for _ in centers]
    matched = {}
    if not len(guests):
        return occupants, matched
    pairs, distances = capped_distance(centers, guests, radius, box=box)
    if not len(pairs):
        return occupants, matched
    # Compute periodic face centroids and area normals once for shared faces.
    col = np.arange(nodes.shape[1])
    xyz = oxygen[nodes]
    xyz = pbc_delta(xyz - xyz[:, :1], box)
    xyz[col >= sizes[:, None]] = 0.0
    face_centers = oxygen[nodes[:, 0]] + xyz.sum(axis=1) / sizes[:, None]
    normals = np.cross(xyz[:, :-1], xyz[:, 1:]).sum(axis=1)
    order = np.argsort(distances, kind="stable")
    ci, gi = pairs[order].T
    ids = [shells[selected[i]][1] for i in ci]
    lengths = np.array([len(f) for f in ids])
    flat = np.concatenate(ids)
    center_to_face = pbc_delta(
        face_centers[flat] - np.repeat(centers[ci], lengths, axis=0), box
    )
    site = pbc_delta(guests[gi] - centers[ci], box)
    n = normals[flat]
    height = np.einsum("ij,ij->i", n, center_to_face)
    offset = np.einsum("ij,ij->i", n, np.repeat(site, lengths, axis=0))
    inside = np.logical_and.reduceat(
        height * (height - offset) > 0.0, np.cumsum(lengths) - lengths
    )
    for i, j in zip(ci[inside].tolist(), gi[inside].tolist()):
        if j not in matched:
            occupants[i].append(j)
            matched[j] = i
    return occupants, matched


def search(frame, oxygen, guests, box, graph, mask, params, labels, quiet=True, retain_faces=False):
    """Assemble closed cages without guests, then optionally add site-bound partials.

    The caller supplies the optional HOP candidate mask separately. Face IDs
    are frame-local indices into the planarity-filtered water rings.
    """
    from .cage import Cage, CageAnalysisResult

    oxygen = np.asarray(oxygen, dtype=np.float64)
    guests = (
        np.empty((0, 3)) if guests is None else np.asarray(guests, dtype=np.float64)
    )
    box = np.asarray(box, dtype=np.float64)
    if box.shape == (3,):
        box = np.r_[box, 90.0, 90.0, 90.0]
    if mask is None:
        mask = np.ones(len(oxygen), dtype=bool)
    mask = np.asarray(mask, dtype=bool)
    if graph.n_atoms != len(oxygen) or mask.shape != (len(oxygen),):
        raise ValueError("Oxygen graph, coordinates and candidate mask must agree")
    if labels is not None and (np.ndim(labels) != 1 or len(labels) > len(oxygen)):
        raise ValueError("Expected HOP labels for the water prefix of the framework")
    lo, hi = max(4, params.min_ring), min(6, params.max_ring)
    if lo > hi:
        raise ValueError("Water search requires rings in the range 4..6")
    cap = max(params.max_local_cycles, min(500_000, 8 * len(oxygen)))
    args = graph.indptr, graph.indices

    def run(fn, *values):
        if params.ring_backend == "python" or not neighbor.NUMBA_RUNTIME_ENABLED:
            fn = getattr(fn, "py_func", fn)
        return fn(*values)

    hybrid = params.search == "auto" and len(guests) > 0 and not params.standard_only
    nodes, sizes = run(_cycles, *args, mask, lo, hi, cap + 1, 2 if hybrid else 3)
    if len(nodes) > cap:
        raise ValueError("Water ring limit reached; increase --max-local-cycles")
    n_cycles = len(nodes)
    if n_cycles:
        planar = np.zeros(n_cycles, dtype=bool)
        if (
            (len(box) == 3 or np.all(box[3:] == 90))
            and np.all(box[:3] > 4 * graph.cutoff)
            and params.ring_planarity > 0
        ):
            planar = run(
                _certified, nodes, sizes, oxygen, box[:3], params.ring_planarity
            )
        check = ~planar
        if check.any():
            valid = np.arange(hi) < sizes[check, None]
            _, _, deviation = fit_ring_arrays(nodes[check], valid, oxygen, box)
            planar[check] = deviation <= params.ring_planarity
            nodes, sizes = nodes[planar], sizes[planar]
    targets = np.array([signature for signature, _ in TARGETS], dtype=np.int64)
    shells = run(_assemble, *args, nodes, sizes, targets)
    cages = []
    matched = {}
    if shells:
        lengths = np.array([len(item[2]) for item in shells])
        waters = np.zeros((len(shells), lengths.max()), dtype=np.int64)
        for i, item in enumerate(shells):
            waters[i, : lengths[i]] = item[2]
        priority = [TYPE_PRIORITY[TARGETS[item[0]][1]] for item in shells]
        order = np.lexsort((-lengths, -np.asarray(priority)))
        keep = run(
            _unique, waters, lengths, order, len(oxygen), params.dedup_water_overlap
        )
        # Unwrap before averaging, including cages that cross cell faces.
        selected = np.flatnonzero(keep)
        lengths = lengths[keep]
        waters = waters[keep]
        if np.min(box[:3]) < 24.0 or np.any(box[3:] != 90):
            centers = _small_cell_centers(oxygen, box, shells, selected)
        else:
            valid = np.arange(waters.shape[1]) < lengths[:, None]
            ref = oxygen[waters[:, 0]]
            delta = pbc_delta(
                oxygen[waters[valid]] - np.repeat(ref, lengths, axis=0), box
            )
            centers = wrap_point(
                ref
                + np.add.reduceat(delta, np.cumsum(lengths) - lengths)
                / lengths[:, None],
                box,
            )
        occupants, matched = _occupants(
            centers,
            guests,
            box,
            params.occupancy_radius,
            nodes,
            sizes,
            oxygen,
            shells,
            selected,
        )
        for i, idx in enumerate(selected):
            t, ids, vertices, ends = shells[idx]
            cages.append(
                Cage(
                    tuple(vertices.tolist()),
                    tuple(zip(*ends.tolist())),
                    tuple(ids.tolist()),
                    TARGETS[t][1],
                    tuple(centers[i].tolist()),
                    occupants[i][0] if occupants[i] else -1,
                    frame,
                    2,
                    1.0,
                    occupant_ids=tuple(occupants[i]),
                )
            )
    pending = [i for i in range(len(guests)) if i not in matched] if hybrid else []
    environments, pairs = _environments(
        run,
        guests,
        oxygen,
        box,
        params.guest_radius,
        labels,
        max(4, params.min_ring),
        pending,
    )
    results, rows = [], []
    if hybrid:
        from .hybrid import add_guest_partials

        results, rows = add_guest_partials(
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
        )
    faces = {}
    if retain_faces:
        for f in {f for c in cages for f in c.rings}:
            faces[f] = tuple(nodes[f, :sizes[f]].tolist())
    return CageAnalysisResult(
        frame,
        cages,
        results,
        rows,
        Counter(c.cage_type for c in cages),
        len(guests),
        len(cages),
        n_cycles,
        len(nodes),
        environments,
        faces,
    )
