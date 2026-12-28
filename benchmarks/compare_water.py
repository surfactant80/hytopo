"""Compare complete cages on identical frames, excluding loading and JIT costs.

python -m benchmarks.compare_water -top ARAS1.tpr -traj ARAS1.xtc -guest 'resname CH4' --frames 0:5001:500 --repeat 3
"""

from dataclasses import replace
from statistics import median
from time import perf_counter

import numpy as np

from hytopo.benchmark_regression import build_parser, make_config, parse_frames
from hytopo.cage import analyze_cages_for_frame
from hytopo.hop import analyze_hop_from_graph, build_cage_candidate_mask
from hytopo.neighbor import build_oo_graph
from hytopo.trajectory import create_context, read_frame


def main():
    args = build_parser().parse_args()
    if not args.guest_selection or args.no_hop or args.repeat < 1:
        raise ValueError("Comparison requires -guest, HOP and positive repeat")
    config = make_config(args)
    ctx = create_context(config)
    params = config.cage
    modes = ["guest", "water"]
    times = []
    print("frame guest_n water_n matched empty guest_ms water_ms hop_ms")
    for index, frame in enumerate(parse_frames(args.frames)):
        p = read_frame(ctx, frame)
        durations = {m: [] for m in modes}
        hop_times = []
        results = {}
        for step in range(-1 if index == 0 else 0, args.repeat):
            start = perf_counter()
            g = build_oo_graph(p.oxygen_positions, p.box, config.hop.oo_cutoff)
            hop = analyze_hop_from_graph(g, config.hop)
            mask = build_cage_candidate_mask(
                labels=hop.labels,
                probabilities=hop.probabilities,
                exclude_liquid=params.exclude_liquid,
                include_ice=params.include_ice,
                liquid_exclude_prob=params.liquid_exclude_prob,
                hyd_candidate_prob=params.hyd_candidate_prob,
                ice_candidate_prob=params.ice_candidate_prob,
            )
            if step >= 0:
                hop_times.append(1000 * (perf_counter() - start))
            for mode in modes[:: (-1 if (step + index) % 2 else 1)]:
                options = replace(params, search=mode, standard_only=True)
                start = perf_counter()
                graph = build_oo_graph(p.oxygen_positions, p.box, params.oo_cutoff)
                result = analyze_cages_for_frame(
                    frame,
                    p.oxygen_positions,
                    p.guest_positions,
                    p.box,
                    graph,
                    mask,
                    options,
                    quiet=True,
                    hop_labels=hop.labels,
                )
                elapsed = 1000 * (perf_counter() - start)
                if step >= 0:
                    durations[mode].append(elapsed)
                results[mode] = result
        old, new = [{(c.cage_type, c.nodes) for c in results[m].cages} for m in modes]
        row = [median(durations[m]) for m in modes] + [median(hop_times)]
        times.append(row)
        print(
            frame,
            len(old),
            len(new),
            len(old & new),
            sum(results["water"].empty_counts.values()),
            *(f"{v:.3f}" for v in row),
            flush=True,
        )
    guest, water, hop = np.mean(times, axis=0)
    print(f"Mean ms: guest={guest:.3f} water={water:.3f} HOP={hop:.3f}")
    print(f"Speedup: cages={guest/water:.2f}x with_HOP={(guest+hop)/(water+hop):.2f}x")


if __name__ == "__main__":
    main()
