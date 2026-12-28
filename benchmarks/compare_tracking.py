"""Reproduce the scalar vs batched tracking-event timing, not total run time."""

from statistics import mean
from time import perf_counter
from unittest.mock import patch

from hytopo.benchmark_regression import build_parser, make_config, parse_frames
from hytopo.runner import analyze_frame_payload, make_frame_payload
from hytopo.trajectory import create_context, read_frame
from hytopo import tracking


def main():
    args = build_parser().parse_args()
    cfg = make_config(args)
    ctx = create_context(cfg)
    timings = [[], []]
    for i in parse_frames(args.frames):
        frame = analyze_frame_payload(make_frame_payload(read_frame(ctx, i)), cfg)
        prev = None
        for j in range(2 * max(1, args.repeat)):
            fn = tracking._batch_quality if j % 2 else lambda *a: {}
            with patch.object(tracking, "_batch_quality", fn):
                start = perf_counter()
                events = tracking.build_cage_events(
                    i,
                    frame.time_ps,
                    frame.cage_result.cages,
                    frame.guest_positions,
                    frame.oxygen_positions,
                    frame.box,
                    cfg.tracking,
                )
                timings[j % 2].append(1000 * (perf_counter() - start))
            if prev is not None and events != prev:
                raise AssertionError(f"frame {i} differs")
            prev = events
    scalar, batch = map(mean, timings)
    print(
        f"Tracking event construction only: scalar {scalar:.3f} ms, batch {batch:.3f} ms, {scalar/batch:.2f}x. Exact event equality."
    )


if __name__ == "__main__":
    main()
