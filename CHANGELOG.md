# HyTopo releases

[中文](CHANGELOG.zh-CN.md) · [User guide](README.md) · [Citation](CITATION.cff)

## 1.1.1 — Directed cage pathways

- Directed chord diagram and mirrored frequency comparison. New closed-cage runs report conditional duration bounds, single-sample detections and boundary censoring. Tracking gaps now count analysed samples, not raw frame numbers.

- A directed pathway figure now complements the transition matrix. Opposite arrows show both directions, including event frequencies. All edges are retained in the tables. The displayed interval includes frames before the first and after the last detected cage. Zero or unknown duration yields counts only.
- Compact mode records fine-grained guest-site switches, including changes between different closed cages. These are unsmoothed and differ from lifetime tracking. Full mode uses the tracked network for the figure and also writes the raw site table.
- Updated English and Chinese usage guides, wheel metadata and GitHub citation metadata for [Chen et al., Energy & Fuels](https://doi.org/10.1021/acs.energyfuels.6c04935). The software license remains LGPL-3.0-or-later.
- Start a new output folder for this version. Older checkpoints lack the detailed site counters and cannot be resumed.

## 1.1.0 — Local development milestone

Guest-independent closed cages, guest-bound partial shells, site selectors and experimental bromide frameworks. Local embryo lineages, initial hydrate screening, independent GROMACS shooting workflow, bilingual summaries and vector plots. A structural growth marker is not a committor measurement.

## 1.0.4 and earlier

The previous public wheel and Git history are preserved. For the historical guest-centred search use `--cage-search guest`. See [historical notes](hytopo/UPDATES.md).
