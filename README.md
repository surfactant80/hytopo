# HyTopo 1.1.1

[中文说明](README.zh-CN.md) · [Release](https://github.com/surfactant80/hytopo/releases/tag/v1.1.1) · [Changes](CHANGELOG.md) · [Energy & Fuels](https://pubs.acs.org/enfuem/article/doi/10.1021/acs.energyfuels.6c04935/5498801/HyTopo-A-High-Performance-Hierarchical-Algorithm)

### First run

```bash
python -m pip install https://github.com/surfactant80/hytopo/releases/download/v1.1.1/hytopo-1.1.1-py3-none-any.whl
hytopo --version
hytopo npt --stop 5001
```

This reads your `npt.tpr` and `npt.xtc`, frames 0–5000 if available. Omit `--stop` to read all frames. Open `npt_analysis/report.html`. No MD is launched. In a source checkout try `python -m hytopo benchmarks/genice_cases/sII_thf.gro --serial` (16 empty small cages, eight THF-filled large cages). A single frame cannot give transition frequencies.

| Goal | Command |
|---|---|
| Compact automatic analysis | `hytopo npt` |
| Known seeded growth or dissociation | `hytopo npt --template present` |
| Full tracking, lifetimes, phase and local pathways | `hytopo npt --nucleus-path --no-hop-pdb --no-cage-pdb --no-labels` |
| Legacy beam search | `hytopo -top npt.tpr -traj npt.xtc -guest "resname CH4" --find-cages --cage-search guest` |
| Water classification only | `hytopo -top npt.tpr -traj npt.xtc --no-nucleation` |

The shortcut recognizes SOL/HOH/WAT/TIP3/TIP4/TIP4P with OW/O/OH2 and CH4/Me/CO2/THF/CP/CYC5/C5H10. Check the printed selections; specify unusual guests explicitly. Structural analysis requires coordinates, a periodic cell and correct atom mapping. A neighbouring MDP mismatch is a warning, not a ban on coordinate analysis. Shooting requires matching production files.

**hytopo** analyses the structure and evolution of gas hydrates in molecular
dynamics trajectories. It classifies every water molecule by local order
(HOP), finds closed cages including vacancies in the water network or detects
guest-centred complete and defective cages, tracks them over time, assigns phase from
the spatial association of cage centres, detects nucleation, and writes a
one-page summary report.

The name is the package and the command:

```bash
hytopo -top system.tpr -traj traj.xtc -guest "resname CH4" --find-cages
```



MDAnalysis handles topology-based input. A usable periodic cell, consistent atom order and correct selections are required. Point `-top` and `-traj` at the files — GROMACS
(`.tpr`/`.xtc`/`.trr`), Amber, NAMD/CHARMM (DCD), LAMMPS, `.gro`, `.pdb`,
`.dcd`, `.trj`, … all go through the same MDAnalysis readers. Periodic extended
XYZ (`.xyz`, `.extxyz`, `.etxyz`) is handled by hytopo's own lightweight reader
because that format carries no topology.

---

## Table of contents

1. [Features](#features)
2. [Installation](#installation)
3. [Requirements](#requirements)
4. [Quick start](#quick-start)
5. [Input and selections](#input-and-selections)
6. [Command-line options](#command-line-options)
7. [Output layout](#output-layout)
8. [What the analysers do](#what-the-analysers-do)
9. [Performance](#performance)
10. [Parallelism, checkpoints and long runs](#parallelism-checkpoints-and-long-runs)
11. [Verification and benchmarks](#verification-and-benchmarks)
12. [Python API](#python-api)
13. [Troubleshooting](#troubleshooting)
14. [Citation and license](#citation-and-license)

---

## Features

### 1. Hydrate order parameter (HOP)

Every water oxygen is described by a smoothed local environment (tetrahedrality
`qtet`, staggered/eclipsed bond counts `S`/`E`, coordination) and mapped onto a
continuous six-state probability spectrum:

| label | meaning |
|---|---|
| `liquid` | bulk liquid-like |
| `ice_Ih`, `ice_Ic` | hexagonal / cubic ice-like |
| `hydrate_crystal_like` | crystalline hydrate |
| `hydrate_precursor` | amorphous hydrate / precursor |
| `interface_or_uncertain` | interface or ambiguous |

The per-frame statistics (`H_total`, `H_crys`, `H_pre`, `Hyd_order`, `Ice`,
`Delta`, `Nmax_hyd`, `Nmax_ice`) go to the main time series; per-water labels can
be written to a text table and to a multi-model PDB (label in the B-factor) for
VMD/PyMOL.

### 2. Cage recognition

The default `--cage-search auto` first finds complete cages including vacancies
from the framework. Only unmatched guest sites can seed partial shells. These
are neighbourhood classifications, not proof of enclosure. Without a guest
selection only closed cages are reported. `water` or `auto --standard-cages-only`
skips partial search. Use `guest` for the original beam algorithm.

```bash
python -m hytopo -top benchmarks/genice_cases/sII_three_species.gro \
  -oxygen "name O" -guest "resname THF CH4 CO2" --find-cages -outdir mixed
python -m hytopo -top benchmarks/genice_cases/HS1_tba.gro -oxygen "name O" \
  --framework-br "name Br" --br-o-cutoff 3.6 \
  --guest-site "resname G0 and name C2 C3 C4" --find-cages --no-phase-analysis -outdir hs1
```

Closed surfaces require trivalent vertices, two faces per edge, connectivity,
Euler characteristic 2 and a supported face signature. `auto` keeps degree-two
rim nodes for open shells. After the radius prefilter (`--occupancy-radius`,
4.5 Å), a guest site must lie on the centroid side of all face planes (convex
approximation). The nearest qualifying cage wins. Multiple sites can occupy one
cage. `guest_id=-1` means unmatched, not physical vacancy if the selection is
incomplete. In auto `cage_stat.dat`, `total=complete_total+partial_total`;
`empty_total` and `empty_5^12` etc. are subsets of complete cages only.

Experimental semiclathrate support: repeat `--guest-site` instead of `-guest`
for disjoint selectors, each split by residue. Use one per arm for a single
TBA residue; the HS1 fixture already has separate G0 residues. `guest_sites.tsv`
maps site IDs to residues. Counts and tracking are per **site**, not per ion.
Framework Br connects only to water O. Calibrate the Br–O cutoff for your
system. HOP stays water-only and does not filter ionic graphs. These options
require residue topology. There is no TBAB phase classifier. Recreate the
[GenIce2 controls](benchmarks/genice_cases/results.json) with
`python -m benchmarks.genice_matrix NEW_DIRECTORY`.

In legacy `guest` mode:

* chordless rings of 4–6 oxygens are perceived once per frame (Numba DFS), with
  a planarity gate on each ring;
* rings facing a guest are assembled into a closed polyhedron by a beam search
  over faces (bitmask state, Numba kernel), validated by the Euler
  characteristic, edge-sharing and connectivity;
* 13 standard topologies are recognised (`5^12`, `5^12 6^2`, `5^12 6^4`,
  `4^3 5^6 6^3`, `5^12 6^8`, …), plus half cages, partial cages, incipient,
  open and distorted cages;
* a HOP-based candidate mask skips water that cannot belong to a cage, which is
  what makes the search affordable on large systems.

### 3. Guest molecule recognition

A guest is a **molecule**, not an atom:

* with topology (`.tpr`, `.gro`, `.pdb`) the atoms selected by `-guest` are
  grouped by residue;
* without topology (extended XYZ) bonds are inferred from covalent radii with
  `d <= 1.15 (r_i + r_j)` (configurable), using a periodic-aware capped-distance
  neighbour list;
* each molecule contributes one periodic-aware centre, so an all-atom CH4 is one
  guest and a CO2 is one guest.

Selecting only the central atom (`-guest "resname CH4 and name C"`) makes each
guest a single atom — the numbers then match a united-atom model.

### 4. Cage tracking

Cages are linked between frames by water-set Jaccard overlap, guest identity and
type continuity, with a tolerance for missed detections. Outputs:

* cage lifetimes per track,
* cage type transition events and their aggregated summary,
* guest occupancy per cage (empty / single / multiple),
* cage shape quality: mean and spread of the centre-to-vertex radius,
  sphericity `1 - std/mean`, and anisotropy from the vertex covariance,
* guest escape (cage lost) and recapture (cage reformed around the same guest).

### 5. Hydrate phase from cage-centre spatial association

Cages are linked when they share a **validated** face: at least three common
water oxygens, the two centres on opposite sides of the shared polygon, and
`|d(centre,centre) - (d_a + d_b)|` within tolerance. The connected components of
that network are the crystal domains. The phase (`sI`, `sII`, `sH`, `mixed`) is
assigned from the composition of the largest domain, scaled by the lattice
coherence, and cross-checked against the ideal structures shipped in
`hytopo/ideal_crystal/`:

* reference cage-centre distance signatures are extracted from `sI.pdb`,
  `sII.pdb` and `sH.pdb` on first use and cached;
* the observed face-sharing distance distribution is compared with each
  reference (abundance-weighted) so a structure with a few stray `5^12 6^4`
  cages is not mistaken for `sII`;
* the report also gives the domain size (cages), domain radius (Å) and the
  fraction of cages outside the largest domain (interface + amorphous).

The old composition-only decision remains available with `--no-ideal-reference`.

### 6. Nucleation

For local embryo tracking use `--nucleus-path` (implies `--find-cages`) or `--nucleus-only` (also disables full guest/atom dumps, phase and conventional lifetime tracking). Requires HOP and `auto` or `water`. Use equally spaced frames with increasing times.

```bash
python -m hytopo -top ../nucleation/npt.tpr -traj ../nucleation/npt.xtc \
  -guest 'resname CH4' --nucleus-only --stop 5001 --n-procs 6 -outdir npt_path
```

The legacy rounded `Nmax_hyd` measures a probability-weighted global component. Local analysis instead links closed cages and connected guest shells (≥6 faces, closure ≥0.45) on opposite sides of a common face. A lineage needs ≥8 shared waters and ≥40% overlap relative to the smaller set, allowing 100 ps missing. Periodic winding invalidates the finite-cluster centroid. Growth is screened retrospectively over 5 ns: ≥3 sites including ≥1 closed in the initial 1 ns; ≥5 sites including ≥2 closed in the last 1 ns; ≥70% sample support within each window and ≥70% presence overall, with median size increasing by ≥2. Separately check recurrence of identical closed frameworks, not continuous lifetimes. Use `--help` for adjustable `--nucleus-*` parameters.

The `05_nucleation` tables include component IDs, split/merge links, membership overlaps, guest histories, threshold sensitivity and snapshots (Å, ps, zero-based frames and site IDs, one-based atom indices). These are local growth candidates, not a thermodynamic critical size or committor measurement.

### Template screening and committor analysis

`--template auto` checks the first up to three source frames, even if `--start` is later. Each must contain ≥8 connected complete cages in the largest domain and retain ≥50% of the first domain’s water. The result is evidence of pre-existing hydrate, not proof of how it formed. Override with `present` or `absent`.

Use a compatible production TPR, XTC, MDP and a matching TOP/ITP set, one common target temperature, and GROMACS on PATH. `check` compares the time step, thermostat and temperature with the optional log and water geometry where supported. `prepare` extracts the full configuration (never the display PDB), assigns independent velocity and stochastic seeds, and validates the generated topology. Choose calibrated basins before launching.

```bash
hytopo committor check npt
hytopo committor prepare npt --frame 2198
hytopo committor run shots_npt_2198 --limit 2
hytopo committor score shots_npt_2198
```

Only `run` starts MD. Without `--limit` it runs all pending shots (default `--shots 120 --ps 5000`, 600 ns in total). `--interval 20 --hold 500` sets output and residence in ps. First sustained arrival at ≤`--a-max 0` or ≥`--b-min 8` closed cages in the largest connected domain defines A/B. `--members` instead of `--frame` infers the frame and requires overlap of at least eight original water oxygens. This measures a different, material-specific probability. `committor.json` reports B/(A+B) for decided runs and exact binomial 95% limits. Undecided shots are not failures. `near_half` requires all trials decided and the interval inside [0.40, 0.60]. This is a fixed-sample screening convention, not proof of a critical nucleus. Never pool configurations or reuse identical seeds.

### 7. Directed cage-state pathways

`08_plots/cage_transition_pathways.{pdf,svg,png}` combines a chord diagram and a mirrored frequency plot. The ribbon starts in its source colour and points to the destination. Ribbon width encodes counts. The graph displays up to ten state pairs ranked by combined traffic within nine nodes. A → B and B → A are distinct, with A → B the more frequent direction within each pair. Neither colour is a universal growth label. All observed transitions remain in the tables.

Frequency = event count divided by **the entire analysed time span** in ns, including initial and final periods without cages. It is not a rate constant or a conditional probability. With no positive duration only counts are meaningful. Compare equivalent selections and output intervals.

- Compact: `02_cages/site_transition_frequency.tsv` compares successive raw assignments for each guest site, including closed → closed switches. `Unassigned` is not a liquid label. `site_flux.tsv` and `site_transitions.tsv` group changes. The `site_pathways` plot shows entries and exits.
- Full tracking: `03_tracking/cage_transition_network_edges.dat` combines changes in tracked cages with guest environment changes smoothed over three observations. Appearance/disappearance is bookkeeping, not a physical liquid state. The matrix `cage_transition_network` shows log₁₀(1 + count). The raw site table is separate and may give different counts.

No changes means no arrow diagram. Replot a saved tracking network with `from hytopo.network import generate_network_from_tables` followed by `generate_network_from_tables("run/03_tracking", outdir="run")`.

### 8. Reports and sampling-aware lifetimes

Read `report.html` (embedded figures), `final_summary.txt` (English) or `summary_zh.md` (Chinese). PDF/SVG retain editable text, PNG is 400 dpi. Use a fresh output folder for each analysis.

`03_tracking/cage_lifetime.dat` is a **track span**, including tolerated misses and changes of type. `closed_cage_runs.tsv` instead requires the same closed type and exact framework membership on consecutive analysed samples; a missing detection or water exchange splits the run. Guest replacement alone does not. Empty cages are included. For one uninterrupted episode and perfect classification, first and last detections at tᵢ and tⱼ give lower and upper bounds tⱼ − tᵢ and tⱼ₊₁ − tᵢ₋₁. Boundary runs lack a finite upper bound. One detection between two absences at 100 ps spacing means 0–200 ps, not a measured zero. Hidden breaks and undetected short events are not recoverable from those coordinates.

`cage_persistence.tsv` uses each observed closed cage as a time origin, excluding origins without follow-up. `continuous` requires closure at every sample; `intermittent` only at the endpoints. Their difference is the fraction that disappeared and returned. `miss_fraction` is the fraction of currently known runs missed under thinning by s, averaged over all s offsets. Each m-sample run contributes max(0, 1 − m/s). It is not the missing fraction at the original resolution. On a regular grid `exponential_scale_ps = −lag / ln(continuous)` is a diagnostic conditional on a single exponential, not a corrected lifetime. Do not combine inconsistent lag estimates.

Example: `hytopo npt --lifetime-target-ps 5 --md-step-ps 0.002` suggests spacing ≤0.5 ps and writes `sampling_override.mdp` with `nstxout-compressed = 250`. The step must be verified independently. This is an output-only snippet, not a complete MDP. Start with stride 1. If stored frames remain too sparse, collect high-cadence segments from valid checkpoints, then compare persistence curves on finer and coarser grids. The ten-sample target is a heuristic, not a guarantee.

### 9. Engineering

* all-core multiprocessing by default (CPU-affinity and cgroup aware), with the
  worker count limited to the number of frames;
* checkpoint / resume (`--checkpoint-every`, `--resume`) that reproduces a clean
  run byte for byte;
* progress bar with rate and ETA;
* Numba kernels with pure-Python fallbacks (`--no-numba`);
* regression harness that fingerprints a frame result and fails loudly if a
  kernel change alters the science.

---

## Installation

### From source (recommended)

```bash
git clone https://github.com/surfactant80/hytopo.git
cd hytopo
pip install .
```

or, for development (editable install):

```bash
pip install -e ".[dev]"
```

### From a wheel

```bash
pip install hytopo-1.1.1-py3-none-any.whl
```

### With conda

```bash
conda create -n hytopo python=3.11
conda activate hytopo
conda install -c conda-forge numpy scipy mdanalysis numba matplotlib networkx
pip install .
```

The command is then available as `hytopo`. Without installing:

```bash
python -m hytopo -h
```

---

## Requirements

| package | version | role |
|---|---|---|
| Python | ≥ 3.10 | |
| numpy | ≥ 1.22 | arrays, linear algebra |
| scipy | ≥ 1.8 | spherical harmonics |
| MDAnalysis | ≥ 2.0 | trajectory I/O, periodic distances |
| numba | ≥ 0.56 | ring perception, cage assembly |
| matplotlib | ≥ 3.5 | plots and the report figures |
| networkx | ≥ 2.8 | transition network |

Optional: `pytest` for the test suite.

Numba is used through cached kernels; a system without numba still runs, just
slower (`--no-numba` forces the Python fallbacks).

---

## Quick start

Minimal HOP-only run:

```bash
hytopo -top system.tpr -traj traj.xtc
```

HOP plus cage search:

```bash
hytopo -top system.tpr -traj traj.xtc -guest "resname CH4" --find-cages
```

Production run with sparse visualisation output:

```bash
hytopo -top system.tpr -traj traj.xtc \
  -start 0 -stop 10001 -stride 2 \
  -guest "resname CH4" --find-cages \
  --cage-pdb-stride 100 --hop-pdb-stride 1000 \
  -outdir hydrate_analysis
```

Cage search only (no HOP):

```bash
hytopo -top system.tpr -traj traj.xtc -guest "resname CH4" \
  --find-cages --skip-hop --no-nucleation
```

Periodic extended XYZ:

```bash
hytopo -top trajectory.etxyz -water "element O" -oxygen "element O" \
  -guest "element C" --find-cages
```

After the run, open `hydrate_analysis/report.html`.

---

## Input and selections

| option | meaning | default |
|---|---|---|
| `-top`, `--top` | topology / structure (unless using a prefix) | – |
| `-traj`, `--traj` | trajectory file | topology only |
| `-water`, `--water-selection` | water molecules | `resname SOL` |
| `-oxygen`, `--oxygen-selection` | water oxygens | `name OW` |
| `-guest`, `--guest-selection` | guest atoms / molecules | none |
| `-start`, `--start` | first frame | 0 |
| `-stop`, `--stop` | stop frame (exclusive) | end |
| `-stride`, `--stride` | frame stride | 1 |

The oxygen selection is applied as `(water) and (oxygen)`. For extended XYZ the
selection grammar is `all`, `element X`, `name X`, `species X`, `resname X`,
`index a:b`.

Guest grouping (`-guest-grouping`): `auto` (residues with topology, bonds
without), `residue`, `bonded`, `none` (one guest per atom, legacy). The bond
criterion is `d <= scale (r_i + r_j)` with `--guest-bond-scale` (default 1.15).

---

## Command-line options

Run `hytopo -h` for the full list. Groups:

**Analysis mode** — `--find-cages`, `--skip-hop`, `--no-exclude-liquid`,
`--include-ice-for-cage`, `--standard-cages-only`.

**HOP parameters** — `--oo-cutoff` (3.5), `--dist-smooth` (0.15), plus the
thresholds `--hyd-crys-*`, `--hyd-pre-*`, `--ice-q-min`, `--coord-min/max`,
`--pc-hyd`, `--pc-ice`, `--delta-s`, `--c-e-center`, `--sigma-ce`,
`--sigma-count`.

**Cage parameters** — `--cage-oo-cutoff` (3.6), `--guest-radius` (6.2),
`--face-radius` (7.2), `--min-ring`/`--max-ring` (4/6), `--ring-planarity`
(1.5 Å), `--max-local-cycles` (5000 per frame), `--max-rings-per-guest` (56),
`--beam-width` (64), `--candidate-limit` (20), `--cage-dedup-overlap` (0.85),
the partial-cage thresholds, and the candidate-mask probabilities
(`--liquid-exclude-prob`, `--hyd-candidate-prob`, `--ice-candidate-prob`),
`--ring-backend {auto,python,numba}`.

**Tracking** — `--no-tracking`, `--tracking-gap`, `--tracking-water-overlap`,
`--tracking-same-guest-overlap`, `--tracking-dedup-overlap`,
`--occupancy-radius`, `--occupancy-center`.

**Phase** — `--no-phase-analysis`, `--phase-min-cages`,
`--phase-min-confidence`, `--phase-transition-persistence`,
`--phase-mixed-margin`, `--phase-lattice-cutoff`,
`--phase-lattice-tolerance`, `--phase-min-coherence`,
`--no-ideal-reference`, `--phase-reference-weight`.

**Nucleation** — `--no-nucleation`, `--nucleation-method
{fixed,adaptive,commitment}`, `--nucleation-min-size`,
`--nucleation-persist-frames`, `--nucleation-allow-gaps`,
`--nucleation-baseline-frames`, `--nucleation-baseline-sigma`,
`--nucleation-adaptive-min-size`, `--nucleation-min-growth`,
`--nucleation-min-slope`.

**Output** — `-outdir`, `--timeseries`, `--labels`, `--no-labels`,
`--label-stride`, `--hop-pdb`, `--no-hop-pdb`, `--hop-pdb-stride`,
`--cage-stat`, `--shell-stat`, `--cage-pdb-dir`, `--no-cage-pdb`,
`--cage-pdb-stride`, `--no-plots`, `--no-report`.

**Performance** — `--no-numba`, `--serial`, `--n-procs`, `--chunksize`,
`--checkpoint-every`, `--resume`.

**Misc** — `-q/--quiet`, `--verbose-guests`.

---

## Output layout

Outputs are grouped into numbered category directories:

```text
hydrate_analysis/
  report.html                     one-page English summary (self-contained)
  README.txt                      manifest of every file
  final_summary.txt               plain-text summary
  summary_zh.md
  01_timeseries/hydrate_timeseries.dat
  02_cages/cage_stat.dat
  02_cages/guest_shell.dat
  02_cages/site_flux.tsv, site_transitions.tsv, site_transition_frequency.tsv
  02_cages/guest_sites.tsv
  03_tracking/closed_cage_runs.tsv, lifetime_sampling.json, cage_persistence.tsv
  02_cages/cage_center_distances.dat
  03_tracking/cage_lifetime.dat
  03_tracking/cage_transitions.dat
  03_tracking/cage_transition_summary.dat
  03_tracking/cage_occupancy.dat
  03_tracking/cage_quality.dat
  03_tracking/guest_events.dat
  03_tracking/cage_transition_network_{nodes,edges}.dat
  03_tracking/cage_network_events.dat
  04_phase/hydrate_phase_timeseries.dat
  04_phase/hydrate_phase_transitions.dat
  04_phase/phase_domains.dat
  05_nucleation/template_check.json, nucleus_site.json
  05_nucleation/growth_candidates.tsv, candidate_path.tsv, sensitivity.tsv
  05_nucleation/candidate.pdb, candidate.ndx, candidate_members.tsv
  05_nucleation/nucleation_summary.txt
  05_nucleation/nucleation_timeseries.dat
  06_labels/hydrate_labels.dat
  06_labels/hydrate_labels.pdb
  07_cages_pdb/cages_frame_*.pdb
  08_plots/cage_transition_pathways.{pdf,svg,png}
  08_plots/*.{pdf,svg,png}
  09_views/view_*.vmd, view_*.pml
```

Most tables are TSV. Legacy network tables use whitespace and `#` headers; `# elapsed_ns` records duration for replotting. Only enabled modules write data.

Key columns:

* `hydrate_timeseries.dat` — HOP statistics, `Nmax_hyd`/`Nmax_ice`, one column
  per cage type, `total_cages`.
* `hydrate_phase_timeseries.dat` — `phase`, `confidence`, per-phase scores,
  composition, `domain_size`, `domain_radius`, `interface_fraction`,
  `coherence`, `n_domains`, and the ideal-structure reference scores.
* `phase_domains.dat` — one row per crystal domain (rank, size, phase, score,
  radius).
* `cage_center_distances.dat` — face-sharing centre-centre distances per cage
  type pair (count, mean, median, min, max).
* `cage_quality.dat` — per-cage sphericity and anisotropy.
* `guest_events.dat` — escape / recapture events.

---

### Cage PDB residue names

`07_cages_pdb/cages_frame_*.pdb` stores **one HETATM residue per cage**:

* `resid` is the cage index within the frame;
* the first atom of each residue, `CNT` with residue name `CGE` (element `X`),
  marks the cage centre;
* every water oxygen of that cage carries the cage-type residue name, a
  pseudo-element in the `name`/`element` columns, and the same type code in the
  B-factor column, so VMD/PyMOL can colour by type;
* `CONECT` records follow the ring edges of the cage, and coordinates are
  unwrapped around the centre so a cage crossing the periodic boundary stays
  whole.

PDB residue names are limited to three characters, so cage types that share a
code are distinguished by the B-factor:

| residue | cage type | pseudo-element | B-factor |
|---|---|---|---|
| `SML` | `5^12` | C | 1 |
| `LR1` | `5^12 6^2` | N | 2 |
| `LR2` | `5^12 6^4` | S | 3 |
| `SHM` | `4^3 5^6 6^3` | P | 4 |
| `SHL` | `5^12 6^8` | F | 5 |
| `T13` | `5^12 6^1` | O | 6 |
| `T15` | `5^12 6^3` | B | 7 |
| `T17` | `5^12 6^5` | I | 8 |
| `T18` | `5^12 6^6` | K | 9 |
| `A13` | `4^1 5^10 6^2` | V | 10 |
| `A14` | `4^1 5^10 6^3` | Ti | 11 |
| `A15` | `4^1 5^10 6^4` | Cr | 12 |
| `A16` | `4^2 5^8 6^4` | Mn | 13 |
| `HSM` | `half 5^12` | Xe | 21 |
| `HLR` | `half 5^12 6^2` / `half 5^12 6^4` | Xe | 22 / 23 |
| `HSH` | `half 4^3 5^6 6^3` / `half 5^12 6^8` | Xe | 24 / 25 |
| `HT1` | `half 5^12 6^1` / `6^3` / `6^5` / `6^6` | Xe | 26 / 27 / 28 / 29 |
| `HA1` | `half 4^1 5^10 6^2` / `6^3` / `6^4`, `half 4^2 5^8 6^4` | Xe | 30 / 31 / 32 / 33 |
| `P12` | `partial 5^12` | Al | 45 |
| `P14` | `partial 5^12 6^2` | Si | 46 |
| `P16` | `partial 5^12 6^4` | Cl | 47 |
| `INC` | incipient cage | Y | 41 |
| `OPN` | open cage | Zr | 42 |
| `DST` | distorted cage | Nb | 43 |
| `PAR` | generic partial cage | Xe | 44 |
| `OTH` | other | Xe | 50 |

The same codes appear in the `cage_type` column of the tracking and transition
tables, so a residue name maps one-to-one onto the statistics.


## What the analysers do

**HOP.** Each water oxygen is described by the four nearest neighbours: the
tetrahedrality `qtet` and the correlation `q3m` of the local bond-orientation
vectors. Pair correlations are turned into staggered/eclipsed bond counts,
smoothed over the first neighbour shell (CSR graph, mixing 0.15), and passed
through Fermi/Gaussian gates to obtain the phase propensities. The label is the
most confident state that also passes the structural gates.

**Cages.** `auto` and `water` assemble a trivalent connected surface from shared rings before assigning guests. `auto` then scores faces near unmatched guests. Only `guest` uses beam search around every guest.

**Phase.** Face-sharing cage centres form a lattice; the largest connected
component is the crystal domain. Composition is taken over that domain and
blended with the ideal-structure distance check, so isolated or defective cages
cannot flip the phase.

**Nucleation.** `Nmax_hyd` must exceed a threshold persistently (with optional
gaps). The `fixed` method uses `--nucleation-min-size`; `adaptive` derives the
threshold from the initial baseline; `commitment` additionally requires growth
and a positive slope.

---

## Performance

Separate JIT warmup, frame analysis, tracking and file I/O when benchmarking. For long runs use compact mode or reduce PDB output. `--n-procs 0` chooses the available CPU pool. Reduce workers if memory or I/O is limited. See [benchmark methods](benchmarks/PERFORMANCE.md).

## Parallelism, checkpoints and long runs

Multiprocessing is on by default. The worker count is
`min(usable CPUs, number of frames)`, where "usable" honours
`HYTOPO_NPROCS`, scheduler affinity, cgroup CPU quotas and SLURM/PBS/SGE
variables. Control it with `--n-procs N`, or disable with `--serial`.

Long runs can be interrupted and resumed:

```bash
hytopo ... --checkpoint-every 200 --outdir run
# ... crash or Ctrl-C ...
hytopo ... --checkpoint-every 200 --outdir run --resume
```

The checkpoint stores the tracker state and the byte offsets of every output
file; on resume the files are truncated to those offsets and the run continues.
A resumed run is byte-identical to an uninterrupted one.

---

## Verification and benchmarks

`hytopo.benchmark_regression` fingerprints a frame result (HOP statistics, label
hash, full cage list, cage counts, complete guest-shell table) and compares it
with a stored reference:

```bash
python -m hytopo.benchmark_regression \
  -top system.tpr -traj traj.xtc -guest "resname CH4" \
  --frames 0,500,1000,1500 --golden my_reference.json --write-golden
```

It prints the wall time per frame and `REGRESSION : PASSED/FAILED`. Create a
reference with `--golden file --write-golden`.

`hytopo.benchmark_scaling` measures the local-graph construction on synthetic
million-atom systems.

The test suite:

```bash
python -m unittest discover -s hytopo -t .      # or: python -m unittest hytopo.test_core
```

---

## Python API

```python
from hytopo.config import AnalysisConfig, TrajectoryConfig, CageParameters
from hytopo.runner import run

config = AnalysisConfig(
    trajectory=TrajectoryConfig(top="system.tpr", traj="traj.xtc",
                                guest_selection="resname CH4"),
    find_cages=True,
)
run(config)
```

The per-frame building blocks are also importable
(`hytopo.cage.analyze_cages_for_frame`, `hytopo.hop.analyze_hop_from_graph`,
`hytopo.cage_lattice.build_cage_lattice`, `hytopo.phase.classify_phase`,
`hytopo.tracking.CageTracker`).

---

## Troubleshooting

**`No water oxygen atoms found`** — the selection does not match. For GROMACS
the usual pair is `-water "resname SOL" -oxygen "name OW"`; check with
`-oxygen "name O"` or `element O`.

**No cages** — use the prefix shortcut or `--find-cages`. Check periodic dimensions, oxygen names, Å distances and HOP filtering. Closed cages do not require guests.

**No nucleation output** — check `05_nucleation/template_check.json`. Pre-existing hydrate suppresses spontaneous nucleation; `--template absent` overrides it. Check `--no-nucleation` and `--skip-hop`.

**Very slow or out of memory** — check `--n-procs` (each worker loads the
topology itself), reduce `--max-rings-per-guest`/`--beam-width`, or set
`--cage-pdb-stride`/`--hop-pdb-stride` so fewer PDB frames are written.

**Numba problems** — `--no-numba` falls back to the equivalent Python kernels.

**MDAnalysis cannot read the trajectory** — for GROMACS use `.tpr` + `.xtc`;
the topology and trajectory must describe the same atoms.

**No pathway figure** — provide multiple samples with guests or use tracking. Check that the relevant table contains changes and plots are enabled.

## Citation and license

Please cite the journal article and state the software version. See [CITATION.cff](CITATION.cff).

> Zherui Chen, Shuquan Huang, Ke Xu, Zhanbo Li, Xinyu Song, Haijun Wang, Dingyuan Tang, Qingxia Liu, and Yajun Deng. [HyTopo: A High-Performance Hierarchical Algorithm for Mapping the Structural Evolution and Transition Networks of Gas Hydrates](https://pubs.acs.org/enfuem/article/doi/10.1021/acs.energyfuels.6c04935/5498801/HyTopo-A-High-Performance-Hierarchical-Algorithm). *Energy & Fuels* (2026). DOI: [10.1021/acs.energyfuels.6c04935](https://doi.org/10.1021/acs.energyfuels.6c04935).

```bibtex
@article{Chen2026HyTopo,
  author = {Chen, Zherui and Huang, Shuquan and Xu, Ke and Li, Zhanbo and
            Song, Xinyu and Wang, Haijun and Tang, Dingyuan and Liu, Qingxia and Deng, Yajun},
  title = {{HyTopo}: A High-Performance Hierarchical Algorithm for Mapping the
           Structural Evolution and Transition Networks of Gas Hydrates},
  journal = {Energy \& Fuels},
  year = {2026},
  doi = {10.1021/acs.energyfuels.6c04935},
  url = {https://doi.org/10.1021/acs.energyfuels.6c04935}
}
```

**License.** hytopo is distributed under the **GNU Lesser General Public
License, version 3 or (at your option) any later version** (LGPL-3.0-or-later);
see `LICENSE` (LGPL-3.0) and `COPYING` (GPL-3.0, which the LGPL incorporates by
reference). You may use hytopo as a library in your own code — including
proprietary code — and redistribute modified versions of hytopo under the LGPL.
