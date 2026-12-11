# Simulation of Chromosomal Domain Formation by Loop Extrusion

02-601 Programming for Scientists, Fall Semester
Team: Anastasiia Streltsova, Ryan Quach, Grace Gupta

## Goal

We simulate 1D cohesin loop extrusion on human chr14 (65–70 Mb),
following Fudenberg et al. 2016, "Formation of Chromosomal Domains
by Loop Extrusion". CTCF sites act as barriers that block cohesin.
From the simulated loops we build contact maps and compare them
with Hi-C data from Rao et al. 2014 (GM12878).

## How to run

Requirements: Python 3.13.2, numpy, matplotlib, hicstraw, pytest

    pip install numpy matplotlib hicstraw pytest

Data files in `data/`:
- `ctcf_whole_genome.bed` — CTCF ChIP-seq peaks (<source>)
- `rao_chr14_65-70Mb_10kb.npy` — Rao 2014 Hi-C matrix for the region
  (downloaded with `hic_compare.load_hic`)
- `GSE63525_GM12878_primary+replicate_HiCCUPS_looplist.txt.gz` —
  Rao 2014 loop list (GEO GSE63525), used by `hic_compare.py`;
  not included in the repo

Run from the repo folder (not from inside `src/`):

    python src/main.py   # full pipeline; figures saved to results/
    pytest               # tests

Single steps can also be run on their own, e.g. `python src/loop.py`.

## Files

| File | Contents |
|---|---|
| `src/main.py` | Runs the full pipeline: loop-based maps, shortest-path map, P(s) |
| `dataclass.py` | `Cohesin`, `Sequence`, `ContactMap` classes |
| `loop.py` | Main simulation loop; contact map built from loop positions |
| `sh_loop.py` | Contact map built from shortest-path distances |
| `parsers.py` | Reads the CTCF bed file; converts peaks to lattice positions |
| `hic_compare.py` | Loads Rao Hi-C data; finds simulated loops; compares them with Rao loops |
| `visualization.py` | Arc plots and contact-map plots |
| `pcurves.py` | P(s) curves; score vs Rao Hi-C |
| `tests/test_cohesin.py` | Unit tests for cohesin movement and CTCF blocking |

All modules are in `src/`. Input data is in `data/`, figures are saved to `results/`.

## Model

- 1 site = 600 bp
- 40 cohesins (about 125 kb apart, close to the paper's 120 kb)
- Each step, an unbound cohesin binds at a random free site.
  A bound cohesin moves each leg one site outward.
- At a CTCF site, a leg is blocked with probability `prob_block`
  (default 1.0)
- Each step, a cohesin unbinds with probability 0.01
- Snapshots are taken every 10 steps. The second half is used
  for averaging.

## Contact maps

We have two approaches:

1. **Loop-based (`loop.py`)**: baseline contact ∝ 1/(1+d). Pairs
   inside a loop get a multiplier.
2. **Shortest-path (`sh_loop.py`)**: each loop is treated as a
   shortcut along the chromosome. Contact ∝ (shortest distance + 1)^-α,
   averaged over snapshots.

## Current results

All results: chr14 65–70 Mb, 40 cohesins, 1 site = 600 bp.
Maps average the second half of the snapshots.

### Loop-based contact maps (`loop.py`)

![Contact map, no CTCF blocking](results/contact_map_p0.0.png)

**No CTCF blocking (p = 0.0).** Observed/expected contact map,
6 kb per bin. Cohesins load and extrude anywhere, so loops are
spread evenly along the region. The result is a uniform band
along the diagonal with no domain structure.

![Contact map, CTCF blocking](results/contact_map_p0.99.png)

**CTCF blocking (p = 0.99).** Same map, but cohesin legs stop at
CTCF sites. Square domains appear along the diagonal. Each square
is a region between neighboring CTCF sites where loops build up.
Domains vary in size. This is the TAD-like pattern the paper
predicts.

### Shortest-path contact map (`sh_loop.py`)

![Contact map, shortest-path model](results/contact_map_shortest_path.png)

**Shortest-path model (CTCF blocking p = 1.0).** Contact
probability on a log scale; axes are bin indices (18 kb per bin).
Loops shorten the path along the chromosome, which raises contact
between distant regions. Small domains and dots near the diagonal
come from loops stopped at CTCF sites. Contact falls off with
distance, but that falloff is partly set by the model's power law.

### Loops in the final snapshot

![Loop arcs, no CTCF blocking](results/arcs_p0.0.png)

**No CTCF blocking (p = 0.0).** Each arc is one cohesin loop in
the last snapshot. The x-axis is lattice position (600 bp per
site). Arc width equals loop size. Loops are scattered, vary in
size, and some cross each other, because cohesins don't collide
in our model yet.

![Loop arcs, CTCF blocking](results/arcs_p0.99.png)

**CTCF blocking (p = 0.99).** Loops now group into clusters with
gaps in between. Within a cluster, nested loops often share an
end point at the same CTCF site. This is how the domains in the
contact map form.

### Contact probability vs distance, P(s) (`pcurves.py`)

![P(s) curves](results/pcurve.png)

P(s) is the mean contact at each genomic distance (each diagonal of the
map). Curves are normalized to 1 at 60 kb, the first distance shared by
simulation (12 kb) and Rao (10 kb) bins. The loop-based model matches
Rao below 60 kb, underestimates contact at 60 kb–1 Mb, and misses the
drop beyond 1 Mb. Score = mean |log10(simulation / Rao)| at shared
distances, 60 kb–1 Mb (lower is better): **0.217 at p = 0** (~1.65× off),
**0.144 at p = 0.99** (~1.39× off). CTCF blocking improves the fit.
One run, one seed.

## Known limitations / planned work

- Cohesins can pass through each other. In the paper, they stay put
  when they collide.
- CTCF orientation is ignored (the bed file has no strand
  information).
- Both contact models impose a power law by hand. Potentially planned:
  a Gaussian-chain polymer model.

## Questions for feedback

1. Is it enough to keep our two approaches, or is it worth also
   trying a Gaussian-chain polymer model?
2. Should the final presentation compare both contact-map approaches,
   or pick one?
3. Should we add P(s) curves to compare with the data?

## AI use

Test functions entirely Claude. Other functions: Claude assistance. Dataclass.py and base loop function had no assistance.
