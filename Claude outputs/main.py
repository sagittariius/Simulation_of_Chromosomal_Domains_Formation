"""
main.py: runs the full pipeline.

1. Loop extrusion simulation on chr14 65-70 Mb, without (p = 0) and
   with (p = 0.99) CTCF blocking.
2. For each: loop statistics, loop arc plot, loop-based contact map,
   P(s) curve and score vs Rao et al. (2014) Hi-C.
3. Shortest-path contact map (p = 0.99).
4. Simulated loops vs Rao et al. (2014) loops, if the loop list is in data/.

Inputs are read from data/, figures are saved to results/.

Run:
    python main.py
"""

import os
import sys
import random

# Modules live in src/; let Python find them
ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(ROOT, "src"))

import matplotlib
matplotlib.use("Agg")  # save figures without opening windows
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np

from dataclass import Sequence, OrderedPair, Cohesin
from parsers import genome_parser, ctcf_to_position
from loop import loop, build_contact_map, loop_stats, BP_PER_BIN
from sh_loop import average_contact
from visualization import plot_arcs
from pcurves import p_curves, normalization, score
import hic_compare as hc

# Settings
CHROM = "chr14"
BOUNDS = (65_000_000, 70_000_000)
N_COHESINS = 40
TIME = 100_000
SEED = 1
RAO_RES = 10_000                      # Rao Hi-C bin size (bp)

DATA = os.path.join(ROOT, "data")
RESULTS = os.path.join(ROOT, "results")
CTCF_FILE = os.path.join(DATA, "ctcf_whole_genome.bed")
RAO_MATRIX = os.path.join(DATA, "rao_chr14_65-70Mb_10kb.npy")
RAO_LOOPS = os.path.join(DATA, "GSE63525_GM12878_primary+replicate_HiCCUPS_looplist.txt.gz")


def simulate(positions, prob_block):
    """Runs one loop extrusion simulation; returns the sequence, snapshots and loop sizes."""
    random.seed(SEED)
    seq = Sequence(length=(BOUNDS[1] - BOUNDS[0]) // BP_PER_BIN, ctcf_positions=positions)
    cohesins = [Cohesin(position=OrderedPair(-1, -1)) for _ in range(N_COHESINS)]
    snapshots, loop_sizes = loop(cohesins, seq, TIME, prob_block)
    return seq, snapshots, loop_sizes


def save_contact_map(seq, snapshots, prob_block, bin_width=10):
    """Saves the loop-based observed/expected contact map."""
    contact = build_contact_map(seq, snapshots, bin_width).observed_over_expected()
    start_mb, end_mb = BOUNDS[0] / 1e6, BOUNDS[1] / 1e6
    plt.imshow(contact, cmap="YlOrRd", extent=[start_mb, end_mb, end_mb, start_mb])
    plt.colorbar(label="Observed / expected contact")
    plt.xlabel(f"{CHROM} position (Mb)")
    plt.ylabel(f"{CHROM} position (Mb)")
    plt.title(f"CTCF Blocking (p = {prob_block})")
    plt.savefig(os.path.join(RESULTS, f"contact_map_p{prob_block}.png"), dpi=150)
    plt.close()


def save_shortest_path_map(seq, snapshots, bin_width=30):
    """Saves the shortest-path contact map."""
    contact = average_contact(snapshots, seq, bin_width, n=20)
    plt.imshow(contact, cmap="YlOrRd", norm=LogNorm())
    plt.colorbar(label="Contact probability")
    plt.title("Shortest-path contact map (p = 0.99)")
    plt.savefig(os.path.join(RESULTS, "contact_map_shortest_path.png"), dpi=150)
    plt.close()


def compare_loops(snapshots):
    """Compares simulated loops with Rao loops and saves an arc plot."""
    # Convert loop ends from simulation sites to Rao's 10 kb bins
    snaps_10kb = [[(l * BP_PER_BIN // RAO_RES, r * BP_PER_BIN // RAO_RES) for l, r in s]
                  for s in snapshots[len(snapshots) // 2:]]
    n_bins = (BOUNDS[1] - BOUNDS[0]) // RAO_RES
    sim_loops = hc.find_sim_loops(snaps_10kb, 1, n_bins)
    real_loops = hc.load_rao_loops(RAO_LOOPS, CHROM, BOUNDS[0], BOUNDS[1], RAO_RES)
    found, correct = hc.match_loops(sim_loops, real_loops)
    print(f"Loops: {correct}/{len(sim_loops)} simulated loops match Rao; "
          f"{found}/{len(real_loops)} Rao loops found")
    hc.plot_loop_arcs(sim_loops, real_loops, RAO_RES, BOUNDS[0],
                      os.path.join(RESULTS, "loop_arcs.png"))
    plt.close()


def main():
    os.makedirs(RESULTS, exist_ok=True)
    genome = genome_parser(CTCF_FILE)
    positions = ctcf_to_position(genome, CHROM, BP_PER_BIN, BOUNDS)

    # Real Hi-C P(s): downloaded once, then loaded from file
    if os.path.exists(RAO_MATRIX):
        rao = np.load(RAO_MATRIX)
    else:
        rao = hc.load_hic(CHROM, BOUNDS[0], BOUNDS[1], RAO_RES)
        np.save(RAO_MATRIX, rao)
    dist_rao, cont_rao = p_curves(rao, RAO_RES)
    cont_rao = normalization(dist_rao, cont_rao)

    pcurve_fig = plt.figure()
    plt.loglog(dist_rao, cont_rao, label="Rao 2014 Hi-C")

    for p in (0.0, 0.99):
        print(f"--- p = {p} ---")
        seq, snapshots, loop_sizes = simulate(positions, p)
        loop_stats(snapshots, loop_sizes, seq.length)

        # Loop arcs from the final snapshot
        final = [(l, r) for l, r in snapshots[-1] if r > l]
        plot_arcs(final, path=os.path.join(RESULTS, f"arcs_p{p}.png"))
        plt.close()

        save_contact_map(seq, snapshots, p)

        # P(s) curve and score
        bin_width = 20  # 12 kb bins
        matrix = build_contact_map(seq, snapshots, bin_width).average()
        dist, cont = p_curves(matrix, bin_width * BP_PER_BIN)
        cont = normalization(dist, cont)
        print(f"P(s) score: {score(dist, cont, dist_rao, cont_rao):.3f}")
        plt.figure(pcurve_fig.number)
        plt.loglog(dist, cont, label=f"simulation, p = {p}")

    plt.figure(pcurve_fig.number)
    plt.xlabel("Genomic distance (bp)")
    plt.ylabel("Contact probability (relative to 60 kb)")
    plt.xlim(10_000, 2_500_000)
    plt.legend()
    plt.savefig(os.path.join(RESULTS, "pcurve.png"), dpi=150)
    plt.close()

    # The last simulation is p = 0.99
    print("--- Shortest-path map ---")
    save_shortest_path_map(seq, snapshots)

    if os.path.exists(RAO_LOOPS):
        print("--- Loop comparison ---")
        compare_loops(snapshots)
    else:
        print(f"Skipping loop comparison: {os.path.basename(RAO_LOOPS)} not in data/")

    print(f"Figures saved to {RESULTS}")


if __name__ == "__main__":
    main()
