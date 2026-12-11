"""
pcurves.py: Contact probability vs genomic distance, P(s).

Computes P(s) curves from contact matrices and compares the loop-based
simulation (with and without CTCF blocking) to real Hi-C data from
Rao et al. 2014 (GM12878, chr14 65-70 Mb, 10 kb bins).

Each curve is normalized to 1 at 60 kb, the first distance shared by the
simulation's 12 kb bins and Rao's 10 kb bins, so curves in different
units can be compared by shape.

Run:
    python pcurves.py

Output:
    pcurve.png — P(s) curves on log-log axes

Data:
    rao_chr14_65-70Mb_10kb.npy: Rao Hi-C matrix. Downloaded with
    hic_compare.load_hic on the first run (needs hicstraw), then loaded
    from this file.
"""

import numpy as np
import os
import random
import matplotlib.pyplot as plt
from dataclass import Sequence, OrderedPair, Cohesin
from parsers import genome_parser, ctcf_to_position
from loop import loop, build_contact_map, BP_PER_BIN
import hic_compare as hc

def p_curves(matrix, bin_size= 12000):
    """
    Average contact probability P(s) at each genomic distance s.
    Each diagonal d of the contact matrix holds all pairs taht are d bins apart.
    The means of d are P at distances d * bin_size.

    Args:
        matrix: square contact matrix (may contain NaN, e.g. real Hi-C)
        bin_size: base pairs per matrix bin

    Returns:
        distances: genomic distances in bp
        contacts: mean contact at each distance
    """
    rows, columns = matrix.shape
    distances = []
    contacts = []
    for d in range(1, rows):
        average = np.nanmean(np.diagonal(matrix, d))
        distances.append(d*bin_size)
        contacts.append(average)
    return np.array(distances), np.array(contacts)

def normalization(distances, contacts, ref_bp=60000):
    """
    Divide a P(s) curve by its value at ref_bp, so curves in different
    units (simulation vs Hi-C read counts) all equal 1 at that distance
    and can be compared by shape. 60 kb is the first distance shared by
    12 kb (simulation) and 10 kb (Rao) bins.

    Args:
        distances: genomic distances in bp
        contacts: contact values at those distances
        ref_bp: reference distance in bp
    Returns:
        contacts divided by the contact at ref_bp
    """
    index = 0
    for i in range(len(distances)):
        if distances[i] == ref_bp:
            index = i
    return contacts/contacts[index]
     

if __name__ == "__main__":
    bounds = (65_000_000, 70_000_000)
    genome = genome_parser("ctcf_whole_genome.bed")
    positions = ctcf_to_position(genome, "chr14", BP_PER_BIN, bounds)
    bin_width = 20   # 20 sites x 600 bp = 12 kb per map bin

    # Simulated P(s) with and without CTCF blocking
    for p in (0.0, 0.99):
        random.seed(1)
        seq = Sequence(length=(bounds[1] - bounds[0]) // BP_PER_BIN,
                       ctcf_positions=positions)
        cohesins = [Cohesin(position=OrderedPair(-1, -1)) for _ in range(40)]
        snapshots, loop_sizes = loop(cohesins, seq, 10000, p)
        matrix = build_contact_map(seq, snapshots, bin_width).average()
        distances, contacts = p_curves(matrix, bin_width * BP_PER_BIN)
        contacts = normalization(distances, contacts)
        plt.loglog(distances, contacts, label=f"simulation, p = {p}")

    # Real Hi-C P(s)
    rao_file = "rao_chr14_65-70Mb_10kb.npy"
    if os.path.exists(rao_file):
        rao = np.load(rao_file)
    else:
        rao = hc.load_hic("chr14", bounds[0], bounds[1], 10000)
        np.save(rao_file, rao)
    
    distances, contacts = p_curves(rao, 10000)
    contacts = normalization(distances, contacts)
    plt.loglog(distances, contacts, label="Rao 2014 Hi-C")

    plt.xlabel("Genomic distance (bp)")
    plt.ylabel("Contact probability (relative to 60 kb)")
    plt.legend()
    plt.xlim(10000, 2500000)
    plt.savefig("pcurve.png", dpi=150)