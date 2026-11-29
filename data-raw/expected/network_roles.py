# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""Reference values for the Zi-Pi roles and global efficiency.

Reads the graphs that data-raw/expected/network_roles.r writes to
data-raw/expected/network_roles/ (adj_<i>.csv: a network's weighted
adjacency matrix, every feature, as hexadecimal floats; mod_<i>.csv: each
feature's module, a cluster-0 feature in a module of its own), and writes:

  bct_<i>.csv  bctpy's module_degree_zscore() and participation_coef() of
               the binary adjacency matrix, then of the weighted one (four
               columns: Z, P, Z, P), as hexadecimal floats.
  nx_<i>.csv   NetworkX's global_efficiency() of the graph of the features
               with edges.

bctpy (GPL-3) was run for its outputs only; no source of it was read.

Prerequisites: Python 3 with numpy, bctpy 0.6.1 and NetworkX 3.7
(BSD-3-Clause), the versions the fixtures were made with. Run from the
repository root:

    Rscript data-raw/expected/network_roles.r REF_DIR
    python data-raw/expected/network_roles.py
    Rscript data-raw/expected/network_roles.r REF_DIR
"""

import os
import sys
import warnings

import numpy as np
import bct
import networkx as nx

warnings.simplefilter("ignore")
assert nx.__version__ == "3.7", nx.__version__

DIR = sys.argv[1] if len(sys.argv) > 1 else os.path.join("data-raw", "expected", "network_roles")


def read_hex(path):
    with open(path) as f:
        return np.array([[float.fromhex(v) for v in line.strip().split(",")]
                         for line in f if line.strip()])


def write_hex(path, rows):
    with open(path, "w") as f:
        for row in rows:
            f.write(",".join(float(v).hex() for v in row) + "\n")


i = 1
while os.path.exists(os.path.join(DIR, "adj_%d.csv" % i)):
    W = read_hex(os.path.join(DIR, "adj_%d.csv" % i))
    with open(os.path.join(DIR, "mod_%d.csv" % i)) as f:
        ci = np.array([int(v) for v in f.read().split()])
    B = (W > 0).astype(float)
    cols = [
        bct.module_degree_zscore(B, ci), bct.participation_coef(B, ci),
        bct.module_degree_zscore(W, ci), bct.participation_coef(W, ci)]
    write_hex(os.path.join(DIR, "bct_%d.csv" % i), np.column_stack(cols))

    G = nx.from_numpy_array(B)
    G.remove_nodes_from([v for v in list(G.nodes) if G.degree(v) == 0])
    write_hex(os.path.join(DIR, "nx_%d.csv" % i), [[nx.global_efficiency(G)]])
    i += 1

print(i - 1, "networks")
