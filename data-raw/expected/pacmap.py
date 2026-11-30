#!/usr/bin/env python3
# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit
"""
Reference fixtures for ecodive::pacmap(), from the Python package pacmap
0.9.1 (numba 0.68.1, numpy 2.5.5, scikit-learn 1.9.1, faiss-cpu 1.13.2;
the pacmap version is asserted below).

Usage (from the package root; see data-raw/expected/pacmap.r):

    Rscript data-raw/expected/pacmap.r
    python data-raw/expected/pacmap.py data-raw/expected/pacmap
    Rscript data-raw/expected/pacmap.r

PaCMAP has no precomputed-distance mode, and works in single precision
with numba's random number generator. So, for the exact cases, PaCMAP's
own functions are run as plain Python (their numba `py_func`s, rebuilt
with these globals):

* numpy's float32 is mapped to float64, so the arithmetic is in double
  precision, as ecodive's;
* calculate_dist() looks up the distances given by pacmap.r (X is each
  sample's index), and compute_nearest_neighbors() returns the exact
  neighbours (by distance, then index; never the sample itself) in place
  of FAISS's approximate ones;
* np.random.seed() and np.random.randint() read shared draws: one row of
  uniform integers in 0 .. n - 1 per sample for its mid-near pairs, and
  one for its further pairs. PaCMAP reseeds with random_state + i * n_MN +
  j for sample i's j-th mid-near pair and random_state + i for its
  further pairs (random_state = 0 here); each seed is mapped to sample i,
  whose row is read on from where it stopped, as ecodive reads its PCG
  stream.

Everything else is PaCMAP's code: generate_pair() (sigma, scale_dist(),
sample_neighbors_pair(), sample_MN_pair_deterministic(),
sample_FP_pair_deterministic(), sample_FP()), and pacmap() for the
layout (find_weight(), pacmap_grad(), update_embedding_adam()), from the
pairs and the start 0.01 * P (P: ecodive's PCoA start, given as PaCMAP's
"PCA solution"), with snapshots after selected iterations. Y_f32 is the
final layout of PaCMAP's compiled (single precision) pacmap() from the
same pairs and start. PaCMAP.decide_num_pairs() gives the pair counts on
the grid in counts.csv ("error" where it raises).

The quality runs are PaCMAP end to end (PaCMAP(n_components = 2,
random_state = s).fit_transform(X), its defaults otherwise: FAISS
neighbours, PCA start, and for the GEMS-like data, PCA to 100 dimensions
first) on the swiss roll and on the Hellinger transform of the GEMS-like
counts, for s = 0, 1, 2.

File format: one item per line, "key value value ...", separated by single
spaces; numbers are hexadecimal floats (float.hex()) or integers, matrices
row by row (pairs and draws) or column by column (layouts).
"""

import csv
import math
import os
import sys
import time
import types

from importlib.metadata import version

import numpy as np
import pacmap
import pacmap.pacmap as pm

assert version('pacmap') == '0.9.1', version('pacmap')

out_dir = sys.argv[1]


def read_kv(path):
    fx = {}
    with open(path) as f:
        for line in f:
            parts = line.split()
            if parts:
                fx[parts[0]] = parts[1:]
    return fx


def hexs(v):
    return ' '.join(float(x).hex() for x in np.asarray(v, dtype=np.float64).ravel(order='F'))


def ints(v):
    return ' '.join(str(int(x)) for x in np.asarray(v).ravel())


#--------------------------------------------------------------
# PaCMAP's functions in double precision, with shared draws.
#--------------------------------------------------------------
class NP64:
    """numpy, with float32 mapped to float64 and its own random module."""
    float32 = np.float64

    def __init__(self, random=np.random):
        self.random = random

    def __getattr__(self, name):
        return getattr(np, name)


class Draws:
    """np.random's seed() and randint() from shared draws."""

    def __init__(self, draws, per_sample):
        self.draws = draws
        self.per   = per_sample
        self.pos   = np.zeros(draws.shape[0], dtype=np.int64)
        self.cur   = None

    def seed(self, s):
        self.cur = s // self.per

    def randint(self, maximum):
        i, p = self.cur, self.pos[self.cur]
        if p >= self.draws.shape[1]:
            raise RuntimeError('ran out of draws')
        self.pos[i] += 1
        v = int(self.draws[i, p])
        assert 0 <= v < maximum
        return v


def rebuild(f, **overrides):
    """A numba function's py_func (or a plain function) with new globals."""
    py = getattr(f, 'py_func', f)
    g = dict(pm.__dict__)
    g.update(overrides)
    return types.FunctionType(py.__code__, g, py.__name__, py.__defaults__, py.__closure__)


def exact_case(case):

    fi = read_kv(os.path.join(out_dir, 'exact_%s.txt' % case))
    n  = int(fi['n'][0])
    k  = int(fi['n_axes'][0])
    n_nb, n_mn, n_fp = (int(x) for x in fi['counts'])
    lr = float.fromhex(fi['lr'][0])
    phases = tuple(int(x) for x in fi['phases'])
    dv = np.array([float.fromhex(x) for x in fi['dist']])
    P  = np.array([float.fromhex(x) for x in fi['P']]).reshape((n, k), order='F')

    D = np.zeros((n, n))
    pos = 0
    for j in range(n):
        for i in range(j + 1, n):
            D[i, j] = D[j, i] = dv[pos]
            pos += 1

    # Shared draws.
    L = 64
    rng = np.random.default_rng({'gems80': 1, 'swiss50': 2, 'small9': 3}[case])
    draws_mn = rng.integers(0, n, size=(n, L))
    draws_fp = rng.integers(0, n, size=(n, L))

    def calc_dist(x1, x2, distance_index):
        return D[int(x1[0]), int(x2[0])]

    def exact_knn(X, n_neighbors, distance, knn_backend, random_state):
        nbrs = np.zeros((n, n_neighbors), dtype=np.int32)
        kd   = np.zeros((n, n_neighbors), dtype=np.float64)
        for i in range(n):
            order = sorted((j for j in range(n) if j != i), key=lambda j: (D[i, j], j))
            nbrs[i] = order[:n_neighbors]
            kd[i]   = D[i, nbrs[i]]
        return None, nbrs, kd

    np_mn = NP64(Draws(draws_mn, n_mn if n_mn > 0 else 1))
    np_fp = NP64(Draws(draws_fp, 1))
    np64  = NP64()

    common = dict(calculate_dist=calc_dist, _RANDOM_STATE=0)
    fp_mn  = rebuild(pm.sample_FP, np=np_mn, **common)
    fp_fp  = rebuild(pm.sample_FP, np=np_fp, **common)

    generate_pair = rebuild(
        pm.generate_pair, np=np64,
        compute_nearest_neighbors=exact_knn,
        scale_dist=rebuild(pm.scale_dist, np=np64),
        sample_neighbors_pair=rebuild(pm.sample_neighbors_pair, np=np64),
        sample_MN_pair_deterministic=rebuild(
            pm.sample_MN_pair_deterministic, np=np_mn, sample_FP=fp_mn, **common),
        sample_FP_pair_deterministic=rebuild(
            pm.sample_FP_pair_deterministic, np=np_fp, sample_FP=fp_fp, **common),
        **common )

    X = np.arange(n, dtype=np.float64).reshape((n, 1))
    pair_nb, pair_mn, pair_fp, _ = generate_pair(X, n_nb, n_mn, n_fp, 'euclidean', False, 'faiss')
    assert pair_nb.shape == (n * n_nb, 2) and pair_mn.shape == (n * n_mn, 2) and pair_fp.shape == (n * n_fp, 2)

    # Layout in double precision.
    layout = rebuild(
        pm.pacmap, np=np64,
        pacmap_grad=rebuild(pm.pacmap_grad, np=np64),
        update_embedding_adam=rebuild(pm.update_embedding_adam, np=np64) )
    total = sum(phases)
    snaps = sorted(set(s for s in [0, 1, 2, 10, 50, 100, 150, 200, 300, total] if s <= total))
    t0 = time.time()
    _, inter, _, _, _ = layout(
        P.copy(), k, pair_nb, pair_mn, pair_fp, lr, phases, None, False,
        True, snaps, True, None )
    t1 = time.time()

    # PaCMAP's compiled code (single precision) from the same pairs and start.
    Y32, _, _, _, _ = pm.pacmap(
        P.astype(np.float32), k, pair_nb.astype(np.int32), pair_mn.astype(np.int32),
        pair_fp.astype(np.int32), lr, phases, None, False, False, [], True, None )

    Yd = inter[-1]
    print('%s: n %d, pairs %d/%d/%d, double-precision layout %.1fs, '
          'max |float32 - float64| %.3g (scale %.3g); draws used: mn %d, fp %d of %d' % (
              case, n, n_nb, n_mn, n_fp, t1 - t0, np.max(np.abs(Y32 - Yd)),
              np.max(np.abs(Yd)), np_mn.random.pos.max(), np_fp.random.pos.max(), L))

    with open(os.path.join(out_dir, 'exact_%s_out.txt' % case), 'w') as f:
        f.write('draws_len %d\n' % L)
        f.write('draws_mn %s\n' % ints(draws_mn))
        f.write('draws_fp %s\n' % ints(draws_fp))
        f.write('pair_nb %s\n' % ints(pair_nb[:, 1]))
        f.write('pair_mn %s\n' % ints(pair_mn[:, 1]))
        f.write('pair_fp %s\n' % ints(pair_fp[:, 1]))
        f.write('snapshots %s\n' % ints(snaps))
        # Layouts: one n x k matrix per snapshot, each column by column.
        f.write('Y %s\n' % ' '.join(hexs(inter[s]) for s in range(len(snaps))))
        f.write('Y_f32 %s\n' % hexs(Y32))


#--------------------------------------------------------------
# Pair counts.
#--------------------------------------------------------------
def counts_grid():
    rows = []
    with open(os.path.join(out_dir, 'counts.csv')) as f:
        for r in csv.DictReader(f):
            n, nb = int(float(r['n'])), int(float(r['n_neighbors']))
            mn, fp = float(r['mn_ratio']), float(r['fp_ratio'])
            obj = pm.PaCMAP(n_neighbors=nb, MN_ratio=mn, FP_ratio=fp, random_state=0)
            try:
                obj.decide_num_pairs(n)
                res = (obj.n_neighbors, obj.n_MN, obj.n_FP, 'FALSE')
            except ValueError:
                res = ('NA', 'NA', 'NA', 'TRUE')
            rows.append((n, nb, r['mn_ratio'], r['fp_ratio']) + res)
    with open(os.path.join(out_dir, 'counts_out.csv'), 'w') as f:
        f.write('n,n_neighbors,mn_ratio,fp_ratio,nb,mn,fp,error\n')
        for r in rows:
            f.write(','.join(str(x) for x in r) + '\n')


#--------------------------------------------------------------
# PaCMAP end to end, for the quality comparisons.
#--------------------------------------------------------------
def quality(nm):
    fi = read_kv(os.path.join(out_dir, 'quality_%s.txt' % nm))
    n, p = int(fi['n'][0]), int(fi['ncol'][0])
    if 'coords' in fi:
        X = np.array([float.fromhex(x) for x in fi['coords']]).reshape((n, p), order='F')
    else:
        C = np.array([int(x) for x in fi['counts']], dtype=np.float64).reshape((n, p), order='F')
        X = np.sqrt(C / C.sum(axis=1, keepdims=True))
    states = [0, 1, 2]
    Ys = []
    for s in states:
        t0 = time.time()
        Y = pacmap.PaCMAP(n_components=2, random_state=s).fit_transform(X.copy())
        Ys.append(np.asarray(Y, dtype=np.float64))
        print('quality %s, random_state %d: %.2fs' % (nm, s, time.time() - t0))
    with open(os.path.join(out_dir, 'quality_%s_out.txt' % nm), 'w') as f:
        f.write('random_states %s\n' % ints(states))
        f.write('Y %s\n' % ' '.join(hexs(Y) for Y in Ys))


if __name__ == '__main__':
    counts_grid()
    for case in ['small9', 'swiss50', 'gems80']:
        exact_case(case)
    for nm in ['swiss', 'gems']:
        quality(nm)
