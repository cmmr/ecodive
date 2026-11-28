#!/usr/bin/env python3
# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit
"""
Reference fixtures for ecodive::diffusion_map(), from pydiffmap 0.2.0.1
(kernel = "gaussian") and scanpy 1.13.0 (kernel = "adaptive" or "umap").

Usage (from the package root; see data-raw/expected/diffusion_map.r):

    Rscript data-raw/expected/diffusion_map.r
    python data-raw/expected/diffusion_map.py data-raw/expected/diffusion_map
    Rscript data-raw/expected/diffusion_map.r

Requires pydiffmap 0.2.0.1, scanpy 1.13.0 (with anndata and umap-learn),
scikit-learn, scipy and numpy (fixtures were made with umap-learn 0.6.0,
anndata 0.13.4, scikit-learn 1.9.1, scipy 1.18.1 and numpy 2.5.5); the
versions are asserted below. Reads dist_<data>.txt (coordinates, whose
Euclidean distances are computed with R's stats::dist() arithmetic, or the
packed distances) and cases.csv, and writes <case>.txt for each case.

Neighbours. Each sample's n_neighbors nearest other samples, by distance
and then index (ecodive's rule), with the sample itself first. pydiffmap
finds its own (k = n_neighbors + 1, metric = "precomputed", so the sample
is its own nearest neighbour); "knn_same" records whether they agree
(always so without ties). scanpy's kernels are built from the reference
neighbours, given to its own functions (scanpy.neighbors._connectivity:
gauss(knn = True), the default sparse path, and umap(), which calls
umap-learn's fuzzy_simplicial_set()).

Results, as ecodive returns them: eig, the transition matrix's
eigenvalues after the trivial 1; psi, its right eigenvectors (column by
column), each scaled so that sum_i pi_i psi_i^2 = 1 (pi: the stationary
distribution), signs as the reference gives them; q, the kernel's row
sums; eps_used and dimension, pydiffmap's epsilon_fitted and its
dimension estimate d (NA for scanpy's kernels).

* gaussian: pydiffmap end to end, DiffusionMap.from_sklearn(alpha, k,
  epsilon, n_evecs, metric = "precomputed").fit(D). Its evals are those of
  L = (P - I) / eps, so eig = 1 + eps * evals, and psi rescales its unit
  eigenvectors; pydiffmap_evals and pydiffmap_dmap are its own outputs.
* adaptive / umap with alpha = 1: scanpy's Neighbors.compute_transitions()
  (transitions_sym, T), whose dense eigendecomposition (numpy.linalg.eigh,
  in double precision) gives eig and phi; psi = phi / sqrt(pi), with
  pi = phi_0^2 from T's top (trivial) eigenvector phi_0, proportional to
  the square roots of the row sums of scanpy's density-normalized kernel. scanpy_evals and
  scanpy_dc are scanpy.tl.diffmap()'s own (single precision) results,
  trivial component included.
* adaptive / umap with other alpha: pydiffmap's normalization
  (_make_right_norm_vec, _right_normalize, _left_normalize) of scanpy's
  kernel, and pydiffmap's eigensolver (_make_diffusion_coords on
  _build_generator(P, 1)).
* kernel_i, kernel_j, kernel_x (1-based triplets of the symmetric kernel)
  are written for scanpy's kernels when n <= 100, so that ecodive's
  eigen stage can be checked on scanpy's own kernel.

File format: one item per line, "key value value ...", separated by single
spaces; numbers are hexadecimal floats (float.hex()), matrices column by
column.
"""

import csv
import sys
import warnings
from pathlib import Path

import numpy as np
import scipy
import scipy.sparse as sp
import sklearn

import anndata
import pydiffmap
import scanpy as sc
import umap
from importlib.metadata import version
from pydiffmap.diffusion_map import DiffusionMap
from scanpy.neighbors import Neighbors
from scanpy.neighbors._common import _get_sparse_matrix_from_indices_distances
from scanpy.neighbors._connectivity import gauss, umap as umap_conn

assert version("pydiffmap") == "0.2.0.1", version("pydiffmap")
assert version("scanpy") == "1.13.0", version("scanpy")
assert version("anndata") == "0.13.4", version("anndata")
assert version("umap-learn") == "0.6.0", version("umap-learn")
assert sklearn.__version__ == "1.9.1", sklearn.__version__
assert scipy.__version__ == "1.18.1", scipy.__version__
assert np.__version__ == "2.5.5", np.__version__


def hexf(v):
    v = float(v)
    if np.isinf(v):
        return "Inf" if v > 0 else "-Inf"
    return "NA" if np.isnan(v) else v.hex()


def line(key, vals):
    return " ".join([key] + [hexf(v) for v in np.ravel(vals, order="F")])


def read_kv(path):
    out = {}
    for ln in Path(path).read_text().splitlines():
        parts = ln.split(" ")
        out[parts[0]] = parts[1:]
    return out


def r_dist(x):
    """Euclidean distances with R's stats::dist() arithmetic."""
    n = x.shape[0]
    d = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            s = 0.0
            for c in range(x.shape[1]):
                dev = float(x[i, c]) - float(x[j, c])
                s += dev * dev
            d[i, j] = d[j, i] = np.sqrt(s)
    return d


def read_dist(path):
    fx = read_kv(path)
    n = int(fx["n"][0])
    if "coords" in fx:
        ncol = int(fx["ncol"][0])
        x = np.array([float.fromhex(v) for v in fx["coords"]]).reshape((n, ncol), order="F")
        return r_dist(x)
    v = [float.fromhex(s) for s in fx["dist"]]
    d = np.zeros((n, n))
    pos = 0
    for j in range(n - 1):          # R's packed order: column by column
        for i in range(j + 1, n):
            d[i, j] = d[j, i] = v[pos]
            pos += 1
    return d


def knn(d, k):
    """Self first, then the k nearest others by distance, then index."""
    n = d.shape[0]
    ind = np.zeros((n, k + 1), dtype=np.int64)
    dst = np.zeros((n, k + 1))
    for i in range(n):
        others = np.array([j for j in range(n) if j != i])
        order = np.lexsort((others, d[i, others]))[:k]
        ind[i, 0], dst[i, 0] = i, 0.0
        ind[i, 1:] = others[order]
        dst[i, 1:] = d[i, others[order]]
    return ind, dst


def psi_scale(vecs, pi):
    return vecs / np.sqrt((pi[:, None] * vecs ** 2).sum(axis=0))


def gaussian_case(d, nn, eps, alpha, k, out):
    dmap = DiffusionMap.from_sklearn(
        alpha=alpha, k=nn + 1, epsilon="bgh" if np.isnan(eps) else eps,
        n_evecs=k, metric="precomputed")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        dmap.fit(d)

    ind, _ = knn(d, nn)
    ref = sp.csr_matrix((np.ones(ind.size), (np.repeat(np.arange(d.shape[0]), nn + 1), ind.ravel())),
                        shape=d.shape)
    got = dmap.local_kernel.neigh.kneighbors_graph(d, mode="connectivity")
    knn_same = (abs(ref - got)).sum() == 0

    e = dmap.epsilon_fitted
    lam = 1 + e * dmap.evals
    K = dmap.kernel_matrix
    r = dmap.right_norm_vec
    dd = r * np.asarray((K @ sp.diags(r)).sum(axis=1)).ravel()
    pi = dd / dd.sum()
    psi = psi_scale(dmap.evecs, pi)

    out.append("knn_same %s" % ("TRUE" if knn_same else "FALSE"))
    out.append(line("eps_used", [e]))
    out.append(line("dimension", [np.nan if dmap.local_kernel.d is None else dmap.local_kernel.d]))
    out.append(line("eig", lam))
    out.append(line("psi", psi))
    out.append(line("q", dmap.q))
    out.append(line("pydiffmap_evals", dmap.evals))
    out.append(line("pydiffmap_dmap", dmap.dmap))


def scanpy_case(d, kernel, nn, alpha, k, out):
    n = d.shape[0]
    ind, dst = knn(d, nn)
    if kernel == "adaptive":
        D = _get_sparse_matrix_from_indices_distances(ind, dst, keep_self=False)
        W = gauss(D, nn + 1, knn=True)
    else:
        W = umap_conn(ind, dst, n_obs=n, n_neighbors=nn + 1)
    W = sp.csr_matrix(W, dtype=np.float64)
    W.eliminate_zeros()
    assert abs(W - W.T).max() == 0

    q = np.asarray(W.sum(axis=1)).ravel()

    if alpha == 1:
        adata = anndata.AnnData(np.zeros((n, 1)))
        adata.obsp["connectivities"] = W
        adata.obsp["distances"] = sp.csr_matrix((n, n))
        adata.uns["neighbors"] = dict(
            connectivities_key="connectivities", distances_key="distances",
            params=dict(n_neighbors=nn + 1, method=kernel))
        nb = Neighbors(adata)
        nb.compute_transitions()
        T = nb.transitions_sym.toarray()
        w, v = np.linalg.eigh(T)
        w, v = w[::-1], v[:, ::-1]
        pi = v[:, 0] ** 2 / (v[:, 0] ** 2).sum()  # phi_0 is sqrt(d), normalized
        lam = w[1:k + 1]
        psi = psi_scale(v[:, 1:k + 1] / np.sqrt(pi)[:, None], pi)

        sc.tl.diffmap(adata, n_comps=k + 1)
        out.append(line("scanpy_evals", adata.uns["diffmap_evals"]))
        out.append(line("scanpy_dc", adata.obsm["X_diffmap"]))
    else:
        dm = DiffusionMap(None, alpha=alpha, n_evecs=k)
        _, rnv = dm._make_right_norm_vec(W)
        P = dm._left_normalize(dm._right_normalize(W, rnv, None))
        L = dm._build_generator(P, 1.0)
        _, evecs, evals = dm._make_diffusion_coords(L)
        lam = 1 + evals
        dd = rnv * np.asarray((W @ sp.diags(rnv)).sum(axis=1)).ravel()
        pi = dd / dd.sum()
        psi = psi_scale(evecs, pi)

    out.append("knn_same TRUE")
    out.append(line("eps_used", [np.nan]))
    out.append(line("dimension", [np.nan]))
    out.append(line("eig", lam))
    out.append(line("psi", psi))
    out.append(line("q", q))
    if n <= 100:
        C = sp.coo_matrix(W)
        out.append("kernel_i " + " ".join(str(i + 1) for i in C.row))
        out.append("kernel_j " + " ".join(str(j + 1) for j in C.col))
        out.append(line("kernel_x", C.data))


def main():
    folder = Path(sys.argv[1] if len(sys.argv) > 1 else "data-raw/expected/diffusion_map")
    with open(folder / "cases.csv", newline="") as f:
        cases = list(csv.DictReader(f))
    dists = {}
    for c in cases:
        if c["data"] not in dists:
            dists[c["data"]] = read_dist(folder / ("dist_%s.txt" % c["data"]))
        d = dists[c["data"]]
        nn, k = int(c["n_neighbors"]), int(c["n_axes"])
        eps = float("nan") if c["epsilon"] == "NA" else float(c["epsilon"])
        alpha = float(c["alpha"])
        out = ["# %s: pydiffmap %s, scanpy %s, umap-learn %s, scikit-learn %s, scipy %s, numpy %s" % (
            c["case"], version("pydiffmap"), version("scanpy"), version("umap-learn"),
            sklearn.__version__, scipy.__version__, np.__version__)]
        if c["kernel"] == "gaussian":
            gaussian_case(d, nn, eps, alpha, k, out)
        else:
            scanpy_case(d, c["kernel"], nn, alpha, k, out)
        (folder / ("%s.txt" % c["case"])).write_text("\n".join(out) + "\n")
        print(c["case"], "done")


if __name__ == "__main__":
    main()
