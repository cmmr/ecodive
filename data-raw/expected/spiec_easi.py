# scikit-learn 1.9.1 references for the solvers of spiec_easi_glasso() and
# spiec_easi_mb() (ported in src/spiec_easi.c). Reads the correlation
# matrices and tables that data-raw/expected/spiec_easi_refs.r writes, and
# writes text outputs into data-raw/expected/spiec_easi/sklearn_*.tsv.
#
#     python3 -I data-raw/expected/spiec_easi.py data-raw/expected/spiec_easi
#
# 1. graphical_lasso(S, alpha) on the clr correlation matrices, at several
#    alpha, with scikit-learn's defaults (tol = enet_tol = 1e-4, max_iter =
#    100) and at a tight tolerance: covariance and precision.
# 2. Lasso(fit_intercept = False) of each feature on all the others, on the
#    clr data standardized so that X'X / n is the correlation matrix (the
#    Meinshausen-Buhlmann regressions), at a tight tolerance.

import os
import sys
import warnings

import numpy as np
import sklearn
from sklearn.covariance import graphical_lasso
from sklearn.linear_model import Lasso

assert sklearn.__version__ == '1.9.1', sklearn.__version__

d = sys.argv[1]


def write(name, rows):
    with open(os.path.join(d, name), 'w') as f:
        for r in rows:
            f.write('\t'.join(r) + '\n')


fmt = lambda v: repr(float(v))

# 1. The graphical lasso.
# d45 is the first 45 features of d60 (40 samples): a singular S.
rows = [['table', 'alpha', 'tol', 'n_iter', 'what', 'i', 'j', 'value']]
for table, alphas, whats in (('d20', (0.05, 0.1, 0.3), ('cov', 'prec')),
                             ('d45', (0.3,), ('prec',))):
    if table == 'd45':
        S = np.loadtxt(os.path.join(d, 'd60_cor.tsv'))[:45, :45]
    else:
        S = np.loadtxt(os.path.join(d, table + '_cor.tsv'))
    p = S.shape[0]
    for a in alphas:
        for tol in (1e-4, 1e-10):
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                cov, prec, n_iter = graphical_lasso(
                    S, a, tol=tol, enet_tol=tol, max_iter=1000 if tol < 1e-4 else 100,
                    return_n_iter=True)
            for what, M in (('cov', cov), ('prec', prec)):
                if what not in whats:
                    continue
                for j in range(p):
                    for i in range(j, p):
                        rows.append([table, fmt(a), fmt(tol), str(n_iter), what,
                                     str(i + 1), str(j + 1), fmt(M[i, j])])
write('sklearn_glasso.tsv', rows)

# 2. The node-wise lasso.
rows = [['table', 'alpha', 'node', 'j', 'coef']]
for table, alphas in (('d20', (0.02, 0.1, 0.3)),):
    x = np.loadtxt(os.path.join(d, table + '.tsv'), skiprows=1, delimiter='\t',
                   usecols=range(1, 21))
    z = np.log(x + 1)
    z = z - z.mean(axis=1, keepdims=True)
    n, p = z.shape
    z = z - z.mean(axis=0)
    z = z / np.sqrt((z ** 2).sum(axis=0) / n)
    for a in alphas:
        for i in range(p):
            others = [k for k in range(p) if k != i]
            m = Lasso(alpha=a, fit_intercept=False, tol=1e-14, max_iter=1000000)
            m.fit(z[:, others], z[:, i])
            for k, b in zip(others, m.coef_):
                rows.append([table, fmt(a), str(i + 1), str(k + 1), fmt(b)])
write('sklearn_lasso.tsv', rows)

with open(os.path.join(d, 'sklearn_versions.txt'), 'w') as f:
    f.write('scikit-learn %s\nnumpy %s\npython %s\n' % (
        sklearn.__version__, np.__version__, sys.version.split()[0]))
