"""Reference fixtures for ecodive's permanova_power() and alpha_power().

Reads data-raw/expected/power_analysis/{dm,groups,alpha}.csv (written by
`Rscript data-raw/expected/power_analysis.r inputs`) and writes, in the
same folder, with every real number a hexadecimal float (float.hex(),
which R reads back exactly):

  py_skbio_permanova.csv   scikit-bio 0.7.4's subsample_power() (BSD-3)
                           with a PERMANOVA test function (skbio.stats.
                           distance.permanova, 199 permutations) on dm.csv:
                           size, power, n (draws). 500 draws, one run.

  py_skbio_mannwhitney.csv subsample_power() on alpha.csv's Shannon values
                           with scipy's Welch t-test (groups a and b) and
                           Kruskal-Wallis test (a, b and c): test, size,
                           power, n. 1,000 draws, one run.

  py_skbio_calc.csv        _calculate_power() (strict p < alpha) of fixed
                           p-values: alpha, k (how many), power.

  py_evident.csv           Evident 0.4.0 (BSD-3): calculate_effect_size()
                           and power_analysis(total_observations=...) for
                           groups a, b (Cohen's d, t-test) and a, b, c
                           (Cohen's f, ANOVA): groups, metric, effect,
                           total, power.

  py_evident_n.csv         power_analysis(power=0.8) (the total Evident
                           reports) and statsmodels 0.15.0's continuous
                           solve_power() per group (t-test: nobs1; ANOVA:
                           nobs / k): groups, effect, total, n_cont.

Run from the package root, after the R script's `inputs` step:

    python data-raw/expected/power_analysis.py
"""

import csv
import os

import numpy as np
import pandas as pd
import scipy
import scipy.stats
import skbio
import statsmodels
from skbio import DistanceMatrix
from skbio.stats.distance import permanova
from skbio.stats.power import subsample_power, _calculate_power
from statsmodels.stats.power import TTestIndPower, FTestAnovaPower
import evident
from evident import UnivariateDataHandler

assert skbio.__version__ == '0.7.4', skbio.__version__
assert evident.__version__ == '0.4.0', evident.__version__
assert statsmodels.__version__ == '0.15.0', statsmodels.__version__
assert scipy.__version__ == '1.18.1', scipy.__version__

DIR = os.path.join('data-raw', 'expected', 'power_analysis')


def read(name):
    with open(os.path.join(DIR, name)) as f:
        return list(csv.DictReader(f))


def hx(v):
    return float(v).hex()


def write(name, header, rows):
    with open(os.path.join(DIR, name), 'w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(header)
        w.writerows(rows)


#----------------------------------------------------------
# The pilot distance matrix: PERMANOVA power.
#----------------------------------------------------------
d = np.array([float.fromhex(r['d']) for r in read('dm.csv')])
groups = [r['group'] for r in read('groups.csv')]
n = len(groups)
D = np.zeros((n, n))
k = 0
for j in range(n):          # R's dist: column-major lower triangle
    for i in range(j + 1, n):
        D[i, j] = D[j, i] = d[k]
        k += 1
ids = ['S%02d' % (i + 1) for i in range(n)]
DM = DistanceMatrix(D, ids)
grp_of = dict(zip(ids, groups))
samples = [np.array([s for s in ids if grp_of[s] == g]) for g in ('a', 'b')]


def perm_test(subs):
    keep = list(subs[0]) + list(subs[1])
    sub = DM.filter(keep)
    res = permanova(sub, [grp_of[s] for s in sub.ids], permutations=199, seed=8306)
    return float(res['p-value'])


power, counts = subsample_power(
    perm_test, samples, min_counts=3, max_counts=12, counts_interval=2,
    num_iter=500, num_runs=1, seed=8305)
write('py_skbio_permanova.csv', ['size', 'power', 'n'],
      [[int(c), hx(p), 500] for c, p in zip(counts, np.atleast_1d(power))])


#----------------------------------------------------------
# Alpha values: Welch t-test and Kruskal-Wallis power.
#----------------------------------------------------------
alpha = read('alpha.csv')
vals = {g: np.array([float.fromhex(r['shannon']) for r in alpha if r['group'] == g])
        for g in ('a', 'b', 'c')}

rows = []
pw, cn = subsample_power(
    lambda x: float(scipy.stats.ttest_ind(x[0], x[1], equal_var=False).pvalue),
    [vals['a'], vals['b']], min_counts=3, max_counts=10, counts_interval=2,
    num_iter=1000, num_runs=1, seed=8307)
rows += [['ttest', int(c), hx(p), 1000] for c, p in zip(cn, np.atleast_1d(pw))]
pw, cn = subsample_power(
    lambda x: float(scipy.stats.kruskal(*x).pvalue),
    [vals['a'], vals['b'], vals['c']], min_counts=3, max_counts=10,
    counts_interval=2, num_iter=1000, num_runs=1, seed=8308)
rows += [['kruskal', int(c), hx(p), 1000] for c, p in zip(cn, np.atleast_1d(pw))]
write('py_skbio_mannwhitney.csv', ['test', 'size', 'power', 'n'], rows)


#----------------------------------------------------------
# _calculate_power(): strictly below alpha.
#----------------------------------------------------------
rng = np.random.default_rng(8309)
p = np.concatenate([rng.uniform(size=97), [0.05, 0.05, 0.01]])
rows = []
for a in (0.01, 0.05, 0.1):
    rows.append([hx(a), int(np.sum(p < a)), hx(_calculate_power(p, a)[0])])
write('py_skbio_calc.csv', ['alpha', 'k', 'power'], rows)


#----------------------------------------------------------
# Evident: effect sizes and power; statsmodels' solve_power.
#----------------------------------------------------------
rows, rows_n = [], []
for gs in (('a', 'b'), ('a', 'b', 'c')):
    sub = [r for r in alpha if r['group'] in gs]
    sid = ['A%02d' % i for i in range(len(sub))]
    data = pd.Series([float.fromhex(r['shannon']) for r in sub], index=sid)
    # Object dtype: Evident keeps only object columns as categories (pandas 3
    # would otherwise store strings as 'str').
    meta = pd.DataFrame({'group': pd.Series([r['group'] for r in sub], index=sid, dtype=object)})
    dh = UnivariateDataHandler(data, meta)
    es = dh.calculate_effect_size('group')
    totals = [len(gs) * m for m in (4, 6, 10, 20, 40)]
    for t in totals:
        res = dh.power_analysis('group', total_observations=t, alpha=0.05)
        rows.append(['-'.join(gs), es.metric, hx(es.effect_size), t, hx(res.power)])
    res = dh.power_analysis('group', alpha=0.05, power=0.8)
    if len(gs) == 2:
        cont = TTestIndPower().solve_power(effect_size=es.effect_size, nobs1=None,
                                           alpha=0.05, power=0.8, ratio=1.0)
    else:
        cont = FTestAnovaPower().solve_power(effect_size=es.effect_size, nobs=None,
                                             alpha=0.05, power=0.8, k_groups=len(gs)) / len(gs)
    rows_n.append(['-'.join(gs), hx(es.effect_size), hx(res.total_observations), hx(cont)])
write('py_evident.csv', ['groups', 'metric', 'effect', 'total', 'power'], rows)
write('py_evident_n.csv', ['groups', 'effect', 'total', 'n_cont'], rows_n)
