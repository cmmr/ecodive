"""Reference fixtures for ecodive's alpha_kruskal() and alpha_cor().

Reads data-raw/expected/alpha_test/groups.csv (written by
`Rscript data-raw/expected/alpha_test.r inputs`) and writes, in the same
folder, with every real number a hexadecimal float (float.hex(), which R
reads back exactly):

  py_dunn.csv     scikit-posthocs 0.18.0 (MIT): posthoc_dunn(p_adjust=None)
                  for each metric (missing values left out) and pair of
                  groups: metric, group1, group2, p.

  py_kruskal.csv  q2-diversity's alpha-group-significance (BSD-3), its calls
                  replayed: scipy.stats.mstats.kruskalwallis over all groups
                  (group1 and group2 empty) and over each pair, then
                  statsmodels' multipletests(method='fdr_bh') over the
                  pairs' p-values: metric, group1, group2, h, p, p_bh.

  py_cor.csv      q2-diversity's alpha-correlation's calls:
                  scipy.stats.spearmanr and pearsonr of each metric with
                  `age`: metric, method, r, p.

Run from the package root, after the R script's `inputs` step:

    python data-raw/expected/alpha_test.py
"""

import csv
import itertools
import math
import os

import numpy as np
import scipy.stats
import scikit_posthocs
from statsmodels.stats.multitest import multipletests


DIR = os.path.join('data-raw', 'expected', 'alpha_test')


def num(s):
    return math.nan if s == 'NA' else float.fromhex(s)


def hexs(v):
    return 'NA' if v is None or (isinstance(v, float) and math.isnan(v)) else float(v).hex()


with open(os.path.join(DIR, 'groups.csv')) as fh:
    rows = list(csv.DictReader(fh))

metrics = ['shannon', 'observed', 'simpson']
groups  = sorted(set(r['group'] for r in rows))
age     = np.array([num(r['age']) for r in rows])

dunn_out, kw_out, cor_out = [], [], []

for m in metrics:
    vals = np.array([num(r[m]) for r in rows])
    grp  = np.array([r['group'] for r in rows])
    ok   = ~np.isnan(vals)
    v, g, a = vals[ok], grp[ok], age[ok]

    # scikit-posthocs: Dunn's test.
    import pandas as pd
    df = pd.DataFrame({'v': v, 'g': g})
    pm = scikit_posthocs.posthoc_dunn(df, val_col='v', group_col='g', p_adjust=None)
    for g1, g2 in itertools.combinations(groups, 2):
        dunn_out.append([m, g1, g2, hexs(pm.loc[g1, g2])])

    # q2-diversity's alpha-group-significance.
    samples = [v[g == k] for k in groups]
    h, p = scipy.stats.mstats.kruskalwallis(*samples)
    kw_out.append([m, '', '', hexs(h), hexs(p), 'NA'])
    pairs = []
    for g1, g2 in itertools.combinations(groups, 2):
        h, p = scipy.stats.mstats.kruskalwallis(v[g == g1], v[g == g2])
        pairs.append([m, g1, g2, float(h), float(p)])
    bh = multipletests([r[4] for r in pairs], method='fdr_bh')[1]
    for r, q in zip(pairs, bh):
        kw_out.append([r[0], r[1], r[2], hexs(r[3]), hexs(r[4]), hexs(q)])

    # q2-diversity's alpha-correlation.
    r, p = scipy.stats.spearmanr(v, a)
    cor_out.append([m, 'spearman', hexs(r), hexs(p)])
    r, p = scipy.stats.pearsonr(v, a)
    cor_out.append([m, 'pearson', hexs(r), hexs(p)])


def write(name, header, out):
    with open(os.path.join(DIR, name), 'w', newline='') as fh:
        w = csv.writer(fh, lineterminator='\n')
        w.writerow(header)
        w.writerows(out)


write('py_dunn.csv', ['metric', 'group1', 'group2', 'p'], dunn_out)
write('py_kruskal.csv', ['metric', 'group1', 'group2', 'h', 'p', 'p_bh'], kw_out)
write('py_cor.csv', ['metric', 'method', 'r', 'p'], cor_out)
