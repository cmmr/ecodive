"""PyDESeq2's size factors, a permissive cross-check of ecodive's RLE.

Reads the tables that `Rscript data-raw/expected/normalization_factors.r
inputs` writes under data-raw/expected/normalization_factors/:

  counts-<name>.csv   Samples x features, no header.

and writes, for each:

  pydeseq2-<name>.csv   Columns ratio and poscounts: each sample's size
                        factor from DeseqDataSet.fit_size_factors() with
                        fit_type "ratio" (empty when every feature has a
                        zero) and "poscounts", as repr() of a float.

Prerequisites: Python 3 with pydeseq2 0.7.0 (MIT). Run from the repository
root, after the `inputs` step:

    python -I data-raw/expected/normalization_factors.py
"""

import os
import sys
import warnings

import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet

d = os.path.join('data-raw', 'expected', 'normalization_factors')

for name in ['pos', 'sim', 'even', 'ties', 'ones']:
    x = np.loadtxt(os.path.join(d, 'counts-%s.csv' % name), delimiter=',')
    x = np.rint(x).astype(int)
    n = x.shape[0]
    counts = pd.DataFrame(x, index=['s%d' % i for i in range(n)],
                          columns=['f%d' % j for j in range(x.shape[1])])
    meta = pd.DataFrame({'g': ['a', 'b'] * (n // 2) + ['a'] * (n % 2)},
                        index=counts.index)
    out = {}
    for fit in ['ratio', 'poscounts']:
        if fit == 'ratio' and not (x > 0).all(0).any():
            out[fit] = [''] * n
            continue
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            dds = DeseqDataSet(counts=counts, metadata=meta, design='~g', quiet=True)
            dds.fit_size_factors(fit_type=fit)
        out[fit] = [repr(float(v)) for v in dds.obs['size_factors']]
    with open(os.path.join(d, 'pydeseq2-%s.csv' % name), 'w') as f:
        f.write('ratio,poscounts\n')
        for i in range(n):
            f.write('%s,%s\n' % (out['ratio'][i], out['poscounts'][i]))
    sys.stdout.write('%s\n' % name)
