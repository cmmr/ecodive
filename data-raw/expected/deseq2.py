# PyDESeq2 0.6.0 (MIT; run for its outputs only) on the tables that
# data-raw/expected/deseq2.r writes to data-raw/expected/deseq2/. Writes
# py_*.csv there, every real number a hexadecimal float; deseq2.r then folds
# them into tests/full/expected/deseq2.rds.
#
# Run from the package root, in a virtualenv with pydeseq2==0.6.0:
#
#     python -I data-raw/expected/deseq2.py

import os
import numpy as np
import pandas as pd
import pydeseq2
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

assert pydeseq2.__version__ == '0.6.0'
d = os.path.join('data-raw', 'expected', 'deseq2')


def hexs(v):
    return ['NA' if (v is None or not np.isfinite(x)) else float(x).hex() for x in np.asarray(v, dtype=float)]


def write(df, name):
    out = df.copy()
    for c in out.columns:
        if c not in ('feature', 'sample') and np.issubdtype(out[c].dtype, np.number):
            out[c] = hexs(out[c].to_numpy())
    out.to_csv(os.path.join(d, name), index=False)


def read(case):
    counts = pd.read_csv(os.path.join(d, case + '_counts.csv'), index_col=0)
    meta = pd.read_csv(os.path.join(d, case + '_meta.csv'), index_col=0)
    meta['g'] = meta['g'].astype(str)
    if 'x' in meta.columns:
        meta['x'] = [float.fromhex(v) for v in meta['x'].astype(str)]
    return counts, meta


def run(case, design, sf_type='ratio', fit_type='parametric', counts=None, meta=None):
    if counts is None:
        counts, meta = read(case)
    dds = DeseqDataSet(counts=counts, metadata=meta, design=design, size_factors_fit_type=sf_type,
                       fit_type=fit_type, refit_cooks=True, quiet=True, n_cpus=1)
    dds.deseq2()
    v = dds.var
    write(pd.DataFrame({
        'feature': counts.columns,
        'disp_gene': v['genewise_dispersions'].to_numpy(),
        'disp_trend': v['fitted_dispersions'].to_numpy(),
        'disp_map': v['MAP_dispersions'].to_numpy(),
        'dispersion': v['dispersions'].to_numpy(),
        'refitted': v['refitted'].to_numpy().astype(float),
    }), 'py_%s_fit.csv' % case)
    write(pd.DataFrame({'sample': counts.index, 'sf': dds.obs['size_factors'].to_numpy()}), 'py_%s_sf.csv' % case)
    return dds


def results(dds, case, name, contrast, **kw):
    st = DeseqStats(dds, contrast=contrast, alpha=0.1, quiet=True, n_cpus=1, **kw)
    st.summary()
    r = st.results_df
    write(pd.DataFrame({
        'feature': r.index, 'log2_fc': r['log2FoldChange'].to_numpy(), 'lfc_se': r['lfcSE'].to_numpy(),
        'stat': r['stat'].to_numpy(), 'p_value': r['pvalue'].to_numpy(), 'p_adjusted': r['padj'].to_numpy(),
    }), 'py_%s_res_%s.csv' % (case, name))
    return st


dds = run('a', '~ g')
results(dds, 'a', 'gb', ['g', 'b', 'a'])
dds = run('a', '~ g', fit_type='mean', counts=read('a')[0], meta=read('a')[1])
os.replace(os.path.join(d, 'py_a_fit.csv'), os.path.join(d, 'py_d_fit.csv'))
os.replace(os.path.join(d, 'py_a_sf.csv'), os.path.join(d, 'py_d_sf.csv'))
results(dds, 'd', 'gb', ['g', 'b', 'a'])
dds = run('a', '~ g')   # again, so that py_a_fit.csv is the parametric fit

dds = run('b', '~ g + x', sf_type='poscounts')
results(dds, 'b', 'gb', ['g', 'b', 'a'])
results(dds, 'b', 'gc', ['g', 'c', 'a'])
results(dds, 'b', 'x', np.array([0.0, 0.0, 0.0, 1.0]))

dds = run('c', '~ g')
results(dds, 'c', 'gB', ['g', 'B', 'A'])

dds = run('f', '~ g')
st = results(dds, 'f', 'gb', ['g', 'b', 'a'])
results(dds, 'f', 'cb', ['g', 'c', 'b'])
for alt in ['greaterAbs', 'lessAbs', 'greater', 'less']:
    results(dds, 'f', 'thr_' + alt, ['g', 'b', 'a'], lfc_null=0.5, alt_hypothesis=alt)
st.lfc_shrink(coeff='g[T.b]')
r = st.results_df
write(pd.DataFrame({'feature': r.index, 'shrunk': r['log2FoldChange'].to_numpy(),
                    'shrunk_se': r['lfcSE'].to_numpy()}), 'py_f_shrink_gb.csv')

counts, meta = read('h')
dds = DeseqDataSet(counts=counts, metadata=meta, design='~ g', size_factors_fit_type='iterative',
                   quiet=True, n_cpus=1)
dds.fit_size_factors(fit_type='iterative')
write(pd.DataFrame({'sample': counts.index, 'sf': dds.obs['size_factors'].to_numpy()}), 'py_h_sf.csv')
print('done')
