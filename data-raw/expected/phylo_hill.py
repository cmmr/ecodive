"""Reference values for ecodive's bwpd() (and faith()) from scikit-bio.

For every tree that data-raw/expected/phylo_hill.r writes, and every sample
of its count table, computes scikit-bio's

    phydiv(counts, taxa, tree, rooted=False, weight=w)

for w in False, 0.25, 0.5 and True (ecodive's bwpd(theta = 0, 0.25, 0.5,
1)), phydiv(rooted=True, weight=False) and faith_pd() (both Faith's PD; not
for the unrooted tree).

Input, from `Rscript data-raw/expected/phylo_hill.r inputs`:

  trees.tsv      name, newick: the trees.
  counts.csv     The count table for every tree but ex_tree (samples x
                 taxa, a header of taxon names, a first column of sample
                 names).
  ex_counts.csv  ecodive's ex_counts, for ex_tree.

Output:

  skbio.tsv      tree, sample, metric (bwpd_0, bwpd_0.25, bwpd_0.5, bwpd_1,
                 rooted_pd, faith_pd), value (a hex float from float.hex(),
                 which R reads back exactly).

Prerequisites: scikit-bio 0.7.4 (the version the fixtures were made with).
Run from the repository root:

    Rscript data-raw/expected/phylo_hill.r inputs
    python data-raw/expected/phylo_hill.py
    Rscript data-raw/expected/phylo_hill.r
"""

import csv
import io
import os

import numpy as np
import skbio
from skbio import TreeNode
from skbio.diversity.alpha import faith_pd, phydiv

assert skbio.__version__ == '0.7.4', skbio.__version__

DIR = os.path.join('data-raw', 'expected', 'phylo_hill')
WEIGHTS = (('0', False), ('0.25', 0.25), ('0.5', 0.5), ('1', True))


def read_table(path):
    with open(path, newline='') as fh:
        rows = list(csv.reader(fh))
    taxa = rows[0][1:]
    return taxa, [(r[0], np.array([float(v) for v in r[1:]])) for r in rows[1:]]


def main():
    with open(os.path.join(DIR, 'trees.tsv')) as fh:
        trees = [line.rstrip('\n').split('\t') for line in fh if line.strip()]

    out = [['tree', 'sample', 'metric', 'value']]
    for name, newick in trees:
        path = 'ex_counts.csv' if name == 'ex_tree' else 'counts.csv'
        taxa, samples = read_table(os.path.join(DIR, path))
        for sample, counts in samples:
            tree = TreeNode.read(io.StringIO(newick))
            for label, w in WEIGHTS:
                v = phydiv(counts, taxa, tree, rooted=False, weight=w)
                out.append([name, sample, 'bwpd_' + label, float(v).hex()])
            if name != 'unrooted':
                v = phydiv(counts, taxa, tree, rooted=True, weight=False)
                out.append([name, sample, 'rooted_pd', float(v).hex()])
                v = faith_pd(counts, taxa, tree)
                out.append([name, sample, 'faith_pd', float(v).hex()])

    with open(os.path.join(DIR, 'skbio.tsv'), 'w', newline='') as fh:
        csv.writer(fh, delimiter='\t', lineterminator='\n').writerows(out)
    print('Wrote', len(out) - 1, 'values')


if __name__ == '__main__':
    main()
