# Expected results for tests/full/test-abundance_heatmap.r, from seaborn's
# clustermap as q2-feature-table's heatmap visualizer calls it
# (q2_feature_table/_heatmap/_visualizer.py, BSD-3): log10(count + 1) of
# the table (features as rows, samples as columns), Euclidean distances,
# average linkage, both axes clustered. Output-only: nothing is ported.
#
# Run from the package root after the first run of abundance_heatmap.r has
# written data-raw/expected/abundance_heatmap/counts.tsv:
#
#     python3 data-raw/expected/abundance_heatmap.py
#
# (run with seaborn 0.13.2, SciPy 1.18.1, pandas, NumPy.) Writes:
#   seaborn_cophenetic.txt       the samples' cophenetic distances, in
#                                scipy's condensed order (R's dist order)
#   seaborn_leaves_samples.txt   the samples' leaf order (0-based)
#   seaborn_leaves_features.txt  the features' leaf order (0-based)

import os

import matplotlib
matplotlib.use('Agg')
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.cluster.hierarchy import cophenet

out = 'data-raw/expected/abundance_heatmap'
counts = pd.read_csv(os.path.join(out, 'counts.tsv'), sep='\t', index_col=0)

table = np.log10(counts.T + 1)   # features x samples, as q2 normalizes
g = sns.clustermap(table, metric='euclidean', method='average')

coph = cophenet(g.dendrogram_col.linkage)
np.savetxt(os.path.join(out, 'seaborn_cophenetic.txt'), coph, fmt='%.17g')
np.savetxt(os.path.join(out, 'seaborn_leaves_samples.txt'), g.dendrogram_col.reordered_ind, fmt='%d')
np.savetxt(os.path.join(out, 'seaborn_leaves_features.txt'), g.dendrogram_row.reordered_ind, fmt='%d')
