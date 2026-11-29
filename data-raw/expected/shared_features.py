# UpSetPlot's counts for data-raw/expected/shared_features.r (see there).
#
# Reads data-raw/expected/shared_features/lists.tsv (the membership lists of
# each case, written by the R script) and writes upsetplot.tsv next to it:
# one line per case and exclusive intersection with its size (what "size"),
# and its rank when UpSetPlot sorts the subsets by degree and by cardinality
# (what "degree" and "cardinality"). A pattern is a string of 0s and 1s,
# one per group in the order of lists.tsv.
#
# Run from the package root, with UpSetPlot 0.9.0 (BSD-3) and pandas:
#
#     python -I data-raw/expected/shared_features.py

import os
import upsetplot

root = os.path.join('data-raw', 'expected', 'shared_features')

cases = {}
with open(os.path.join(root, 'lists.tsv')) as fh:
    for line in fh:
        case, group, items = line.rstrip('\n').split('\t')
        cases.setdefault(case, []).append((group, [i for i in items.split(',') if i]))

out = [('case', 'what', 'pattern', 'value')]
for case, groups in cases.items():
    names = [g for g, _ in groups]
    contents = {g: items for g, items in groups if items}
    if not contents:
        continue
    data = upsetplot.from_contents(contents)
    for sort_by in ('degree', 'cardinality'):
        q = upsetplot.query(data, sort_by=sort_by, sort_categories_by='input')
        ss = q.subset_sizes
        for rank, (idx, val) in enumerate(ss.items()):
            if not isinstance(idx, tuple):
                idx = (idx,)
            lv = dict(zip(ss.index.names, idx))
            pat = ''.join('1' if lv.get(g, False) else '0' for g in names)
            if sort_by == 'degree':
                out.append((case, 'size', pat, str(int(val))))
            out.append((case, sort_by, pat, str(rank)))

with open(os.path.join(root, 'upsetplot.tsv'), 'w') as fh:
    for row in out:
        fh.write('\t'.join(row) + '\n')

print('upsetplot', upsetplot.__version__)
