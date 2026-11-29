"""Reference fixtures for ecodive's root_midpoint().

Roots every tree that data-raw/expected/root_midpoint.r writes with
scikit-bio's TreeNode.root_at_midpoint(), exactly as QIIME 2's
`qiime phylogeny midpoint-root` calls it (q2_phylogeny/_util.py):

    tree.root_at_midpoint(reset=True, branch_attrs=[], root_name=None)

and again with branch_attrs=["name"] (ecodive's edge_labels = TRUE). Writes
the rooted trees in a canonical form under data-raw/expected/root_midpoint/,
which data-raw/expected/root_midpoint.r folds into
tests/full/expected/root_midpoint.rds.

Input, from `Rscript data-raw/expected/root_midpoint.r inputs`:

  trees.tsv     name, newick: the input trees.
  counts.csv    A count table (samples x taxa, with a header of taxon names
                and a first column of sample names) for the downstream
                checks, on the tree named in DOWNSTREAM.

Output:

  rooted.tsv    One row per node of each rooted tree, in preorder (children
                in scikit-bio's order): tree, mode ("node" or "edge"),
                row (1-based preorder index), parent (row of the parent, 0
                for the root), min_tip (the smallest 1-based index, in the
                input's tip order, of the tips below the node), n_tips,
                n_nodes (nodes in its subtree, itself included), length (a
                hex float from float.hex(), which R reads back exactly;
                empty for the root) and name (empty for none).
  rooted_large.tsv  The same for the 10,000-tip tree (2 MB: git-ignored;
                only data-raw/expected/root_midpoint.r reads it).
  downstream.tsv  faith_pd per sample, and unweighted and weighted
                (unnormalized) UniFrac per pair of samples, on the
                scikit-bio-rooted tree: metric, sample1, sample2 (empty for
                faith_pd), value (hex float).

ecodive differs from scikit-bio in two places the canonical form allows
for:
  - A root with one child: scikit-bio leaves the old root as a tip with no
    tip label (the root's name). ecodive drops it, so it is removed here
    (and any internal node that it leaves without children).
  - With branch_attrs=["name"], scikit-bio can move a tip's name to the
    internal node above an inserted root; ecodive's edge_labels = TRUE
    never moves tip labels, so internal names that are tip names are
    blanked here.

Prerequisites: Python 3.12 or later (whose sum() of floats is compensated,
as TreeNode.depth() relies on) with scikit-bio 0.7.4 (the version the
fixtures were made with). Run from the repository root:

    Rscript data-raw/expected/root_midpoint.r inputs
    python data-raw/expected/root_midpoint.py
    Rscript data-raw/expected/root_midpoint.r
"""

import csv
import io
import os
import sys
import time

import numpy as np
import skbio
from skbio import TreeNode
from skbio.diversity.alpha import faith_pd
from skbio.diversity.beta import unweighted_unifrac, weighted_unifrac

assert skbio.__version__ == '0.7.4', skbio.__version__
assert sys.version_info >= (3, 12), sys.version

DIR = os.path.join('data-raw', 'expected', 'root_midpoint')
DOWNSTREAM = 'rand50'
LARGE = {'rand10000'}  # rows in rooted_large.tsv, which is not committed


def read_trees():
    csv.field_size_limit(1 << 24)
    with open(os.path.join(DIR, 'trees.tsv'), newline='') as fh:
        rows = list(csv.reader(fh, delimiter='\t'))
    return rows[1:]


def tip_order(tree):
    """Tip names in the order of the Newick text (read_tree's numbering)."""
    return [t.name for t in tree.tips()]


def drop_strays(tree, tips):
    """Remove nodes left as tips that are not tips of the input."""
    changed = True
    while changed:
        changed = False
        for node in list(tree.tips()):
            if node.name not in tips and node.parent is not None:
                node.parent.remove(node)
                changed = True


def canonical(tree, index, tips, mode):
    """Rows of the canonical form, in preorder."""
    order = list(tree.preorder())
    row = {id(n): i + 1 for i, n in enumerate(order)}
    info = {}
    for n in tree.postorder():
        if n.is_tip():
            info[id(n)] = (index[n.name], 1, 1)
        else:
            ch = [info[id(c)] for c in n.children]
            info[id(n)] = (
                min(c[0] for c in ch),
                sum(c[1] for c in ch),
                1 + sum(c[2] for c in ch))
    out = []
    for n in order:
        m, nt, nn = info[id(n)]
        if n.is_tip():
            name = ''
        else:
            name = '' if n.name is None else n.name
            if mode == 'edge' and name in tips:
                name = ''
        length = '' if n.parent is None or n.length is None else float(n.length).hex()
        out.append([
            row[id(n)], row[id(n.parent)] if n.parent is not None else 0,
            m, nt, nn, length, name])
    return out


def main():
    trees = read_trees()
    rooted_rows = []
    rooted = {}

    for name, newick in trees:
        if name == 'two_tips':
            continue  # scikit-bio's unroot() drops a tip: written by hand
        for mode, attrs in (('node', []), ('edge', ['name'])):
            tree = TreeNode.read(io.StringIO(newick))
            tips = tip_order(tree)
            index = {t: i + 1 for i, t in enumerate(tips)}
            t0 = time.perf_counter()
            res = tree.root_at_midpoint(
                reset=True, branch_attrs=attrs, root_name=None)
            secs = time.perf_counter() - t0
            if mode == 'node' and name.startswith('rand'):
                print(f'{name}: {secs:.3f} s', file=sys.stderr)
            drop_strays(res, set(tips))
            for r in canonical(res, index, set(tips), mode):
                rooted_rows.append([name, mode] + r)
            if mode == 'node':
                rooted[name] = res

    header = ['tree', 'mode', 'row', 'parent', 'min_tip', 'n_tips',
              'n_nodes', 'length', 'name']
    for fname, keep in (('rooted.tsv', lambda r: r[0] not in LARGE),
                        ('rooted_large.tsv', lambda r: r[0] in LARGE)):
        with open(os.path.join(DIR, fname), 'w', newline='') as fh:
            w = csv.writer(fh, delimiter='\t', lineterminator='\n')
            w.writerow(header)
            w.writerows(r for r in rooted_rows if keep(r))

    # Downstream: faith_pd and UniFrac on the scikit-bio-rooted tree.
    with open(os.path.join(DIR, 'counts.csv'), newline='') as fh:
        rows = list(csv.reader(fh))
    taxa = rows[0][1:]
    samples = [r[0] for r in rows[1:]]
    counts = np.array([[int(v) for v in r[1:]] for r in rows[1:]])
    tree = rooted[DOWNSTREAM]

    out = []
    for i, s in enumerate(samples):
        out.append(['faith_pd', s, '',
                    float(faith_pd(counts[i], taxa=taxa, tree=tree)).hex()])
    for i in range(len(samples)):
        for j in range(i + 1, len(samples)):
            u = unweighted_unifrac(counts[i], counts[j], taxa=taxa, tree=tree)
            w = weighted_unifrac(counts[i], counts[j], taxa=taxa, tree=tree)
            out.append(['unweighted_unifrac', samples[i], samples[j], float(u).hex()])
            out.append(['weighted_unifrac', samples[i], samples[j], float(w).hex()])

    with open(os.path.join(DIR, 'downstream.tsv'), 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['metric', 'sample1', 'sample2', 'value'])
        w.writerows(out)


if __name__ == '__main__':
    main()
