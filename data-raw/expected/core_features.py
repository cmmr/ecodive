# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""Reference values for core_features() from q2-feature-table 2026.10.1
(BSD-3, QIIME 2 development team).

q2-feature-table's core-features visualizer calls _get_core_features(table,
fraction) at each of np.linspace(min_fraction = 0.5, max_fraction = 1,
steps = 11): the features with a non-zero count in at least fraction * n
samples, each with its seven-number summary (pandas' describe() at the 2,
9, 25, 50, 75, 91 and 98th percentiles), sorted by the median, descending.
This script calls that function directly, so no QIIME 2 install is needed:

  * q2_feature_table/_core_features/_visualizer.py (Q2FT_DIR, a checkout of
    its 2026.10.1 tag) is loaded on its own, with an empty package object in
    place of the package's __init__.py (which imports the QIIME 2
    framework).
  * q2templates and seaborn (used only to draw the visualizer's page) are
    stand-ins. biom, numpy and pandas are the real packages.

Reads data-raw/expected/core_features/counts.csv (sample, group, then one
column per feature) and writes, to the same folder, text files of
"key<TAB>values" lines (values separated by spaces; real numbers as
float.hex()):

  q2-all.txt    All 60 samples.
  q2-A.txt      Group A's 30 samples.
  versions.txt  Package versions.

Each q2-*.txt holds: fractions (q2's 11 fractions); min_count (fraction * n,
as q2 computes it); core_<i> (the core features at the i-th fraction, in
q2's order); summary_<feature> (the seven numbers of each feature core at
the first fraction; they don't depend on the fraction).

Run from the repository root (see data-raw/expected/core_features.r):

    Q2FT_DIR=/path/to/q2-feature-table python -I data-raw/expected/core_features.py
"""

import csv
import importlib.machinery
import importlib.util
import os
import sys
import types

import numpy as np
import pandas as pd
import biom

assert biom.__version__ == "2.1.18", biom.__version__
assert pd.__version__ == "3.1.1", pd.__version__
assert np.__version__ == "2.5.5", np.__version__

DIR = os.path.join("data-raw", "expected", "core_features")
Q2FT = os.environ["Q2FT_DIR"]


def hexf(v):
    return float(v).hex()


def line(key, values):
    return key + "\t" + " ".join(values) + "\n"


# Stand-ins for the packages the visualizer imports only to draw its page.
sys.modules["q2templates"] = types.ModuleType("q2templates")
sys.modules["seaborn"] = types.ModuleType("seaborn")

# The package and its _core_features subpackage, without their __init__.py.
pkg_dir = os.path.join(Q2FT, "q2_feature_table")
for name, path in [("q2_feature_table", pkg_dir),
                   ("q2_feature_table._core_features",
                    os.path.join(pkg_dir, "_core_features"))]:
    pkg = types.ModuleType(name)
    pkg.__path__ = [path]
    pkg.__spec__ = importlib.machinery.ModuleSpec(name, None, is_package=True)
    pkg.__spec__.submodule_search_locations = [path]
    sys.modules[name] = pkg

spec = importlib.util.spec_from_file_location(
    "q2_feature_table._core_features._visualizer",
    os.path.join(pkg_dir, "_core_features", "_visualizer.py"))
vis = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = vis
spec.loader.exec_module(vis)


with open(os.path.join(DIR, "counts.csv")) as fh:
    rows = list(csv.reader(fh))
features = rows[0][2:]
samples = [r[0] for r in rows[1:]]
groups = [r[1] for r in rows[1:]]
data = np.array([[float(v) for v in r[2:]] for r in rows[1:]])


def run(case, keep):
    ids = [s for s, k in zip(samples, keep) if k]
    table = biom.Table(data[np.array(keep)].T, features, ids)
    fractions = np.linspace(0.5, 1.0, 11)
    out = [line("fractions", [hexf(f) for f in fractions]),
           line("min_count", [hexf(f * table.shape[1]) for f in fractions])]
    summary = None
    for i, fraction in enumerate(fractions):
        core = vis._get_core_features(table, fraction)
        out.append(line("core_%d" % (i + 1), [str(x) for x in core.index]))
        if summary is None:
            summary = core
        else:
            # A feature's summary doesn't depend on the fraction.
            assert core.equals(summary.loc[core.index])
    assert list(summary.columns) == ["2%", "9%", "25%", "50%", "75%", "91%", "98%"]
    for fid, vals in summary.iterrows():
        out.append(line("summary_" + str(fid), [hexf(v) for v in vals]))
    with open(os.path.join(DIR, "q2-%s.txt" % case), "w") as fh:
        fh.writelines(out)


run("all", [True] * len(samples))
run("A", [g == "A" for g in groups])

with open(os.path.join(DIR, "versions.txt"), "w") as fh:
    fh.write("q2-feature-table=2026.10.1\n")
    fh.write("biom-format=%s\npandas=%s\nnumpy=%s\n"
             % (biom.__version__, pd.__version__, np.__version__))
