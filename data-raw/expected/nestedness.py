# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""Reference values for nodf() from nestedness_calculator.

Reads the binary tables that data-raw/expected/nestedness.r writes to
data-raw/expected/nestedness/*.tsv and writes the NODF of each (on
nestedness_calculator's 0-1 scale, order-free: ecodive's nodf() / 100 with
order = TRUE) to nestedness_calculator.tsv in the same directory, which
nestedness.r folds into tests/full/expected/nestedness.rds. Uses Mika J.
Straka's nestedness_calculator.py (github.com/tsakim/nestedness, master,
fetched through jsDelivr on 2026-11-30; MIT; MD5
da832e2f802346088eb01a8842995147), with NumPy 2.5.5:

    python data-raw/expected/nestedness.py <dir holding nestedness_calculator.py>

Every number is written with 17 significant digits.
"""

import hashlib
import os
import sys

import numpy as np

SRC = sys.argv[1]
with open(os.path.join(SRC, "nestedness_calculator.py"), "rb") as fh:
    assert hashlib.md5(fh.read()).hexdigest() == "da832e2f802346088eb01a8842995147"
assert np.__version__ == "2.5.5"
sys.path.insert(0, SRC)

from nestedness_calculator import NestednessCalculator  # noqa: E402

DIR = os.path.join("data-raw", "expected", "nestedness")
TABLES = ["sipoo", "dune", "nested", "equal", "ties"]

with open(os.path.join(DIR, "nestedness_calculator.tsv"), "w") as out:
    out.write("table\tnodf\n")
    for name in TABLES:
        mat = np.loadtxt(os.path.join(DIR, name + ".tsv"), delimiter="\t", ndmin=2)
        nodf = NestednessCalculator(mat).nodf(mat)
        out.write("%s\t%.17g\n" % (name, nodf))
