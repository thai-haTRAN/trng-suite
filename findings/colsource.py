"""Restart matrix (1000 restarts x 1000 samples, 8 bits) whose rows are IID uniform
but whose columns are dependent: sample j after restart r repeats sample j after
restart r-1 with probability c, otherwise it is fresh.  Models a source whose state
survives a restart.  Written row by row, as ea_restart expects."""
import sys, numpy as np
c, out = float(sys.argv[1]), sys.argv[2]
rng = np.random.default_rng(int(c * 1000) + 11)
X = np.empty((1000, 1000), np.uint8)
X[0] = rng.integers(0, 256, 1000)
for r in range(1, 1000):
    keep = rng.random(1000) < c
    X[r] = np.where(keep, X[r - 1], rng.integers(0, 256, 1000))
X.tofile(out)
