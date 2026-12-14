"""Scratch: profile implant generation and incremental apply (global link only; random labels)."""
import os
import sys
import time
import cProfile
import pstats
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import c3_core as C

rep_ids, fnames, reps = C.load_repertoires()
base = C.Base(reps, kinds=("g", "l5"))
imp = C.Implanter(base)
rng = np.random.default_rng(1)
y = C.random_labels(2)
for sc in [{"type": "SM1", "w": 250}, {"type": "SM3", "G": 10, "k": 5, "w": 100},
           {"type": "SM4", "w": 250}, {"type": "SM0", "k": 4, "w": 250}, {"type": "SM5", "m": 250},
           {"type": "CC1", "m": 320}, {"type": "CC2", "m": 320}]:
    t = time.perf_counter()
    rem, add, ar, car = imp.make(sc, y, rng)
    t1 = time.perf_counter()
    s = base.apply(rem, add, ar)
    t2 = time.perf_counter()
    print(sc, "make %.2fs apply %.2fs n_add %d" % (t1 - t, t2 - t1, len(add)), flush=True)
pr = cProfile.Profile()
pr.enable()
imp.make({"type": "CC1", "m": 320}, y, rng)
pr.disable()
pstats.Stats(pr).sort_stats("cumulative").print_stats(8)
