"""Rows hit by a broadband power jump: prints the files whose noise-source OFF level (mean of
the two polarisations over the band) exceeds FACTOR x the median over all files in any
calibration dump. The source itself adds at most ~40% (15 Jy on a ~35 Jy SEFD); a burst adds
tens of times the system power, so a whole-row cut is safe where dump flagging by total
power would also cut the source.

usage: row_check.py <band> <factor> <raw .hdf files...>
"""
import sys

import h5py
import numpy as np

band, factor, files = sys.argv[1], float(sys.argv[2]), sys.argv[3:]
peak = {}
for fn in files:
    with h5py.File(fn, "r") as f:
        beam = [k for k in f if k.startswith("beam")][0]
        off = f[f"{beam}/band_{band}/calibrator_data/calibrator_data_off"][:, :2, :, 0]
        peak[fn] = np.nanmedian(off, axis=2).mean(axis=1)       # per calibration dump
med = np.median(np.concatenate(list(peak.values())))
for fn, p in peak.items():
    if p.max() > factor * med:
        print(fn)
