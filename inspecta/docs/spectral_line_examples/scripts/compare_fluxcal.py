"""Compare a .fluxcal file with the published Parkes table nearest in time.

usage: compare_fluxcal.py <file.fluxcal> <mjd>

Prints, per 128-MHz UWL sub-band, the median S_cal (AA, BB; Jy) of both files on the
channels valid in both, and their ratio.
"""
import datetime as dt
import glob
import os
import sys

import numpy as np
from astropy.io import fits

own, mjd = sys.argv[1], float(sys.argv[2])
caldir = os.path.join(os.environ["SDHDF_RUNTIME"], "observatory/parkes/calibration/UWL")


def file_mjd(name):
    t = dt.datetime.strptime("_".join(os.path.basename(name).split("_")[1:3])[:13], "%y%m%d_%H%M%S")
    return (t - dt.datetime(1858, 11, 17)).total_seconds() / 86400


def load(name):
    t = fits.open(name)["FLUX_CAL"].data[0]
    f, w = t["DAT_FREQ"], t["DAT_WTS"]
    s = np.asarray(t["S_CAL"], float).reshape(2, len(f)) / 1000.0  # stored in mJy
    return f, w > 0, s


pub = min(glob.glob(os.path.join(caldir, "uwl_*.fluxcal")), key=lambda n: abs(file_mjd(n) - mjd))
print(f"# own: {os.path.basename(own)}   published: {os.path.basename(pub)} "
      f"({file_mjd(pub) - mjd:+.1f} d)")
f1, ok1, s1 = load(own)
f2, ok2, s2 = load(pub)
print("# sub-band(MHz)  nchan  S_cal own AA BB (Jy)  published AA BB (Jy)  ratio own/published")
for lo in np.arange(704, 4032, 128):
    m = ok1 & (f1 >= lo) & (f1 < lo + 128)
    if m.sum() < 5:
        continue
    p = np.array([np.interp(f1[m], f2[ok2], s2[k][ok2]) for k in range(2)])
    a, b = np.median(s1[:, m], axis=1), np.median(p, axis=1)
    print(f"{lo:5d}-{lo + 128:<5d} {m.sum():5d}   {a[0]:6.3f} {a[1]:6.3f}        {b[0]:6.3f} {b[1]:6.3f}"
          f"          {np.median((s1[0, m] + s1[1, m]) / (p[0] + p[1])):.3f}")
