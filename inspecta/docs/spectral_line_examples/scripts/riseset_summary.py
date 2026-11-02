"""Rise-to-set summary for Example 11 (PKS 1934-638, UWL).

usage: riseset_summary.py scans.txt <band> [<band> ...]

For each ON scan and each band, the ON - OFF spectra against the reference before and after it
(<on>.<band>.R1.hdf, <on>.<band>.R2.hdf, in Jy) give I = (AA+BB)/2, Q = (AA-BB)/2, U = Re(AB) and
V = Im(AB) as medians over the unflagged 1 MHz channels. Printed per band:
  - I / model (Reynolds 1994) at the elevations covered, and a straight-line fit against elevation
    (the gain curve, relative to the median);
  - R2 - R1: the difference of the two references (their own sky brightness);
  - the off-source level (AA+BB)/2 in Jy (the system equivalent flux density) against airmass
    1/sin(El): the slope is the elevation-dependent part (spillover, atmosphere);
  - Q/I, U/I, V/I: median and the range over the parallactic angles covered.
Writes riseset.csv (one row per ON scan, band and reference).
"""
import csv
import math
import os
import sys

import h5py
import numpy as np

scans = [line.split() for line in open(sys.argv[1]) if line.strip()]
bands = sys.argv[2:]


def reynolds(fmhz):
    lg = math.log10(fmhz)
    return 10 ** (-30.7667 + 26.4908 * lg - 7.0977 * lg ** 2 + 0.605334 * lg ** 3)


def band_data(fn):
    with h5py.File(fn, "r") as f:
        beam = [k for k in f if k.startswith("beam")][0]
        band = [k for k in f[beam] if k.startswith("band")][0]
        a = f[f"{beam}/{band}/astronomy_data"]
        d = a["data"][...].astype(float)                      # (dump, pol, chan, bin)
        fl = a["flags"][...] if "flags" in a else np.zeros(d.shape[0:1] + d.shape[2:3], np.uint8)
        fr = a["frequency"][...].reshape(-1, d.shape[2])[0]
        op = f[f"{beam}/{band}/metadata/obs_params"]
        names = op.dtype.names
        el = float(np.mean(op["EL"])) if "EL" in names else float(np.mean(op["ELEVATION_ANGLE"]))
        pa = float(np.mean(op["PARA_ANGLE"])) if "PARA_ANGLE" in names else float(np.mean(op["PARALLACTIC_ANGLE"]))
        utc = op["UTC"][len(op) // 2]
        utc = utc.decode() if isinstance(utc, bytes) else str(utc)
    good = (fl.reshape(fl.shape[0], -1)[:, : d.shape[2]] == 0).all(axis=0)
    m = d[:, :, :, 0].mean(axis=0)                            # (pol, chan)
    return m, good, fr, el, pa, utc


rows = []
for b, src in scans:
    if src != "1934-638":
        continue
    for band in bands:
        for ref in ("R1", "R2"):
            fn = f"{b}.{band}.{ref}.hdf"
            if not os.path.exists(fn):
                continue
            m, good, fr, el, pa, utc = band_data(fn)
            if good.sum() < 10:
                continue
            aa, bb, re_, im_ = m[0][good], m[1][good], m[2][good], m[3][good]
            i_ = np.median(0.5 * (aa + bb))
            fc = float(np.mean(fr))
            rows.append(dict(scan=b, utc=utc, band=band, ref=ref, freq_mhz=round(fc, 1), el=round(el, 2),
                             pa=round(pa, 1), I_jy=i_, I_over_model=i_ / reynolds(fc),
                             Q_over_I=np.median(0.5 * (aa - bb)) / i_, U_over_I=np.median(re_) / i_,
                             V_over_I=np.median(im_) / i_, nchan=int(good.sum())))

# off-source level (system equivalent flux density) per reference scan
sefd = []
for b, src in scans:
    if src == "1934-638":
        continue
    for band in bands:
        fn = f"{b}.{band}.jy.hdf"
        if os.path.exists(fn):
            m, good, fr, el, pa, utc = band_data(fn)
            if good.sum() >= 10:
                sefd.append((band, el, float(np.median(0.5 * (m[0][good] + m[1][good])))))

with open("riseset.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)

print(f"{len(set(r['scan'] for r in rows))} ON scans, El {min(r['el'] for r in rows):.1f}-{max(r['el'] for r in rows):.1f} deg, "
      f"PA {min(r['pa'] for r in rows):.0f} to {max(r['pa'] for r in rows):.0f} deg")
print("band  MHz   I/model: median (R1, R2)  slope per 10 deg El  R2-R1 (Jy)  SEFD-airmass slope (Jy)  "
      "Q/I        U/I        V/I   (median, range over PA)")
for band in bands:
    rr = [r for r in rows if r["band"] == band]
    if not rr:
        continue
    r1 = np.array([r["I_over_model"] for r in rr if r["ref"] == "R1"])
    r2 = np.array([r["I_over_model"] for r in rr if r["ref"] == "R2"])
    both = np.array([r["I_over_model"] for r in rr])
    els = np.array([r["el"] for r in rr])
    ok = np.abs(both - np.median(both)) < 5 * 1.4826 * np.median(np.abs(both - np.median(both))) + 1e-9
    slope = np.polyfit(els[ok], both[ok] / np.median(both[ok]), 1)[0] * 10
    # R2 - R1 from the same ON scan: I(ON-R1) - I(ON-R2)
    byscan = {}
    for r in rr:
        byscan.setdefault(r["scan"], {})[r["ref"]] = r["I_jy"]
    diff = np.array([v["R1"] - v["R2"] for v in byscan.values() if "R1" in v and "R2" in v])
    s = [(e, v) for bnd, e, v in sefd if bnd == band]
    if len(s) > 3:
        am = 1 / np.sin(np.radians([e for e, _ in s]))
        sl = np.polyfit(am, [v for _, v in s], 1)[0]
    else:
        sl = float("nan")

    def pol(k):
        v = np.array([r[k] for r in rr])[ok]
        return f"{np.median(v):+.4f} [{np.percentile(v, 5):+.4f},{np.percentile(v, 95):+.4f}]"
    print(f"{band:5s} {rr[0]['freq_mhz']:6.0f}  {np.median(both):.3f} ({np.median(r1):.3f}, {np.median(r2):.3f})"
          f"       {slope:+.4f}          {np.median(diff):+.3f}        {sl:+8.2f}            "
          f"{pol('Q_over_I')} {pol('U_over_I')} {pol('V_over_I')}")
