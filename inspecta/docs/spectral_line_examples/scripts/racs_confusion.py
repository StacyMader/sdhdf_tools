"""Expected Parkes flux density at the Example 11 pointings from the RACS-mid (1367.5 MHz) images.

usage: racs_confusion.py <RACS image> [<RACS image> ...]

For the source and the two reference positions, the RACS image (Jy/beam, 25" restoring beam) is
convolved with a circular Gaussian Parkes beam (FWHM 1.27 lambda/D, as fitted in Example 9):
S = sum(pixel * G) / (RACS beam area in pixels). Each position uses the first image that covers the
whole aperture (3 FWHM). The ON value is split into 1934-638 itself (within 2' of it) and the rest,
the confusion that the reference subtraction cannot remove. Other bands are scaled from 1367.5 MHz
with alpha = -0.7 (a typical background source; RACS has one frequency). RACS lacks short spacings,
so smooth Galactic emission on degree scales is not in it.
"""
import sys

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
import astropy.units as u

POS = {"1934-638": ("19:39:25.026", "-63:42:45.63"), "R1": ("19:36:00.0", "-62:45:00.0"),
       "R2": ("19:45:00.0", "-64:10:00.1")}
BANDS = (1408, 1792, 2176, 2560, 2944, 3328, 3840)       # SB5 ... SB24 centres (MHz)
F0 = 1367.49
ALPHA = -0.7

imgs = []
for fn in sys.argv[1:]:
    h = fits.open(fn)[0]
    imgs.append((fn.split("/")[-1], np.asarray(h.data).squeeze().astype(float), WCS(h.header).celestial,
                 1.1331 * h.header["BMAJ"] * h.header["BMIN"] / abs(h.header["CDELT1"] * h.header["CDELT2"]),
                 abs(h.header["CDELT1"])))


def parkes(c, fwhm_deg, exclude=None):
    for name, d, w, bpix, cd in imgs:
        x, y = w.world_to_pixel(c)
        r = int(np.ceil(1.5 * fwhm_deg / cd))
        xi, yi = int(round(float(x))), int(round(float(y)))
        if xi - r < 0 or yi - r < 0 or xi + r >= d.shape[1] or yi + r >= d.shape[0]:
            continue
        sub = d[yi - r:yi + r + 1, xi - r:xi + r + 1]
        if not np.isfinite(sub).all():
            continue
        yy, xx = np.mgrid[yi - r:yi + r + 1, xi - r:xi + r + 1]
        sc = w.pixel_to_world(xx, yy)
        sep = c.separation(sc).deg
        g = np.exp(-4 * np.log(2) * (sep / fwhm_deg) ** 2)
        total = np.sum(sub * g) / bpix
        if exclude is None:
            return name, total, None
        near = exclude.separation(sc).deg < 2 / 60
        return name, total, np.sum((sub * g)[near]) / bpix
    return None, np.nan, np.nan


src = SkyCoord(*POS["1934-638"], unit=(u.hourangle, u.deg))
cs = {k: SkyCoord(ra, de, unit=(u.hourangle, u.deg)) for k, (ra, de) in POS.items()}
for k in ("R1", "R2"):
    print(f"{k}: {cs[k].separation(src).arcmin:.0f}' from 1934-638")
print("Each band: the RACS image convolved with that band's beam, scaled by (f/1367.5 MHz)^-0.7")
print(" MHz  FWHM   1934-638   ON rest    R1      R2     R2-R1   ON rest-R1  ON rest-R2  (Jy)")
for f in (F0,) + BANDS:
    fwhm = np.degrees(1.27 * 299792458 / (f * 1e6) / 64)
    s = (f / F0) ** ALPHA
    n0, on, s1934 = parkes(cs["1934-638"], fwhm, src)
    n1, r1, _ = parkes(cs["R1"], fwhm)
    n2, r2, _ = parkes(cs["R2"], fwhm)
    rest = on - s1934
    print(f"{f:6.0f} {fwhm * 60:4.1f}'  {s1934:7.2f}  {rest * s:7.3f}  {r1 * s:7.3f} {r2 * s:7.3f}  {(r2 - r1) * s:+.3f}"
          f"     {(rest - r1) * s:+.3f}      {(rest - r2) * s:+.3f}")
print("images used: ON", n0, "R1", n1, "R2", n2)
