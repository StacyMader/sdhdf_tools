"""Band-averaged image of each map cube: peak, and a 2-D Gaussian fit (FWHM along the two
axes, which are cross-elevation and elevation for an AZ-EL cube, and the centre offset).

usage: map_beam.py <cube.fits> [<cube.fits> ...]
"""
import sys

import numpy as np
from astropy.io import fits
from scipy.optimize import curve_fit


def gauss2d(xy, a, x0, y0, sx, sy, c):
    x, y = xy
    return a * np.exp(-0.5 * (((x - x0) / sx) ** 2 + ((y - y0) / sy) ** 2)) + c


for name in sys.argv[1:]:
    h = fits.open(name)[0]
    d = h.data.squeeze().astype(float)                      # (chan, y, x)
    img = np.nanmedian(np.where(np.isfinite(d) & (d != 0), d, np.nan), axis=0)   # median: narrow RFI
    ny, nx = img.shape
    cd1, cd2 = abs(h.header["CDELT1"]) * 60, abs(h.header["CDELT2"]) * 60     # arcmin
    y, x = np.mgrid[0:ny, 0:nx]
    x = (x + 1 - h.header["CRPIX1"]) * cd1                  # offsets from the map centre (arcmin)
    y = (y + 1 - h.header["CRPIX2"]) * cd2
    ok = np.isfinite(img)
    src = ok & (np.hypot(x, y) < 30)                       # the source is at the map origin
    j, i = np.unravel_index(np.nanargmax(np.where(src, img, np.nan)), img.shape)
    near = ok & (np.hypot(x - x[j, i], y - y[j, i]) < 25)   # fit the main beam only
    p, _ = curve_fit(gauss2d, (x[near], y[near]), img[near],
                     p0=[img[j, i], x[j, i], y[j, i], 5, 5, 0])
    f = 2 * np.sqrt(2 * np.log(2))
    nch = d.shape[0]
    freq = ((h.header["CRVAL3"] + ((nch + 1) / 2 - h.header["CRPIX3"]) * h.header["CDELT3"]) / 1e6
            if h.header.get("CTYPE3", "").startswith("FREQ") else float("nan"))   # band centre
    print(f"{name}: {np.sum(np.any(np.isfinite(d) & (d != 0), axis=(1, 2)))} channels around "
          f"{freq:.0f} MHz; peak {img[j, i]:.2f} {h.header.get('BUNIT', '')}\n  Gaussian fit: peak "
          f"{p[0]:.2f}, FWHM {abs(p[3]) * f:.2f}' x {abs(p[4]) * f:.2f}' ({h.header['CTYPE1'][:4]}, "
          f"{h.header['CTYPE2'][:4]}), centre ({p[1] * 60:+.0f}\", {p[2] * 60:+.0f}\"); "
          f"rms away from the source {np.nanstd(img[ok & (np.hypot(x, y) > 45)]):.3f}")
