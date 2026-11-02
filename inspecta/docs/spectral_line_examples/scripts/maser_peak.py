"""Brightest feature of a maser cube: peak value, velocity, position (2-D Gaussian fit to the
peak channel), the fitted width, and the rms in line-free channels.

usage: maser_peak.py <cube.fits>
"""
import sys

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from scipy.optimize import curve_fit


def gauss2d(xy, a, x0, y0, s, c):
    x, y = xy
    return a * np.exp(-0.5 * ((x - x0) ** 2 + (y - y0) ** 2) / s ** 2) + c


h = fits.open(sys.argv[1])[0]
d = h.data.squeeze().astype(float)                         # (chan, y, x)
w = WCS(h.header)
v = np.asarray(w.spectral.pixel_to_world_values(np.arange(d.shape[0]))) / 1e3   # km/s
k, j, i = np.unravel_index(np.nanargmax(d), d.shape)
img = d[k]
cell = abs(h.header["CDELT2"]) * 60                        # arcmin
y, x = np.mgrid[0:img.shape[0], 0:img.shape[1]]
near = np.isfinite(img) & (np.hypot(x - i, y - j) * cell < 3)
p, _ = curve_fit(gauss2d, (x[near], y[near]), img[near], p0=[img[j, i], i, j, 1 / cell, 0])
ra, dec = w.celestial.pixel_to_world_values(p[1], p[2])
c = SkyCoord(float(ra) * u.deg, float(dec) * u.deg)
off = (np.abs(v) > 60)
rms = np.nanmedian(np.nanstd(d[off], axis=0))
print(f"peak {d[k, j, i]:.0f} {h.header.get('BUNIT', '')} at v = {v[k]:.2f} km/s; fitted peak {p[0]:.0f}, "
      f"position {c.to_string('hmsdms', precision=1)}, FWHM {2.3548 * abs(p[3]) * cell:.2f}'; "
      f"rms {rms:.2f} per {abs(v[1] - v[0]):.3f} km/s channel")
