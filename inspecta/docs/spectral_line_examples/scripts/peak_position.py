"""Peak of an equatorial and a Galactic cube, and their separation on the sky.

usage: peak_position.py <equatorial.fits> <galactic.fits>
"""
import sys

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS


def peak(name):
    h = fits.open(name)[0]
    d = np.nan_to_num(h.data.squeeze())          # (chan, y, x)
    k, j, i = np.unravel_index(np.argmax(d), d.shape)
    w = WCS(h.header).celestial
    lon, lat = w.pixel_to_world_values(i, j)
    spec = WCS(h.header).spectral
    return float(lon), float(lat), d[k, j, i], float(spec.pixel_to_world_values(k)), h.header.get("BUNIT", "")


ra, dec, peq, feq, unit = peak(sys.argv[1])
l, b, pgal, fgal, _ = peak(sys.argv[2])
c_eq = SkyCoord(ra * u.deg, dec * u.deg, frame="icrs")
c_gal = SkyCoord(l * u.deg, b * u.deg, frame="galactic")
print(f"equatorial peak: RA {c_eq.ra.to_string(u.hour, sep=':', precision=1)} "
      f"Dec {c_eq.dec.to_string(sep=':', precision=0)}  {peq:.2f} {unit}")
print(f"Galactic peak:   l {l:.4f} b {b:.4f}  {pgal:.2f} {unit}")
print(f"separation: {c_eq.separation(c_gal).arcsec:.1f} arcsec (pixel-quantised)")
