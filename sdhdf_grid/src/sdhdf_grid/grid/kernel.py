"""Spatial weighting: beam response and smoothing kernel.

Ports the per-contribution weighting math from `MBGridder::buildStack`
(`code/atnf/apps/pksgridzilla/MBGridder.cc`, lines ~3399-3560) and the
kernel-size derivation from `MBGridder::setInterp` (lines ~1738-1752).

Only the SPHERIC metric is ported (true great-circle distance via Cartesian
chord length) -- MBGridder's ORTHO/CYLINDRIC metrics are alternate distance
approximations used for elongated kernels / non-spherical coordinate pairs
(`elongation != 1`, `coordSys == "ZPA-EL"`), neither of which is needed for
standard multibeam sky gridding; dropped for MVP per the plan.
"""

from __future__ import annotations

import math

import numpy as np
from scipy.special import j1


def radec_to_xyz(lng_rad: np.ndarray, lat_rad: np.ndarray) -> np.ndarray:
    """Unit-sphere Cartesian coordinates for (lng, lat) in radians.

    Returns an array of shape (..., 3).
    """
    x = np.cos(lat_rad) * np.sin(lng_rad)
    y = np.cos(lat_rad) * np.cos(lng_rad)
    z = np.sin(lat_rad)
    return np.stack([x, y, z], axis=-1)


def arc_dist_sq(xyz_a: np.ndarray, xyz_b: np.ndarray) -> np.ndarray:
    """Squared great-circle angular distance (radians^2) between two sets of
    unit-sphere Cartesian points, via chord length -- matches MBGridder's
    `xyzDistSqr` -> `arcDist = 2*asin(chord/2)` (MBGridder.cc:3479-3494)."""
    chord = np.linalg.norm(xyz_a - xyz_b, axis=-1)
    chord = np.clip(chord, 0.0, 2.0)
    arc = 2.0 * np.arcsin(chord / 2.0)
    return arc * arc


def beam_fwhm_to_bw(beam_fwhm_arcmin: float) -> float:
    """Gaussian beam-response decay constant `cBW` such that
    `exp(bw * theta^2)` has FWHM = beam_fwhm_arcmin (MBGridder.cc:271-273)."""
    fwhm_rad = math.radians(beam_fwhm_arcmin / 60.0)
    return math.log(0.5) / (fwhm_rad * fwhm_rad / 4.0)


def beam_response(arc_dist_sq_: np.ndarray, beam_fwhm_arcmin: float, beam_weight: int = 1) -> np.ndarray:
    """Primary-beam response factor at the given squared angular distances,
    raised to `beam_weight` (1/2/3, MBGridder.cc:3505-3512)."""
    bw = beam_fwhm_to_bw(beam_fwhm_arcmin)
    beam_fct = np.exp(bw * arc_dist_sq_)
    if beam_weight <= 1:
        return beam_fct
    return beam_fct**beam_weight


KERNEL_TOP_HAT = "TOP-HAT"
KERNEL_GAUSSIAN = "GAUSSIAN"
KERNEL_BOX = "BOX"
# Gaussian-tapered Bessel (Mangum, Emerson & Greisen 2007, A&A 474 679) --
# the radio-astronomy "optimal" OTF gridding function; beyond livedata
# parity, adopted from gbtgridder/cygrid (constants verified against
# cygrid/kernels.pyx and gbtgridder/grid_otf.py, not from the paper alone):
# with p = kernel_fwhm/3, weight(r) = [J1(pi*r/(1.55*p)) / (pi*r/(1.55*p))]
# * exp(-r^2 / (2*(2.52*p)^2)), truncated at r = kernel_fwhm (gbtgridder's
# support_distance = 1.0 * fwhm). Peak-normalized to 1 here (J1(x)/x -> 1/2
# as x -> 0; cygrid leaves the 0.5, a pure scale factor that cancels in
# weighted statistics) so all kernel types share peak weight 1. NOTE: J1
# goes negative past its first zero (r ~ 0.63*fwhm), so this kernel has a
# negative sidelobe -- essential to its resolution-preserving property, but
# only meaningful for the convolution statistic (MEAN); Gridder enforces
# that pairing.
KERNEL_GAUSSBESSEL = "GAUSSBESSEL"


def smoothing_weight(
    arc_dist_sq_: np.ndarray,
    kernel_type: str,
    kernel_fwhm_arcmin: float,
    dlat_rad: np.ndarray | None = None,
    dlng_coslat_rad: np.ndarray | None = None,
) -> np.ndarray:
    """Spatial smoothing-kernel weight (MBGridder.cc:3519-3533).

    `dlat_rad`/`dlng_coslat_rad` (spectrum-minus-pixel offsets, tangent-plane)
    are only required for the BOX kernel.
    """
    fwhm_rad = math.radians(kernel_fwhm_arcmin / 60.0)
    kernel_type = kernel_type.upper()

    if kernel_type == KERNEL_TOP_HAT:
        half_fwhm_sq = fwhm_rad * fwhm_rad / 4.0
        return np.where(arc_dist_sq_ <= half_fwhm_sq, 1.0, 0.0)

    if kernel_type == KERNEL_GAUSSIAN:
        half_fwhm_sq = fwhm_rad * fwhm_rad / 4.0
        gw = math.log(0.5) / half_fwhm_sq
        return np.exp(gw * arc_dist_sq_)

    if kernel_type == KERNEL_GAUSSBESSEL:
        r = np.sqrt(arc_dist_sq_)
        p = fwhm_rad / 3.0
        arg = np.pi * r / (1.55 * p)
        with np.errstate(invalid="ignore", divide="ignore"):
            bessel = np.where(arg > 0.0, 2.0 * j1(arg) / arg, 1.0)  # peak-normalized
        taper = np.exp(-(r * r) / (2.0 * (2.52 * p) ** 2))
        return np.where(r <= fwhm_rad, bessel * taper, 0.0)

    if kernel_type == KERNEL_BOX:
        if dlat_rad is None or dlng_coslat_rad is None:
            msg = "BOX kernel requires dlat_rad and dlng_coslat_rad"
            raise ValueError(msg)
        half_width = fwhm_rad / 2.0
        inside = (
            (-half_width < dlat_rad)
            & (dlat_rad <= half_width)
            & (-half_width < dlng_coslat_rad)
            & (dlng_coslat_rad <= half_width)
        )
        return np.where(inside, 1.0, 0.0)

    msg = f"Unknown kernel type {kernel_type!r}"
    raise ValueError(msg)
