from __future__ import annotations

import math

import numpy as np
import pytest

from sdhdf_grid.grid.kernel import arc_dist_sq, beam_response, radec_to_xyz, smoothing_weight


def test_beam_response_at_half_fwhm_is_half_max():
    fwhm_arcmin = 14.4
    half_fwhm_rad = math.radians(fwhm_arcmin / 60.0 / 2.0)
    d2 = np.array([0.0, half_fwhm_rad**2])
    result = beam_response(d2, fwhm_arcmin)
    assert result[0] == pytest.approx(1.0)
    assert result[1] == pytest.approx(0.5)


def test_beam_weight_power():
    fwhm_arcmin = 14.4
    half_fwhm_rad = math.radians(fwhm_arcmin / 60.0 / 2.0)
    d2 = np.array([half_fwhm_rad**2])
    assert beam_response(d2, fwhm_arcmin, beam_weight=2)[0] == pytest.approx(0.25)
    assert beam_response(d2, fwhm_arcmin, beam_weight=3)[0] == pytest.approx(0.125)


def test_tophat_kernel_cutoff():
    fwhm_arcmin = 12.0
    half_fwhm_rad = math.radians(fwhm_arcmin / 60.0 / 2.0)
    d2 = np.array([0.0, (0.99 * half_fwhm_rad) ** 2, (1.01 * half_fwhm_rad) ** 2])
    result = smoothing_weight(d2, "TOP-HAT", fwhm_arcmin)
    assert list(result) == [1.0, 1.0, 0.0]


def test_gaussian_kernel_half_max_at_half_fwhm():
    fwhm_arcmin = 12.0
    half_fwhm_rad = math.radians(fwhm_arcmin / 60.0 / 2.0)
    d2 = np.array([0.0, half_fwhm_rad**2])
    result = smoothing_weight(d2, "GAUSSIAN", fwhm_arcmin)
    assert result[0] == pytest.approx(1.0)
    assert result[1] == pytest.approx(0.5)


def test_arc_dist_one_degree_at_equator():
    xyz1 = radec_to_xyz(np.array([0.0]), np.array([0.0]))
    xyz2 = radec_to_xyz(np.array([math.radians(1.0)]), np.array([0.0]))
    d2 = arc_dist_sq(xyz1, xyz2)
    assert math.degrees(math.sqrt(d2[0])) == pytest.approx(1.0, abs=1e-6)


def test_box_kernel_requires_offsets():
    with pytest.raises(ValueError, match="BOX kernel"):
        smoothing_weight(np.array([0.0]), "BOX", 12.0)


def test_gaussbessel_matches_meg07_formula():
    """Independent recomputation of the cygrid/gbtgridder form (MEG 2007):
    with p = fwhm/3, w(r) = [J1(pi*r/(1.55p)) / (pi*r/(1.55p))]
    * exp(-r^2/(2*(2.52p)^2)), peak-normalized (x2), truncated at fwhm."""
    from scipy.special import j1

    fwhm_arcmin = 12.0
    fwhm_rad = math.radians(fwhm_arcmin / 60.0)
    r = np.array([0.3, 0.5, 0.63]) * fwhm_rad
    result = smoothing_weight(r**2, "GAUSSBESSEL", fwhm_arcmin)

    p = fwhm_rad / 3.0
    arg = np.pi * r / (1.55 * p)
    expected = 2.0 * j1(arg) / arg * np.exp(-(r**2) / (2.0 * (2.52 * p) ** 2))
    assert np.allclose(result, expected)


def test_gaussbessel_peak_negative_lobe_and_support():
    fwhm_arcmin = 12.0
    fwhm_rad = math.radians(fwhm_arcmin / 60.0)
    d2 = np.array([0.0, (0.8 * fwhm_rad) ** 2, (1.05 * fwhm_rad) ** 2])
    result = smoothing_weight(d2, "GAUSSBESSEL", fwhm_arcmin)
    assert result[0] == pytest.approx(1.0)  # peak-normalized
    assert result[1] < 0.0  # negative sidelobe past J1's first zero (~0.63 fwhm)
    assert result[2] == 0.0  # truncated at the 1.0*fwhm support radius
