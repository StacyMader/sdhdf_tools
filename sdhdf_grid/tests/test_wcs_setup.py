from __future__ import annotations

import math

import numpy as np
import pytest

from sdhdf_grid.grid.wcs_setup import WCSConfig, build_wcs, find_map_centre


def test_autosize_bounding_box_and_roundtrip():
    rng = np.random.default_rng(0)
    n = 500
    ra = 180.0 + rng.normal(0, 0.3, n) / np.cos(np.radians(-71))
    dec = -71.0 + rng.normal(0, 0.3, n)

    cfg = WCSConfig(pixel_width_arcmin=4.0, cutoff_radius_arcmin=6.0)
    w, nx, ny = build_wcs(cfg, ra, dec)

    px, py = w.wcs_world2pix(ra, dec, 1)
    assert px.min() >= 0.5
    assert px.max() <= nx + 0.5
    assert py.min() >= 0.5
    assert py.max() <= ny + 0.5

    ra2, dec2 = w.wcs_pix2world(px, py, 1)
    err_arcsec = np.max(np.hypot((ra2 - ra) * np.cos(np.radians(dec)), dec2 - dec)) * 3600
    assert err_arcsec < 1e-6


def test_wraparound_centre():
    ra = np.array([359.5, 0.5, 0.2, 359.8])
    dec = np.array([10.0, 10.0, 10.0, 10.0])
    lng, lat = find_map_centre(ra, dec)
    assert lat == pytest.approx(10.0)
    assert min(abs(lng), abs(lng - 360.0)) < 1.0


def test_explicit_size_centres_reference_pixel():
    cfg = WCSConfig(
        autosize=False,
        image_width=100,
        image_height=80,
        centre_lng=180.0,
        centre_lat=-71.0,
        pixel_width_arcmin=2.0,
    )
    w, nx, ny = build_wcs(cfg, np.array([180.0]), np.array([-71.0]))
    px, py = w.wcs_world2pix([180.0], [-71.0], 1)
    assert px[0] == pytest.approx(nx / 2 + 1, abs=0.01)
    assert py[0] == pytest.approx(ny / 2 + 1, abs=0.01)


def test_direct_crpix_mode():
    cfg = WCSConfig(
        autosize=False,
        image_width=50,
        image_height=50,
        ref_point=True,
        reference_lng=180.0,
        reference_lat=-71.0,
        int_ref_pix=2,
        centre_lng=25.0,
        centre_lat=25.0,
        pixel_width_arcmin=2.0,
    )
    w, _nx, _ny = build_wcs(cfg, np.array([180.0]), np.array([-71.0]))
    assert tuple(w.wcs.crpix) == (25.0, 25.0)


def test_invalid_reference_latitude_raises():
    cfg = WCSConfig(ref_point=True, reference_lng=0.0, reference_lat=95.0)
    with pytest.raises(ValueError, match="latitude"):
        build_wcs(cfg, np.array([0.0]), np.array([0.0]))


def test_naxis_clamp_keeps_crpix_consistent_and_warns():
    """Pre-review bug: the autosized NAXIS was clamped to 16384 but CRPIX was
    computed from the unclamped bounding box, leaving the reference pixel
    inconsistent with the image -- every world coordinate in the clamped map
    was wrong. After the fix the clamped window is recentred on the data (as
    the original MBGridder does) and the data centre must land mid-image."""
    # 2 deg RA separation is ~0.65 deg of arc at dec=-71; 0.002' pixels make
    # that ~19,500 px -- past the 16384 clamp.
    ra = np.array([179.0, 181.0])
    dec = np.array([-71.0, -71.0])
    cfg = WCSConfig(pixel_width_arcmin=0.002, cutoff_radius_arcmin=1.0)

    with pytest.warns(UserWarning, match="16384"):
        w, nx, ny = build_wcs(cfg, ra, dec)
    assert nx == 16384

    centre_ra, centre_dec = 180.0, -71.0
    px, py = w.wcs_world2pix([centre_ra], [centre_dec], 1)
    # The data centre must sit near the middle of the clamped image, not
    # kilopixels outside it as with unadjusted CRPIX.
    assert abs(px[0] - nx / 2) < nx * 0.05
    assert 0.5 <= py[0] <= ny + 0.5


def test_naxis_minimum_clamp_still_contains_the_data():
    """A single-point autosize gets padded up to the 3-px minimum; the point
    must still fall inside the (recentred) image."""
    cfg = WCSConfig(pixel_width_arcmin=4.0, cutoff_radius_arcmin=1.0)
    w, nx, ny = build_wcs(cfg, np.array([180.0]), np.array([-71.0]))
    assert nx >= 3
    assert ny >= 3
    px, py = w.wcs_world2pix([180.0], [-71.0], 1)
    assert 0.5 <= px[0] <= nx + 0.5
    assert 0.5 <= py[0] <= ny + 0.5
