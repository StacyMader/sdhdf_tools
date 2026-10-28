"""Synthetic-source injection test -- the primary regression harness for the
gridder, standing in for MBGridder's SourceParm/addCont Gaussian-injection
feature (MBGridder.h:59-70, 122-126).

Injects a known Gaussian source into synthetic per-dump records at jittered,
multibeam-like pointings, grids them, and checks the recovered peak position
and amplitude against the injected truth -- ground truth, not agreement with
a possibly-buggy reference, and needs no real data.
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from sdhdf_grid.grid.gridder import Gridder, GridderConfig
from sdhdf_grid.grid.wcs_setup import WCSConfig, build_wcs
from sdhdf_grid.io.records import GridRecord


def _inject_gaussian_source(
    rng, ra0, dec0, peak, source_fwhm_arcmin, n, spread_arcmin, noise_sigma, nchan=3
):
    source_fwhm_rad = math.radians(source_fwhm_arcmin / 60.0)
    bw = math.log(0.5) / (source_fwhm_rad**2 / 4.0)

    spread_deg = spread_arcmin / 60.0
    ra = ra0 + rng.uniform(-spread_deg, spread_deg, n) / math.cos(math.radians(dec0))
    dec = dec0 + rng.uniform(-spread_deg, spread_deg, n)

    dist_rad = np.radians(np.hypot((ra - ra0) * math.cos(math.radians(dec0)), dec - dec0))
    flux = peak * np.exp(bw * dist_rad**2) + rng.normal(0, noise_sigma, n)

    records = [
        GridRecord(
            ra_deg=ra[i],
            dec_deg=dec[i],
            mjd=59000.0 + i,
            beam="beam_0",
            band="band_SB0",
            frequency=np.arange(nchan, dtype=float) + 1000.0,
            spectra=np.full((2, nchan), flux[i]),
            flagged=np.zeros((2, nchan), dtype=bool),
            source_file="synthetic",
        )
        for i in range(n)
    ]
    return records, ra, dec


def test_recovers_position_and_amplitude_of_a_well_resolved_source():
    rng = np.random.default_rng(42)
    ra0, dec0, peak = 180.0, -71.0, 10.0

    # Source FWHM much larger than the gridding kernel/beam so kernel
    # smoothing doesn't materially dilute the peak -- see the gridder's
    # kernel-size-comparable-to-source case in the plan's verification notes.
    records, ra, dec = _inject_gaussian_source(
        rng, ra0, dec0, peak, source_fwhm_arcmin=40.0, n=1500, spread_arcmin=30.0, noise_sigma=0.05
    )

    wcs_cfg = WCSConfig(pixel_width_arcmin=1.0, cutoff_radius_arcmin=6.0)
    w, nx, ny = build_wcs(wcs_cfg, ra, dec)

    grid_cfg = GridderConfig(
        statistic="WGTMED",
        kernel_type="GAUSSIAN",
        kernel_fwhm_arcmin=8.0,
        beam_fwhm_arcmin=14.4,
        cutoff_radius_arcmin=6.0,
        beam_normal=False,
    )
    g = Gridder(grid_cfg, w, nx, ny)
    g.add_records(records)
    cube = g.form_cube()

    plane = cube[0]
    iy, ix = np.unravel_index(np.nanargmax(plane), plane.shape)
    peak_val = plane[iy, ix]
    recovered_ra, recovered_dec = w.wcs_pix2world([ix + 1], [iy + 1], 1)
    sep_arcsec = (
        math.hypot(
            (recovered_ra[0] - ra0) * math.cos(math.radians(dec0)), recovered_dec[0] - dec0
        )
        * 3600
    )

    assert peak_val == pytest.approx(peak, abs=0.5)
    assert sep_arcsec < 120  # within 2 pixels of the true position

    # All three (identical) channels should agree.
    assert np.allclose(cube[0][~np.isnan(cube[0])], cube[1][~np.isnan(cube[1])], atol=1e-4)


def test_point_source_is_detected_and_centred_even_when_diluted():
    """A source comparable in size to the gridding kernel gets its peak
    amplitude diluted by kernel smoothing (expected, physical behaviour --
    matches the original MBGridder's convolution-like gridding), but its
    recovered position should still be accurate and it should still be
    clearly detected above the noise floor."""
    rng = np.random.default_rng(7)
    ra0, dec0, peak = 180.0, -71.0, 10.0

    records, ra, dec = _inject_gaussian_source(
        rng, ra0, dec0, peak, source_fwhm_arcmin=8.0, n=800, spread_arcmin=15.0, noise_sigma=0.05
    )

    wcs_cfg = WCSConfig(pixel_width_arcmin=1.0, cutoff_radius_arcmin=6.0)
    w, nx, ny = build_wcs(wcs_cfg, ra, dec)

    grid_cfg = GridderConfig(
        statistic="WGTMED",
        kernel_type="GAUSSIAN",
        kernel_fwhm_arcmin=8.0,
        beam_fwhm_arcmin=14.4,
        cutoff_radius_arcmin=6.0,
        beam_normal=False,
    )
    g = Gridder(grid_cfg, w, nx, ny)
    g.add_records(records)
    cube = g.form_cube()

    plane = cube[0]
    iy, ix = np.unravel_index(np.nanargmax(plane), plane.shape)
    peak_val = plane[iy, ix]
    recovered_ra, recovered_dec = w.wcs_pix2world([ix + 1], [iy + 1], 1)
    sep_arcsec = (
        math.hypot(
            (recovered_ra[0] - ra0) * math.cos(math.radians(dec0)), recovered_dec[0] - dec0
        )
        * 3600
    )

    assert sep_arcsec < 120
    assert peak_val > 3.0 * 0.05  # well above the noise floor


def _records_at(ra0, dec0, n, nchan=3):
    return [
        GridRecord(
            ra_deg=ra0,
            dec_deg=dec0,
            mjd=59000.0 + i,
            beam="beam_0",
            band="band_SB0",
            frequency=np.arange(nchan, dtype=float) + 1000.0,
            spectra=np.full((2, nchan), 1.0),
            flagged=np.zeros((2, nchan), dtype=bool),
            source_file="synthetic",
        )
        for i in range(n)
    ]


def test_spectra_counts_and_beam_rss_at_a_single_pixel():
    """gridzilla's spectracounts.fits/beamRSS.fits companions (see
    Gridder.spectra_counts/beam_rss). Pixels are 10' apart and the cutoff
    is 1' -- much smaller than the pixel spacing -- so N records placed
    exactly on one pixel's sky position land in that pixel alone, at
    exactly zero distance, making both diagnostics hand-verifiable:
    beam_response(distance=0, ..., beam_weight=1) is exactly 1.0, so
    beam_rss should be exactly sqrt(N)."""
    ra0, dec0, n = 180.0, -71.0, 7
    records = _records_at(ra0, dec0, n)
    ra = np.array([r.ra_deg for r in records])
    dec = np.array([r.dec_deg for r in records])

    wcs_cfg = WCSConfig(pixel_width_arcmin=10.0, cutoff_radius_arcmin=1.0)
    w, nx, ny = build_wcs(wcs_cfg, ra, dec)
    grid_cfg = GridderConfig(
        cutoff_radius_arcmin=1.0, beam_fwhm_arcmin=14.4, kernel_fwhm_arcmin=1.0, beam_normal=False
    )

    g = Gridder(grid_cfg, w, nx, ny)
    g.add_records(records)

    counts = g.spectra_counts()
    rss = g.beam_rss()

    px, py = w.wcs_world2pix([ra0], [dec0], 1)
    ix, iy = int(round(px[0])) - 1, int(round(py[0])) - 1

    assert counts[iy, ix] == n
    assert np.count_nonzero(counts) == 1  # nothing else within the tiny cutoff
    assert rss[iy, ix] == pytest.approx(math.sqrt(n), rel=1e-6)
    assert np.count_nonzero(rss) == 1


def test_candidate_window_covers_cutoff_with_non_square_pixels():
    """With pixel_height finer than pixel_width, the candidate window must be
    sized per axis -- the pre-review code used the x pixel scale for both
    axes, silently truncating contributions along the finer axis."""
    ra0, dec0 = 180.0, -71.0
    records = _records_at(ra0, dec0, 1)

    # 4' wide x 1' tall pixels, 6' cutoff: the cutoff reaches +-6 rows in y
    # but only +-1.5 columns in x. The old single-scale window (from
    # cdelt[0]) stopped at +-2 rows.
    wcs_cfg = WCSConfig(
        pixel_width_arcmin=4.0,
        pixel_height_arcmin=1.0,
        cutoff_radius_arcmin=6.0,
        autosize=False,
        centre_lng=ra0,
        centre_lat=dec0,
        image_width=15,
        image_height=31,
    )
    w, nx, ny = build_wcs(wcs_cfg, np.array([ra0]), np.array([dec0]))
    grid_cfg = GridderConfig(
        cutoff_radius_arcmin=6.0, beam_fwhm_arcmin=14.4, kernel_fwhm_arcmin=12.0, beam_normal=False
    )
    g = Gridder(grid_cfg, w, nx, ny)
    g.add_records(records)
    counts = g.spectra_counts()

    px, py = w.wcs_world2pix([ra0], [dec0], 1)
    ix, iy = int(round(px[0])) - 1, int(round(py[0])) - 1

    # 5 rows (=5') above the source is still inside the 6' cutoff (and the
    # 12' kernel), so that pixel must have received the contribution.
    assert counts[iy + 5, ix] == 1
    assert counts[iy - 5, ix] == 1
    # And the x extent is properly bounded by the cutoff too (2 cols = 8' > 6').
    assert counts[iy, ix + 2] == 0


def test_box_kernel_grids_end_to_end_with_square_footprint():
    """BOX was configurable but unusable before the review fix (Gridder never
    passed the tangent-plane offsets kernel.py requires). Footprint per the
    original (MBGridder.cc:3526-3533): a half-open square of half-width
    kernel_fwhm/2 in dlat and cos(lat)*dlng."""
    ra0, dec0 = 180.0, -71.0
    records = _records_at(ra0, dec0, 1)

    wcs_cfg = WCSConfig(
        pixel_width_arcmin=1.0,
        pixel_height_arcmin=1.0,
        cutoff_radius_arcmin=6.0,
        autosize=False,
        centre_lng=ra0,
        centre_lat=dec0,
        image_width=15,
        image_height=15,
    )
    w, nx, ny = build_wcs(wcs_cfg, np.array([ra0]), np.array([dec0]))
    grid_cfg = GridderConfig(
        kernel_type="BOX",
        kernel_fwhm_arcmin=4.0,  # half-width 2'
        cutoff_radius_arcmin=6.0,
        beam_fwhm_arcmin=14.4,
        beam_normal=False,
    )
    g = Gridder(grid_cfg, w, nx, ny)
    g.add_records(records)
    counts = g.spectra_counts()

    px, py = w.wcs_world2pix([ra0], [dec0], 1)
    ix, iy = int(round(px[0])) - 1, int(round(py[0])) - 1

    assert counts[iy, ix] == 1
    # Square corner at (1,1) pixels: |dlat|=1' and |dlng*cos|~1', inside the
    # 2' half-width box (arc distance ~1.4' is also inside the cutoff).
    assert counts[iy + 1, ix + 1] == 1
    # 3' along dec: outside the 2' box half-width but well inside the 6'
    # cutoff -- a circular kernel would include it, BOX must not.
    assert counts[iy + 3, ix] == 0
    assert counts[iy - 3, ix] == 0
    cube = g.form_cube()
    assert np.isfinite(cube[0, iy, ix])


def test_gaussbessel_requires_mean_statistic():
    wcs_cfg = WCSConfig(pixel_width_arcmin=1.0, cutoff_radius_arcmin=8.0)
    w, nx, ny = build_wcs(wcs_cfg, np.array([180.0]), np.array([-71.0]))
    cfg = GridderConfig(
        statistic="WGTMED",
        kernel_type="GAUSSBESSEL",
        kernel_fwhm_arcmin=8.0,
        beam_fwhm_arcmin=14.4,
        cutoff_radius_arcmin=8.0,
    )
    with pytest.raises(ValueError, match="GAUSSBESSEL requires statistic MEAN"):
        Gridder(cfg, w, nx, ny)


def test_gaussbessel_mean_recovers_synthetic_source():
    """End-to-end with the MEG07 kernel: source recovery like the Gaussian-
    kernel test, negative sidelobe weights and all. Resolution-preserving
    kernel, so peak dilution should be no worse than the Gaussian case."""
    rng = np.random.default_rng(42)
    ra0, dec0, peak = 180.0, -71.0, 10.0
    records, ra, dec = _inject_gaussian_source(
        rng, ra0, dec0, peak, source_fwhm_arcmin=40.0, n=1500, spread_arcmin=30.0, noise_sigma=0.05
    )

    wcs_cfg = WCSConfig(pixel_width_arcmin=1.0, cutoff_radius_arcmin=8.0)
    w, nx, ny = build_wcs(wcs_cfg, ra, dec)
    grid_cfg = GridderConfig(
        statistic="MEAN",
        kernel_type="GAUSSBESSEL",
        kernel_fwhm_arcmin=8.0,
        beam_fwhm_arcmin=14.4,
        cutoff_radius_arcmin=8.0,  # full kernel support -- sidelobe included
        beam_normal=False,
    )
    g = Gridder(grid_cfg, w, nx, ny)
    g.add_records(records)
    cube = g.form_cube()

    plane = cube[0]
    iy, ix = np.unravel_index(np.nanargmax(plane), plane.shape)
    recovered_ra, recovered_dec = w.wcs_pix2world([ix + 1], [iy + 1], 1)
    sep_arcsec = (
        math.hypot(
            (recovered_ra[0] - ra0) * math.cos(math.radians(dec0)), recovered_dec[0] - dec0
        )
        * 3600
    )
    assert plane[iy, ix] == pytest.approx(peak, abs=0.5)
    assert sep_arcsec < 120


def test_blank_level_blanks_low_beam_rss_pixels():
    """gBlankLevel port: pixels whose beam-RSS falls below the threshold stay
    NaN. 7 stacked records give the centre pixel beamRSS=sqrt(7)~2.65; a
    lone offset record gives its pixel beamRSS=1. blank_level=2 keeps the
    first, blanks the second; blank_level=0 (default) keeps both."""
    ra0, dec0 = 180.0, -71.0
    records = _records_at(ra0, dec0, 7) + _records_at(ra0 + 40.0 / 60.0 / math.cos(math.radians(dec0)), dec0, 1)
    ra = np.array([r.ra_deg for r in records])
    dec = np.array([r.dec_deg for r in records])

    wcs_cfg = WCSConfig(pixel_width_arcmin=10.0, cutoff_radius_arcmin=1.0)
    w, nx, ny = build_wcs(wcs_cfg, ra, dec)

    def grid_with(blank):
        cfg = GridderConfig(
            cutoff_radius_arcmin=1.0, beam_fwhm_arcmin=14.4, kernel_fwhm_arcmin=1.0,
            beam_normal=False, blank_level=blank,
        )
        g = Gridder(cfg, w, nx, ny)
        g.add_records(records)
        return g, g.form_cube()

    g, cube = grid_with(2.0)
    px, py = w.wcs_world2pix([records[0].ra_deg, records[-1].ra_deg],
                             [records[0].dec_deg, records[-1].dec_deg], 1)
    cx, cy = int(round(px[0])) - 1, int(round(py[0])) - 1
    lx, ly = int(round(px[1])) - 1, int(round(py[1])) - 1
    assert np.isfinite(cube[0, cy, cx])   # beamRSS sqrt(7) > 2
    assert np.isnan(cube[0, ly, lx])      # beamRSS 1 < 2 -> blanked
    # diagnostics stay unblanked -- blanking is a map-value concept
    assert g.spectra_counts()[ly, lx] == 1

    _, cube0 = grid_with(0.0)
    assert np.isfinite(cube0[0, ly, lx])  # default: no blanking


def test_spectra_counts_zero_where_no_data():
    ra0, dec0 = 180.0, -71.0
    records = _records_at(ra0, dec0, 3)
    # Explicit oversized grid (autosize off) so empty pixels are guaranteed
    # to exist regardless of how autosize would have padded a single point.
    wcs_cfg = WCSConfig(
        pixel_width_arcmin=10.0,
        cutoff_radius_arcmin=1.0,
        autosize=False,
        centre_lng=ra0,
        centre_lat=dec0,
        image_width=9,
        image_height=9,
    )
    w, nx, ny = build_wcs(wcs_cfg, np.array([ra0]), np.array([dec0]))
    grid_cfg = GridderConfig(cutoff_radius_arcmin=1.0, beam_fwhm_arcmin=14.4, kernel_fwhm_arcmin=1.0)

    g = Gridder(grid_cfg, w, nx, ny)
    g.add_records(records)

    assert g.spectra_counts().shape == (ny, nx)
    assert g.beam_rss().shape == (ny, nx)
    assert np.any(g.spectra_counts() == 0)  # only the centre pixel got data
