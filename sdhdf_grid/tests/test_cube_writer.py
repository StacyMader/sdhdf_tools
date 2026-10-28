"""FITS header conventions in `grid/cube_writer.py`, in particular the
legacy AIPS-style CTYPE3/RESTFREQ needed for Karma/kvis compatibility (see
module docstring in `cube_writer.py` -- confirmed by reading Karma's own WCS
source, `/opt/karma-1.7.20/source/lib/karma/packages/wcs/astro.c`, which has
no notion of SPECSYS and only recognizes CTYPE3 starting VELO/FELO/FREQ, and
looks up rest frequency under the key "RESTFREQ", never "RESTFRQ")."""

from __future__ import annotations

import math

import numpy as np
import pytest
from astropy.io import fits
from astropy.wcs import WCS

from sdhdf_grid.grid.cube_writer import OutputConfig, SpectralConfig, write_cube


def _write(tmp_path, axis_type, doppler_frame, beam_fwhm_arcmin=None, kernel_fwhm_arcmin=None):
    wcs2d = WCS(naxis=2)
    wcs2d.wcs.ctype = ["RA---SIN", "DEC--SIN"]
    wcs2d.wcs.crval = [180.0, -71.0]
    wcs2d.wcs.crpix = [1.0, 1.0]
    wcs2d.wcs.cdelt = [-1.0 / 60, 1.0 / 60]

    cube = np.zeros((5, 2, 2), dtype=np.float32)
    frequency_mhz = 1420.0 + np.arange(5) * 0.1
    spectral_cfg = SpectralConfig(
        axis_type=axis_type, rest_freq_mhz=1420.40575, doppler_frame=doppler_frame
    )
    outfile = tmp_path / "cube.fits"
    output_cfg = OutputConfig(path=str(outfile))

    write_cube(
        cube,
        wcs2d,
        frequency_mhz,
        spectral_cfg,
        output_cfg,
        beam_fwhm_arcmin=beam_fwhm_arcmin,
        kernel_fwhm_arcmin=kernel_fwhm_arcmin,
    )
    return fits.getheader(outfile)


def test_vrad_lsrk_uses_legacy_velo_lsr_ctype(tmp_path):
    """The exact CTYPE3 real pksgridzilla output uses (confirmed against a
    real cube it produced, h2o_WGTMED.fits) -- Karma's astro.c dispatches
    on this, not the modern CTYPE3=VRAD."""
    hdr = _write(tmp_path, "VRAD", "LSRK")
    assert hdr["CTYPE3"] == "VELO-LSR"


def test_vopt_uses_legacy_felo_prefix(tmp_path):
    hdr = _write(tmp_path, "VOPT", "LSRK")
    assert hdr["CTYPE3"] == "FELO-LSR"


def test_topocent_and_heliocen_suffixes(tmp_path):
    assert _write(tmp_path, "VRAD", "TOPOCENT")["CTYPE3"] == "VELO-OBS"
    assert _write(tmp_path, "VRAD", "HELIOCEN")["CTYPE3"] == "VELO-HEL"


def test_frame_without_legacy_suffix_falls_back_to_bare_prefix(tmp_path):
    """LSRD/BARYCENT have no clean single-token AIPS-era equivalent --
    better to omit the suffix than guess wrong."""
    hdr = _write(tmp_path, "VRAD", "BARYCENT")
    assert hdr["CTYPE3"] == "VELO"


def test_both_restfrq_spellings_written_and_agree(tmp_path):
    hdr = _write(tmp_path, "VRAD", "LSRK")
    assert "RESTFRQ" in hdr
    assert "RESTFREQ" in hdr
    assert hdr["RESTFRQ"] == hdr["RESTFREQ"]


def test_specsys_still_written_for_modern_readers(tmp_path):
    hdr = _write(tmp_path, "VRAD", "LSRK")
    assert hdr["SPECSYS"] == "LSRK"


def test_freq_axis_unaffected(tmp_path):
    hdr = _write(tmp_path, "FREQ", "LSRK")
    assert hdr["CTYPE3"] == "FREQ"


def test_vrad_channel_order_is_increasing_velocity(tmp_path):
    """Channels come out of the gridder in increasing-frequency order (how
    SDHDF/iter_records stores them), and radio velocity *decreases* as
    frequency increases -- so left uninverted, channel 0 would be the most
    positive velocity, backwards from what radio astronomers expect from a
    cube. write_cube should reverse the channel axis so channel 0 ends up
    the most negative velocity, CDELT3 positive."""
    wcs2d = WCS(naxis=2)
    wcs2d.wcs.ctype = ["RA---SIN", "DEC--SIN"]
    wcs2d.wcs.crval = [180.0, -71.0]
    wcs2d.wcs.crpix = [1.0, 1.0]
    wcs2d.wcs.cdelt = [-1.0 / 60, 1.0 / 60]

    nchan = 5
    frequency_mhz = 1420.0 + np.arange(nchan) * 0.1  # increasing -> velocity decreasing
    cube = np.zeros((nchan, 1, 1), dtype=np.float32)
    cube[:, 0, 0] = np.arange(nchan)  # channel-index marker

    spectral_cfg = SpectralConfig(axis_type="VRAD", rest_freq_mhz=1420.40575, doppler_frame="LSRK")
    outfile = tmp_path / "cube.fits"
    write_cube(cube, wcs2d, frequency_mhz, spectral_cfg, OutputConfig(path=str(outfile)))

    with fits.open(outfile) as hdul:
        hdr = hdul[0].header
        data = hdul[0].data

    assert hdr["CDELT3"] > 0
    # The marker that was at the highest-frequency channel (index nchan-1,
    # the most negative velocity) should now be at channel 0.
    assert data[0, 0, 0] == nchan - 1
    assert data[-1, 0, 0] == 0
    # And CRVAL3 (channel-0 velocity) should be the more negative of the two.
    v_first = hdr["CRVAL3"]
    v_last = hdr["CRVAL3"] + hdr["CDELT3"] * (nchan - 1)
    assert v_first < v_last


def test_bmaj_bmin_bpa_from_quadrature_sum(tmp_path):
    """gbtgridder's grid_otf.py: final_fwhm = sqrt(beam_fwhm**2 + gauss_fwhm**2)
    -- the effective post-smoothing resolution. Circular beam only in this
    MVP (no elongation support), so BMAJ=BMIN, BPA=0."""
    hdr = _write(tmp_path, "FREQ", "LSRK", beam_fwhm_arcmin=12.0, kernel_fwhm_arcmin=9.0)
    expected_deg = math.hypot(12.0, 9.0) / 60.0  # = 15.0 arcmin exactly (3-4-5 triangle)
    assert hdr["BMAJ"] == pytest.approx(expected_deg)
    assert hdr["BMIN"] == pytest.approx(expected_deg)
    assert hdr["BPA"] == 0.0


def test_bmaj_omitted_when_beam_kernel_fwhm_not_given(tmp_path):
    """Backward-compatible default: callers that don't pass beam/kernel FWHM
    (e.g. older code, or callers that don't have a GridderConfig handy) get
    a header with no BMAJ/BMIN/BPA rather than a crash or a bogus 0.0."""
    hdr = _write(tmp_path, "FREQ", "LSRK")
    assert "BMAJ" not in hdr
    assert "BMIN" not in hdr
    assert "BPA" not in hdr


def test_velref_written_even_for_freq_axis(tmp_path):
    """gbtgridder's make_header.py writes VELREF unconditionally (its CTYPE3
    is always FREQ, VELREF is how a velocity-aware reader is told how to
    derive velocity from it) -- matched here rather than only writing it
    when axis_type requests a velocity axis."""
    hdr = _write(tmp_path, "FREQ", "LSRK")
    assert "VELREF" in hdr


def test_velref_values_per_frame():
    from sdhdf_grid.grid.cube_writer import _VELREF_BASE

    assert _VELREF_BASE["LSRK"] == 1
    assert _VELREF_BASE["HELIOCEN"] == 2
    assert _VELREF_BASE["TOPOCENT"] == 3


def test_velref_is_radio_convention_regardless_of_axis_type(tmp_path):
    """The +256 (radio convention, per the AIPS memo) applies whether
    axis_type is FREQ, VRAD, or VOPT -- the VRAD/VOPT branch always computes
    velocity with the radio-definition formula regardless of which was
    requested (a separate, pre-existing simplification; VELREF should
    describe what was actually computed, not what VOPT's FELO-* label
    implies)."""
    for axis_type in ("FREQ", "VRAD", "VOPT"):
        hdr = _write(tmp_path, axis_type, "LSRK")
        assert hdr["VELREF"] == 1 + 256, axis_type


def test_velref_unknown_frame_still_gets_radio_offset(tmp_path):
    hdr = _write(tmp_path, "VRAD", "BARYCENT")
    assert hdr["VELREF"] == 0 + 256
