"""CLI + config round-trip tests, against a synthetic SDHDF v3.0 file built
directly with h5py (no dependency on real archival data being mounted)."""

from __future__ import annotations

import math

import h5py
import numpy as np
import pytest
from astropy.io import fits

from sdhdf_grid.cli.grid import main
from sdhdf_grid.config.schema import load_config


def test_load_config_defaults():
    cfg = load_config(None)
    assert cfg.wcs.projection == "SIN"
    assert cfg.grid.statistic == "WGTMED"
    assert cfg.output.path == "cube.fits"


def test_load_config_from_example_yaml():
    cfg = load_config("docs/config_example.yaml")
    assert cfg.grid.kernel_type == "TOP-HAT"
    assert cfg.spectral.rest_freq_mhz == pytest.approx(1420.40575)
    # beam_fwhm_arcmin/kernel_fwhm_arcmin/cutoff_radius_arcmin/pixel_width_arcmin
    # are null here, not a fixed value -- auto-detected per-band once the
    # actual band being gridded is known (cli/preflight.py::resolve_beam_params).
    assert cfg.grid.beam_fwhm_arcmin is None
    assert cfg.wcs.pixel_width_arcmin is None


def _write_synthetic_sdhdf(path, ra0=180.0, dec0=-71.0, peak=10.0, n=600, nchan=5, with_frequency=True):
    """A minimal SDHDF v3.0 file: one beam, one band, `n` time dumps tracing
    a jittered raster over a Gaussian source -- just enough structure for
    `iter_records` to read (primary_header/HDR_DEFN_VERSION, band_params/
    LABEL, astronomy_data/{data,frequency}, metadata/obs_params)."""
    rng = np.random.default_rng(1)
    source_fwhm_rad = math.radians(40.0 / 60.0)
    bw = math.log(0.5) / (source_fwhm_rad**2 / 4.0)

    spread_deg = 25.0 / 60.0
    ra = ra0 + rng.uniform(-spread_deg, spread_deg, n) / math.cos(math.radians(dec0))
    dec = dec0 + rng.uniform(-spread_deg, spread_deg, n)
    dist_rad = np.radians(np.hypot((ra - ra0) * math.cos(math.radians(dec0)), dec - dec0))
    flux = peak * np.exp(bw * dist_rad**2)

    with h5py.File(path, "w") as h5:
        hdr_dtype = np.dtype([("HDR_DEFN_VERSION", "S10")])
        h5.create_dataset("metadata/primary_header", data=np.array([("3.0",)], dtype=hdr_dtype))

        band_dtype = np.dtype([("LABEL", "S16")])
        h5.create_dataset(
            "beam_0/metadata/band_params", data=np.array([("band_SB0",)], dtype=band_dtype)
        )

        obs_dtype = np.dtype([("RA_DEG", "f8"), ("DEC_DEG", "f8"), ("MJD", "f8")])
        obs = np.zeros(n, dtype=obs_dtype)
        obs["RA_DEG"] = ra
        obs["DEC_DEG"] = dec
        obs["MJD"] = 59000.0 + np.arange(n)
        h5.create_dataset("beam_0/band_SB0/metadata/obs_params", data=obs)

        data = np.zeros((n, 2, nchan, 1), dtype=np.float32)
        data[:, :, :, 0] = flux[:, None, None]
        h5.create_dataset("beam_0/band_SB0/astronomy_data/data", data=data)
        if with_frequency:
            h5.create_dataset(
                "beam_0/band_SB0/astronomy_data/frequency",
                data=(1000.0 + np.arange(nchan)).astype(np.float32),
            )

    return ra, dec


def test_cli_end_to_end_on_synthetic_file(tmp_path):
    infile = tmp_path / "synthetic.hdf"
    outfile = tmp_path / "cube.fits"
    ra0, dec0, peak = 180.0, -71.0, 10.0
    _write_synthetic_sdhdf(infile, ra0=ra0, dec0=dec0, peak=peak)

    config_path = tmp_path / "config.yaml"
    config_path.write_text(
        """
wcs:
  pixel_width_arcmin: 1.0
  cutoff_radius_arcmin: 6.0
kernel:
  kernel_type: GAUSSIAN
  kernel_fwhm_arcmin: 10.0
  beam_fwhm_arcmin: 14.4
  beam_normal: false
statistic:
  statistic: WGTMED
output:
  bunit: Jy/beam
"""
    )

    rc = main(["-c", str(config_path), "-o", str(outfile), str(infile)])
    assert rc == 0
    assert outfile.exists()

    # gridzilla-style companion diagnostics (see Gridder.spectra_counts/beam_rss).
    counts_file = tmp_path / "cube.spectracounts.fits"
    beamrss_file = tmp_path / "cube.beamRSS.fits"
    assert counts_file.exists()
    assert beamrss_file.exists()
    counts = fits.getdata(counts_file)
    rss = fits.getdata(beamrss_file)
    assert counts.shape == rss.shape
    assert fits.getheader(counts_file)["BUNIT"] == "Spectra"
    assert fits.getheader(beamrss_file)["BUNIT"] == "Beam sensitivity"
    assert np.nanmax(counts) > 0  # some pixel actually got contributions
    assert np.nanmax(rss) > 0

    with fits.open(outfile) as hdul:
        header = hdul[0].header
        cube = hdul[0].data
        assert cube.ndim == 3
        assert header["CTYPE1"].startswith("RA")
        assert header["CTYPE2"].startswith("DEC")
        assert header["CTYPE3"] == "FREQ"

        # Provenance HISTORY block (MBGridder::FITSheader's parameter +
        # input-dataset provenance, restored per the code review).
        history = "\n".join(str(c) for c in header["HISTORY"])
        assert "Statistic: WGTMED" in history
        assert "Kernel FWHM" in history
        assert "synthetic.hdf" in history

        plane = cube[0]
        iy, ix = np.unravel_index(np.nanargmax(plane), plane.shape)
        # WCS is 1-indexed; header pixel (ix+1, iy+1).
        from astropy.wcs import WCS

        w = WCS(header).celestial
        recovered_ra, recovered_dec = w.wcs_pix2world([ix + 1], [iy + 1], 1)
        sep_arcsec = (
            math.hypot(
                (recovered_ra[0] - ra0) * math.cos(math.radians(dec0)), recovered_dec[0] - dec0
            )
            * 3600
        )
        assert sep_arcsec < 180  # this test checks the CLI plumbing, not tight gridding
        # accuracy -- see test_gridder_synthetic.py for that.

    # Companions carry the same provenance.
    counts_hist = "\n".join(str(c) for c in fits.getheader(counts_file)["HISTORY"])
    assert "synthetic.hdf" in counts_hist


def test_cli_rejects_no_matching_records(tmp_path):
    infile = tmp_path / "synthetic.hdf"
    _write_synthetic_sdhdf(infile)
    rc = main(["-o", str(tmp_path / "cube.fits"), "--beam", "beam_9", str(infile)])
    assert rc == 1


def test_cli_rejects_missing_frequency_dataset(tmp_path, capsys):
    """Pre-review bug: a file with no astronomy_data/frequency dataset made
    the CLI crash with `len(None)` (TypeError) instead of a clear error.
    Beam params are given explicitly so preflight's frequency-based beam
    lookup isn't what fails first."""
    infile = tmp_path / "nofreq.hdf"
    _write_synthetic_sdhdf(infile, n=20, with_frequency=False)

    config_path = tmp_path / "config.yaml"
    config_path.write_text(
        """
wcs:
  pixel_width_arcmin: 1.0
kernel:
  kernel_fwhm_arcmin: 10.0
  beam_fwhm_arcmin: 14.4
  cutoff_radius_arcmin: 6.0
"""
    )
    rc = main(["-c", str(config_path), "-o", str(tmp_path / "cube.fits"), str(infile)])
    assert rc == 1
    assert "frequency" in capsys.readouterr().err
