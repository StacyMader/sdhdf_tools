"""Preflight safety checks: single-band enforcement and memory/disk headroom
estimation (`cli/preflight.py`), added after a real 117-file gridding run
OOM-killed partway through (see module docstring in `cli/preflight.py`)."""

from __future__ import annotations

import math

import h5py
import numpy as np
import pytest

from sdhdf_grid.cli.grid import main
from sdhdf_grid.cli.preflight import (
    PreflightError,
    check_resources,
    estimate_resources,
    resolve_beam_params,
    resolve_single_band,
)
from sdhdf_grid.grid.gridder import GridderConfig
from sdhdf_grid.grid.wcs_setup import WCSConfig


def _write_synthetic_sdhdf(path, bands=("band_SB0",), n=100, nchan=8):
    """Minimal SDHDF v3.0 file with one or more bands, each with `n` dumps."""
    with h5py.File(path, "w") as h5:
        hdr_dtype = np.dtype([("HDR_DEFN_VERSION", "S10")])
        h5.create_dataset("metadata/primary_header", data=np.array([("3.0",)], dtype=hdr_dtype))

        band_dtype = np.dtype([("LABEL", "S16")])
        h5.create_dataset(
            "beam_0/metadata/band_params",
            data=np.array([(b,) for b in bands], dtype=band_dtype),
        )

        obs_dtype = np.dtype([("RA_DEG", "f8"), ("DEC_DEG", "f8"), ("MJD", "f8")])
        obs = np.zeros(n, dtype=obs_dtype)
        obs["RA_DEG"] = 180.0
        obs["DEC_DEG"] = -71.0
        obs["MJD"] = 59000.0 + np.arange(n)

        for band in bands:
            h5.create_dataset(f"beam_0/{band}/metadata/obs_params", data=obs)
            data = np.ones((n, 2, nchan, 1), dtype=np.float32)
            h5.create_dataset(f"beam_0/{band}/astronomy_data/data", data=data)
            h5.create_dataset(
                f"beam_0/{band}/astronomy_data/frequency",
                data=(1000.0 + np.arange(nchan)).astype(np.float32),
            )


def test_resolve_single_band_ok(tmp_path):
    infile = tmp_path / "one_band.hdf"
    _write_synthetic_sdhdf(infile, bands=("band_SB0",))
    assert resolve_single_band(infile, beams=None, bands=None) == "band_SB0"


def test_resolve_single_band_rejects_multiple(tmp_path):
    infile = tmp_path / "two_bands.hdf"
    _write_synthetic_sdhdf(infile, bands=("band_SB0", "band_SB1"))
    with pytest.raises(PreflightError, match="not exactly one"):
        resolve_single_band(infile, beams=None, bands=None)


def test_resolve_single_band_narrows_via_filter(tmp_path):
    infile = tmp_path / "two_bands.hdf"
    _write_synthetic_sdhdf(infile, bands=("band_SB0", "band_SB1"))
    assert resolve_single_band(infile, beams=None, bands=["band_SB1"]) == "band_SB1"


def test_resolve_beam_params_fills_all_four_from_known_band(tmp_path):
    """band_SB3's real measured beam is 12.0' (Table 1, sub-band 8) -- kernel/
    cutoff/pixel should all be derived from it, not left at any old fixed
    default. Looked up from the file's actual frequency content, not the
    band label -- band labels aren't a reliable signal on their own (they
    collide across receivers/tunings, see config/beam_tables.py)."""
    infile = tmp_path / "sb3.hdf"
    _write_synthetic_sdhdf(infile, bands=("band_SB3",), n=5, nchan=4)
    with h5py.File(infile, "r+") as h5:
        del h5["beam_0/band_SB3/astronomy_data/frequency"]
        h5.create_dataset(
            "beam_0/band_SB3/astronomy_data/frequency",
            data=np.array([1790.0, 1791.0, 1792.0, 1793.0]),  # inside 1728-1856 MHz
        )

    grid_cfg = GridderConfig()
    wcs_cfg = WCSConfig()
    resolve_beam_params(str(infile), "band_SB3", grid_cfg, wcs_cfg)

    assert grid_cfg.beam_fwhm_arcmin == 12.0
    assert grid_cfg.kernel_fwhm_arcmin == pytest.approx(12.0 * 12.0 / 14.4)
    assert grid_cfg.cutoff_radius_arcmin == pytest.approx(grid_cfg.kernel_fwhm_arcmin / 2)
    assert wcs_cfg.pixel_width_arcmin == pytest.approx(12.0 / 3.6)
    # wcs_cfg.cutoff_radius_arcmin (autosize padding) is a separate dataclass
    # field from grid_cfg.cutoff_radius_arcmin (actual gridding cutoff) for
    # what's conceptually one Glish gCutoffRadius parameter -- must stay in
    # sync, or autosize could pad the map by a different amount than the
    # cutoff radius actually used to grid it.
    assert wcs_cfg.cutoff_radius_arcmin == grid_cfg.cutoff_radius_arcmin


def test_resolve_beam_params_respects_explicit_override():
    """An explicit value in the config always wins over the per-band table --
    this is the "beam stays user-configurable" requirement, not just a
    convenience default."""
    grid_cfg = GridderConfig(beam_fwhm_arcmin=99.0)
    wcs_cfg = WCSConfig()
    resolve_beam_params("unused.hdf", "band_SB3", grid_cfg, wcs_cfg)
    assert grid_cfg.beam_fwhm_arcmin == 99.0
    # kernel/cutoff/pixel still auto-derive, from the *overridden* beam value.
    assert grid_cfg.kernel_fwhm_arcmin == pytest.approx(99.0 * 12.0 / 14.4)


def test_resolve_beam_params_all_explicit_values_respected():
    grid_cfg = GridderConfig(
        beam_fwhm_arcmin=1.0, kernel_fwhm_arcmin=2.0, cutoff_radius_arcmin=3.0
    )
    wcs_cfg = WCSConfig(pixel_width_arcmin=4.0)
    resolve_beam_params("unused.hdf", "band_SB3", grid_cfg, wcs_cfg)
    assert grid_cfg.beam_fwhm_arcmin == 1.0
    assert grid_cfg.kernel_fwhm_arcmin == 2.0
    assert grid_cfg.cutoff_radius_arcmin == 3.0
    assert wcs_cfg.pixel_width_arcmin == 4.0


def test_resolve_beam_params_unknown_band_without_override_raises():
    """"unused.hdf" doesn't exist -- reading its frequency content should
    fail gracefully (not crash on the bad path) and fall through to the
    normal "unknown band" error."""
    grid_cfg = GridderConfig()
    wcs_cfg = WCSConfig()
    with pytest.raises(PreflightError, match="No built-in beam FWHM"):
        resolve_beam_params("unused.hdf", "band_SB99", grid_cfg, wcs_cfg)


def test_resolve_beam_params_unknown_band_with_override_ok():
    """An unknown band is only a problem if beam_fwhm_arcmin was also left
    unset -- an explicit value works for any band, known or not."""
    grid_cfg = GridderConfig(beam_fwhm_arcmin=20.0)
    wcs_cfg = WCSConfig()
    resolve_beam_params("unused.hdf", "band_SB99", grid_cfg, wcs_cfg)
    assert grid_cfg.beam_fwhm_arcmin == 20.0


def test_resolve_beam_params_uses_frequency_content(tmp_path):
    """The real case frequency-based lookup exists for: sdhdf_extractBand
    -zoom output is always named "band_zoom000" regardless of which real
    UWL subband the window was cut from -- label lookup alone would always
    fail on it."""
    infile = tmp_path / "zoom.hdf"
    # 1780-1785 MHz, well inside band_SB3's real range (1728-1856 MHz).
    _write_synthetic_sdhdf(infile, bands=("band_zoom000",), n=5, nchan=4)
    with h5py.File(infile, "r+") as h5:
        del h5["beam_0/band_zoom000/astronomy_data/frequency"]
        h5.create_dataset(
            "beam_0/band_zoom000/astronomy_data/frequency",
            data=np.array([1780.0, 1781.0, 1782.0, 1783.0]),
        )

    grid_cfg = GridderConfig()
    wcs_cfg = WCSConfig()
    resolve_beam_params(str(infile), "band_zoom000", grid_cfg, wcs_cfg)
    assert grid_cfg.beam_fwhm_arcmin == 12.0  # band_SB3's real measured FWHM


def test_resolve_beam_params_frequency_outside_any_known_receiver_raises(tmp_path):
    infile = tmp_path / "zoom.hdf"
    _write_synthetic_sdhdf(infile, bands=("band_zoom000",), n=5, nchan=4)
    with h5py.File(infile, "r+") as h5:
        del h5["beam_0/band_zoom000/astronomy_data/frequency"]
        h5.create_dataset(
            "beam_0/band_zoom000/astronomy_data/frequency",
            data=np.array([500.0, 501.0, 502.0, 503.0]),  # nowhere near UWL/MARS/13MM
        )

    grid_cfg = GridderConfig()
    wcs_cfg = WCSConfig()
    with pytest.raises(PreflightError, match="No built-in beam FWHM"):
        resolve_beam_params(str(infile), "band_zoom000", grid_cfg, wcs_cfg)


def test_estimate_resources_shape_math(tmp_path):
    infile = tmp_path / "one_band.hdf"
    n, nchan = 100, 8
    _write_synthetic_sdhdf(infile, bands=("band_SB0",), n=n, nchan=nchan)

    wcs_cfg = WCSConfig(pixel_width_arcmin=4.0)
    grid_cfg = GridderConfig(cutoff_radius_arcmin=6.0)
    estimate = estimate_resources([str(infile)], beams=None, band="band_SB0", wcs_cfg=wcs_cfg, grid_cfg=grid_cfg)

    assert estimate.total_dumps == n
    assert estimate.nchan == nchan
    # 6/4 = 1.5 px cutoff radius -> pi*1.5^2 candidate pixels per dump
    assert estimate.contributions_per_dump == pytest.approx(math.pi * 1.5**2, rel=1e-6)
    expected_bytes = n * estimate.contributions_per_dump * nchan * 8
    assert estimate.estimated_memory_bytes == pytest.approx(expected_bytes)


def test_recommend_chunk_size_math():
    from sdhdf_grid.cli import preflight

    estimate = preflight.ResourceEstimate(
        total_dumps=100,
        nchan=1000,
        contributions_per_dump=1.0,
        estimated_memory_bytes=100 * 1.0 * 1000 * 8,  # unused by this function
        estimated_cube_bytes=1.0,
    )
    # budget = 8000 bytes/chan * N -- pick available so exactly 10 chan fit
    bytes_per_chan = 100 * 1.0 * 8
    available = (10 * bytes_per_chan) / preflight.MEMORY_SAFETY_MARGIN
    assert preflight.recommend_chunk_size(estimate, available) == 10


def test_recommend_chunk_size_clamps_to_at_least_one():
    from sdhdf_grid.cli import preflight

    estimate = preflight.ResourceEstimate(
        total_dumps=100,
        nchan=8,
        contributions_per_dump=3.0,
        estimated_memory_bytes=1e9,
        estimated_cube_bytes=1.0,
    )
    assert preflight.recommend_chunk_size(estimate, available_bytes=1) == 1


def test_recommend_chunk_size_clamps_to_nchan():
    from sdhdf_grid.cli import preflight

    estimate = preflight.ResourceEstimate(
        total_dumps=1,
        nchan=8,
        contributions_per_dump=1.0,
        estimated_memory_bytes=8.0,
        estimated_cube_bytes=1.0,
    )
    assert preflight.recommend_chunk_size(estimate, available_bytes=1e18) == 8


def test_check_resources_recommends_smaller_chunk_when_memory_low(tmp_path, monkeypatch):
    from sdhdf_grid.cli import preflight

    class _FakeVM:
        available = 1024  # 1 KB -- only the smallest chunk size fits

    monkeypatch.setattr(preflight.psutil, "virtual_memory", lambda: _FakeVM())

    estimate = preflight.ResourceEstimate(
        total_dumps=100,
        nchan=8,
        contributions_per_dump=3.0,
        estimated_memory_bytes=1e9,
        estimated_cube_bytes=1.0,
    )
    # low memory recommends chunking down, it does not raise -- chunking
    # makes the full grid still achievable, just in smaller pieces.
    assert check_resources(estimate, tmp_path / "cube.fits") == 1


def test_check_resources_rejects_low_disk(tmp_path, monkeypatch):
    from sdhdf_grid.cli import preflight

    estimate = preflight.ResourceEstimate(
        total_dumps=100,
        nchan=8,
        contributions_per_dump=3.0,
        estimated_memory_bytes=1.0,  # trivially fits in memory
        estimated_cube_bytes=1e18,  # absurdly large output
    )
    with pytest.raises(PreflightError, match="exceeds available disk"):
        check_resources(estimate, tmp_path / "cube.fits")


def test_check_disk_space_rejects_oversized(tmp_path):
    from sdhdf_grid.cli.preflight import check_disk_space

    with pytest.raises(PreflightError, match="exceeds available disk"):
        check_disk_space(1e18, tmp_path / "cube.fits")


def test_check_disk_space_creates_missing_output_dir(tmp_path):
    """Pre-review bug: shutil.disk_usage on a nonexistent output directory
    raised an unhandled FileNotFoundError (hit for real regenerating cubes
    into a fresh cubes/ directory)."""
    from sdhdf_grid.cli.preflight import check_disk_space

    out = tmp_path / "does" / "not" / "exist" / "cube.fits"
    check_disk_space(1024, out)  # must not raise
    assert out.parent.is_dir()


def test_cutoff_radius_explicit_on_wcs_side_fills_grid_side():
    """Pre-review trap: the example config exposed only wcs.cutoff_radius_arcmin,
    but only GridderConfig's copy actually grids -- an explicit wcs-side value
    silently did nothing. The two fields port one Glish gCutoffRadius; an
    explicit value on either side must now fill the other."""
    grid_cfg = GridderConfig(beam_fwhm_arcmin=14.4)
    wcs_cfg = WCSConfig(cutoff_radius_arcmin=20.0)
    resolve_beam_params("unused.hdf", "band_SB0", grid_cfg, wcs_cfg)
    assert grid_cfg.cutoff_radius_arcmin == 20.0
    assert wcs_cfg.cutoff_radius_arcmin == 20.0


def test_cutoff_radius_explicit_on_grid_side_fills_wcs_side():
    grid_cfg = GridderConfig(beam_fwhm_arcmin=14.4, cutoff_radius_arcmin=7.5)
    wcs_cfg = WCSConfig()
    resolve_beam_params("unused.hdf", "band_SB0", grid_cfg, wcs_cfg)
    assert wcs_cfg.cutoff_radius_arcmin == 7.5


def test_gaussbessel_auto_derives_full_support_cutoff():
    """MEG07 kernel: auto kernel_fwhm = beam (gbtgridder's own tie), auto
    cutoff = 1.0 * kernel_fwhm (its support radius) -- a kernel/2 cutoff
    would amputate the negative sidelobe the kernel exists for."""
    grid_cfg = GridderConfig(kernel_type="GAUSSBESSEL", statistic="MEAN", beam_fwhm_arcmin=12.0)
    wcs_cfg = WCSConfig()
    resolve_beam_params("unused.hdf", "band_SB3", grid_cfg, wcs_cfg)
    assert grid_cfg.kernel_fwhm_arcmin == 12.0
    assert grid_cfg.cutoff_radius_arcmin == 12.0
    assert wcs_cfg.cutoff_radius_arcmin == 12.0


def test_cli_rejects_multiband_without_dash_B(tmp_path):
    infile = tmp_path / "two_bands.hdf"
    _write_synthetic_sdhdf(infile, bands=("band_SB0", "band_SB1"))
    rc = main(["-o", str(tmp_path / "cube.fits"), str(infile)])
    assert rc == 1


def test_cli_force_bypasses_resource_check(tmp_path, monkeypatch):
    from sdhdf_grid.cli import preflight

    class _FakeVM:
        available = 1024  # would recommend chunking down to 1 channel without --force

    monkeypatch.setattr(preflight.psutil, "virtual_memory", lambda: _FakeVM())

    infile = tmp_path / "one_band.hdf"
    _write_synthetic_sdhdf(infile, bands=("band_SB0",))
    outfile = tmp_path / "cube.fits"

    rc = main(["--force", "-o", str(outfile), str(infile)])
    assert rc == 0
    assert outfile.exists()


def test_cli_chunked_grid_matches_unchunked(tmp_path):
    """The core correctness claim behind channel-chunking: every statistic
    in grid/statistics.py is independent per channel, so gridding in chunks
    must produce a bit-identical cube to gridding all channels at once."""
    from astropy.io import fits

    infile = tmp_path / "one_band.hdf"
    _write_synthetic_sdhdf(infile, bands=("band_SB0",), n=50, nchan=20)

    whole = tmp_path / "whole.fits"
    rc = main(["--chan-chunk-size", "20", "-o", str(whole), str(infile)])
    assert rc == 0

    chunked = tmp_path / "chunked.fits"
    rc = main(["--chan-chunk-size", "3", "-o", str(chunked), str(infile)])
    assert rc == 0

    a = fits.getdata(whole)
    b = fits.getdata(chunked)
    assert a.shape == b.shape
    assert np.array_equal(a, b, equal_nan=True)
