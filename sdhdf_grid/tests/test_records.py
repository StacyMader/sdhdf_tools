"""Direct tests for io/records.py -- the SDHDF ingest path. Flagged by the
code review as the biggest coverage gap: until now it was exercised only
through test_cli.py's single happy-path file (decimal RA/Dec, 1-D frequency,
no flags), while the documented real-data cases (sexagesimal raw-archival
positions, sdhdf_extractBand -zoom's 2-D frequency, flag datasets) had no
tests at all."""

from __future__ import annotations

import h5py
import numpy as np
import pytest

from sdhdf_grid.io.records import iter_records


def _base_file(path, n=3, npol=2, nchan=6, obs=None, freq=None, flags=None):
    """Minimal SDHDF v3.0 file; obs/freq/flags arrays injectable per test."""
    with h5py.File(path, "w") as h5:
        hdr = np.dtype([("HDR_DEFN_VERSION", "S10")])
        h5.create_dataset("metadata/primary_header", data=np.array([("3.0",)], dtype=hdr))
        band = np.dtype([("LABEL", "S16")])
        h5.create_dataset(
            "beam_0/metadata/band_params", data=np.array([("band_SB0",)], dtype=band)
        )

        if obs is None:
            dt = np.dtype([("RA_DEG", "f8"), ("DEC_DEG", "f8"), ("MJD", "f8")])
            obs = np.zeros(n, dtype=dt)
            obs["RA_DEG"] = 180.0
            obs["DEC_DEG"] = -71.0
            obs["MJD"] = 59000.0 + np.arange(n)
        h5.create_dataset("beam_0/band_SB0/metadata/obs_params", data=obs)

        data = np.zeros((n, npol, nchan, 1), dtype=np.float32)
        data[:, :, :, 0] = np.arange(nchan)[None, None, :] + 10.0
        h5.create_dataset("beam_0/band_SB0/astronomy_data/data", data=data)

        if freq is None:
            freq = (1000.0 + np.arange(nchan)).astype(np.float64)
        h5.create_dataset("beam_0/band_SB0/astronomy_data/frequency", data=freq)

        if flags is not None:
            h5.create_dataset("beam_0/band_SB0/astronomy_data/flags", data=flags)


def test_decimal_position_and_basic_fields(tmp_path):
    f = tmp_path / "t.hdf"
    _base_file(f, n=3, nchan=6)
    recs = list(iter_records(f))
    assert len(recs) == 3
    r = recs[0]
    assert r.ra_deg == pytest.approx(180.0)
    assert r.dec_deg == pytest.approx(-71.0)
    assert r.mjd == pytest.approx(59000.0)
    assert r.beam == "beam_0"
    assert r.band == "band_SB0"
    assert r.spectra.shape == (2, 6)
    assert r.frequency.shape == (6,)
    assert not r.flagged.any()


def test_sexagesimal_position_fallback(tmp_path):
    """Raw archival dumps carry only RIGHT_ASCENSION (HMS) / DECLINATION
    (DMS) strings, no RA_DEG/DEC_DEG -- the real cross-scan data case."""
    n = 2
    dt = np.dtype([("RIGHT_ASCENSION", "S16"), ("DECLINATION", "S16"), ("MJD", "f8")])
    obs = np.zeros(n, dtype=dt)
    obs["RIGHT_ASCENSION"] = b"04:08:20.38"
    obs["DECLINATION"] = b"-65:45:09.1"
    obs["MJD"] = 60000.0

    f = tmp_path / "raw.hdf"
    _base_file(f, n=n, obs=obs)
    recs = list(iter_records(f))
    # 04:08:20.38 hourangle = 62.084917 deg
    assert recs[0].ra_deg == pytest.approx(62.084917, abs=1e-5)
    assert recs[0].dec_deg == pytest.approx(-65.752528, abs=1e-5)


def test_two_dim_constant_frequency_is_squeezed(tmp_path):
    """sdhdf_extractBand -zoom stores a constant frequency axis as (1, nchan)
    instead of (nchan,) -- must squeeze, or freq[idump] indexes out of
    bounds for idump > 0 (real bug 3 from project history)."""
    nchan = 6
    freq = (2000.0 + np.arange(nchan)).astype(np.float64).reshape(1, nchan)
    f = tmp_path / "zoom.hdf"
    _base_file(f, n=3, nchan=nchan, freq=freq)
    recs = list(iter_records(f))
    assert len(recs) == 3
    for r in recs:
        assert r.frequency.shape == (nchan,)
        assert r.frequency[0] == pytest.approx(2000.0)


def test_missing_frequency_yields_none(tmp_path):
    f = tmp_path / "nofreq.hdf"
    _base_file(f, n=2)
    with h5py.File(f, "r+") as h5:
        del h5["beam_0/band_SB0/astronomy_data/frequency"]
    recs = list(iter_records(f))
    assert len(recs) == 2
    assert recs[0].frequency is None


def test_per_dump_flags(tmp_path):
    """Full (ndump, npol, nchan) flags: each dump gets its own slice."""
    n, npol, nchan = 3, 2, 6
    flags = np.zeros((n, npol, nchan), dtype=np.uint8)
    flags[1, 0, 2] = 1  # dump 1, pol 0, channel 2
    f = tmp_path / "flagged.hdf"
    _base_file(f, n=n, npol=npol, nchan=nchan, flags=flags)
    recs = list(iter_records(f))
    assert not recs[0].flagged.any()
    assert recs[1].flagged[0, 2]
    assert recs[1].flagged.sum() == 1
    assert not recs[2].flagged.any()


def test_shared_channel_flags_broadcast(tmp_path):
    """A 1-D (nchan,) flag vector (shared across dumps and pols) broadcasts
    onto every record's (npol, nchan) shape."""
    n, nchan = 2, 6
    flags = np.zeros(nchan, dtype=np.uint8)
    flags[4] = 1
    f = tmp_path / "sharedflag.hdf"
    _base_file(f, n=n, nchan=nchan, flags=flags)
    recs = list(iter_records(f))
    for r in recs:
        assert r.flagged.shape == (2, 6)
        assert r.flagged[:, 4].all()
        assert r.flagged.sum() == 2


def test_channel_slice(tmp_path):
    """chan_start/chan_end slice data, frequency, and flags consistently --
    the channel-chunking contract cli/grid.py relies on."""
    nchan = 8
    flags = np.zeros((3, 2, nchan), dtype=np.uint8)
    flags[:, :, 5] = 1
    f = tmp_path / "sliced.hdf"
    _base_file(f, n=3, nchan=nchan, flags=flags)
    recs = list(iter_records(f, chan_start=4, chan_end=7))
    r = recs[0]
    assert r.spectra.shape == (2, 3)
    assert r.frequency.shape == (3,)
    assert r.frequency[0] == pytest.approx(1004.0)
    assert r.spectra[0, 0] == pytest.approx(14.0)  # channel 4's value
    assert r.flagged[:, 1].all()  # original channel 5
    assert r.flagged.sum() == 2


def test_beam_and_band_filters(tmp_path):
    f = tmp_path / "t.hdf"
    _base_file(f, n=2)
    assert list(iter_records(f, beams=["beam_9"])) == []
    assert list(iter_records(f, bands=["band_SB7"])) == []
    assert len(list(iter_records(f, beams=["beam_0"], bands=["band_SB0"]))) == 2
