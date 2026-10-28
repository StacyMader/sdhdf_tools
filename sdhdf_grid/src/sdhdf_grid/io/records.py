"""SDHDF reader built on pyINSPECTA's version-aware path definitions.

Reads INSPECTA-processed SDHDF products directly via h5py, reusing
pyINSPECTA's per-version `sdhdf_def_v*.json` path-resolution tables and
version-detection logic (`pyINSPECTA.sdhdf._get_sdhdf_version`).

Deliberately bypasses pyINSPECTA's `SubBand`/`MetaData` xarray-assembly layer
(`SDHDF(...).beams[...].subbands[...].astronomy_dataset`): that code assumes
attributes such as `DIMENSION_LABELS` and `UNIT` are always present, and its
dimension-label fallback mislabels the size-1 "bin" axis as "time" whenever a
file has exactly one dump (e.g. `sdhdf_sum` output) -- producing a dataset
with two axes both named "time". Real p798 archive products (confirmed via
h5ls on `products/stacked/*.sum.hdf`) are missing those attributes and are
exactly this ndump==1 case, so this module indexes the `data` array
positionally by the fixed SDHDF axis order (time, polarization, channel,
bin) instead of relying on named dimensions.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

import astropy.units as u
import h5py
import numpy as np
from astropy.coordinates import Angle, SkyCoord
from pyINSPECTA.sdhdf import _get_sdhdf_version
from pyINSPECTA.tables import SDHDFTable


#: Coordinate systems whose positions `map_positions` converts into. The WCS
#: (grid/wcs_setup.py) also accepts ECLIPTIC, ZPA-EL and FEED-PLANE CTYPEs, but
#: nothing converts dump positions into those frames.
SUPPORTED_COORD_SYS = ("EQUATORIAL", "GALACTIC", "AZ-EL")


@dataclass
class GridRecord:
    """One spectral dump -- the SDHDF analogue of livedata's PKSrecord.

    `ra_deg`/`dec_deg` are the longitude/latitude in the map's coordinate
    system (see `map_positions`): RA/Dec (J2000) for EQUATORIAL, Galactic l/b
    for GALACTIC, (cross-elevation, elevation) offsets for AZ-EL.
    """

    ra_deg: float
    dec_deg: float
    mjd: float
    beam: str
    band: str
    frequency: np.ndarray  # (nchan,) MHz
    spectra: np.ndarray  # (npol, nchan)
    flagged: np.ndarray  # (npol, nchan) bool
    source_file: str


def _row_position(row) -> tuple[float, float]:
    """RA/Dec in decimal degrees from an obs_params row.

    INSPECTA-processed products (`sdhdf_onoff`/`sdhdf_sum` output) carry
    decimal-degree `RA_DEG`/`DEC_DEG` columns, but raw archival dumps only
    have sexagesimal `RIGHT_ASCENSION` (HMS)/`DECLINATION` (DMS) strings --
    confirmed via h5ls on raw `uwl_*.hdf` cross-scan data, which has no
    RA_DEG/DEC_DEG at all.
    """
    if "RA_DEG" in row.index:
        return float(row["RA_DEG"]), float(row["DEC_DEG"])
    return (
        Angle(row["RIGHT_ASCENSION"], unit=u.hourangle).degree,
        Angle(row["DECLINATION"], unit=u.deg).degree,
    )


def _parallactic_angle(row) -> float:
    """Parallactic angle (deg) from an obs_params row: PARA_ANGLE in SDHDF
    < 4.0, PARALLACTIC_ANGLE in 4.0. NaN if neither is present."""
    for key in ("PARALLACTIC_ANGLE", "PARA_ANGLE"):
        if key in row.index:
            return float(row[key])
    return float("nan")


def map_positions(
    ra_deg: np.ndarray,
    dec_deg: np.ndarray,
    coord_sys: str = "EQUATORIAL",
    para_deg: np.ndarray | None = None,
    offset_centre: tuple[float, float] | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Convert J2000 RA/Dec (deg) into (longitude, latitude) of the map frame.

    EQUATORIAL: unchanged. GALACTIC: Galactic l, b (from ICRS; the files' own
    GL/GB columns are rounded to 0.01 deg in SDHDF < 4.0, so are not used).
    AZ-EL: offsets from the fixed J2000 position `offset_centre` in the
    antenna frame, rotated by each dump's parallactic angle -- the convention
    of atnf-parkes-beammodel `beammap.coords.to_antenna_frame` (from pyspot
    `para`). Longitude = cross-elevation offset, latitude = elevation offset,
    both in degrees, with longitude wrapped into [0, 360) so the map's
    reference point is (0, 0).
    """
    ra_deg = np.asarray(ra_deg, dtype=float)
    dec_deg = np.asarray(dec_deg, dtype=float)
    coord_sys = coord_sys.upper()
    if coord_sys == "EQUATORIAL":
        return ra_deg, dec_deg
    if coord_sys == "GALACTIC":
        gal = SkyCoord(ra=ra_deg * u.deg, dec=dec_deg * u.deg, frame="icrs").galactic
        return gal.l.degree, gal.b.degree
    if coord_sys == "AZ-EL":
        if offset_centre is None:
            msg = "AZ-EL maps need offset_centre (J2000 RA, Dec in deg)"
            raise ValueError(msg)
        if para_deg is None or np.any(~np.isfinite(para_deg)):
            msg = "AZ-EL maps need the parallactic angle of every dump (PARA_ANGLE/PARALLACTIC_ANGLE)"
            raise ValueError(msg)
        ra0, dec0 = offset_centre
        dra = ((ra_deg - ra0 + 180.0) % 360.0 - 180.0) * np.cos(np.radians(dec0))
        ddec = dec_deg - dec0
        q = np.radians(np.asarray(para_deg, dtype=float))
        dxel = -dra * np.cos(q) + ddec * np.sin(q)
        delv = ddec * np.cos(q) + dra * np.sin(q)
        return dxel % 360.0, delv
    msg = f"coord_sys {coord_sys!r}: dump positions are only converted for {', '.join(SUPPORTED_COORD_SYS)}"
    raise ValueError(msg)


def read_positions(
    filename: str | Path, beams: list[str] | None = None, bands: list[str] | None = None
) -> tuple[np.ndarray, np.ndarray]:
    """J2000 RA/Dec (deg) of every dump, from the obs_params tables only (no
    spectra read) -- e.g. to choose an AZ-EL offset centre."""
    filename = Path(filename)
    version, definition = _load_definition(filename)
    ra, dec = [], []
    with h5py.File(filename, "r") as h5:
        for beam in sorted(k for k in h5 if k.startswith("beam_")):
            if beams is not None and beam not in beams:
                continue
            for band in _band_labels(h5, beam, definition, version):
                if bands is not None and band not in bands:
                    continue
                obs_path = f"{beam}/{band}/{definition['beam']['band']['metadata']['obs_params']}"
                if obs_path not in h5:
                    continue
                for _, row in SDHDFTable(h5[obs_path], version).table.iterrows():
                    r, d = _row_position(row)
                    ra.append(r)
                    dec.append(d)
    return np.array(ra), np.array(dec)


def read_unit(filename: str | Path, band: str, beams: list[str] | None = None) -> str | None:
    """The UNIT attribute of a band's astronomy data (first matching beam), or
    None if it has none -- e.g. 'K' after sdhdf_calibrate -tcal or
    sdhdf_referenced, 'Jy' after flux calibration."""
    filename = Path(filename)
    _, definition = _load_definition(filename)
    data_def = definition["beam"]["band"]["astronomy"]["data"]
    with h5py.File(filename, "r") as h5:
        for beam in sorted(k for k in h5 if k.startswith("beam_")):
            if beams is not None and beam not in beams:
                continue
            path = f"{beam}/{band}/{data_def}"
            if path in h5 and "UNIT" in h5[path].attrs:
                unit = h5[path].attrs["UNIT"]
                unit = unit.decode() if isinstance(unit, bytes) else str(unit)
                return unit.strip() or None
    return None


def _load_definition(filename: Path) -> tuple[float, dict]:
    version, definition_file = _get_sdhdf_version(filename)
    with Path(definition_file).open() as f:
        return version, json.load(f)


def _band_labels(h5file: h5py.File, beam: str, definition: dict, version: float) -> list[str]:
    band_params_path = f"{beam}/{definition['beam']['metadata']['band_params']}"
    if band_params_path not in h5file:
        return []
    table = SDHDFTable(h5file[band_params_path], version)
    return [str(v) for v in table["LABEL"]]


def iter_records(
    filename: str | Path,
    beams: list[str] | None = None,
    bands: list[str] | None = None,
    chan_start: int | None = None,
    chan_end: int | None = None,
    coord_sys: str = "EQUATORIAL",
    offset_centre: tuple[float, float] | None = None,
):
    """Yield one `GridRecord` per (beam, band, time dump) in an SDHDF file.

    Args:
        filename: Path to an SDHDF file (typically INSPECTA-processed, e.g.
            the output of `sdhdf_onoff`/`sdhdf_modify -lsr_regrid`/`sdhdf_sum`).
        beams: Optional list of beam group names (e.g. `["beam_0"]`) to
            restrict to. Defaults to all beams in the file.
        bands: Optional list of band labels (e.g. `["band_SB0"]`) to
            restrict to. Defaults to all bands. Gridding multiple bands
            together only makes sense if they share one frequency axis --
            different sub-bands (e.g. SB0 vs SB1 of a UWL file) cover
            different, non-overlapping frequency ranges despite having the
            same channel *count*, so mixing them silently produces a cube
            whose channel axis doesn't mean anything. Restrict to one band
            per call unless you know the inputs share a frequency axis.
        chan_start, chan_end: Optional channel-index slice (Python slice
            semantics, chan_end exclusive). Used by `cli/grid.py` to grid in
            channel chunks -- each `GridRecord.spectra`/`flagged`/`frequency`
            covers only this slice, so peak memory in the gridder's per-pixel
            accumulator scales with chunk size instead of the full channel
            count. Every statistic in `grid/statistics.py` is independent
            per channel, so chunking changes nothing about the result.
        coord_sys, offset_centre: map frame of the yielded positions -- see
            `map_positions`.
    """
    filename = Path(filename)
    version, definition = _load_definition(filename)

    with h5py.File(filename, "r") as h5:
        beam_labels = sorted(k for k in h5 if k.startswith("beam_"))
        if beams is not None:
            beam_labels = [b for b in beam_labels if b in beams]

        astro_def = definition["beam"]["band"]["astronomy"]
        meta_def = definition["beam"]["band"]["metadata"]

        for beam in beam_labels:
            band_labels = _band_labels(h5, beam, definition, version)
            if bands is not None:
                band_labels = [b for b in band_labels if b in bands]

            for band in band_labels:
                sb_path = f"{beam}/{band}"
                data_path = f"{sb_path}/{astro_def['data']}"
                freq_path = f"{sb_path}/{astro_def['frequency']}"
                flag_path = f"{sb_path}/{astro_def.get('flags', '')}"
                obs_path = f"{sb_path}/{meta_def['obs_params']}"

                if data_path not in h5 or obs_path not in h5:
                    continue

                data = h5[data_path]  # (ndump, npol, nchan, nbin)
                chan_slice = slice(chan_start, chan_end)
                freq = np.asarray(h5[freq_path]) if freq_path in h5 else None
                if freq is not None and freq.ndim == 2 and freq.shape[0] == 1:
                    # A constant (per-file, not per-dump) frequency axis stored with a
                    # size-1 leading dim -- seen in sdhdf_extractBand -zoom output.
                    freq = freq[0]
                if freq is not None:
                    freq = freq[..., chan_slice] if freq.ndim == 1 else freq[:, chan_slice]
                obs = SDHDFTable(h5[obs_path], version)

                ndump = data.shape[0]
                rows = [obs.table.iloc[i] for i in range(ndump)]
                pos = np.array([_row_position(r) for r in rows]).reshape(-1, 2)
                para = np.array([_parallactic_angle(r) for r in rows])
                lng, lat = map_positions(pos[:, 0], pos[:, 1], coord_sys, para, offset_centre)

                flags = np.asarray(h5[flag_path]) if flag_path in h5 else None
                if flags is not None:
                    flags = flags[..., chan_slice] if flags.ndim <= 2 else flags[:, :, chan_slice]

                for idump in range(ndump):
                    spectra = np.asarray(data[idump, :, chan_slice, 0])  # (npol, nchan_chunk)

                    if flags is None:
                        flagged = np.zeros(spectra.shape, dtype=bool)
                    else:
                        f = flags[idump] if flags.shape[0] == ndump else flags
                        f = np.asarray(f)
                        flagged = (
                            np.broadcast_to(f.astype(bool), spectra.shape)
                            if f.ndim == 1
                            else f.astype(bool)
                        )

                    row = rows[idump]
                    band_freq = freq if (freq is None or freq.ndim == 1) else freq[idump]

                    yield GridRecord(
                        ra_deg=float(lng[idump]),
                        dec_deg=float(lat[idump]),
                        mjd=float(row["MJD"]),
                        beam=beam,
                        band=band,
                        frequency=band_freq,
                        spectra=spectra,
                        flagged=flagged,
                        source_file=str(filename),
                    )
