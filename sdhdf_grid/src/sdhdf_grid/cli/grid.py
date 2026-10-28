"""`sdhdf_grid` CLI entry point.

Follows the `sdhdf_<verb> -flag` convention of the INSPECTA binaries
(`sdhdf_onoff`, `sdhdf_modify`, `sdhdf_sum`) and the p798 pipeline's
"YAML/config.sh for shared defaults, flags for per-invocation overrides"
split (`/Volumes/MURRIYANG_1/p798/uwl/scripts/`).

    sdhdf_grid -c grid_config.yaml -o cube.fits --beam beam_0 uwl_*.sum.hdf

Assumes all input files/bands share one frequency axis (true for the normal
case of gridding one field's same-band INSPECTA products, e.g. the output of
`sdhdf_sum` for one sub-band) -- the output cube's spectral axis is taken
from the first record read.
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.coordinates import Angle

from sdhdf_grid.cli.preflight import (
    PreflightError,
    check_disk_space,
    check_resources,
    estimate_resources,
    resolve_beam_params,
    resolve_single_band,
)
from sdhdf_grid.config.schema import load_config
from sdhdf_grid.grid.cube_writer import write_counts, write_cube
from sdhdf_grid.grid.gridder import Gridder
from sdhdf_grid.grid.wcs_setup import build_wcs
from sdhdf_grid.io.records import SUPPORTED_COORD_SYS, iter_records, read_positions, read_unit


def _parse_args(argv: list[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        prog="sdhdf_grid",
        description="Grid SDHDF spectral-line data into a FITS image cube.",
    )
    parser.add_argument("-c", "--config", help="YAML config file")
    parser.add_argument("-o", "--output", help="Output FITS cube path (overrides config)")
    parser.add_argument(
        "-b", "--beam", help="Comma-separated beam group names to include (default: all)"
    )
    parser.add_argument(
        "-B",
        "--band",
        help=(
            "Comma-separated band labels to include (default: all). "
            "Restrict to one band unless inputs are known to share a frequency axis "
            "-- see sdhdf_grid.io.records.iter_records."
        ),
    )
    parser.add_argument("infiles", nargs="+", help="Input SDHDF file(s)")
    parser.add_argument(
        "--force",
        action="store_true",
        help="Skip the preflight disk/memory check and grid all channels in one chunk "
        "(the single-band requirement cannot be bypassed -- gridding assumes one "
        "shared frequency axis)",
    )
    parser.add_argument(
        "--chan-chunk-size",
        type=int,
        help="Grid this many channels at a time instead of the size preflight "
        "recommends (every statistic is independent per channel, so this changes "
        "memory use and run time, not the result)",
    )
    return parser.parse_args(argv)


def provenance_history(cfg, band: str, infiles: list[str]) -> list[str]:
    """Provenance HISTORY block -- the port of `MBGridder::FITSheader`'s
    parameter + input-dataset provenance (MBGridder.cc:2767-2970), which the
    review flagged as the cheapest high-value gap: without it a cube can't
    be traced back to how it was made."""
    from datetime import datetime, timezone
    from importlib.metadata import PackageNotFoundError, version

    try:
        ver = version("sdhdf_grid")
    except PackageNotFoundError:
        ver = "unknown"

    g = cfg.grid
    lines = [
        f"Formed {datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')} by sdhdf_grid {ver}",
        f"Band: {band}",
        f"Polarization mode: {g.pol_mode}",
        "Gridding parameters:",
        f"  Statistic: {g.statistic}",
        f"  Clip fraction: {g.clip_fraction}",
        f"  Beam FWHM: {g.beam_fwhm_arcmin:.3f} arcmin",
        f"  Beam weight order: {g.beam_weight}",
        f"  Beam normalization: {'on' if g.beam_normal else 'off'}",
        f"  Smoothing kernel type: {g.kernel_type}",
        f"  Kernel FWHM: {g.kernel_fwhm_arcmin:.3f} arcmin",
        f"  Cutoff radius: {g.cutoff_radius_arcmin:.3f} arcmin",
        f"  Brightness scale factor: {cfg.output.bscale}",
        f"Input data sets ({len(infiles)}):",
    ]
    lines += [f"  {Path(f).name}" for f in infiles]
    return lines


def _offset_centre(value, infiles, beams, bands) -> tuple[float, float]:
    """AZ-EL offset centre (J2000 RA, Dec in deg): from the config, as degrees
    or sexagesimal strings, or else the median position of all the dumps."""
    if value is not None:
        ra, dec = value
        if isinstance(ra, str) and ":" in ra:
            return Angle(ra, unit=u.hourangle).degree, Angle(dec, unit=u.deg).degree
        return float(ra), float(dec)
    ra, dec = [], []
    for infile in infiles:
        r, d = read_positions(infile, beams=beams, bands=bands)
        ra.append(r)
        dec.append(d)
    ra, dec = np.concatenate(ra), np.concatenate(dec)
    # median RA relative to the first dump, so a field through RA 0 is handled
    ra0 = (ra[0] + float(np.median((ra - ra[0] + 180.0) % 360.0 - 180.0))) % 360.0
    return ra0, float(np.median(dec))


def main(argv: list[str] | None = None) -> int:
    args = _parse_args(argv)

    cfg = load_config(args.config)
    if args.output:
        cfg.output.path = args.output
    if args.beam:
        cfg.selection.beams = [b.strip() for b in args.beam.split(",")]
    if args.band:
        cfg.selection.bands = [b.strip() for b in args.band.split(",")]

    beams = None if cfg.selection.beams == "all" else cfg.selection.beams
    bands = None if cfg.selection.bands == "all" else cfg.selection.bands

    chunk_size = None  # None -> grid every channel in a single chunk
    try:
        band = resolve_single_band(args.infiles[0], beams, bands)
        # Fills any beam_fwhm_arcmin/kernel_fwhm_arcmin/cutoff_radius_arcmin/
        # pixel_width_arcmin left null in the config from the real per-band
        # UWL beam table, now that the actual band being gridded is known --
        # always, not just under --force, since build_wcs/Gridder need real
        # numbers regardless of whether the preflight memory check runs.
        resolve_beam_params(args.infiles[0], band, cfg.grid, cfg.wcs)
        if not args.force:
            estimate = estimate_resources(args.infiles, beams, band, cfg.wcs, cfg.grid)
            chunk_size = check_resources(estimate, cfg.output.path)
    except PreflightError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    if args.chan_chunk_size:
        chunk_size = args.chan_chunk_size

    # Map frame. Dump positions are J2000 RA/Dec; iter_records converts them.
    coord_sys = cfg.wcs.coord_sys.upper()
    if coord_sys not in SUPPORTED_COORD_SYS:
        print(f"ERROR: coord_sys {coord_sys!r} is not supported for gridding "
              f"(supported: {', '.join(SUPPORTED_COORD_SYS)})", file=sys.stderr)
        return 1
    offset_centre = None
    if coord_sys == "AZ-EL":
        offset_centre = _offset_centre(cfg.wcs.offset_centre, args.infiles, beams, bands)
        print(f"AZ-EL offsets from J2000 RA {offset_centre[0]:.5f} Dec {offset_centre[1]:.5f} deg")
        if not cfg.wcs.ref_point:
            # the offset centre is the map's reference point
            cfg.wcs.ref_point = True
            cfg.wcs.reference_lng, cfg.wcs.reference_lat = 0.0, 0.0
    frame = {"coord_sys": coord_sys, "offset_centre": offset_centre}

    # Pass 1: positions only, to size the WCS before any data is gridded.
    # `resolve_single_band` above already guarantees one band, so every
    # record shares one frequency axis -- take it from the first one seen.
    # Records aren't retained past each loop iteration, so peak memory here
    # is one record at a time, not the whole dataset (unlike the previous
    # `records = []; records.extend(...)` accumulation, which held every
    # dump from every input file in memory simultaneously and was the actual
    # cause of the OOM kills preflight now warns about -- see cli/preflight.py).
    ra_list: list[float] = []
    dec_list: list[float] = []
    frequency_mhz = None
    for infile in args.infiles:
        for record in iter_records(infile, beams=beams, bands=bands, **frame):
            ra_list.append(record.ra_deg)
            dec_list.append(record.dec_deg)
            if frequency_mhz is None:
                frequency_mhz = record.frequency

    if not ra_list:
        print("No records read from input file(s).", file=sys.stderr)
        return 1
    if frequency_mhz is None:
        print(
            "ERROR: no input record carries a frequency dataset "
            "(astronomy_data/frequency missing from every selected beam/band) -- "
            "cannot build a spectral axis.",
            file=sys.stderr,
        )
        return 1

    # Brightness unit: from the data unless the config sets one. Single-dish
    # flux densities gridded into a map are per beam
    if cfg.output.bunit is None:
        unit = read_unit(args.infiles[0], band, beams)
        cfg.output.bunit = {"K": "K", "JY": "Jy/beam"}.get((unit or "").upper(), unit) or "Jy/beam"
        print(f"BUNIT {cfg.output.bunit} (data UNIT: {unit})")
    # The rest frequency defaults to HI: say so if that can't be the line
    fmid = 0.5 * (float(frequency_mhz[0]) + float(frequency_mhz[-1]))
    if abs(fmid / cfg.spectral.rest_freq_mhz - 1.0) > 0.05:
        print(f"WARNING: rest frequency {cfg.spectral.rest_freq_mhz} MHz is far from the data ({fmid:.1f} MHz): "
              "set spectral.rest_freq_mhz (RESTFRQ, and the velocity axis if axis_type is VRAD/VOPT)",
              file=sys.stderr)

    wcs, naxis1, naxis2 = build_wcs(cfg.wcs, np.array(ra_list), np.array(dec_list))
    print(f"Grid size: {naxis1} x {naxis2}")

    # The real disk check: preflight only had a dump-count proxy for the cube
    # size, the actual grid dimensions exist only now.
    if not args.force:
        try:
            check_disk_space(naxis1 * naxis2 * len(frequency_mhz) * 4, cfg.output.path)
        except PreflightError as exc:
            print(f"ERROR: {exc}", file=sys.stderr)
            return 1

    # Pass 2: grid in channel chunks, one file streamed into a fresh Gridder
    # at a time within each chunk. Every statistic in grid/statistics.py is
    # independent per channel, so chunking is exact -- it changes peak memory
    # (bounded by chunk_size instead of the full channel count) and run time
    # (each chunk re-reads every input file), not the result. `form_cube()`'s
    # output cube is comparatively tiny (one reduced float32 per pixel/
    # channel, not the many raw contributions the accumulator holds), so
    # assembling the full-resolution cube across chunks costs little even
    # though the accumulator itself never holds more than one chunk's worth.
    nchan = len(frequency_mhz)
    step = chunk_size or nchan
    nchunks = math.ceil(nchan / step)
    cube = np.full((nchan, naxis2, naxis1), np.nan, dtype=np.float32)
    # Both spatial-only (see Gridder.spectra_counts/beam_rss), same for every
    # channel chunk -- only need capturing from the first one.
    counts = None
    beam_rss = None
    for i, chan0 in enumerate(range(0, nchan, step)):
        chan1 = min(chan0 + step, nchan)
        if nchunks > 1:
            print(f"Gridding channels {chan0}:{chan1} of {nchan} (chunk {i + 1}/{nchunks})")
        gridder = Gridder(cfg.grid, wcs, naxis1, naxis2)
        for infile in args.infiles:
            gridder.add_records(
                iter_records(infile, beams=beams, bands=bands, chan_start=chan0, chan_end=chan1, **frame)
            )
        cube[chan0:chan1] = gridder.form_cube()
        if counts is None:
            counts = gridder.spectra_counts()
            beam_rss = gridder.beam_rss()

    history = provenance_history(cfg, band, args.infiles)
    write_cube(
        cube,
        wcs,
        frequency_mhz,
        cfg.spectral,
        cfg.output,
        beam_fwhm_arcmin=cfg.grid.beam_fwhm_arcmin,
        kernel_fwhm_arcmin=cfg.grid.kernel_fwhm_arcmin,
        history=history,
    )
    print(f"Wrote {cfg.output.path}: {cube.shape} (chan, y, x)")

    stem = cfg.output.path.rsplit(".fits", 1)[0]
    counts_path = f"{stem}.spectracounts.fits"
    write_counts(counts, wcs, counts_path, bunit="Spectra", history=history)
    print(f"Wrote {counts_path}: {counts.shape} (y, x)")

    beamrss_path = f"{stem}.beamRSS.fits"
    write_counts(beam_rss, wcs, beamrss_path, bunit="Beam sensitivity", history=history)
    print(f"Wrote {beamrss_path}: {beam_rss.shape} (y, x)")

    return 0


if __name__ == "__main__":
    sys.exit(main())
