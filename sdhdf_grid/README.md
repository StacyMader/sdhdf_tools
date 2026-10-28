# sdhdf_grid

Robust multibeam gridder for SDHDF spectral-line data, producing FITS image cubes.

This is the SDHDF-era successor to `livedata`'s `pksgridzilla`/`MBGridder` (RPFITS-based).
Calibration, flagging, and I/O are handled upstream by INSPECTA (`sdhdf_calibrate`,
`sdhdf_onoff`, `sdhdf_modify -lsr_regrid`, `sdhdf_sum`); `sdhdf_grid` reads the resulting
SDHDF products (via `pyINSPECTA`) and grids them.

## Quick start

No config file is needed for the common case -- beam, kernel, cutoff and pixel
sizes are auto-detected from the input files' own frequency content
(UWL/MARS/13MM beam tables), and the map is autosized from the data's sky
coverage:

    sdhdf_grid -B band_SB3 -o cube.fits uwl_*.hdf

`-B` selects the one band to grid (required whenever a file carries more than
one band -- gridding assumes a single shared frequency axis). Alongside the
cube, `*.spectracounts.fits` and `*.beamRSS.fits` coverage diagnostics are
always written.

For anything beyond the defaults, pass a YAML config with `-c`:

- `docs/config_example.yaml` -- the handful of fields worth editing.
- `docs/config_hi.yaml` -- HI-line preset (velocity axis, VRAD/LSRK).
- `docs/config_reference.yaml` -- every accepted field, with defaults.

Config files are partial: set only what you want to change, everything else
keeps its default/auto-detected value.

## Map frames

`wcs.coord_sys` sets the frame each dump's J2000 RA/Dec is converted into
before gridding:

- `EQUATORIAL` (default): RA/Dec.
- `GALACTIC`: Galactic l/b (computed from RA/Dec with astropy).
- `AZ-EL`: (cross-elevation, elevation) offsets from a fixed J2000 position,
  rotated by each dump's parallactic angle (the `atnf-parkes-beammodel`
  convention). Set `wcs.offset_centre: ["HH:MM:SS", "DD:MM:SS"]` (or degrees);
  by default it is the median position of the data. The map is centred on
  (0, 0).

`ECLIPTIC`, `ZPA-EL` and `FEED-PLANE` are refused: nothing converts positions
into them. RPFITS data are gridded after `rpfits2sdhdf` and
`sdhdf_referenced`.

`output.bunit` defaults to the data's UNIT attribute (K -> `K`, Jy ->
`Jy/beam`). `spectral.rest_freq_mhz` defaults to HI; a warning is printed when
that is far from the data.

## Documentation

- `docs/howto_pipeline.md` -- **start here**: the full raw-data-to-cube
  pipeline guide (calibration, line prep, gridding, SEDs) with example
  configurations for continuum, HI, OH, and the Bessel-kernel mode.
- `docs/comparison_with_mbgridder.md` -- how each parameter maps back to the
  original Glish `pksgridzilla` interface, and what was deliberately simplified.
- `docs/code_review.md` -- critical review against the original (findings,
  faithful-port confirmations, known gaps).

Tests: `.venv/bin/python -m pytest tests/` from the repo root.
