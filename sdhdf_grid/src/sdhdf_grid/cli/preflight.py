"""Pre-run safety checks: single-band enforcement, disk headroom, and
channel-chunk sizing for memory.

These exist because of a real failure mode hit gridding a 117-file,
~400-dump-per-file, 32768-channel raster on an 18GB machine: `Gridder`
(`grid/gridder.py::add_record`) keeps every contributing (nchan,) spectrum
per output pixel alive until `form_cube()` computes the per-pixel statistic
-- WGTMED needs every sample, not just a running sum -- so peak memory scales
with total_dumps * pixels_per_dump * nchan, and there was previously no
warning before the OS SIGKILLed the process partway through a multi-minute
run.

Fixed at the architecture level in `cli/grid.py`: every statistic in
`grid/statistics.py` is computed independently per channel, so the cube can
be built in channel chunks -- a fresh `Gridder` (fresh accumulator) per
chunk -- without changing the result at all, bounding peak memory to
chunk_size instead of the full channel count. `check_resources` here picks
the largest chunk size that fits the memory budget, so a run essentially
never has to be rejected for memory reasons the way it used to (only disk
space is still a hard, non-bypassable-except-by---force constraint) --
before this, the only way through an oversized grid was to manually shrink
the input with `sdhdf_extractBand -zoom` and hope the guess was small enough
(it wasn't, twice, gridding 1934-638 -- see project memory).
"""

from __future__ import annotations

import math
import shutil
from dataclasses import dataclass
from pathlib import Path

import h5py
import numpy as np
import psutil

from sdhdf_grid.config.beam_tables import beam_fwhm_for_frequency
from sdhdf_grid.grid.gridder import GridderConfig
from sdhdf_grid.grid.wcs_setup import WCSConfig
from sdhdf_grid.io.records import _band_labels, _load_definition

BYTES_PER_SAMPLE = 8  # float64 spectrum accumulated per contributing dump/pixel/channel
MEMORY_SAFETY_MARGIN = 0.8  # only budget this fraction of *available* memory
DISK_SAFETY_MARGIN = 0.9  # only budget this fraction of free disk space

# kernel = beam * this, cutoff = kernel * this, pixel = beam * this --
# preserves the ratios the project's original single fixed-value config used
# (kernel_fwhm=12.0/beam_fwhm=14.4, cutoff_radius=6.0, pixel_width=4.0), so
# per-band auto-detection scales every dependent parameter consistently
# rather than only correcting beam_fwhm_arcmin in isolation. pixel/beam=1/3.6
# already matches the standard "3-4 px across the FWHM" imaging convention.
_KERNEL_TO_BEAM_RATIO = 12.0 / 14.4
_CUTOFF_TO_KERNEL_RATIO = 0.5
_PIXEL_TO_BEAM_RATIO = 1.0 / 3.6


class PreflightError(RuntimeError):
    """A run was rejected before touching any bulk data."""


def _beam_labels(h5: h5py.File, beams: list[str] | None) -> list[str]:
    labels = sorted(k for k in h5 if k.startswith("beam_"))
    return [b for b in labels if b in beams] if beams is not None else labels


def resolve_single_band(
    infile: str | Path, beams: list[str] | None, bands: list[str] | None
) -> str:
    """Confirm the (beam, band) selection resolves to exactly one band label.

    Gridding assumes one shared frequency axis (see `io.records.iter_records`),
    and with `bands=None` ("all") on real 8-subband UWL data that silently
    multiplies the memory estimate ~8x with no earlier warning than an OOM
    kill. Peeked from the first input file only -- later files are assumed to
    share the same band layout, same assumption the rest of this module and
    `iter_records` already make.
    """
    version, definition = _load_definition(Path(infile))
    with h5py.File(infile, "r") as h5:
        seen: set[str] = set()
        for beam in _beam_labels(h5, beams):
            labels = _band_labels(h5, beam, definition, version)
            seen.update(labels if bands is None else [b for b in labels if b in bands])

    if len(seen) != 1:
        msg = (
            f"{infile}: band selection resolves to {sorted(seen) or 'no bands'}, not "
            "exactly one. Restrict with -B/--band to a single band label -- gridding "
            "assumes one shared frequency axis, and processing multiple subbands' "
            "worth of data at once multiplies the memory estimate accordingly."
        )
        raise PreflightError(msg)
    return next(iter(seen))


def _representative_frequency_mhz(infile: str | Path, band: str) -> float | None:
    """Median frequency (MHz) of `band` in `infile` -- cheap (one small
    array, not the bulk astronomy_data cube). This is the only signal
    `resolve_beam_params` uses to identify which real subband is being
    gridded -- band *labels* aren't reliable for that: they collide across
    receivers (`band_SB0` is 1408 MHz for UWL, 7945 MHz for MARS, and
    re-tuned per observation for 13MM -- confirmed against real archival
    data, see `config/beam_tables.py`) and `sdhdf_extractBand -zoom` always
    names its output band "band_zoom000" regardless of which real subband it
    was cut from. Frequency content is always real, whatever the label says.
    """
    try:
        with h5py.File(infile, "r") as h5:
            for beam in _beam_labels(h5, None):
                path = f"{beam}/{band}/astronomy_data/frequency"
                if path in h5:
                    freq = np.asarray(h5[path])
                    return float(np.median(freq)) if freq.size else None
    except OSError:
        # Not every caller of resolve_beam_params has a real file handy --
        # only reachable at all when beam_fwhm_arcmin wasn't already given
        # explicitly, where a missing/unreadable infile should read as
        # "couldn't determine the frequency", not crash differently.
        return None
    return None


def resolve_beam_params(
    infile: str | Path, band: str, grid_cfg: GridderConfig, wcs_cfg: WCSConfig
) -> None:
    """Fill in `beam_fwhm_arcmin`/`kernel_fwhm_arcmin`/`cutoff_radius_arcmin`/
    `pixel_width_arcmin` from the real per-band beam table
    (`config/beam_tables.py`, UWL+MARS+13MM) wherever the config left them
    `None` -- mutates `grid_cfg`/`wcs_cfg` in place. An explicit value in the
    config always wins; this only fills gaps.

    Looks up `infile`'s actual frequency content against each known
    subband's real range (`_representative_frequency_mhz`) -- not the band
    label, which isn't a reliable receiver/frequency signal on its own.

    Must run after `resolve_single_band` (needs the real resolved band) and
    before anything that uses these fields as plain floats -- preflight's own
    `estimate_resources`, `build_wcs`, and `Gridder` all require real numbers,
    None is only a valid config-file value, never a valid runtime one.
    """
    if grid_cfg.beam_fwhm_arcmin is None:
        freq_mhz = _representative_frequency_mhz(infile, band)
        fwhm = beam_fwhm_for_frequency(freq_mhz) if freq_mhz is not None else None
        if fwhm is None:
            msg = (
                f"No built-in beam FWHM for {band!r} in {infile} -- couldn't read its "
                "frequency content, or that frequency falls outside every known "
                "receiver's range (UWL 704-4032 MHz, MARS 7881-8905 MHz, 13MM "
                "16000-26000 MHz nominal). Set beam_fwhm_arcmin explicitly in the "
                "config for any other receiver/frequency."
            )
            raise PreflightError(msg)
        grid_cfg.beam_fwhm_arcmin = fwhm

    gaussbessel = grid_cfg.kernel_type.upper() == "GAUSSBESSEL"
    if grid_cfg.kernel_fwhm_arcmin is None:
        # GAUSSBESSEL: kernel FWHM tied 1:1 to the beam (gbtgridder's own
        # parameterization -- kernel_params scale from beam_fwhm directly).
        ratio = 1.0 if gaussbessel else _KERNEL_TO_BEAM_RATIO
        grid_cfg.kernel_fwhm_arcmin = grid_cfg.beam_fwhm_arcmin * ratio
    # cutoff_radius_arcmin is conceptually ONE parameter (Glish gCutoffRadius)
    # stored on two dataclasses (WCSConfig: autosize padding; GridderConfig:
    # the actual gridding cutoff). An explicit value on either side fills the
    # other, so setting whichever one a config exposes actually takes effect
    # everywhere; only if both were explicitly set (and possibly different)
    # are they left alone.
    if grid_cfg.cutoff_radius_arcmin is None and wcs_cfg.cutoff_radius_arcmin is not None:
        grid_cfg.cutoff_radius_arcmin = wcs_cfg.cutoff_radius_arcmin
    if grid_cfg.cutoff_radius_arcmin is None:
        # GAUSSBESSEL's support extends to a full kernel FWHM (gbtgridder's
        # support_distance = 1.0 * fwhm; the negative sidelobe lives beyond
        # ~0.63*fwhm) -- a kernel/2 cutoff would amputate exactly the part
        # that makes this kernel worth using.
        cutoff_ratio = 1.0 if gaussbessel else _CUTOFF_TO_KERNEL_RATIO
        grid_cfg.cutoff_radius_arcmin = grid_cfg.kernel_fwhm_arcmin * cutoff_ratio
    if wcs_cfg.pixel_width_arcmin is None:
        wcs_cfg.pixel_width_arcmin = grid_cfg.beam_fwhm_arcmin * _PIXEL_TO_BEAM_RATIO
    if wcs_cfg.cutoff_radius_arcmin is None:
        wcs_cfg.cutoff_radius_arcmin = grid_cfg.cutoff_radius_arcmin


@dataclass
class ResourceEstimate:
    total_dumps: int
    nchan: int
    contributions_per_dump: float
    estimated_memory_bytes: float
    estimated_cube_bytes: float


def estimate_resources(
    infiles: list[str],
    beams: list[str] | None,
    band: str,
    wcs_cfg: WCSConfig,
    grid_cfg: GridderConfig,
) -> ResourceEstimate:
    """Cheap (HDF5 shape metadata only, no bulk array reads) estimate of peak
    gridding memory and output cube size, from the same accumulation model as
    `Gridder.add_record`: every contributing dump keeps one (nchan,) float64
    array alive per pixel it lands in, until `form_cube()`.
    """
    total_dumps = 0
    nchan = None
    for infile in infiles:
        with h5py.File(infile, "r") as h5:
            for beam in _beam_labels(h5, beams):
                path = f"{beam}/{band}/astronomy_data/data"
                if path not in h5:
                    continue
                shape = h5[path].shape  # (ndump, npol, nchan, nbin)
                total_dumps += shape[0]
                nchan = shape[2]

    if nchan is None:
        msg = f"None of the input files have a {band} astronomy_data/data table"
        raise PreflightError(msg)

    pixel_width = wcs_cfg.pixel_width_arcmin
    radius_px = grid_cfg.cutoff_radius_arcmin / pixel_width
    # Candidate pixels within the cutoff disc around one dump's sky position --
    # the `_candidate_window` search area in `Gridder.add_record`.
    contributions_per_dump = math.pi * radius_px**2

    estimated_memory_bytes = total_dumps * contributions_per_dump * nchan * BYTES_PER_SAMPLE

    # naxis1/naxis2 aren't known until `build_wcs` runs (needs every record's
    # RA/Dec), so no dimensionally-correct cube size exists yet at preflight
    # time -- this proxy (dump count standing in for pixel count) is only a
    # rough early heads-up. The real, enforced disk check is
    # `check_disk_space(naxis1 * naxis2 * nchan * 4, ...)`, called from
    # cli/grid.py right after build_wcs with the actual grid dimensions.
    estimated_cube_bytes = total_dumps * nchan * 4  # float32 cube (proxy)

    return ResourceEstimate(
        total_dumps=total_dumps,
        nchan=nchan,
        contributions_per_dump=contributions_per_dump,
        estimated_memory_bytes=estimated_memory_bytes,
        estimated_cube_bytes=estimated_cube_bytes,
    )


def recommend_chunk_size(estimate: ResourceEstimate, available_bytes: int) -> int:
    """Largest channel-chunk size whose per-pixel accumulator fits the
    memory budget, clamped to at least 1 and at most `estimate.nchan`.

    `estimate.estimated_memory_bytes` scales linearly in channel count (see
    `estimate_resources`), so this is just that formula solved for nchan.
    """
    budget = available_bytes * MEMORY_SAFETY_MARGIN
    bytes_per_chan = estimate.total_dumps * estimate.contributions_per_dump * BYTES_PER_SAMPLE
    if bytes_per_chan <= 0:
        return estimate.nchan
    chunk = int(budget / bytes_per_chan)
    return max(1, min(estimate.nchan, chunk))


def check_disk_space(cube_bytes: float, output_path: str | Path) -> None:
    """Hard (non-bypassable-except-by---force) disk-space check against the
    real output cube size. Called from `cli/grid.py` right after `build_wcs`,
    once the actual grid dimensions are known -- the preflight-time
    `estimated_cube_bytes` is only a dump-count proxy, not dimensionally a
    cube size (see `estimate_resources`). Creates the output directory if it
    doesn't exist yet (checking free space on a nonexistent path would raise
    FileNotFoundError, and the write itself would fail there anyway)."""
    out_dir = Path(output_path).resolve().parent
    out_dir.mkdir(parents=True, exist_ok=True)
    free = shutil.disk_usage(out_dir).free
    if cube_bytes > free * DISK_SAFETY_MARGIN:
        msg = (
            f"Output cube ({cube_bytes / 1e9:.1f} GB) exceeds available disk "
            f"space at {out_dir} ({free / 1e9:.1f} GB free). "
            "Pass --force to run anyway."
        )
        raise PreflightError(msg)


def check_resources(estimate: ResourceEstimate, output_path: str | Path) -> int:
    """Early disk heads-up (proxy estimate -- the enforced check is
    `check_disk_space`, post-`build_wcs`) and return the channel-chunk size
    to grid with (soft: memory low enough to need chunking is normal and
    expected, not an error)."""
    check_disk_space(estimate.estimated_cube_bytes, output_path)
    available = psutil.virtual_memory().available
    return recommend_chunk_size(estimate, available)
