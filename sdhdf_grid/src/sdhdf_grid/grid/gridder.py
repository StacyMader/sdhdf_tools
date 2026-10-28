"""Gridder: ties WCS, kernel weighting, and statistics into a FITS cube.

The MBGridder/pksgridzilla equivalent (`code/atnf/apps/pksgridzilla/`,
`MBGridder::formCube`/`buildStack`/`formRow`), reorganized for NumPy: for
each output pixel, gather the contributing spectra within the cutoff radius
into a (n_contrib, n_channels) stack and hand it to
`sdhdf_grid.grid.statistics.grid_statistic`.

MVP simplification vs. the original: polarizations are combined into a
single intensity (unweighted mean of unflagged pols) per record before
gridding, rather than gridded as separate output planes the way the default
`pol_op="A&B"` mode did in `pksgridzilla.cc`. Multi-plane pol output is
deferred -- see `docs/comparison_with_mbgridder.md`.
"""

from __future__ import annotations

import math
import warnings
from dataclasses import dataclass
from typing import Iterable

import numpy as np
from astropy.wcs import WCS

from sdhdf_grid.grid.kernel import (
    KERNEL_BOX,
    KERNEL_GAUSSBESSEL,
    arc_dist_sq,
    beam_response,
    radec_to_xyz,
    smoothing_weight,
)
from sdhdf_grid.grid.statistics import STAT_MEAN, STAT_MEDIAN, STAT_WGTMED, grid_statistic

#: Statistics the original applies gBlankLevel to (MBGridder.cc:1735 forces
#: cBlankLevel = 0 for everything else).
_AVERAGING_STATS = {STAT_WGTMED, STAT_MEDIAN, STAT_MEAN}
from sdhdf_grid.io.records import GridRecord


@dataclass
class GridderConfig:
    statistic: str = STAT_WGTMED
    clip_fraction: float = 0.0
    kernel_type: str = "TOP-HAT"
    # None -> auto-derived from beam_fwhm_arcmin once the band being gridded
    # is known (see cli/preflight.py::resolve_beam_params) -- Gridder itself
    # still needs real floats by construction time, so these must be resolved
    # before a Gridder is built, not left None going into it.
    kernel_fwhm_arcmin: float | None = None
    beam_fwhm_arcmin: float | None = None  # None -> looked up per-band, config.beam_tables
    cutoff_radius_arcmin: float | None = None
    beam_weight: int = 1
    beam_normal: bool = True
    pol_mode: str = "A&B"  # "A" | "B" | "A&B" (mean of unflagged A/B) | "A+B" (alias of A&B, MVP)
    # gBlankLevel: pixels whose beam-RSS falls below this stay blank (NaN).
    # 0 = off (the original's default). Essential for GAUSSBESSEL+MEAN maps:
    # poorly-covered border pixels can have a tiny/negative net weight and
    # blow up instead of averaging -- the original blanked them for exactly
    # this reason. Applied to averaging statistics only, matching
    # MBGridder.cc:1735 (non-averaging statistics force cBlankLevel = 0).
    blank_level: float = 0.0


_POL_MODES = {"A", "B", "A&B", "A+B"}


def _combine_pols(spectra: np.ndarray, flagged: np.ndarray, pol_mode: str) -> tuple[np.ndarray, np.ndarray]:
    """(npol, nchan) -> (nchan,) flux + flagged-everywhere mask.

    Only the first two pol products (A/AA and B/BB) are ever used: real
    INSPECTA/SDHDF products carry npol=4 -- AA, BB, Re(AB), Im(AB) --
    and the cross terms must not enter an intensity average (verified on
    real calibrated 0407-658 data: per-pol means ~[16.7, 18.3, -0.5, -0.0]
    Jy; averaging all four halves the flux scale). The original combined
    exactly A and B too (pksgridzilla.cc:1264-1271, `(A + B)/2`).
    """
    pol_mode = pol_mode.upper()
    if pol_mode not in _POL_MODES:
        msg = f"Unknown pol_mode {pol_mode!r} (choose from {sorted(_POL_MODES)})"
        raise ValueError(msg)
    npol = spectra.shape[0]
    if npol < 2 and pol_mode != "A":
        msg = f"pol_mode {pol_mode!r} needs at least 2 polarization products, data has {npol}"
        raise ValueError(msg)
    masked = np.where(flagged, np.nan, spectra)

    if pol_mode == "A":
        return masked[0], flagged[0]
    if pol_mode == "B":
        return masked[1], flagged[1]

    with np.errstate(invalid="ignore"), warnings.catch_warnings():
        # nanmean over an all-NaN (both pols flagged) channel legitimately
        # yields NaN -- the "Mean of empty slice" RuntimeWarning is expected.
        warnings.simplefilter("ignore", RuntimeWarning)
        combined = np.nanmean(masked[:2], axis=0)
    all_flagged = np.all(flagged[:2], axis=0)
    return combined, all_flagged


class Gridder:
    def __init__(self, config: GridderConfig, wcs: WCS, naxis1: int, naxis2: int):
        if (
            config.kernel_type.upper() == KERNEL_GAUSSBESSEL
            and config.statistic.upper() != STAT_MEAN
        ):
            # The Bessel kernel's negative sidelobe (the thing that makes it
            # resolution-preserving, MEG 2007) only has meaning as a linear
            # convolution weight -- a weighted median/sum over weights of
            # mixed sign is not a defined quantity.
            msg = (
                f"kernel_type {KERNEL_GAUSSBESSEL} requires statistic {STAT_MEAN} "
                f"(got {config.statistic!r}): its negative sidelobe weights are only "
                "meaningful in a linear convolution"
            )
            raise ValueError(msg)
        self.config = config
        self.wcs = wcs
        self.naxis1 = naxis1
        self.naxis2 = naxis2

        self._cutoff_rad = math.radians(config.cutoff_radius_arcmin / 60.0)
        # Per-axis pixel scales: cdelt[0]/cdelt[1] differ whenever
        # pixel_height_arcmin != pixel_width_arcmin (supported config; the
        # original's AUDS preset used 1'x5.2' pixels), and the candidate
        # window must be sized per axis or a finer axis silently truncates
        # contributions.
        self._pixel_scale_x_rad = abs(math.radians(wcs.wcs.cdelt[0]))
        self._pixel_scale_y_rad = abs(math.radians(wcs.wcs.cdelt[1]))

        # Precompute (lng, lat, xyz) for every output pixel once.
        ii, jj = np.meshgrid(np.arange(1, naxis1 + 1), np.arange(1, naxis2 + 1), indexing="xy")
        lng, lat = wcs.wcs_pix2world(ii.ravel(), jj.ravel(), 1)
        self._pix_lng_rad = np.radians(lng).reshape(naxis2, naxis1)
        self._pix_lat_rad = np.radians(lat).reshape(naxis2, naxis1)
        self._pix_xyz = radec_to_xyz(self._pix_lng_rad, self._pix_lat_rad)  # (ny, nx, 3)

        # Per-pixel accumulators: list of (flux (nchan,), weight scalar) per (row, col).
        self._contrib_flux: dict[tuple[int, int], list[np.ndarray]] = {}
        self._contrib_weight: dict[tuple[int, int], list[float]] = {}
        self._n_channels: int | None = None

        # Running sum of beamFct**2 per pixel -- MBGridder.cc's beamRSS bookkeeping
        # (buildStack: `beamRSS(i) += beamFct*beamFct`). Only the running sum is
        # kept, not a list, since RSS is the only thing ever derived from it
        # (matches the original's own incremental accumulator, not a stored stack).
        self._beam_sq_sum: dict[tuple[int, int], float] = {}

    def _candidate_window(self, ra_deg: float, dec_deg: float) -> tuple[int, int, int, int] | None:
        px, py = self.wcs.wcs_world2pix([ra_deg], [dec_deg], 1)
        px, py = px[0], py[0]

        radius_px_x = self._cutoff_rad / self._pixel_scale_x_rad
        radius_px_y = self._cutoff_rad / self._pixel_scale_y_rad
        i0 = int(math.floor(px - radius_px_x - 1))
        i1 = int(math.ceil(px + radius_px_x - 1))
        j0 = int(math.floor(py - radius_px_y - 1))
        j1 = int(math.ceil(py + radius_px_y - 1))

        i0 = max(i0, 0)
        j0 = max(j0, 0)
        i1 = min(i1, self.naxis1 - 1)
        j1 = min(j1, self.naxis2 - 1)

        if i0 > i1 or j0 > j1:
            return None
        return i0, i1, j0, j1

    def add_record(self, record: GridRecord) -> None:
        flux, all_flagged = _combine_pols(record.spectra, record.flagged, self.config.pol_mode)
        if self._n_channels is None:
            self._n_channels = flux.shape[0]

        window = self._candidate_window(record.ra_deg, record.dec_deg)
        if window is None:
            return
        i0, i1, j0, j1 = window

        spc_xyz = radec_to_xyz(
            np.array([math.radians(record.ra_deg)]), np.array([math.radians(record.dec_deg)])
        )[0]

        win_xyz = self._pix_xyz[j0 : j1 + 1, i0 : i1 + 1, :]
        d2 = arc_dist_sq(spc_xyz, win_xyz)  # (win_ny, win_nx)

        within = d2 <= self._cutoff_rad**2
        if not np.any(within):
            return

        beam_wgt = beam_response(d2, self.config.beam_fwhm_arcmin, self.config.beam_weight)
        if self.config.kernel_type.upper() == KERNEL_BOX:
            # BOX is a square, half-open in tangent-plane offsets (pixel
            # minus spectrum): -w < dLat <= w and -w < cos(lat)*dLng <= w,
            # MBGridder.cc:3526-3533. Longitude difference wrapped to
            # [-pi, pi) so a map spanning RA=0 doesn't see ~2*pi offsets.
            win_lat = self._pix_lat_rad[j0 : j1 + 1, i0 : i1 + 1]
            win_lng = self._pix_lng_rad[j0 : j1 + 1, i0 : i1 + 1]
            dlat = win_lat - math.radians(record.dec_deg)
            dlng = win_lng - math.radians(record.ra_deg)
            dlng = (dlng + math.pi) % (2.0 * math.pi) - math.pi
            smooth_wgt = smoothing_weight(
                d2,
                self.config.kernel_type,
                self.config.kernel_fwhm_arcmin,
                dlat_rad=dlat,
                dlng_coslat_rad=np.cos(win_lat) * dlng,
            )
        else:
            smooth_wgt = smoothing_weight(d2, self.config.kernel_type, self.config.kernel_fwhm_arcmin)
        total_wgt = np.where(within, beam_wgt * smooth_wgt, 0.0)

        # The plain (beam_weight=1) response, regardless of the configured
        # beam_weight power -- both the normalization (if beam_normal) and
        # beamRSS bookkeeping use this unweighted form, matching MBGridder.cc's
        # `beamFct` (used for both) vs `beamWgt` (the power-weighted, data-side
        # factor computed above as beam_wgt).
        beam_fct = beam_response(d2, self.config.beam_fwhm_arcmin, beam_weight=1)
        norm = np.where(beam_fct > 0, 1.0 / beam_fct, 0.0) if self.config.beam_normal else np.ones_like(d2)

        # != 0, not > 0: the GAUSSBESSEL kernel's sidelobe weights are
        # negative and must still contribute (only exact zeros are skipped).
        rows, cols = np.nonzero(total_wgt != 0.0)
        for r, c in zip(rows, cols):
            w = float(total_wgt[r, c])
            key = (j0 + r, i0 + c)
            self._contrib_flux.setdefault(key, []).append(flux * norm[r, c])
            self._contrib_weight.setdefault(key, []).append(w)
            self._beam_sq_sum[key] = self._beam_sq_sum.get(key, 0.0) + float(beam_fct[r, c]) ** 2

    def add_records(self, records: Iterable[GridRecord]) -> None:
        for record in records:
            self.add_record(record)

    def form_cube(self) -> np.ndarray:
        """Return a (n_channels, naxis2, naxis1) cube, NaN where unfilled."""
        if self._n_channels is None:
            msg = "No records were added"
            raise RuntimeError(msg)

        cube = np.full((self._n_channels, self.naxis2, self.naxis1), np.nan, dtype=np.float32)

        blank_level = (
            self.config.blank_level
            if self.config.statistic.upper() in _AVERAGING_STATS
            else 0.0
        )

        for (row, col), flux_list in self._contrib_flux.items():
            if blank_level > 0.0 and math.sqrt(self._beam_sq_sum.get((row, col), 0.0)) < blank_level:
                continue  # stays NaN -- below the beam-sensitivity blanking threshold
            values = np.stack(flux_list, axis=0)  # (n_contrib, nchan)
            weights = np.asarray(self._contrib_weight[(row, col)])  # (n_contrib,)
            result = grid_statistic(
                values,
                weights,
                statistic=self.config.statistic,
                clip_fraction=self.config.clip_fraction,
            )
            cube[:, row, col] = result

        return cube

    def spectra_counts(self) -> np.ndarray:
        """Return a (naxis2, naxis1) map of how many dumps contributed to
        each pixel (0 where none did) -- gridzilla's `spectracounts.fits`
        (real example: `/Volumes/MURRIYANG_1/RCrA/Parkes/13mm/mms13_otf/
        h2o.spectracounts.fits`), which is spatial-only, not per-channel:
        it counts contributing dumps by position/geometry, the same
        `_candidate_window` test every statistic already uses, before any
        per-channel flagging is applied. That's also why this is identical
        across channel chunks in `cli/grid.py` -- geometry doesn't depend on
        which channels are being gridded, so it only needs computing once.
        """
        counts = np.zeros((self.naxis2, self.naxis1), dtype=np.float32)
        for (row, col), flux_list in self._contrib_flux.items():
            counts[row, col] = len(flux_list)
        return counts

    def beam_rss(self) -> np.ndarray:
        """Return a (naxis2, naxis1) map of the root-sum-square beam
        response contributing to each pixel (0 where nothing did) --
        gridzilla's `beamRSS.fits` (real example: `/Volumes/MURRIYANG_1/
        RCrA/Parkes/13mm/mms13_otf/h2o.beamRSS.fits`, `BUNIT='Beam
        sensitivity'`). Spatial-only like `spectra_counts()` -- beam
        geometry doesn't depend on which channels were gridded, so this is
        the same for every channel chunk.
        """
        rss = np.zeros((self.naxis2, self.naxis1), dtype=np.float32)
        for (row, col), sq_sum in self._beam_sq_sum.items():
            rss[row, col] = math.sqrt(sq_sum)
        return rss
