"""Celestial WCS setup for the gridder.

Ports `MBGridder::findMapCentre` / `findMapSize` / `mapCelCrd`
(`code/atnf/apps/pksgridzilla/MBGridder.cc`, livedata) onto `astropy.wcs.WCS`.
Where the original used WCSLIB's C API (`celini`/`celset`/`cels2x`) directly,
this uses the equivalent low-level `astropy.wcs.Wcsprm` calls (`wcs.wcs.s2p`),
which wrap the same WCSLIB projection code, so the projection math itself
(SIN/TAN/ARC/etc, PV parameters, LONPOLE/LATPOLE defaulting via the 999.0
sentinel) is identical -- only the bounding-box/autosize bookkeeping around it
is reimplemented, in plain NumPy floor/ceil rather than C integer-truncation
tricks.
"""

from __future__ import annotations

import math
import warnings
from dataclasses import dataclass, field

import numpy as np
from astropy.wcs import WCS

#: FITS CTYPE prefixes per coordinate system, mirroring pksgridzilla.cc's
#: cCTYPE1/cCTYPE2 assignment (MBGridder.cc lines ~163-186). Each is 5 chars
#: so that prefix + 3-char projection code makes an 8-char CTYPE.
_CTYPE_PREFIXES = {
    "EQUATORIAL": ("RA---", "DEC--"),
    "ECLIPTIC": ("ELON-", "ELAT-"),
    "GALACTIC": ("GLON-", "GLAT-"),
    "AZ-EL": ("HLON-", "HLAT-"),
    "ZPA-EL": ("ZLON-", "ZLAT-"),
    "FEED-PLANE": ("FLON-", "FLAT-"),
}

_MIN_NAXIS = 3
_MAX_NAXIS = 16384


@dataclass
class WCSConfig:
    """Mirrors the WCS-related constructor arguments of `MBGridder` (and
    their Glish parameter names in `pksgridzilla.cc`, in comments)."""

    projection: str = "SIN"  # gProjection
    pv: list[float] = field(default_factory=list)  # gPV
    coord_sys: str = "EQUATORIAL"  # gCoordSys
    # AZ-EL only: the fixed J2000 position the (cross-elevation, elevation)
    # offsets are measured from, [RA, Dec] in degrees or sexagesimal strings.
    # None -> the median position of the data (see cli/grid.py)
    offset_centre: list | None = None
    ref_point: bool = False  # gRefPoint
    reference_lng: float = 0.0  # gRefLng
    reference_lat: float = -90.0  # gRefLat
    lonpole: float = 999.0  # gLonpole (999.0 = let WCSLIB compute the default)
    latpole: float = 999.0  # gLatpole
    autosize: bool = True  # gAutoSize
    int_ref_pix: int = 1  # gIntRefPix (0=exact, 1=round to nearest int, 2=centre_lng/lat ARE crpix)
    centre_lng: float | None = None  # gCentreLng
    centre_lat: float | None = None  # gCentreLat
    image_width: int | None = None  # gImageWidth
    image_height: int | None = None  # gImageHeight
    # None -> auto-derived from beam_fwhm_arcmin once the band being gridded
    # is known (see cli/preflight.py::resolve_beam_params). build_wcs itself
    # still needs a real float by call time, so this must be resolved first.
    pixel_width_arcmin: float | None = None  # gPixelWidth -- arcmin, matches livedata's convention
    pixel_height_arcmin: float | None = None  # gPixelHeight; None -> same as width
    # gCutoffRadius, only used to pad autosize bounds -- kept in sync with
    # GridderConfig.cutoff_radius_arcmin (the actual per-record gridding
    # cutoff) by resolve_beam_params when both are left None. These are two
    # separate dataclass fields for what's conceptually one Glish parameter;
    # previously benign since both defaulted to the same fixed 6.0, but
    # would silently diverge once GridderConfig's copy started auto-deriving
    # per band unless this one derives the same way.
    cutoff_radius_arcmin: float | None = None


def find_map_centre(ra_deg: np.ndarray, dec_deg: np.ndarray) -> tuple[float, float]:
    """Bounding-box midpoint of a set of sky positions, handling wraparound
    through RA=0/360 -- port of `MBGridder::findMapCentre`."""
    lng = np.asarray(ra_deg, dtype=float)
    lat = np.asarray(dec_deg, dtype=float)

    min_lng, max_lng = float(lng.min()), float(lng.max())
    diff_lng = max_lng - min_lng

    if diff_lng > 180.0:
        # Longitude cycles through zero: re-derive min/max from the two
        # clusters either side of the wrap.
        hi = lng[lng > 180.0]
        lo = lng[lng < 180.0]
        min_lng = float(hi.min()) if hi.size else 999.0
        max_lng = float(lo.max()) if lo.size else -999.0
        diff_lng = (max_lng + 360.0) - min_lng

    centre_lng = min_lng + diff_lng / 2.0
    if centre_lng > 360.0:
        centre_lng -= 360.0

    centre_lat = (float(lat.min()) + float(lat.max())) / 2.0
    return centre_lng, centre_lat


def _make_base_wcs(cfg: WCSConfig, crval: tuple[float, float]) -> WCS:
    if cfg.coord_sys not in _CTYPE_PREFIXES:
        msg = f"Unknown coord_sys {cfg.coord_sys!r}"
        raise ValueError(msg)
    lon_prefix, lat_prefix = _CTYPE_PREFIXES[cfg.coord_sys]

    projection = cfg.projection.upper()
    pv = list(cfg.pv)
    if projection == "NCP":
        # NCP == SIN with PV2_2 = cot(reference latitude) -- MBGridder.cc:188-196.
        proj_code = "SIN"
        pv = [0.0, 0.0, 1.0 / math.tan(math.radians(crval[1]))]
    else:
        proj_code = projection

    if not (0.0 <= crval[0] <= 360.0):
        msg = f"Invalid reference longitude: {crval[0]}"
        raise ValueError(msg)
    if not (-90.0 <= crval[1] <= 90.0):
        msg = f"Invalid reference latitude: {crval[1]}"
        raise ValueError(msg)

    cdelt1 = -cfg.pixel_width_arcmin / 60.0
    cdelt2 = (cfg.pixel_height_arcmin or cfg.pixel_width_arcmin) / 60.0

    w = WCS(naxis=2)
    w.wcs.ctype = [f"{lon_prefix}{proj_code}", f"{lat_prefix}{proj_code}"]
    w.wcs.crval = [crval[0], crval[1]]
    w.wcs.cdelt = [cdelt1, cdelt2]
    w.wcs.crpix = [0.0, 0.0]  # placeholder; set for real once naxis is known
    w.wcs.lonpole = cfg.lonpole
    w.wcs.latpole = cfg.latpole
    if pv:
        w.wcs.set_pv([(2, m, val) for m, val in enumerate(pv)])
    w.wcs.set()
    return w


def _intermediate_xy(w: WCS, lng_deg: np.ndarray, lat_deg: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(x, y) intermediate world coordinates (degrees), independent of
    CRPIX -- the equivalent of WCSLIB's `cels2x`."""
    world = np.column_stack([np.atleast_1d(lng_deg), np.atleast_1d(lat_deg)])
    result = w.wcs.s2p(world, 1)
    xy = result["imgcrd"]
    return xy[:, 0], xy[:, 1]


def build_wcs(cfg: WCSConfig, ra_deg: np.ndarray, dec_deg: np.ndarray) -> tuple[WCS, int, int]:
    """Build the final gridded-cube WCS (CRVAL/CDELT/CRPIX/NAXIS all set)
    from a gridding config and the sky positions of the contributing data.

    Returns (wcs, naxis1, naxis2).
    """
    ra_deg = np.asarray(ra_deg, dtype=float)
    dec_deg = np.asarray(dec_deg, dtype=float)

    if cfg.ref_point:
        crval = (cfg.reference_lng, cfg.reference_lat)
    elif not cfg.autosize:
        if cfg.centre_lng is None or cfg.centre_lat is None:
            msg = "centre_lng/centre_lat are required when autosize is False and ref_point is False"
            raise ValueError(msg)
        crval = (cfg.centre_lng, cfg.centre_lat)
    else:
        crval = find_map_centre(ra_deg, dec_deg)

    w = _make_base_wcs(cfg, crval)
    cdelt1, cdelt2 = w.wcs.cdelt

    if cfg.autosize:
        x, y = _intermediate_xy(w, ra_deg, dec_deg)
        cutoff_deg = abs(cfg.cutoff_radius_arcmin / 60.0)
        xmin, xmax = float(x.min()) - cutoff_deg, float(x.max()) + cutoff_deg
        ymin, ymax = float(y.min()) - cutoff_deg, float(y.max()) + cutoff_deg

        imin = math.floor(xmax / cdelt1)
        imax = math.ceil(xmin / cdelt1)
        jmin = math.floor(ymin / cdelt2)
        jmax = math.ceil(ymax / cdelt2)

        # Clamp to sane FITS dimensions like the original (MBGridder.cc:
        # 686-700) -- but CRPIX must be recomputed from the *clamped* window,
        # not the raw bounding box, or the reference pixel is inconsistent
        # with the image size and every world coordinate is wrong. Recentre
        # the clamped window on the data's bounding box, as the original does.
        span1 = imax - imin + 1
        span2 = jmax - jmin + 1
        naxis1 = int(np.clip(span1, _MIN_NAXIS, _MAX_NAXIS))
        naxis2 = int(np.clip(span2, _MIN_NAXIS, _MAX_NAXIS))
        if naxis1 != span1:
            imin += (span1 - naxis1) // 2
            if span1 > _MAX_NAXIS:
                warnings.warn(
                    f"Autosized width {span1} px exceeds the {_MAX_NAXIS} px limit; "
                    "truncating (recentred). Data outside the clamped map is not gridded.",
                    stacklevel=2,
                )
        if naxis2 != span2:
            jmin += (span2 - naxis2) // 2
            if span2 > _MAX_NAXIS:
                warnings.warn(
                    f"Autosized height {span2} px exceeds the {_MAX_NAXIS} px limit; "
                    "truncating (recentred). Data outside the clamped map is not gridded.",
                    stacklevel=2,
                )

        crpix1 = float(-imin + 1)
        crpix2 = float(-jmin + 1)

    else:
        naxis1 = cfg.image_width or cfg.image_height
        naxis2 = cfg.image_height or cfg.image_width
        if not naxis1 or not naxis2:
            msg = "image_width and/or image_height must be set when autosize is False"
            raise ValueError(msg)

        if cfg.ref_point and cfg.int_ref_pix == 2:
            # centre_lng/centre_lat directly specify the reference pixel.
            crpix1 = cfg.centre_lng
            crpix2 = cfg.centre_lat
        else:
            cx = cfg.centre_lng if cfg.centre_lng is not None else crval[0]
            cy = cfg.centre_lat if cfg.centre_lat is not None else crval[1]
            x, y = _intermediate_xy(w, np.array([cx]), np.array([cy]))
            x, y = float(x[0]), float(y[0])
            if cfg.int_ref_pix:
                crpix1 = round(-x / cdelt1) + naxis1 // 2 + 1
                crpix2 = round(-y / cdelt2) + naxis2 // 2 + 1
            else:
                crpix1 = -x / cdelt1 + naxis1 // 2 + 1
                crpix2 = -y / cdelt2 + naxis2 // 2 + 1

    w.wcs.crpix = [crpix1, crpix2]
    w.wcs.set()

    return w, naxis1, naxis2
