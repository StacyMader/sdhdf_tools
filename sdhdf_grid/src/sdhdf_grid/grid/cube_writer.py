"""FITS cube writer.

Ports the spectral-axis header bookkeeping from `MBGridder::setSpectra` and
`pksgridzilla.cc`'s CRVAL3/CDELT3 computation (`pksgridzilla.cc:1395-1450)
onto `astropy.io.fits`, replacing the CFITSIO-based `FITSIO` wrapper
(`code/atnf/implement/PKSIO/FITSIO.h`/`.cc`).

CTYPE3/RESTFREQ use the legacy AIPS-convention strings (`VELO-LSR` etc,
`RESTFREQ` not `RESTFRQ`) that real `pksgridzilla` output uses (confirmed by
inspecting a real cube it produced, `/Volumes/MURRIYANG_1/RCrA/Parkes/13mm/
mms13_otf/h2o_WGTMED.fits`), rather than the modern FITS WCS Paper III split
(`CTYPE3=VRAD`+`SPECSYS`, `RESTFRQ`) originally used here. This was a
deliberate MVP simplification ("nothing functionally lost for a first
version") that turned out to be wrong in practice: Karma/kvis -- the actual
viewer in use, and this project's whole reason for existing is compatibility
with livedata's downstream tools -- has no notion of `SPECSYS` at all
(confirmed: zero references to it anywhere in `/opt/karma-1.7.20/source/`)
and its CTYPE dispatch (`packages/wcs/astro.c`) only recognizes axis names
starting `VELO`/`FELO`/`FREQ`, never `VRAD`/`VOPT` -- so a modern-standard
cube shows the raw CTYPE3 string ("VRAD") as its axis label instead of a
computed velocity, and would get RESTFREQ wrong too even if CTYPE were
fixed, since `astro.c` looks up the key `"RESTFREQ"` specifically, never
`RESTFRQ`. `SPECSYS`/`RESTFRQ` are still written alongside the legacy
keywords -- redundant to Karma (which ignores keywords it doesn't look
for), but keeps the header meaningful to modern WCS-Paper-III-only readers
(astropy, DS9, CASA) too.

BMAJ/BMIN/BPA and VELREF added after comparing against NRAO's `gbtgridder`
(github.com/GreenBankObservatory/gbtgridder): its `grid_otf.py` computes and
reports an effective post-smoothing beam size
(`sqrt(beam_fwhm**2 + kernel_fwhm**2)`, quadrature sum of the intrinsic beam
and the smoothing kernel's FWHM -- exact for a Gaussian kernel, a reasonable
estimate otherwise) -- exactly `BMAJ`/`BMIN` in the real gridzilla header,
which this module never wrote at all until now. Its `make_header.py` also
writes the legacy AIPS `VELREF` integer (1=LSR/2=HEL/3=OBS, +256 for radio
convention) alongside `SPECSYS` -- Karma's `astro.c` does read `VELREF` (seen
while investigating the CTYPE3 fix above), so it's written here too, cheap
and harmless even though the real gridzilla reference file we matched
against didn't use it (it relied on the CTYPE3 string alone).
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

_C_KM_S = 299792.458

#: AIPS-convention CTYPE3 frame suffix Karma/kvis actually reads (dispatch is
#: a bare "VELO"/4-char prefix match in astro.c, but the suffix is still the
#: correct/meaningful FITS-legacy label for the frame). No clean single-token
#: legacy equivalent exists for LSRD or BARYCENT -- both predate/postdate the
#: AIPS convention's common usage, so fall back to a bare "VELO"/"FELO" (no
#: suffix) for those rather than guessing at a wrong frame label.
_LEGACY_VELO_SUFFIX = {
    "LSRK": "-LSR",
    "HELIOCEN": "-HEL",
    "TOPOCENT": "-OBS",
}

#: AIPS Memo velocity-frame codes (make_header.py's VELREF, base value before
#: the +256 radio-convention offset). Same gap as _LEGACY_VELO_SUFFIX: LSRD/
#: BARYCENT aren't in the original AIPS memo, left at 0 rather than guessed.
_VELREF_BASE = {
    "LSRK": 1,
    "HELIOCEN": 2,
    "TOPOCENT": 3,
}


@dataclass
class SpectralConfig:
    axis_type: str = "FREQ"  # FREQ | VRAD | VOPT
    rest_freq_mhz: float = 1420.40575
    doppler_frame: str = "LSRK"  # -> SPECSYS keyword


@dataclass
class OutputConfig:
    path: str = "cube.fits"
    bunit: str | None = None  # None -> from the data's UNIT attribute (cli/grid.py)
    bscale: float = 1.0


def write_cube(
    cube: np.ndarray,
    wcs2d: WCS,
    frequency_mhz: np.ndarray,
    spectral_cfg: SpectralConfig,
    output_cfg: OutputConfig,
    beam_fwhm_arcmin: float | None = None,
    kernel_fwhm_arcmin: float | None = None,
    history: list[str] | None = None,
) -> None:
    """Write a (n_channels, ny, nx) cube to a FITS file with a full 3-D WCS.

    beam_fwhm_arcmin/kernel_fwhm_arcmin (from GridderConfig -- not imported
    directly to avoid a grid_writer<->gridder import cycle) are optional only
    for callers that don't have them handy (e.g. tests); when given, BMAJ/
    BMIN are written as the quadrature-sum effective resolution.

    `history`: provenance lines written as HISTORY cards -- the original
    wrote its full parameter block and input file list into every output
    (`MBGridder::FITSheader`, MBGridder.cc:2767-2970); `cli/grid.py` builds
    the equivalent here. Kept as plain strings so library callers can write
    whatever provenance suits them.
    """
    nchan = cube.shape[0]
    if frequency_mhz.shape[0] != nchan:
        msg = "frequency axis length does not match cube"
        raise ValueError(msg)

    w3 = WCS(naxis=3)
    w3.wcs.ctype = [wcs2d.wcs.ctype[0], wcs2d.wcs.ctype[1], "FREQ"]
    w3.wcs.crval = [wcs2d.wcs.crval[0], wcs2d.wcs.crval[1], float(frequency_mhz[0]) * 1e6]
    w3.wcs.crpix = [wcs2d.wcs.crpix[0], wcs2d.wcs.crpix[1], 1.0]

    chan_width_hz = 0.0
    if nchan > 1:
        chan_width_hz = float(frequency_mhz[-1] - frequency_mhz[0]) / (nchan - 1) * 1e6
    w3.wcs.cdelt = [wcs2d.wcs.cdelt[0], wcs2d.wcs.cdelt[1], chan_width_hz]
    w3.wcs.cunit = ["deg", "deg", "Hz"]

    pv = wcs2d.wcs.get_pv()
    if pv:
        w3.wcs.set_pv(pv)
    w3.wcs.lonpole = wcs2d.wcs.lonpole
    w3.wcs.latpole = wcs2d.wcs.latpole
    w3.wcs.set()

    header = w3.to_header()
    header["BUNIT"] = output_cfg.bunit or "Jy/beam"
    header["BSCALE"] = output_cfg.bscale
    header["RESTFRQ"] = spectral_cfg.rest_freq_mhz * 1e6
    header["RESTFREQ"] = spectral_cfg.rest_freq_mhz * 1e6  # legacy spelling -- see module docstring
    header["SPECSYS"] = spectral_cfg.doppler_frame.upper()

    # VELREF is written unconditionally (matching gbtgridder's make_header.py),
    # not only when axis_type requests a velocity axis -- it tells a
    # velocity-aware reader how to derive velocity from RESTFRQ+FREQ even for
    # a plain frequency-axis cube. The +256 (radio convention) applies
    # regardless of axis_type: the VRAD/VOPT branch below always uses the
    # radio-definition formula (a pre-existing simplification -- VOPT's
    # optical-convention formula isn't implemented -- so its FELO-* CTYPE3 is
    # honest about the *frame* but not actually the *convention*; VELREF
    # reflects what's actually computed, not what VOPT's label implies).
    header["VELREF"] = _VELREF_BASE.get(spectral_cfg.doppler_frame.upper(), 0) + 256

    if beam_fwhm_arcmin is not None and kernel_fwhm_arcmin is not None:
        # Effective post-smoothing resolution (gbtgridder's grid_otf.py:
        # final_fwhm = sqrt(beam_fwhm**2 + gauss_fwhm**2), exact for a
        # Gaussian kernel, a reasonable estimate for TOP-HAT/BOX) -- BMAJ/BMIN
        # in the real gridzilla reference header, never written here before.
        # No elongated-beam support in this MVP, so BMAJ=BMIN, BPA=0.
        effective_fwhm_deg = math.hypot(beam_fwhm_arcmin, kernel_fwhm_arcmin) / 60.0
        header["BMAJ"] = effective_fwhm_deg
        header["BMIN"] = effective_fwhm_deg
        header["BPA"] = 0.0

    axis_type = spectral_cfg.axis_type.upper()
    if axis_type != "FREQ":
        v0 = _C_KM_S * 1000.0 * (1.0 - float(frequency_mhz[0]) / spectral_cfg.rest_freq_mhz)
        dv = 0.0
        if nchan > 1:
            v1 = _C_KM_S * 1000.0 * (1.0 - float(frequency_mhz[-1]) / spectral_cfg.rest_freq_mhz)
            dv = (v1 - v0) / (nchan - 1)
        if dv < 0:
            # Radio velocity decreases as frequency increases, and channels
            # are always stored in increasing-frequency order coming out of
            # the gridder, so this is the normal case, not an edge case:
            # left as computed, channel 0 would be the *most positive*
            # velocity. Reverse the channel axis so channel 0 is the most
            # negative velocity instead (the increasing-velocity convention
            # radio astronomers actually expect from a cube).
            cube = cube[::-1]
            v0, dv = v1, -dv
        legacy_prefix = "VELO" if axis_type == "VRAD" else "FELO"
        suffix = _LEGACY_VELO_SUFFIX.get(spectral_cfg.doppler_frame.upper(), "")
        header["CTYPE3"] = legacy_prefix + suffix
        header["CRVAL3"] = v0
        header["CDELT3"] = dv
        header["CUNIT3"] = "m/s"

    for line in history or []:
        header.add_history(line)

    hdu = fits.PrimaryHDU(data=cube.astype(np.float32), header=header)
    hdu.writeto(output_cfg.path, overwrite=True)


def write_counts(
    image: np.ndarray,
    wcs2d: WCS,
    output_path: str,
    bunit: str,
    history: list[str] | None = None,
) -> None:
    """Write a (ny, nx) spatial-only diagnostic map -- gridzilla's
    `spectracounts.fits`/`beamRSS.fits` companion outputs (real examples
    inspected: `/Volumes/MURRIYANG_1/RCrA/Parkes/13mm/mms13_otf/
    h2o.{spectracounts,beamRSS}.fits`). Used for both `Gridder.spectra_counts()`
    (`BUNIT='Spectra'`) and `Gridder.beam_rss()` (`BUNIT='Beam sensitivity'`,
    matching gridzilla's own `BUNIT` strings for each. Unlike gridzilla's
    spectracounts this has no nighttime/daytime split (a multi-night-combining
    feature; not meaningful for a single observing session)."""
    header = wcs2d.to_header()
    header["BUNIT"] = bunit
    for line in history or []:
        header.add_history(line)
    hdu = fits.PrimaryHDU(data=image.astype(np.float32), header=header)
    hdu.writeto(output_path, overwrite=True)
