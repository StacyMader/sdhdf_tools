"""Beam FWHM per subband, across every receiver this project's raw archival
data spans: UWL (704-4032 MHz), MARS (7881-8905 MHz), 13MM (16000-26000 MHz
nominal).

Looked up by frequency, not band label. Confirmed against real archival data
that `band_SB0`-`band_SB7` labels collide across receivers and mean
different things each time: UWL band_SB0 = 1408 MHz, MARS band_SB0 = 7945
MHz (/Volumes/MURRIYANG_1/RCrA/Parkes/MARS), and 13MM's band_SB0-SB7 are
re-tuned per observation -- one real file
(/Volumes/MURRIYANG_2/tsys/13mm) had band_SB0 at 25116 MHz, nowhere near
another file's band_SB0. A file's actual frequency content
(`astronomy_data/frequency`) is always real and available regardless of
receiver or tuning, so that's the only lookup key `cli/preflight.py::
resolve_beam_params` uses -- see `_representative_frequency_mhz` there.

Only UWL's RF band 2 (1344-2368 MHz, this project's band_SB0-SB7) has a real
measured FWHM (Table 1 of the UWL system description paper, Hobbs et al.).
Every other subband -- UWL RF bands 1/3, all of MARS, all of 13MM -- has no
measured value yet, so this module falls back to the diffraction-limited
theoretical FWHM (1.22 * lambda / D, Parkes' 64m dish) there. Swap in real
measured values as they come to hand -- see project memory.
"""

from __future__ import annotations

import math

_C_M_S = 299792458.0
_PARKES_DIAMETER_M = 64.0


def theoretical_fwhm_arcmin(freq_mhz: float, dish_diameter_m: float = _PARKES_DIAMETER_M) -> float:
    """Diffraction-limited FWHM (arcmin): 1.22 * lambda / D. A rough
    placeholder, not a measured value -- e.g. ~11.0' at 1792 MHz vs the real
    measured 12.0' for UWL band_SB3 (Table 1), about 9% low. Expect
    similar-sized error wherever this module uses it in place of a
    measurement."""
    wavelength_m = _C_M_S / (freq_mhz * 1.0e6)
    fwhm_rad = 1.22 * wavelength_m / dish_diameter_m
    return math.degrees(fwhm_rad) * 60.0


# ---- UWL: 704-4032 MHz, 128 MHz-wide subbands, 26 total (RF bands 1-3) ----

_UWL_START_MHZ = 704.0
_UWL_SUBBAND_WIDTH_MHZ = 128.0

#: Real measured FWHM (Table 1), RF band 2 only -- subband index 5-12, this
#: project's band_SB0-SB7, the only UWL subbands with real archival data so
#: far. Every other index (RF bands 1 and 3) falls back to the theoretical
#: formula in `_uwl_ranges` below.
_UWL_MEASURED_FWHM_BY_INDEX: dict[int, float] = {
    5: 15.0,  # band_SB0, 1344-1472 MHz
    6: 13.8,  # band_SB1, 1472-1600 MHz
    7: 12.0,  # band_SB2, 1600-1728 MHz
    8: 12.0,  # band_SB3, 1728-1856 MHz
    9: 10.8,  # band_SB4, 1856-1984 MHz
    10: 10.8,  # band_SB5, 1984-2112 MHz
    11: 10.2,  # band_SB6, 2112-2240 MHz
    12: 10.8,  # band_SB7, 2240-2368 MHz
}


def _uwl_ranges() -> list[tuple[float, float, float]]:
    ranges = []
    for index in range(26):
        f0 = _UWL_START_MHZ + _UWL_SUBBAND_WIDTH_MHZ * index
        f1 = f0 + _UWL_SUBBAND_WIDTH_MHZ
        center = f0 + _UWL_SUBBAND_WIDTH_MHZ / 2.0
        fwhm = _UWL_MEASURED_FWHM_BY_INDEX.get(index) or theoretical_fwhm_arcmin(center)
        ranges.append((f0, f1, fwhm))
    return ranges


# ---- MARS: 7881-8905 MHz, 8 fixed 128 MHz-wide subbands ----

#: Confirmed against real archival data (/Volumes/MURRIYANG_1/RCrA/Parkes/
#: MARS) -- fixed centers, unlike 13MM. No measured FWHM yet -- theoretical
#: placeholder only.
_MARS_CENTERS_MHZ = [7945.0, 8073.0, 8201.0, 8329.0, 8457.0, 8585.0, 8713.0, 8841.0]


def _mars_ranges() -> list[tuple[float, float, float]]:
    return [(c - 64.0, c + 64.0, theoretical_fwhm_arcmin(c)) for c in _MARS_CENTERS_MHZ]


# ---- 13MM: 16000-26000 MHz nominal, 128 MHz-wide subbands ----

#: Subband labels are re-tuned per observation (unlike UWL/MARS), so there's
#: no fixed set of centers to name -- just a placeholder grid spanning the
#: receiver's whole nominal range, theoretical FWHM throughout. Real tuning
#: boundaries won't line up exactly with this grid, but FWHM varies slowly
#: enough with frequency that a <=128 MHz mismatch is negligible.
_13MM_START_MHZ = 16000.0
_13MM_END_MHZ = 26000.0
_13MM_SUBBAND_WIDTH_MHZ = 128.0


def _13mm_ranges() -> list[tuple[float, float, float]]:
    ranges = []
    f0 = _13MM_START_MHZ
    while f0 < _13MM_END_MHZ:
        f1 = f0 + _13MM_SUBBAND_WIDTH_MHZ
        center = f0 + _13MM_SUBBAND_WIDTH_MHZ / 2.0
        ranges.append((f0, f1, theoretical_fwhm_arcmin(center)))
        f0 = f1
    return ranges


#: Combined lookup table, all three receivers -- safe to merge into one flat
#: list because their frequency ranges don't overlap (UWL tops out at 4032
#: MHz, MARS runs 7881-8905, 13MM starts at 16000), so no receiver-specific
#: gating is needed before searching it.
BEAM_FWHM_BY_FREQ_RANGE_MHZ: list[tuple[float, float, float]] = (
    _uwl_ranges() + _mars_ranges() + _13mm_ranges()
)


def beam_fwhm_for_frequency(freq_mhz: float) -> float | None:
    """The beam FWHM (arcmin) for whichever subband's frequency range
    contains `freq_mhz`, or None if it falls in none of them (outside
    UWL/MARS/13MM's combined coverage, or in one of the two gaps between
    them)."""
    for lo, hi, fwhm in BEAM_FWHM_BY_FREQ_RANGE_MHZ:
        if lo <= freq_mhz < hi:
            return fwhm
    return None
