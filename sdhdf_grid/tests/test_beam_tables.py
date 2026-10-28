"""config/beam_tables.py -- the combined UWL/MARS/13MM frequency-to-FWHM
lookup `cli/preflight.py::resolve_beam_params` uses. Real measured UWL
values (Table 1) and receiver frequency ranges confirmed against real
archival data are asserted verbatim; MARS/13MM/UWL-RF-bands-1&3 have no
measurement yet, so those are checked against the same theoretical formula
they're generated from, not an independent number."""

from __future__ import annotations

import pytest

from sdhdf_grid.config.beam_tables import beam_fwhm_for_frequency, theoretical_fwhm_arcmin


def test_theoretical_fwhm_matches_known_order_of_magnitude():
    # ~11.0' at 1792 MHz vs UWL band_SB3's real measured 12.0' (Table 1) --
    # diffraction limit alone undershoots the real beam, as expected.
    assert theoretical_fwhm_arcmin(1792.0) == pytest.approx(10.97, abs=0.05)


def test_theoretical_fwhm_decreases_with_frequency():
    assert theoretical_fwhm_arcmin(8000.0) < theoretical_fwhm_arcmin(2000.0)


@pytest.mark.parametrize(
    "freq_mhz,expected",
    [
        (1408.0, 15.0),  # band_SB0
        (1536.0, 13.8),  # band_SB1
        (1664.0, 12.0),  # band_SB2
        (1792.0, 12.0),  # band_SB3
        (1920.0, 10.8),  # band_SB4
        (2048.0, 10.8),  # band_SB5
        (2176.0, 10.2),  # band_SB6
        (2304.0, 10.8),  # band_SB7
    ],
)
def test_uwl_rf_band2_measured_values(freq_mhz, expected):
    assert beam_fwhm_for_frequency(freq_mhz) == expected


def test_uwl_rf_bands_1_and_3_fall_back_to_theoretical():
    # 768 MHz (subband 0, RF band 1) has no measured value.
    assert beam_fwhm_for_frequency(768.0) == pytest.approx(theoretical_fwhm_arcmin(768.0))
    # 3968 MHz (subband 25, RF band 3) likewise.
    assert beam_fwhm_for_frequency(3968.0) == pytest.approx(theoretical_fwhm_arcmin(3968.0))


def test_mars_covers_all_eight_given_centers():
    for center in (8841.0, 8713.0, 8585.0, 8457.0, 8329.0, 8201.0, 8073.0, 7945.0):
        assert beam_fwhm_for_frequency(center) == pytest.approx(theoretical_fwhm_arcmin(center))


def test_13mm_spans_16_to_26_ghz():
    for freq_mhz in (16000.0, 20000.0, 25999.0):
        assert beam_fwhm_for_frequency(freq_mhz) == pytest.approx(theoretical_fwhm_arcmin(freq_mhz), rel=0.01)


@pytest.mark.parametrize("freq_mhz", [100.0, 4032.0, 6000.0, 8905.0, 15999.0, 26200.0])
def test_gaps_and_out_of_range_return_none(freq_mhz):
    assert beam_fwhm_for_frequency(freq_mhz) is None
