"""Polarization-combination tests -- written for the review fix of the
all-pol nanmean bug: real INSPECTA/SDHDF products carry npol=4 (AA, BB,
Re(AB), Im(AB)) and the cross terms must never enter an intensity average
(the original combined exactly A and B, pksgridzilla.cc:1264-1271)."""

from __future__ import annotations

import numpy as np
import pytest

from sdhdf_grid.grid.gridder import _combine_pols


def _four_pol(nchan=4):
    """AA=10, BB=12, Re(AB)=-0.5, Im(AB)=0.1 -- shaped like real calibrated
    UWL data (per-pol means ~[16.7, 18.3, -0.5, -0.0] Jy on 0407-658)."""
    spectra = np.stack(
        [
            np.full(nchan, 10.0),
            np.full(nchan, 12.0),
            np.full(nchan, -0.5),
            np.full(nchan, 0.1),
        ]
    )
    flagged = np.zeros(spectra.shape, dtype=bool)
    return spectra, flagged


def test_a_and_b_uses_first_two_pols_only():
    spectra, flagged = _four_pol()
    combined, all_flagged = _combine_pols(spectra, flagged, "A&B")
    # (10+12)/2, NOT (10+12-0.5+0.1)/4 = 5.4 -- the cross terms stay out.
    assert np.allclose(combined, 11.0)
    assert not all_flagged.any()


def test_a_plus_b_alias_matches_a_and_b():
    spectra, flagged = _four_pol()
    a_and_b, _ = _combine_pols(spectra, flagged, "A&B")
    a_plus_b, _ = _combine_pols(spectra, flagged, "A+B")
    assert np.array_equal(a_and_b, a_plus_b)


def test_two_pol_data_unchanged_by_fix():
    spectra = np.stack([np.full(3, 4.0), np.full(3, 6.0)])
    flagged = np.zeros(spectra.shape, dtype=bool)
    combined, _ = _combine_pols(spectra, flagged, "A&B")
    assert np.allclose(combined, 5.0)


def test_single_pol_modes():
    spectra, flagged = _four_pol()
    a, _ = _combine_pols(spectra, flagged, "A")
    b, _ = _combine_pols(spectra, flagged, "B")
    assert np.allclose(a, 10.0)
    assert np.allclose(b, 12.0)


def test_flagged_a_falls_back_to_b_in_a_and_b():
    spectra, flagged = _four_pol(nchan=3)
    flagged[0, 1] = True  # A flagged in channel 1
    combined, all_flagged = _combine_pols(spectra, flagged, "A&B")
    assert combined[1] == pytest.approx(12.0)  # B alone
    assert combined[0] == pytest.approx(11.0)
    assert not all_flagged[1]  # B still valid there


def test_both_pols_flagged_marks_channel_flagged_regardless_of_cross_terms():
    spectra, flagged = _four_pol(nchan=3)
    flagged[0, 2] = True
    flagged[1, 2] = True  # A and B both flagged; cross terms unflagged
    combined, all_flagged = _combine_pols(spectra, flagged, "A&B")
    assert np.isnan(combined[2])
    assert all_flagged[2]


def test_unknown_pol_mode_raises():
    spectra, flagged = _four_pol()
    with pytest.raises(ValueError, match="pol_mode"):
        _combine_pols(spectra, flagged, "STOKES-I")


def test_two_pol_mode_on_single_pol_data_raises():
    spectra = np.full((1, 3), 5.0)
    flagged = np.zeros(spectra.shape, dtype=bool)
    with pytest.raises(ValueError, match="at least 2"):
        _combine_pols(spectra, flagged, "A&B")
    with pytest.raises(ValueError, match="at least 2"):
        _combine_pols(spectra, flagged, "B")
    a, _ = _combine_pols(spectra, flagged, "A")  # A alone is fine
    assert np.allclose(a, 5.0)
