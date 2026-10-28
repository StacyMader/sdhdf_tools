"""Map-frame conversion of dump positions (io.records.map_positions)."""

import astropy.units as u
import numpy as np
import pytest
from astropy.coordinates import SkyCoord

from sdhdf_grid.io.records import map_positions


def test_equatorial_is_unchanged():
    ra, dec = np.array([10.0, 359.9]), np.array([-30.0, 5.0])
    lng, lat = map_positions(ra, dec, "EQUATORIAL")
    assert np.array_equal(lng, ra) and np.array_equal(lat, dec)


def test_galactic_matches_astropy():
    ra, dec = np.array([266.41684, 285.46]), np.array([-29.00781, -36.958])
    lng, lat = map_positions(ra, dec, "GALACTIC")
    gal = SkyCoord(ra * u.deg, dec * u.deg, frame="icrs").galactic
    assert np.allclose(lng, gal.l.degree) and np.allclose(lat, gal.b.degree)
    assert lng[0] == pytest.approx(359.944, abs=1e-3)  # Sgr A*, l wraps near 0


def test_azel_zero_parallactic_angle():
    # q = 0: elevation along +Dec, cross-elevation along -RA (pyspot para())
    lng, lat = map_positions(np.array([100.0 + 0.1 / np.cos(np.radians(-40.0)), 100.0]),
                             np.array([-40.0, -39.9]), "AZ-EL", np.array([0.0, 0.0]), (100.0, -40.0))
    assert lng[0] == pytest.approx(360.0 - 0.1) and lat[0] == pytest.approx(0.0, abs=1e-12)
    assert lng[1] == pytest.approx(0.0, abs=1e-12) and lat[1] == pytest.approx(0.1)


def test_azel_rotation_preserves_offset_and_wraps_ra():
    q = np.array([0.0, 37.0, -120.0])
    ra = np.array([359.95, 359.95, 359.95])  # 0.1 deg west of the centre, across RA 0
    dec = np.zeros(3)
    lng, lat = map_positions(ra, dec, "AZ-EL", q, (0.05, 0.0))
    x = (lng + 180.0) % 360.0 - 180.0
    assert np.allclose(np.hypot(x, lat), 0.1)


def test_azel_needs_centre_and_parallactic_angle():
    with pytest.raises(ValueError, match="offset_centre"):
        map_positions(np.array([1.0]), np.array([1.0]), "AZ-EL", np.array([0.0]))
    with pytest.raises(ValueError, match="parallactic"):
        map_positions(np.array([1.0]), np.array([1.0]), "AZ-EL", np.array([np.nan]), (1.0, 1.0))


def test_unsupported_frame_is_refused():
    with pytest.raises(ValueError, match="only converted"):
        map_positions(np.array([1.0]), np.array([1.0]), "ECLIPTIC")
