from __future__ import annotations

import numpy as np
import pytest

from sdhdf_grid.grid.statistics import grid_statistic


@pytest.fixture
def two_channel_stack():
    # 5 contributions, 2 channels: channel 0 = [1..5], channel 1 = 10x that.
    return np.array([[1.0, 10.0], [2.0, 20.0], [3.0, 30.0], [4.0, 40.0], [5.0, 50.0]])


def test_wgtmed_equal_weights_is_median(two_channel_stack):
    result = grid_statistic(two_channel_stack, np.ones(5), "WGTMED")
    assert list(result) == [3.0, 30.0]


def test_mean_equal_weights(two_channel_stack):
    result = grid_statistic(two_channel_stack, np.ones(5), "MEAN")
    assert list(result) == [3.0, 30.0]


def test_sum(two_channel_stack):
    result = grid_statistic(two_channel_stack, np.ones(5), "SUM")
    assert list(result) == [15.0, 150.0]


def test_mean_with_negative_weights():
    """GAUSSBESSEL sidelobe weights are negative and must contribute to the
    MEAN convolution: sum(w*v)/sum(w) with hand-checked mixed-sign weights."""
    values = np.array([[2.0], [4.0]])
    weights = np.array([1.0, -0.25])
    result = grid_statistic(values, weights, "MEAN")
    # (1*2 + (-0.25)*4) / (1 - 0.25) = 1.0 / 0.75
    assert result[0] == pytest.approx(1.0 / 0.75)


def test_nspectra(two_channel_stack):
    result = grid_statistic(two_channel_stack, np.ones(5), "NSPECTRA")
    assert list(result) == [5.0, 5.0]


def test_wgtmed_pulled_toward_heavily_weighted_value(two_channel_stack):
    weights = np.array([1.0, 1.0, 1.0, 1.0, 100.0])
    result = grid_statistic(two_channel_stack, weights, "WGTMED")
    assert list(result) == [5.0, 50.0]


def test_clip_fraction_removes_outlier_for_mean():
    values = np.array([[1.0], [2.0], [3.0], [4.0], [1000.0]])
    weights = np.ones(5)

    unclipped = grid_statistic(values, weights, "MEAN", clip_fraction=0.0)
    clipped = grid_statistic(values, weights, "MEAN", clip_fraction=0.2)

    assert unclipped[0] > 100  # outlier dominates
    assert clipped[0] == pytest.approx(2.5)  # outlier trimmed, mean of [1,2,3,4]


def test_clip_fraction_has_no_effect_on_wgtmed():
    values = np.array([[1.0], [2.0], [3.0], [4.0], [1000.0]])
    weights = np.ones(5)
    unclipped = grid_statistic(values, weights, "WGTMED", clip_fraction=0.0)
    clipped = grid_statistic(values, weights, "WGTMED", clip_fraction=0.4)
    assert unclipped[0] == pytest.approx(clipped[0])
    assert unclipped[0] == pytest.approx(3.0)


def test_nan_flagged_values_excluded():
    values = np.array([[1.0], [np.nan], [3.0]])
    weights = np.ones(3)
    assert grid_statistic(values, weights, "NSPECTRA")[0] == 2.0
    assert grid_statistic(values, weights, "FLAGRATE")[0] == pytest.approx(100.0 / 3.0)
    assert grid_statistic(values, weights, "MEAN")[0] == pytest.approx(2.0)


def test_all_zero_weight_is_nan():
    values = np.array([[1.0], [2.0]])
    weights = np.zeros(2)
    assert np.isnan(grid_statistic(values, weights, "MEAN")[0])
    assert np.isnan(grid_statistic(values, weights, "WGTMED")[0])


def test_unimplemented_statistic_raises():
    with pytest.raises(NotImplementedError):
        grid_statistic(np.array([[1.0]]), np.ones(1), "RMS")
