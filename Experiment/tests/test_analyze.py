"""Peak analysis on signals with known answers."""

import numpy as np
from qc_clock.analysis.analyze import cycles, lags, peak_times


def test_cosine_period_amplitude_and_refined_peaks():
    t = np.arange(0, 120.0001, 0.1)
    period = 24.5
    s = 0.8 * np.cos(2 * np.pi * (t - 3.03) / period)
    rows = cycles(t, s)
    peaks = np.array([r[0] for r in rows])
    np.testing.assert_allclose(peaks, 3.03 + period * np.arange(len(peaks)), atol=2e-3)
    np.testing.assert_allclose([r[1] for r in rows[:-1]], period, atol=2e-3)
    np.testing.assert_allclose([r[2] for r in rows[:-1]], 0.8, atol=1e-3)


def test_small_wiggles_are_not_peaks():
    t = np.arange(0, 48.0001, 0.1)
    s = np.cos(2 * np.pi * t / 24) + 0.02 * np.sin(2 * np.pi * t / 1.5)
    # Edges (0 h, 48 h) are never peaks; the 1.5 h wiggles must not add any.
    np.testing.assert_allclose(peak_times(t, s), [24.0], atol=0.5)  # wiggle moves the true max ~0.3 h


def test_lag_uses_first_later_peak():
    np.testing.assert_allclose(lags(np.array([1.0, 25.0, 49.0]), np.array([8.0, 32.5])), [7.0, 7.5, np.nan])
