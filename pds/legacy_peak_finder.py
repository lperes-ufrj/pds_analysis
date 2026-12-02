"""Python port of the current peak finder, ``WaveformAnalyzer::findPeak``.

It reproduces coincidence/coincidence_lib.cpp line by line so that the legacy
finder and the multiple-linear-regression finder (pds/mlr_peak_finder.py) can
be compared on the same waveforms without ROOT.  The C++ function remains the
reference; coincidence/tests/compare_cpp_python.py checks that the two agree
(on waveforms dumped by coincidence/tests/test_mlr_peak_finder.cpp).

Algorithm (all quantities in ADC counts, ticks of 16 ns):

    b       = median(adc[n0:n1])                 noise median, the baseline
    sigma   = sqrt(mean((adc[n0:n1] - mean)^2))  population RMS of the noise region
    h_min   = max(H_adc, k_sigma * sigma)        significance threshold
    S[n]    = mean(adc[max(0, n-5) : min(I, n+6)]) - b
    peak    : S[n] > S[n-1]  and  S[n] >= S[n+1]  and  S[n] >= h_min

where
    adc       raw ADC samples of one waveform (int16), length I = 1024 ticks
    [n0, n1)  "noise" interval of the channel in waveform_intervals.ini, [0, 50)
    H_adc     min_height_adc, default 500 ADC
    k_sigma   min_height_sigma, default 10 (dimensionless)
    S[n]      11-tick moving average minus the baseline (PEAK_SMOOTHING_WINDOW = 10
              gives half-window 5, i.e. samples n-5 .. n+5, truncated at the edges)

The primary peak is the candidate with the largest S; a waveform is rejected
when the primary lies outside the "signal" interval [s0, s1) = [50, 110), or
when the primary is inside and any other candidate lies outside.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

PEAK_SMOOTHING_WINDOW = 10
DEFAULT_MIN_HEIGHT_ADC = 500.0
DEFAULT_MIN_HEIGHT_SIGMA = 10.0


@dataclass
class PeakSearchResult:
    """Same fields as the C++ ``PeakSearchResult``.

    tick       primary peak position (ticks), -1 when nothing was found
    amplitude  primary peak height above the baseline (ADC; smoothed for the
               legacy finder, fitted pulse amplitude for the MLR finder)
    peak_count number of significant peaks
    ticks / amplitudes  all significant peaks (not in the C++ struct)
    """

    found: bool = False
    tick: int = -1
    amplitude: float = 0.0
    peak_count: int = 0
    primary_outside_signal_region: bool = False
    additional_outside_signal_region: bool = False
    ticks: list = field(default_factory=list)
    amplitudes: list = field(default_factory=list)

    @property
    def rejected(self) -> bool:
        """The two peak cuts of evaluateCoin1p0vSelection."""
        return self.primary_outside_signal_region or self.additional_outside_signal_region


def noise_baseline(adc: np.ndarray, noise: tuple[int, int]) -> float:
    """Median of the noise interval; mean of the two middle samples for even counts."""
    return float(np.median(np.asarray(adc[noise[0]:noise[1]], dtype=np.float64)))


def noise_rms(adc: np.ndarray, noise: tuple[int, int]) -> float:
    """Population standard deviation of the raw ADC in the noise interval (ADC)."""
    return float(np.std(np.asarray(adc[noise[0]:noise[1]], dtype=np.float64)))


def smooth(adc: np.ndarray, baseline: float) -> np.ndarray:
    """S[n]: moving average over ticks n-5 .. n+5 (truncated at the edges) minus b."""
    y = np.asarray(adc, dtype=np.float64)
    half = PEAK_SMOOTHING_WINDOW // 2
    csum = np.concatenate(([0.0], np.cumsum(y)))
    n = np.arange(y.size)
    start = np.maximum(n - half, 0)
    stop = np.minimum(n + half + 1, y.size)
    return (csum[stop] - csum[start]) / (stop - start) - baseline


def flag_outside(result: PeakSearchResult, signal: tuple[int, int]) -> PeakSearchResult:
    """Fill the two outside-signal flags from result.tick / result.ticks."""
    def outside(t):
        return t < signal[0] or t >= signal[1]

    result.primary_outside_signal_region = outside(result.tick)
    if not result.primary_outside_signal_region:
        result.additional_outside_signal_region = any(
            t != result.tick and outside(t) for t in result.ticks
        )
    return result


def find_peak(
    adc: np.ndarray,
    noise: tuple[int, int] = (0, 50),
    signal: tuple[int, int] = (50, 110),
    min_height_adc: float = DEFAULT_MIN_HEIGHT_ADC,
    min_height_sigma: float = DEFAULT_MIN_HEIGHT_SIGMA,
) -> PeakSearchResult:
    """Legacy finder; see the module docstring for the definitions."""
    adc = np.asarray(adc)
    result = PeakSearchResult()
    if adc.size < 3:
        return result
    b = noise_baseline(adc, noise)
    h_min = max(min_height_adc, min_height_sigma * noise_rms(adc, noise))
    s = smooth(adc, b)
    mid = s[1:-1]
    is_peak = (mid > s[:-2]) & (mid >= s[2:]) & (mid >= h_min)
    ticks = np.nonzero(is_peak)[0] + 1
    result.peak_count = int(ticks.size)
    if ticks.size == 0:
        return result
    amps = s[ticks]
    k = int(np.argmax(amps))  # first maximum, as std::max_element
    result.found = True
    result.tick = int(ticks[k])
    result.amplitude = float(amps[k])
    result.ticks = ticks.tolist()
    result.amplitudes = amps.tolist()
    return flag_outside(result, signal)
