"""Pulse finding by multiple linear regression (Schmailzl et al., arXiv:2304.12441).

Python reference implementation of the peak finder that replaces the
smoothed-local-maximum finder of ``WaveformAnalyzer::findPeak``
(pds/legacy_peak_finder.py is the Python port of that one).  The C++ version
used by the coincidence executables is coincidence/mlr_peak_finder.cpp; both
follow the same steps and are cross-checked by coincidence/tests.

Model (paper eqs. 2.6-2.9)
--------------------------
The baseline-subtracted waveform y[n] is described as an offset plus J copies of
one pulse template, each with its own position and amplitude:

    f(n) = x0 + sum_{j=1..J} x_j * p[n - v_j + s]          (0 <= n - v_j + s < K)

    y      waveform, adc[n] - b, n = 0 .. I-1 (ADC); I = 1024 ticks of 16 ns
    b      noise median of the waveform (ADC), as in the legacy finder
    p      pulse template, normalised so that max|p| = 1 (dimensionless), K samples.
           For PD-VD it is the per-channel mean scintillation waveform of the
           selected sample (coincidence/mlr_templates/), K ~ 1030 ticks (the waveform after the rise plus 64 ticks of flat undershoot)
    s      index of the template peak, s = argmax_k |p[k]| (ticks); ~ 30-40
    v_j    position of the peak of pulse j in the waveform (ticks)
    x_j    amplitude of pulse j = its peak height above the offset (ADC)
    x0     residual offset of the waveform after baseline subtraction (ADC), ~ 0

With the positions v fixed, the amplitudes follow from linear least squares,

    x_hat = argmin_x || A x - y ||^2 ,  A = [1, p shifted to v_1, ..., p shifted to v_J]

(A is I x (J+1)), solved here through the normal equations A^T A x = A^T y
(paper eq. 3.1) with a Cholesky factorisation.  y_hat = A x_hat is the fitted
waveform and r = y - y_hat the residual.

Algorithm (paper Fig. 4)
------------------------
    for restart in 1 .. n_restarts:
        Peak detection     z-score detector (paper ref. [15]) on y (first pass)
                           or on the residual r (later passes); new positions
                           closer than min_separation to known ones are ignored
        repeat n_inner times:
            Least squares  amplitudes x_hat for the current positions
            Pulse filter   drop pulses with x_j < max(pulse_filter_adc,
                           pulse_filter_sigma * sigma_noise); noise rarely
                           matches the pulse shape, so its fitted amplitude is small
            Position optimiser  shift each pulse by n_s in [-max_shift, max_shift]
                           to minimise the squared error in a window around it
                           (paper eq. 2.10)
        stop when the residual has no new peak

Detection on the residual is what finds a pile-up pulse sitting on the tail of
the main pulse: once the main pulse is modelled, the pile-up is the only large
structure left in r.

Significant peaks and selection flags
-------------------------------------
A fitted pulse is *significant* when x_j >= h_min, the same threshold as the
legacy finder, h_min = max(min_height_adc, min_height_sigma * sigma_noise).  The
primary peak is the significant pulse with the largest x_j, and the two flags
(primary outside the signal interval, additional significant pulse outside it)
are defined exactly as before, so every executable that consumes
``PeakSearchResult`` is unchanged.  The difference is what "height" means:
legacy = smoothed height above the baseline at a local maximum, which includes
the tail of an earlier pulse; MLR = the pulse's own fitted amplitude.

Deviations from the paper, all needed for 1024-tick PD-VD waveforms
-------------------------------------------------------------------
* z-score detector: the scale is the noise RMS sigma_noise of the waveform
  instead of the moving standard deviation (option adaptive_std restores the
  moving std, floored at sigma_noise).  A structured residual inflates the moving
  std and hides the pulses that the residual pass must find, and with influence
  0 the moving std collapses to zero inside long pulses.  The moving window starts filled with the median of the first
  ``lag`` samples so that pulses inside the first ``lag`` ticks are detectable.
* Position optimiser: besides the paper's version ("paper", eq. 2.10, which
  slides the fitted waveform window over y) a "local" version shifts only pulse
  j while the other pulses stay fixed; that one is not biased by the slope of a
  neighbouring pulse's tail.  Default "local"; see the comparison study.
* Duplicate pulses closer than min_separation ticks are merged (the larger
  amplitude survives) so that A^T A stays positive definite.
"""
from __future__ import annotations

from dataclasses import dataclass, field, asdict
from pathlib import Path

import numpy as np

from pds.legacy_peak_finder import (
    DEFAULT_MIN_HEIGHT_ADC,
    DEFAULT_MIN_HEIGHT_SIGMA,
    PeakSearchResult,
    flag_outside,
    noise_baseline,
    noise_rms,
)

TICK_NS = 16.0  # ns per tick (DAPHNE at 62.5 MHz)


# --------------------------------------------------------------------------- template

@dataclass
class PulseTemplate:
    """Pulse vector p (max|p| = 1) and its peak index s = argmax|p| (ticks)."""

    shape: np.ndarray

    def __post_init__(self):
        p = np.asarray(self.shape, dtype=np.float64)
        if p.ndim != 1 or p.size < 2 or not np.all(np.isfinite(p)):
            raise ValueError("template must be a finite 1D array with at least 2 samples")
        m = np.max(np.abs(p))
        if m <= 0:
            raise ValueError("template is identically zero")
        self.shape = p / m

    @property
    def peak(self) -> int:
        return int(np.argmax(np.abs(self.shape)))

    @property
    def size(self) -> int:
        return int(self.shape.size)

    @classmethod
    def from_mean_waveform(cls, mean: np.ndarray, lead_fraction: float = 0.005,
                           tail_pad: int = 64, tail_average: int = 32) -> "PulseTemplate":
        """Template from a baseline-subtracted mean waveform m[n] (ADC).

        p = m / max(m), cropped to start at the last sample before the peak with
        p < lead_fraction (dimensionless, default 0.005, i.e. 0.5 % of the peak),
        so that the pre-trigger noise is not part of the pulse.  The tail
        (including the undershoot) is kept to the end of the waveform and
        extended by tail_pad ticks (default 64) at the mean of its last
        tail_average ticks (default 32): the undershoot is flat there, and a pulse
        later than the trigger position would otherwise run out of template
        before the end of the waveform.
        """
        m = np.asarray(mean, dtype=np.float64)
        p = m / np.max(m)
        k = int(np.argmax(p))
        below = np.nonzero(p[:k] < lead_fraction)[0]
        start = int(below[-1]) if below.size else 0
        p = p[start:]
        if tail_pad > 0:
            p = np.concatenate((p, np.full(tail_pad, np.mean(p[-tail_average:]))))
        return cls(p)

    def save(self, path: str | Path, comment: str = "") -> None:
        header = "MLR pulse template (arXiv:2304.12441): p normalised to max|p| = 1, one sample per 16 ns tick"
        if comment:
            header += "\n" + comment
        np.savetxt(path, self.shape, fmt="%.8e", header=header)

    @classmethod
    def load(cls, path: str | Path) -> "PulseTemplate":
        return cls(np.loadtxt(path, comments="#", ndmin=1))


# --------------------------------------------------------------------------- configuration

@dataclass
class MLRConfig:
    """Settings; the same keys exist in the [peak_finder] INI section (mlr_ prefix).

    lag                 z-score moving-window length (ticks); 50 = the noise interval
    z_threshold         detection threshold in units of the moving std (dimensionless)
    influence           weight of flagged samples in the moving window, 0..1 (paper [15])
    adaptive_std        use the moving std (floored at the noise RMS) instead of the noise RMS
    pulse_filter_adc    minimum fitted amplitude kept in the model (ADC)
    pulse_filter_sigma  same, in units of the noise RMS; the larger of the two applies
    opt_left/opt_right  optimiser window, ticks before/after the pulse peak; the
                        PD-VD pulses rise in ~30 ticks, so the window covers the edge
    max_shift           largest shift tried by the optimiser (ticks)
    n_restarts          peak-detection passes (first on y, then on the residual)
    n_inner             least-squares / filter / optimiser loops per pass
    min_separation      pulses closer than this are merged (ticks)
    optimizer           "local" (default) or "paper" (eq. 2.10 as published)
    min_height_adc      significance threshold, ADC (legacy default 500)
    min_height_sigma    significance threshold in noise RMS units (legacy default 10)
    """

    lag: int = 50
    z_threshold: float = 5.0
    influence: float = 0.0
    adaptive_std: bool = False
    pulse_filter_adc: float = 50.0
    pulse_filter_sigma: float = 5.0
    opt_left: int = 30
    opt_right: int = 10
    max_shift: int = 6
    n_restarts: int = 3
    n_inner: int = 3
    min_separation: int = 8
    optimizer: str = "local"
    min_height_adc: float = DEFAULT_MIN_HEIGHT_ADC
    min_height_sigma: float = DEFAULT_MIN_HEIGHT_SIGMA

    def as_dict(self) -> dict:
        return asdict(self)


@dataclass
class MLRFit:
    """Full result of one waveform.

    positions   v_j, peak ticks of all pulses kept in the model
    amplitudes  x_j (ADC)
    offset      x0 (ADC)
    model       y_hat (ADC), residual = y - y_hat
    sigma_noise noise RMS used for the thresholds (ADC)
    h_min       significance threshold (ADC)
    """

    positions: np.ndarray
    amplitudes: np.ndarray
    offset: float
    model: np.ndarray
    residual: np.ndarray
    sigma_noise: float
    h_min: float
    n_restarts_used: int = 0
    history: list = field(default_factory=list)

    @property
    def significant(self) -> np.ndarray:
        return self.amplitudes >= self.h_min


# --------------------------------------------------------------------------- building blocks

def zscore_peaks(u: np.ndarray, lag: int, threshold: float, influence: float,
                 std_floor: float, adaptive_std: bool = False) -> list[int]:
    """Robust peak detection with z-scores (Brakel 2014, paper ref. [15]).

    A sample u[i] is flagged when u[i] - mu > threshold * max(sd, std_floor), where
    mu and sd are the mean and standard deviation of the last ``lag`` filtered
    samples; flagged samples enter the window as
    influence * u[i] + (1 - influence) * previous filtered value.  One peak is
    returned per contiguous flagged run: the tick of its maximum.

    u          baseline-subtracted waveform or residual (ADC)
    lag        window length (ticks)
    threshold  z threshold (dimensionless)
    influence  0..1 (dimensionless)
    std_floor  the noise RMS sigma_noise (ADC): sd = sigma_noise by default, or
               max(moving std, sigma_noise) with adaptive_std=True (paper [15]).
               The moving std is inflated by any structure left in the residual
               (e.g. a pile-up pulse under a mis-fitted tail) and then hides
               exactly the pulses the residual pass must find, hence the default.
    """
    u = np.asarray(u, dtype=np.float64)
    n = u.size
    if n == 0:
        return []
    lag = max(1, min(lag, n))
    window = np.full(lag, float(np.median(u[:lag])))
    total = float(window.sum())
    total2 = float(np.dot(window, window))
    head = 0
    flagged = np.zeros(n, dtype=bool)
    prev = window[-1]
    for i in range(n):
        mu = total / lag
        if adaptive_std:
            sd = max(np.sqrt(max(total2 / lag - mu * mu, 0.0)), std_floor)
        else:
            sd = std_floor
        if u[i] - mu > threshold * sd:
            flagged[i] = True
            value = influence * u[i] + (1.0 - influence) * prev
        else:
            value = u[i]
        old = window[head]
        window[head] = value
        head = (head + 1) % lag
        total += value - old
        total2 += value * value - old * old
        prev = value
    peaks = []
    i = 0
    while i < n:
        if flagged[i]:
            j = i
            while j + 1 < n and flagged[j + 1]:
                j += 1
            peaks.append(i + int(np.argmax(u[i:j + 1])))
            i = j + 1
        else:
            i += 1
    return peaks


def design_matrix(n_samples: int, template: PulseTemplate, positions) -> np.ndarray:
    """A (I x (J+1)): column 0 = 1, column j = p with its peak at v_j (paper eq. 2.8)."""
    p, s, k = template.shape, template.peak, template.size
    a = np.zeros((n_samples, len(positions) + 1))
    a[:, 0] = 1.0
    for j, v in enumerate(positions, start=1):
        lo = max(0, v - s)
        hi = min(n_samples, v - s + k)
        if hi > lo:
            a[lo:hi, j] = p[lo - v + s:hi - v + s]
    return a


def solve_amplitudes(y: np.ndarray, template: PulseTemplate, positions):
    """Least-squares x_hat via the normal equations (paper eq. 3.1) and Cholesky.

    Returns (x0, x[1..J], y_hat).  A ridge of 1e-12 * trace(A^T A) / (J+1) keeps
    the factorisation defined if two columns are almost identical.
    """
    a = design_matrix(y.size, template, positions)
    b = a.T @ a
    c = a.T @ y
    b[np.diag_indices_from(b)] += 1e-12 * np.trace(b) / b.shape[0]
    try:
        l_factor = np.linalg.cholesky(b)
        z = np.linalg.solve(l_factor, c)
        x = np.linalg.solve(l_factor.T, z)
    except np.linalg.LinAlgError:
        x = np.linalg.lstsq(a, y, rcond=None)[0]
    return float(x[0]), x[1:].copy(), a @ x


def _shift_order(max_shift: int):
    """0, -1, +1, -2, +2, ...: ties keep the smallest shift."""
    yield 0
    for k in range(1, max_shift + 1):
        yield -k
        yield k


def optimize_positions(y, y_hat, template, positions, amplitudes, cfg: MLRConfig):
    """Pulse-position optimiser (paper section 2.2); amplitudes are not refitted.

    paper: L(n_s) = sum_{i=v-a}^{v+b} (y[i + n_s] - y_hat[i])^2   (eq. 2.10)
    local: L(n_s) = sum_{i in W} (y[i] - y_hat[i] + x_j p_j(i; v) - x_j p_j(i; v + n_s))^2,
           W = [v - a - S, v + b + S], i.e. only pulse j moves

    a = opt_left, b = opt_right (ticks); S = max_shift (ticks); the new position is
    v + argmin L.  Pulses are processed in order with y_hat fixed, as in the paper.
    """
    n = y.size
    p, s, k = template.shape, template.peak, template.size
    out = []
    for v, xj in zip(positions, amplitudes):
        best_shift, best_loss = 0, np.inf
        if cfg.optimizer == "paper":
            lo, hi = max(0, v - cfg.opt_left), min(n - 1, v + cfg.opt_right)
            for ns in _shift_order(cfg.max_shift):
                if lo + ns < 0 or hi + ns > n - 1:
                    continue
                d = y[lo + ns:hi + ns + 1] - y_hat[lo:hi + 1]
                loss = float(np.dot(d, d))
                if loss < best_loss:
                    best_shift, best_loss = ns, loss
        else:
            lo = max(0, v - cfg.opt_left - cfg.max_shift)
            hi = min(n - 1, v + cfg.opt_right + cfg.max_shift)
            idx = np.arange(lo, hi + 1)
            r = y[lo:hi + 1] - y_hat[lo:hi + 1]

            def pulse(at):
                q = idx - at + s
                ok = (q >= 0) & (q < k)
                out_ = np.zeros(idx.size)
                out_[ok] = p[q[ok]]
                return out_

            base = r + xj * pulse(v)
            for ns in _shift_order(cfg.max_shift):
                if not 0 <= v + ns < n:
                    continue
                d = base - xj * pulse(v + ns)
                loss = float(np.dot(d, d))
                if loss < best_loss:
                    best_shift, best_loss = ns, loss
        out.append(int(v + best_shift))
    return out


def merge_close(positions, amplitudes, min_separation: int):
    """Keep one pulse per cluster closer than min_separation ticks (the largest x_j)."""
    order = np.argsort(positions, kind="stable")
    kept_v, kept_x = [], []
    for i in order:
        v, x = int(positions[i]), float(amplitudes[i])
        if kept_v and v - kept_v[-1] < min_separation:
            if x > kept_x[-1]:
                kept_v[-1], kept_x[-1] = v, x
            continue
        kept_v.append(v)
        kept_x.append(x)
    return kept_v, kept_x


# --------------------------------------------------------------------------- driver

def fit_waveform(y: np.ndarray, template: PulseTemplate, sigma_noise: float,
                 cfg: MLRConfig | None = None, keep_history: bool = False) -> MLRFit:
    """Run the algorithm on a baseline-subtracted waveform y (ADC)."""
    cfg = cfg or MLRConfig()
    y = np.asarray(y, dtype=np.float64)
    sigma = float(sigma_noise)
    keep_threshold = max(cfg.pulse_filter_adc, cfg.pulse_filter_sigma * sigma)
    h_min = max(cfg.min_height_adc, cfg.min_height_sigma * sigma)
    history = []

    positions: list[int] = []
    amplitudes = np.zeros(0)
    x0, y_hat = float(np.mean(y)), np.full(y.size, float(np.mean(y)))
    residual = y - y_hat
    used = 0

    def solve_and_filter(pos):
        x0_, x_, yh_ = solve_amplitudes(y, template, pos)
        while pos and np.any(x_ < keep_threshold):
            pos = [v for v, xx in zip(pos, x_) if xx >= keep_threshold]
            x0_, x_, yh_ = solve_amplitudes(y, template, pos)
        return pos, x0_, x_, yh_

    for restart in range(cfg.n_restarts):
        source = y if restart == 0 else residual
        candidates = zscore_peaks(source, cfg.lag, cfg.z_threshold, cfg.influence, sigma,
                                  cfg.adaptive_std)
        new = [c for c in candidates
               if all(abs(c - v) >= cfg.min_separation for v in positions)]
        if not new:
            break
        used = restart + 1
        positions = sorted(positions + new)
        for _ in range(cfg.n_inner):
            positions, x0, amplitudes, y_hat = solve_and_filter(positions)
            if not positions:
                break
            moved = optimize_positions(y, y_hat, template, positions, amplitudes, cfg)
            moved, _ = merge_close(moved, amplitudes, cfg.min_separation)
            if moved == positions:
                break
            positions = sorted(moved)
        positions, x0, amplitudes, y_hat = solve_and_filter(positions)
        residual = y - y_hat
        if keep_history:
            history.append({"restart": restart, "positions": list(positions),
                            "amplitudes": amplitudes.copy(), "model": y_hat.copy()})

    return MLRFit(np.asarray(positions, dtype=int), np.asarray(amplitudes, dtype=float),
                  x0, y_hat, residual, sigma, h_min, used, history)


def find_peak(
    adc: np.ndarray,
    template: PulseTemplate,
    noise: tuple[int, int] = (0, 50),
    signal: tuple[int, int] = (50, 110),
    cfg: MLRConfig | None = None,
    return_fit: bool = False,
):
    """Drop-in equivalent of ``WaveformAnalyzer::findPeak`` with the MLR algorithm.

    adc     raw ADC samples (int16) of one waveform
    noise   noise interval [n0, n1) (ticks) for the baseline b and the RMS sigma
    signal  signal interval [s0, s1) (ticks) for the two outside flags
    """
    cfg = cfg or MLRConfig()
    adc = np.asarray(adc)
    b = noise_baseline(adc, noise)
    sigma = noise_rms(adc, noise)
    fit = fit_waveform(adc.astype(np.float64) - b, template, sigma, cfg)
    result = PeakSearchResult()
    sig = fit.significant
    result.peak_count = int(sig.sum())
    if result.peak_count:
        ticks = fit.positions[sig]
        amps = fit.amplitudes[sig]
        k = int(np.argmax(amps))
        result.found = True
        result.tick = int(ticks[k])
        result.amplitude = float(amps[k])
        result.ticks = ticks.tolist()
        result.amplitudes = amps.tolist()
        flag_outside(result, signal)
    return (result, fit) if return_fit else result


# --------------------------------------------------------------------------- shape recognition

def learn_template(waveforms, initial: PulseTemplate, sigmas, cfg: MLRConfig | None = None,
                   learning_rate: float = 0.2, n_iterations: int = 20,
                   min_amplitude: float | None = None) -> PulseTemplate:
    """Pulse-shape recognition (paper section 2.4).

    For each iteration the finder runs on every waveform with the current
    template; for every significant pulse j the residual segment under the
    template (peak-to-peak aligned) is collected, and the average over the M
    collected pulses is added to p (batch form of the paper's per-pulse update):

        p[k] <- p[k] + eta * (1/M) * sum_j r[v_j - s + k] / x_j ,   then p <- p / max|p|

    r              residual y - y_hat of the waveform holding pulse j (ADC)
    v_j, x_j, s    pulse position (ticks), amplitude (ADC), template peak index (ticks)

    waveforms      baseline-subtracted waveforms (ADC), shape (N, I)
    sigmas         noise RMS per waveform (ADC)
    eta            learning_rate (dimensionless); the paper scales r by eta
                   only, here r is divided by x_j because PD-VD amplitudes span
                   500 - 10000 ADC and the template is dimensionless
    min_amplitude  only pulses with x_j above this update p (ADC; default h_min)
    """
    cfg = cfg or MLRConfig()
    p = initial.shape.copy()
    for _ in range(n_iterations):
        tmpl = PulseTemplate(p)
        s, k = tmpl.peak, tmpl.size
        update = np.zeros(k)
        count = 0
        for y, sigma in zip(waveforms, sigmas):
            fit = fit_waveform(y, tmpl, sigma, cfg)
            thr = fit.h_min if min_amplitude is None else min_amplitude
            for v, x in zip(fit.positions, fit.amplitudes):
                if x < thr:
                    continue
                lo, hi = max(0, v - s), min(y.size, v - s + k)
                update[lo - v + s:hi - v + s] += fit.residual[lo:hi] / x
                count += 1
        if count == 0:
            break
        p = tmpl.shape + learning_rate * update / count
    return PulseTemplate(p)
