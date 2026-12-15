"""Profile a common onset across the fields, using the existing waveform models."""

from functools import lru_cache, partial

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.signal import find_peaks

from minuit_fit_sources import FIXED_LIMITS, M6_LIMITS, bin_average_model, continuous_model, fit, sampled_model

SHAPE = ('Aslow', 'Afast', 'tau_slow')


def shape_limits(row):
    return M6_LIMITS if row['module'] == 'M6' else FIXED_LIMITS


def onset_limits(row):
    center = row['t0']
    if row.get('timing_method') == 'continuous':
        center = row['old_t0'] - row['kernel_pre_slope_ticks'] * fit.DT
    center = row.get('tangent_reference_us', center)
    return center - 7 * fit.DT, min(center + 7 * fit.DT, row['window_end_us'] - 4 * fit.DT)


def predictor(row, waveform, kernel):
    if 'bin_average' not in row and row.get('timing_method') == 'continuous':
        return partial(continuous_model(kernel), waveform['time'])
    time = waveform['time']
    evaluate = bin_average_model if row.get('bin_average') else sampled_model

    def model(t0, Aslow, Afast, tau_slow, tau_fast=row['tau_fast'], *, Aint=0., tau_int=1.):
        return evaluate(time, kernel, t0, tau_fast, Aslow, Afast, tau_slow, Aint=Aint, tau_int=tau_int)

    return model


def local_minima(grid, objective):
    """Evaluate endpoints and refine all minima resolved by the grid."""
    values = [objective(value) for value in grid]
    candidates = list(zip(values, grid))
    for i in range(1, len(grid) - 1):
        if values[i] <= values[i-1] and values[i] <= values[i+1] and (
                values[i] < values[i-1] or values[i] < values[i+1]):
            opt = minimize_scalar(objective, bounds=(grid[i-1], grid[i+1]),
                                  method='bounded', options={'xatol': 1e-7})
            candidates.append((opt.fun, opt.x))
    return min(candidates)[1]


def profile_field(row, waveform, kernel):
    """For one onset, fit both amplitudes and the slow lifetime at this field."""
    model = predictor(row, waveform, kernel)
    sigma, mask = waveform['sigma'], waveform['mask']
    if not np.all(np.isfinite(sigma) & (sigma > 0)):
        raise ValueError('The chosen window contains points without usable fit weights.')
    target = waveform['observed'][mask] / sigma
    limits = shape_limits(row)
    max_slow, max_fast = (hi if hi is not None else np.inf for _, hi in limits[:2])
    tau_grid = np.geomspace(*limits[2], 35)

    def profile(t0):
        fast = model(t0, 0., 1., 1.)[mask] / sigma

        @lru_cache(maxsize=None)
        def at_tau(tau):
            slow = model(t0, 1., 0., tau)[mask] / sigma
            chi, Aslow, Afast = fit.solution(slow, fast, target)
            if Aslow <= max_slow and Afast <= max_fast:
                return chi, Aslow, Afast

            # The bounded minimum lies on at least one upper face when
            # the nonnegative solution violates the upper bounds.
            candidates = []
            if np.isfinite(max_slow):
                a = np.clip(fast @ (target - max_slow*slow) / (fast @ fast), 0, max_fast)
                candidates.append((max_slow, a))
            if np.isfinite(max_fast):
                a = np.clip(slow @ (target - max_fast*fast) / (slow @ slow), 0, max_slow)
                candidates.append((a, max_fast))
            return min((float(np.linalg.norm(target - a*slow - b*fast)**2), a, b)
                       for a, b in candidates)

        tau = local_minima(tau_grid, lambda value: at_tau(value)[0])
        chi, As, Af = at_tau(tau)
        at_tau.cache_clear()
        return chi, (As, Af, tau)

    return profile


def tangent_scan(datasets):
    """Use the M7 three-point rising-edge tangent for each field's reference."""
    prepared = {}
    for hv,(row,w,k) in datasets.items():
        time,signal=w['time'],w['observed']
        reference_mask = w.get('tangent_mask', w['mask'])
        t,y=time[reference_mask],signal[reference_mask]
        peaks,_=find_peaks(y,prominence=.05*y.max())
        if not len(peaks) or not np.any(time<.75):
            raise ValueError(f'{hv:g} kV: missing peak or pedestal for tangent.')
        peak=peaks[np.argmax(y[peaks])]
        if peak<2:
            raise ValueError(f'{hv:g} kV: insufficient rising-edge samples.')
        i=1+np.argmax(np.gradient(y,t)[1:peak])
        sl=slice(i-1,i+2)
        m,b=np.polyfit(t[sl]-t[i],y[sl],1)
        if m<=0:
            raise ValueError(f'{hv:g} kV: rising-edge tangent must have positive slope.')
        reference=t[i]+(np.median(signal[time<.75])-b)/m
        prepared[hv]=(dict(row,t0=reference,tangent_reference_us=reference),w,k)
    return common_onset(prepared)


def common_onset(datasets):
    """Minimize the sum of per-field profiled chi-squares at a shared t0."""
    profiles = [profile_field(*dataset) for dataset in datasets.values()]
    rows = [row for row, _, _ in datasets.values()]
    bounds = [onset_limits(row) for row in rows]
    lower = max(lo for lo, _ in bounds)
    upper = min(hi for _, hi in bounds)
    if lower >= upper:
        raise ValueError('The onset search ranges of these fields do not overlap.')

    @lru_cache(maxsize=None)
    def evaluate(t0):
        return [profile(t0) for profile in profiles]

    def objective(t0):
        return sum(chi for chi, _ in evaluate(t0))

    if rows[0].get('bin_average'):
        # Include the kinks at acquisition-bin edges and resolve the interior.
        ticks = np.arange(np.floor(4*lower/fit.DT), np.ceil(4*upper/fit.DT)+1)
        grid = np.unique(np.clip(ticks * fit.DT / 4, lower, upper))
        t0 = local_minima(grid, objective)
    elif 'bin_average' not in rows[0] and rows[0].get('timing_method') == 'continuous':
        grid = np.linspace(lower, upper, int(np.ceil((upper-lower)/fit.DT)) + 1)
        t0 = local_minima(grid, objective)
    else:
        time = next(iter(datasets.values()))[1]['time']
        # One representative per onset bin. Keep the archive's median
        # phase since shifts within a bin can be absorbed by the amplitudes.
        phases = [time[np.searchsorted(time, row['t0'])] - row['t0'] for row in rows]
        candidates = time - float(np.median(phases))
        grid = candidates[(candidates >= lower) & (candidates <= upper)]
        if not len(grid):
            raise ValueError('No sampled onset lies in the common search range.')
        t0 = min(grid, key=objective)

    result = {}
    for (hv, (row, waveform, kernel)), (_, params) in zip(datasets.items(), evaluate(t0)):
        result[hv] = (dict(row, t0=float(t0), **dict(zip(SHAPE, params))), waveform, kernel)
    return float(t0), objective(t0), result
