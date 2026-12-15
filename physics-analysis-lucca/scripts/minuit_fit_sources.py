import json

import numpy as np
import pandas as pd
from scipy.signal import fftconvolve, lfilter

import fit_math as fit
from paths import INPUTS

TEMPLATE_NAMES = {'lucca': 'Lucca SPE', 'boza': 'Boza SPE', 'waffles': 'Waffles - Large Pulses'}
COVERAGE = json.loads((INPUTS / 'template-coverage.json').read_text())
MODULES = tuple(module for module, data in COVERAGE.items()
                if data['fields'] and TEMPLATE_NAMES.keys() <= data['families'].keys())


ARCHIVED_XMIN_US = .25
FIXED_LIMITS = ((0, None), (0, None), (.025, 4.0))
M6_LIMITS = ((0, 5), (0, 100), (.7, 1.6))


def crop_fit_start(row, waveform, xmin):
    """Trim fit samples and their weights in lockstep, keeping the full waveform."""
    if not np.isfinite(xmin) or not ARCHIVED_XMIN_US <= xmin < row['window_end_us']:
        raise ValueError(f"xmin must be at least {ARCHIVED_XMIN_US:g} µs and smaller than xmax.")
    previous = waveform['mask']
    mask = previous & (waveform['time'] >= xmin)
    if mask.sum() < 6:
        raise ValueError('The selected fit window must contain at least six samples.')
    return (dict(row, window_start_us=xmin),
            dict(waveform, mask=mask, sigma=waveform['sigma'][mask[previous]],
                 tangent_mask=waveform.get('tangent_mask', previous)))


def load_data(module, xmax=None, *, family=None):
    folder = INPUTS / module
    family = family or 'lucca'
    calibration = COVERAGE[module]['families'][family]
    kernel = np.load(folder / calibration['kernel'])
    fields = pd.read_csv(folder / 'fields.csv', dtype={'run': str, 'template_run': str},
                         float_precision='round_trip')
    datasets = {}
    for row in fields.to_dict('records'):
        voltage = row['field_kV']
        with np.load(folder / f'{voltage:g}kV.npz') as stored:
            wave = dict(stored)
        if xmax is not None:
            if not .25 < xmax <= row['window_end_us']:
                raise ValueError(f"{module}: xmax must be between 0.25 and {row['window_end_us']} µs.")
            previous = wave['mask']
            wave['mask'] = previous & (wave['time'] < xmax)
            wave['sigma'] = wave['sigma'][wave['mask'][previous]]
            row['window_end_us'] = xmax
        datasets[voltage] = (
            dict(row, window_start_us=ARCHIVED_XMIN_US, template_family=family,
                 template_label=TEMPLATE_NAMES[family],
                 template_run='99999' if family == 'boza' else calibration['run'],
                 template_arrays=COVERAGE[module]['arrays']), wave, kernel)
    return datasets


def sampled_model(time, kernel, t0, tau_fast, Aslow, Afast, tau_slow, *, Aint=0., tau_int=1.):
    delay = time - t0
    active = delay >= 0
    light = np.zeros_like(time)
    light[active] = Aslow*np.exp(-delay[active]/tau_slow) + Afast*np.exp(-delay[active]/tau_fast)
    if Aint:
        light[active] += Aint * np.exp(-delay[active] / tau_int)
    source = light.reshape((1,) * (kernel.ndim - 1) + (-1,))
    return fftconvolve(kernel, source, axes=-1)[..., :len(time)] * (time[1] - time[0])


def bin_average_model(time, kernel, t0, tau_fast, Aslow, Afast, tau_slow, *, Aint=0., tau_int=1.):
    """Average the same discrete-SPE convolution over each acquisition bin."""
    dt = time[1] - time[0]
    start = np.maximum(time - t0 - dt / 2, 0.)
    stop = np.maximum(time - t0 + dt / 2, 0.)
    width = stop - start

    def average(tau):
        return (tau / dt) * np.exp(-start / tau) * (-np.expm1(-width / tau))

    light = Aslow * average(tau_slow) + Afast * average(tau_fast)
    if Aint:
        light += Aint * average(tau_int)
    return fftconvolve(kernel, light, axes=-1)[..., :len(time)] * dt


def continuous_model(kernel):
    """Integrate the exponential against a piecewise-linear template."""
    dt = fit.DT
    slopes = np.diff(kernel, axis=-1) / dt

    def fold(lag, tau):
        elapsed = np.clip(lag, 0, (kernel.shape[-1] - 1) * dt)
        index = np.minimum((elapsed / dt).astype(int), kernel.shape[-1] - 2)
        phase = elapsed - index * dt
        full_weight = -tau * np.expm1(-dt / tau)
        steps = full_weight * kernel[..., :-1] + tau * (dt - full_weight) * slopes
        history = np.concatenate([np.zeros((*kernel.shape[:-1], 1)), lfilter(
            [1.0], [1.0, -np.exp(-dt / tau)], steps, axis=-1)], axis=-1)
        partial_weight = -tau * np.expm1(-phase / tau)
        return (np.exp(-phase / tau) * history[..., index]
                + partial_weight * kernel[..., index]
                + tau * (phase - partial_weight) * slopes[..., index])

    def model(time, t0, Aslow, Afast, tau_slow):
        lag = time - t0
        return Aslow * fold(lag, tau_slow) + Afast * fold(lag, fit.FAST)

    return model

