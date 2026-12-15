"""Export fitted observables and field dependence for a waveform run."""

import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from matplotlib.ticker import AutoMinorLocator

FIELD = 'Electric field (kV/cm)'
LIFETIME = r'$\tau_{\rm slow}$ (µs)'
PARAMETERS = {
    't0': ('t0_us', r'$t_0$ (µs)', 1),
    'Aslow': ('Aslow', r'$A_{\rm slow}$', 1),
    'Afast': ('Afast', r'$A_{\rm fast}$', 1),
    'tau_slow': ('tau_slow_us', LIFETIME, 1),
    'tau_fast': ('tau_fast_ns', r'$\tau_{\rm fast}$ (ns)', 1000),
    'tau_rise': ('tau_rise_ns', r'$\tau_{\rm rise}$ (ns)', 1000),
    'Aint': ('Aint', r'$A_I$', 1),
    'C': ('C', 'Baseline C (normalized amplitude)', 1),
    'tau_int': ('tau_int_ns', r'$\tau_I$ (ns)', 1000),
}
MODULE_MARKERS = dict(zip(('C1','C2','C4','M5','M6','M7','M8'), ('D','v','P','s','X','^','o')))


def emission_area_width(lifetime, rise, formation_factor=False):
    if formation_factor:
        return lifetime**2 / (lifetime + rise)
    return lifetime - rise


def integral_uncertainties(record, values, components, integrals):
    covariance = record.get('parameter_covariance')
    if not covariance:
        return {}
    names = covariance['names']
    rise = values.get('tau_rise', 0.)
    formation = record.get('rise_model') == 'formation-factor'
    jacobian = np.zeros((len(components), len(names)))
    for i, (amplitude, lifetime) in enumerate(components.values()):
        amp, tau = values[amplitude], values[lifetime]
        if formation:
            d_lifetime = amp * tau * (tau + 2 * rise) / (tau + rise)**2
            d_rise = -amp * (tau / (tau + rise))**2
        else:
            d_lifetime, d_rise = amp, -amp
        derivatives = {amplitude: emission_area_width(tau, rise, formation),
                       lifetime: d_lifetime, 'tau_rise': d_rise}
        jacobian[i] = [derivatives.get(name, 0.) for name in names]
    parameter_matrix = np.asarray(covariance['matrix'])
    matrix = jacobian @ parameter_matrix @ jacobian.T
    errors = {key + '_err': np.sqrt(max(matrix[i, i], 0.)) for i, key in enumerate(components)}
    errors['I_fast_slow_cov'] = matrix[0, 1]
    total = sum(integrals)
    if total > 0:
        gradient = np.full(len(components), -integrals[0] / total**2)
        gradient[0] += 1 / total
        errors['f_prompt_err'] = np.sqrt(max(gradient @ matrix @ gradient, 0.))
        if 'tau_slow' in names:
            slow_row = parameter_matrix[names.index('tau_slow')]
            errors['tau_slow_f_prompt_cov'] = slow_row @ jacobian.T @ gradient
    return errors


def add_integral_difference(data):
    data['I_diff'] = np.nan
    data['I_diff_err'] = np.nan
    zero = data.loc[data.field_kV_cm.eq(0)]
    if len(zero) != 1:
        return
    reference = zero.iloc[0]
    fast0, slow0 = reference.I_fast, reference.I_slow
    if fast0 <= 0 or slow0 <= 0:
        return
    data['I_diff'] = data.I_slow / slow0 - data.I_fast / fast0
    if 'I_fast_slow_cov' in data:
        # The zero-field normalization is shared. Per-field fits are treated as
        # independent conditional on the template and the shared onset.
        fast_derivative = data.I_fast / fast0**2
        slow_derivative = -data.I_slow / slow0**2
        field_var = ((data.I_fast_err / fast0)**2 + (data.I_slow_err / slow0)**2
                     - 2 * data.I_fast_slow_cov / (fast0 * slow0))
        ref_var = ((fast_derivative * reference.I_fast_err)**2 + (slow_derivative * reference.I_slow_err)**2
                   + 2 * fast_derivative * slow_derivative * reference.I_fast_slow_cov)
        data['I_diff_err'] = np.sqrt((field_var + ref_var).clip(lower=0))
    data.loc[zero.index, 'I_diff_err'] = 0.


def parameters_by_field(records):
    rows = []
    for record in records:
        values = {**record['parameters'], 't0': record['t0_us'], 'tau_fast': record['tau_fast_us']}
        errors = record['parameter_errors']
        row = {name: record[name] for name in
               ('module', 'voltage_kV', 'field_kV_cm', 'chi2', 'ndof', 'valid_minimum')}
        for name, (column, _, scale) in PARAMETERS.items():
            if name not in values:
                continue
            row[column] = values[name] * scale
            row[column + '_err'] = errors.get(name, np.nan) * scale
        components = {'I_fast': ('Afast', 'tau_fast'), 'I_slow': ('Aslow', 'tau_slow')}
        if 'Aint' in values:
            components['I_int'] = ('Aint', 'tau_int')
        formation = record.get('rise_model') == 'formation-factor'
        if formation:
            row['rise_model'] = record['rise_model']
        integrals = [values[amplitude] * emission_area_width(
            values[lifetime], values.get('tau_rise', 0.), formation)
            for amplitude, lifetime in components.values()]
        row.update(zip(components, integrals))
        total = sum(integrals)
        row['f_prompt'] = integrals[0] / total if total > 0 else np.nan
        row.update(integral_uncertainties(record, values, components, integrals))
        rows.append(row)
    data = pd.DataFrame(rows).sort_values('field_kV_cm')
    add_integral_difference(data)
    return data


def field_points(ax, data, column, *, marker='o', color='#0072B2', label=None):
    ax.plot(data.field_kV_cm, data[column], marker, ls='none', color=color, ms=4.5, label=label)
    errors = data.get(column + '_err')
    if errors is not None:
        measured = errors.notna() & data[column].notna()
        if measured.any():
            ax.errorbar(data.loc[measured, 'field_kV_cm'], data.loc[measured, column],
                        yerr=errors[measured], fmt='none', ecolor=color, lw=.8, capsize=2)


def save_field_plot(ax, folder, name, ylabel):
    ax.set(xlabel=FIELD, ylabel=ylabel)
    ax.tick_params(labelsize=9)
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_minor_locator(AutoMinorLocator())
    ax.figure.savefig(folder / f'{name}-vs-field.png', dpi=175)
    plt.close(ax.figure)


def export_light_observables(folder, data):
    """Plot the prompt fraction and the fitted component integrals."""
    if 'f_prompt' in data:
        _, ax = plt.subplots(figsize=(6.4, 4.0), layout='constrained')
        field_points(ax, data, 'f_prompt')
        save_field_plot(ax, folder, 'fprompt', r'$f_{\rm prompt}$')

    components = (
        ('I_fast', r'$I_{\rm fast}$', 'o', '#D55E00'),
        ('I_slow', r'$I_{\rm slow}$', 's', '#0072B2'),
        ('I_int', r'$I_I$', '^', '#009E73'),
    )
    available = [item for item in components if item[0] in data]
    if available:
        _, ax = plt.subplots(figsize=(6.4, 4.0), layout='constrained')
        for column, label, marker, color in available:
            if 'tau_rise_ns' in data:
                part = column.split('_')[1]
                if 'rise_model' in data and data.rise_model.eq('formation-factor').all():
                    label += rf'$ = A_{{\rm {part}}}\tau_{{\rm {part}}}^2/(\tau_{{\rm {part}}}+\tau_{{\rm rise}})$'
                else:
                    label += rf'$ = A_{{\rm {part}}}(\tau_{{\rm {part}}}-\tau_{{\rm rise}})$'
            field_points(ax, data, column, marker=marker, color=color, label=label)
        ax.legend(frameon=False)
        save_field_plot(ax, folder, 'integrals', 'Integral (norm. amp. × µs)')


def export_parameters(folder, data):
    data.to_csv(folder / 'by-electric-field.csv', index=False)
    for name, (column, label, _) in PARAMETERS.items():
        if column not in data:
            continue
        _, ax = plt.subplots(figsize=(6.4, 4.0), layout='constrained')
        field_points(ax, data, column)
        save_field_plot(ax, folder, name, label)
    export_light_observables(folder, data)


def inverse_plot(ax, series, max_field, *, compact=False, show_legend=True, colorbar=True):
    norm = Normalize(0, max_field if max_field > 0 else 1.)
    has_positive = False
    for label, data in series.items():
        positive = np.isfinite(data.f_prompt) & (data.f_prompt > 0)
        has_positive |= positive.any()
        points = data.loc[positive]
        x, y = points.tau_slow_us, 1 / points.f_prompt
        for axis, errors in [('xerr', points.get('tau_slow_us_err')),
                             ('yerr', points.get('f_prompt_err'))]:
            if errors is not None:
                if axis == 'yerr':
                    errors = errors / points.f_prompt**2
                measured = np.isfinite(errors)
                if measured.any():
                    ax.errorbar(x[measured], y[measured], **{axis: errors[measured]},
                                fmt='none', ecolor='.45', alpha=.55, lw=.8, capsize=2, zorder=1)
        ax.scatter(x, y, c=points.field_kV_cm, cmap='cividis', norm=norm,
                   marker=MODULE_MARKERS.get(label, 'o'), label=label,
                   s=29, edgecolors='.18', linewidths=.55, zorder=2)
    ax.set(xlabel=LIFETIME, ylabel=r'$1/f_{\rm prompt}$')
    if not has_positive:
        ax.text(.5, .5, 'No positive prompt fractions', transform=ax.transAxes, ha='center')
    if show_legend and len(series) > 1:
        ax.legend(ncols=min(len(series), 4), fontsize=8, frameon=False)
    if not colorbar:
        return
    cb = ax.figure.colorbar(ScalarMappable(norm=norm, cmap='cividis'), ax=ax,
                            label=r'$E$ (kV/cm)' if compact else FIELD, pad=.035)
    cb.ax.tick_params(labelsize=8 if compact else 9)
    cb.ax.yaxis.label.set_size(9 if compact else 11)


def export_inverse(target, modules, *, max_field=None):
    if max_field is None:
        max_field = max(data.field_kV_cm.max() for data in modules.values())
    fig, ax = plt.subplots(figsize=(7.0, 4.6), layout='constrained')
    inverse_plot(ax, modules, max_field)
    fig.savefig(target.with_suffix('.png'), dpi=180)
    plt.close(fig)
