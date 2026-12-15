"""Save an interactive waveform fit and its zero/mid-field HESSE diagnostics."""

import json

import numpy as np
import pandas as pd

from fit_math import DT


PARAMETER_LABELS = {
    't0': r'$t_0$',
    'Aslow': r'$A_{\rm slow}$',
    'Afast': r'$A_{\rm fast}$',
    'tau_fast': r'$\tau_{\rm fast}$',
    'tau_slow': r'$\tau_{\rm slow}$',
    'Aint': r'$A_I$',
    'tau_rise': r'$\tau_{\rm rise}$',
    'C': r'$C$',
    'tau_int': r'$\tau_I$',
}


RISE_LEGEND = (
    r'$I_{\rm fast}=A_{\rm fast}(\tau_{\rm fast}-\tau_{\rm rise})$',
    r'$I_{\rm slow}=A_{\rm slow}(\tau_{\rm slow}-\tau_{\rm rise})$',
    r'$f_{\rm prompt}=I_{\rm fast}/(I_{\rm fast}+I_{\rm slow})$',
)


FORMATION_LEGEND = (
    r'$I_{\rm fast}=A_{\rm fast}\tau_{\rm fast}^2/(\tau_{\rm fast}+\tau_{\rm rise})$',
    r'$I_{\rm slow}=A_{\rm slow}\tau_{\rm slow}^2/(\tau_{\rm slow}+\tau_{\rm rise})$',
    RISE_LEGEND[-1],
)


def fit_uncertainties(row, fit):
    """Only report HESSE errors from a usable covariance at the current minimum."""
    singular = 't0' in fit.parameters and not fit.fixed['t0'] and not row['bin_average']
    usable = (fit.valid and fit.accurate and fit.covariance is not None
              and fit.fmin.has_posdef_covar and not fit.fmin.has_made_posdef_covar
              and not singular)
    return {name: float(fit.errors[name]) for name in fit.parameters
            if usable and not fit.fixed[name] and np.isfinite(fit.errors[name]) and fit.errors[name] > 0}


def fit_legend(row, fit, values, title='Convolved fit'):
    values = np.asarray(list(values))
    at_minimum = np.array_equal(values, np.array(list(fit.values)))
    errors = fit_uncertainties(row, fit) if at_minimum else {}
    params = dict(zip(fit.parameters, values))
    chi2, ndof = fit.fcn(values), int(fit.ndof)
    ratio = f'{chi2/ndof:.2f} ({chi2:.2f}/{ndof})' if ndof > 0 else 'unavailable'
    lines = [title, rf'$\chi^2$/ndof = {ratio}']
    labels = PARAMETER_LABELS
    if 'custom_names' in row:
        labels = {k:v for k,v in labels.items() if k in params or k in ('t0','tau_fast')}
        for name in row['custom_names']:
            labels.setdefault(name,name)
    for name, symbol in labels.items():
        if name not in params and name not in row:
            continue
        value = params[name] if name in params else row[name]
        unit, scale = {'t0': (' µs', 1), 'tau_slow': (' µs', 1),
                       'tau_rise': (' ns', 1000), 'tau_fast': (' ns', 1000), 'tau_int': (' ns', 1000)}.get(name, ('', 1))
        value *= scale
        if name in errors:
            err = errors[name] * scale
            place = -int(np.floor(np.log10(err)))
            rounded = round(err, place)
            places = max(0, -int(np.floor(np.log10(rounded))))
            entry = f'{round(value, place):.{places}f} ± {rounded:.{places}f}{unit}'
        elif name not in params or fit.fixed[name]:
            entry = f'{value:.5g}{unit} (fixed)'
        else:
            entry = f'{value:.5g}{unit} (error unavailable)'
        lines.append(f'{symbol} = {entry}')
    if row.get('rising'):
        if at_minimum and not fit.valid:
            lines.append('Invalid minimum')
        lines.extend(FORMATION_LEGEND)
    return '\n'.join(lines)


def save_waveform(folder, row, waveform, model, fit, *, x_scale, y_scale):
    from matplotlib import pyplot as plt
    from matplotlib.ticker import AutoMinorLocator

    time = waveform['time']
    observed = waveform['observed']
    mask = waveform['mask']
    prediction = model(*fit.values)
    residual = observed - prediction
    sigma = np.full_like(time, np.nan)
    sigma[mask] = waveform['sigma']
    chi2 = fit.fcn(fit.values)
    stem = f"{row['field_kV']:g}kV"
    for name in ('waveforms', 'residuals', 'parameters'):
        (folder / name).mkdir(exist_ok=True)
    pd.DataFrame({
        'time_us': time, 'waveform': observed, 'fit': prediction,
        'residual': residual, 'sigma': sigma, 'pull': residual / sigma,
        'used_in_fit': mask,
    }).to_csv(folder / 'residuals' / f'{stem}.csv', index=False)

    errors = fit_uncertainties(row, fit)
    names = list(errors)
    metadata = {
        'module': row['module'], 'voltage_kV': row['field_kV'],
        'template_family': row.get('template_family'), 'template_run': row.get('template_run'),
        'template_arrays': row.get('template_arrays'),
        'field_kV_cm': row['efield_kVcm'], 'xmin_us': row.get('window_start_us', .25),
        'xmax_us': row['window_end_us'],
        't0_us': fit.values['t0'] if 't0' in fit.parameters else row['t0'],
        'tau_fast_us': fit.values['tau_fast'] if 'tau_fast' in fit.parameters else row['tau_fast'],
        **({'baseline': True} if row.get('fit_baseline') else {}),
        **({'rising': True, 'rise_model': 'formation-factor'} if row.get('rising') else {}),
        'parameters': dict(zip(fit.parameters, fit.values)),
        'parameter_errors': errors,
        'parameter_covariance': {'names': names, 'matrix': [[fit.covariance[x, y] for y in names]
                                                          for x in names]} if names else None,
        'chi2': chi2, 'ndof': int(mask.sum()) - fit.nfit, 'valid_minimum': bool(fit.valid),
    }
    (folder / 'parameters' / f'{stem}.json').write_text(json.dumps(metadata, indent=2) + '\n')

    fig, (ax, pull_ax) = plt.subplots(
        2, 1, sharex=True, figsize=(7.2, 5.2), height_ratios=(2.2, 1), layout='constrained')
    visible = (time >= .75) & (time <= row['window_end_us'] + .15)
    ax.plot(time[visible], observed[visible], '.', color='.2', ms=3, label='Mean waveform')
    fit_visible = mask & visible
    if y_scale == 'log' and not row.get('fit_baseline'):
        first_light = metadata['t0_us'] - (DT / 2 if row['bin_average'] else 0.)
        fit_visible &= time > first_light
    ax.plot(time[fit_visible], prediction[fit_visible], color='#D55E00', lw=1.4, label=fit_legend(row, fit, fit.values))
    ax.set(ylabel='Normalized amplitude', xlim=(.75, row['window_end_us'] + .15))
    if y_scale == 'log':
        ax.set_yscale('log', nonpositive='mask')
        ax.set_ylim(bottom=1e-2)
    if row.get('rising'):
        fig.set_size_inches(9.2, 5.2)
        ax.legend(loc='upper left', bbox_to_anchor=(1, 1), fontsize=8)
    else:
        ax.legend(loc='lower right', fontsize=8)
    ax.text(.03, .08, f"{row['module']} · {row['efield_kVcm']:.3f} kV/cm",
            transform=ax.transAxes)
    pull_ax.axhline(0, color='.4', lw=.8)
    pull_mask = mask & visible
    pull_ax.plot(time[pull_mask], residual[pull_mask] / sigma[pull_mask], '.', color='#0072B2', ms=3)
    pull_ax.set(xlabel=r'Time ($\mu$s)', ylabel=r'Residual / $\sigma$')
    pull_ax.set_xscale(x_scale)
    pull_ax.yaxis.set_minor_locator(AutoMinorLocator())
    fig.savefig(folder / 'waveforms' / f'{stem}.png', dpi=165)
    plt.close(fig)
    return metadata


def plot_correlations(folder, entries):
    """Render the field pair from saved or newly calculated covariance rows."""
    from matplotlib import pyplot as plt
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize

    labels = dict(t0=r'$t_0$', Aslow=r'$A_s$', Afast=r'$A_f$',
                  tau_slow=r'$\tau_s$', tau_fast=r'$\tau_f$', tau_rise=r'$\tau_{r}$', Aint=r'$A_I$', tau_int=r'$\tau_I$')
    fig, (left, right, cax) = plt.subplots(
        1, 3, figsize=(8.8, 4.1), layout='constrained',
        gridspec_kw={'width_ratios': [1, 1, .055]})
    fig.get_layout_engine().set(wspace=.10)
    scale = ScalarMappable(norm=Normalize(-1, 1), cmap='RdBu_r')
    groups = [(entries[entries.voltage_kV == 0], 'Zero field'),
              (entries[entries.voltage_kV != 0], 'Mid field')]
    for ax, (group, title) in zip((left, right), groups):
        message = 'Field not fitted'
        if not group.empty:
            field = group.field_kV_cm.iloc[0]
            title = f'{title}  ·  {field:.3f} kV/cm'
            matrix_rows = group[group.status == 'HESSE']
            if not matrix_rows.empty:
                names = matrix_rows.row.drop_duplicates().tolist()
                matrix = matrix_rows.pivot(index='row', columns='column', values='rho').loc[names, names].to_numpy()
                ax.imshow(matrix, cmap=scale.cmap, norm=scale.norm)
                ticks = np.arange(len(names))
                symbols = [labels.get(name,name) for name in names]
                ax.set_xticks(ticks, symbols, fontsize=10)
                ax.set_yticks(ticks, symbols, fontsize=10)
                ax.tick_params(which='both', length=0, pad=5)
                for (i, j), value in np.ndenumerate(matrix):
                    color = 'white' if np.dot(scale.to_rgba(value)[:3], [.2126, .7152, .0722]) < .48 else '.1'
                    ax.text(j, i, f'{value:+.2f}', ha='center', va='center', color=color, fontsize=10)
                ax.set_title(title, fontsize=11, pad=9)
                continue
            message = group.status.iloc[0].replace(' Free sub-bin onset', '\nFree sub-bin onset')
        ax.set(xticks=[], yticks=[], aspect='equal', facecolor='.96')
        ax.set_title(title, fontsize=11, pad=9)
        ax.text(.5, .5, message, ha='center', va='center', fontsize=10, transform=ax.transAxes)

    bar = fig.colorbar(scale, cax=cax, ticks=[-1, -.5, 0, .5, 1])
    bar.set_label(r'$\rho$', fontsize=11, labelpad=6)
    bar.ax.tick_params(labelsize=9)
    fig.savefig(folder / 'correlations.png', dpi=180)
    return fig


def save_correlations(folder, completed, midpoint):
    nonzero = [hv for hv in completed if hv != 0]
    middle = min(nonzero, key=lambda hv: abs(completed[hv][0]['efield_kVcm'] - midpoint), default=None)
    entries = []
    for hv in (0, middle):
        if hv not in completed:
            continue
        row, fit = completed[hv]
        entry = {'voltage_kV': hv, 'field_kV_cm': row['efield_kVcm']}
        free = [name for name in fit.parameters if not fit.fixed[name]]
        matrix = None
        if 't0' in free and not row['bin_average']:
            message = 'Singular Hessian Free sub-bin onset'
        else:
            fit.hesse()
            message = 'HESSE covariance unavailable'
            if fit.valid and fit.accurate and fit.covariance is not None:
                rho = fit.covariance.correlation()
                matrix = np.array([[rho[x, y] for y in free] for x in free])
                if not matrix.size or not np.isfinite(matrix).all() or np.linalg.eigvalsh(matrix).min() <= 0:
                    matrix = None
        if matrix is None:
            entries.append(dict(entry, status=message))
        else:
            for (i, j), value in np.ndenumerate(matrix):
                entries.append(dict(entry, row=free[i], column=free[j], rho=value, status='HESSE'))
    data = pd.DataFrame(entries, columns=['voltage_kV', 'field_kV_cm', 'row', 'column', 'rho', 'status'])
    data.to_csv(folder / 'correlations.csv', index=False)
    return plot_correlations(folder, data)
