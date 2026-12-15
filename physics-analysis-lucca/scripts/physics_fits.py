"""Post-process waveform fits with the Segreto lifetime and two-channel models."""

import argparse
import json
import re
import sys

from matplotlib import pyplot as plt
import numpy as np
from scipy.optimize import least_squares

from alpha_model import R as EXCITON_TO_ION_RATIO, T3, lifetime
from field_plots import MODULE_MARKERS, parameters_by_field
from paths import OUT
from plot_style import FIELD_LABEL, field_points, field_scale, use_logbook_style

TAU3_ERROR_US = .020
SEED = 25112026
LIFETIME_NAMES = ('alpha_us_inv', 'beta_us_inv', 'kappa_E_kV_cm')
ALPHA_NAMES = ('alpha_3_exc', 'alpha_3_rec')
PARAMETER_LABELS = {
    'alpha_us_inv': (r'\alpha', r'\mu\mathrm{s}^{-1}'),
    'beta_us_inv': (r'\beta', r'\mu\mathrm{s}^{-1}'),
    'kappa_E_kV_cm': (r'\kappa_E', r'\mathrm{kV/cm}'),
    'alpha_3_exc': (r'\alpha_3^{\rm exc}', ''),
    'alpha_3_rec': (r'\alpha_3^{\rm rec}', ''),
}


def arguments(argv):
    parser = argparse.ArgumentParser(
        usage='%(prog)s --folder_<run-name> [--alphas] [--taw_slow] [--interactive] [--bootstrap N]',
        description='Fit a saved waveform run. Both fits run when neither fit flag is specified.',
    )
    parser.add_argument('--folder', metavar='RUN_NAME', required=True,
                        help='name inside results/waveform-runs (also --folder_<run-name>)')
    parser.add_argument('--alphas', action='store_true', help='fit triplet formation fractions')
    parser.add_argument('--taw_slow', '--tau-slow', action='store_true',
                        help='fit Segreto slow lifetime versus electric field')
    parser.add_argument('--interactive', action='store_true',
                        help='Inspect requested fits in the Minuit editor before export')
    parser.add_argument('--bootstrap', type=int, default=2000, metavar='N',
                        help='number of uncertainty resamples (default 2000)')
    argv = [part for arg in argv for part in
            (('--folder', arg[len('--folder_'):]) if arg.startswith('--folder_') else (arg,))]
    args = parser.parse_args(argv)
    if not re.fullmatch(r'[\w.-]+', args.folder) or args.folder in {'.', '..'}:
        parser.error('provide the exact run folder name')
    if args.bootstrap < 2:
        parser.error('--bootstrap must be at least 2')
    if not args.alphas and not args.taw_slow:
        args.alphas = args.taw_slow = True
    return args


def lifetime_fit(field, slow, error, start=None):
    if len(np.unique(field)) < 4:
        raise ValueError('the lifetime fit requires at least four distinct fields')

    # Fit d = beta/(1+kappa_E), h = kappa_E/(1+kappa_E).
    # Field values are numerical in kV/cm. This also handles a shallow saturation.
    def residual(parameters):
        alpha, d, h = parameters
        return (1 / (alpha + d * field / (h + (1 - h) * field)) - slow) / error

    if start is None:
        start = ([1 / slow[0], .1, .03], [1 / slow[0], .1, .5])
    else:
        start = (start,)
    bounds = ((1e-8, 0, 1e-8), (np.inf, np.inf, 1 - 1e-8))
    results = [least_squares(residual, point, bounds=bounds, max_nfev=300)
               for point in start]
    valid = [fit for fit in results if fit.success and np.isfinite(fit.cost)]
    if not valid:
        raise ValueError('the lifetime minimization failed')
    fit = min(valid, key=lambda candidate: candidate.cost)
    alpha, d, h = fit.x
    return np.array([alpha, d / (1 - h), h / (1 - h)]), fit.x, 2 * fit.cost


def escape_probability(field, rates, tau3):
    """Infer R(E) assuming R(infinity) = 1."""
    alpha, beta, kappa_e = rates
    if tau3 <= 0:
        raise ValueError('the radiative lifetime must be positive')
    ion_rate = alpha - 1 / tau3
    if ion_rate < 0 or ion_rate + beta <= 0:
        raise ValueError('lifetime rates imply an unphysical recombination probability')
    return 1 - (beta / (ion_rate + beta)) * kappa_e / (field + kappa_e)


def excitation_weight(field, rates, tau3):
    recombined = 1 - escape_probability(field, rates, tau3)
    return EXCITON_TO_ION_RATIO / (EXCITON_TO_ION_RATIO + recombined)


def alphas_fit(field, slow, prompt, errors, rates, tau3, start=(.8, .9), *, editor=None):
    weight = excitation_weight(field, rates, tau3)
    if np.ptp(weight) < 1e-8:
        raise ValueError('the two channel fractions cannot be resolved at these fields')
    slow_err, prompt_err, cov = errors

    # Multiply the inverse-prompt residual and its uncertainty by
    # tau3*(1-triplet) to avoid division by zero close to the physical boundary.
    def residual(fractions):
        triplet = weight * fractions[0] + (1 - weight) * fractions[1]
        denom = tau3 * (1 - triplet)
        x = slow_err * triplet
        y = prompt_err * denom / prompt**2
        rho = cov / (slow_err * prompt_err)
        variance = (x + rho * y)**2 + (1 - rho**2) * y**2
        return ((1 / prompt - 1) * denom - slow * triplet) / np.sqrt(variance)

    result = least_squares(residual, start, bounds=(0, 1), max_nfev=500)
    if editor is not None and result.success:
        start = editor(residual, result.x)
        result = least_squares(residual, start, bounds=(0, 1), max_nfev=500)
    if not result.success:
        raise ValueError('the two-fraction minimization failed')
    return result.x, 2 * result.cost


def load_module(folder):
    def load(path):
        with path.open() as stream:
            return json.load(stream)

    records = [load(path) for path in (folder / 'parameters').glob('*kV.json')]
    if not records:
        raise ValueError('no saved per-field waveform parameters')
    data = parameters_by_field(records)
    valid_lifetime = (
        data.valid_minimum.eq(True)
        & np.isfinite(data.field_kV_cm) & data.field_kV_cm.ge(0)
        & np.isfinite(data.tau_slow_us) & data.tau_slow_us.gt(0)
        & np.isfinite(data.tau_slow_us_err) & data.tau_slow_us_err.gt(0)
    )
    data = data.loc[valid_lifetime]
    if data.field_kV_cm.duplicated().any():
        raise ValueError('duplicate electric fields in saved waveform parameters')
    return data, len(records)


def prompt_data(data):
    if 'I_int' in data and data.I_int.notna().any():
        raise ValueError('the two-channel prompt model requires a two-component waveform run')
    columns = ['f_prompt_err', 'tau_slow_f_prompt_cov']
    if not all(column in data for column in columns):
        raise ValueError('missing waveform covariance. Rerun the waveform analysis to export it')
    cov = data.tau_slow_f_prompt_cov
    valid = (
        data.f_prompt.between(0, 1, inclusive='neither')
        & np.isfinite(data.f_prompt_err) & data.f_prompt_err.gt(0)
        & np.isfinite(cov) & cov.abs().lt(data.tau_slow_us_err * data.f_prompt_err)
    )
    selected = data.loc[valid]
    if len(selected) < 3:
        raise ValueError('fewer than three fields have usable joint waveform uncertainties')
    return selected


def summarize(values, samples, names):
    if len(samples) < 2:
        raise ValueError('fewer than two successful uncertainty resamples')
    samples = np.asarray(samples)
    cov = np.atleast_2d(np.cov(samples, rowvar=False))
    low, high = np.quantile(samples, [.16, .84], axis=0)
    parameters = {name: dict(value=value, uncertainty=error, p16=lo, p84=hi)
                  for name, value, error, lo, hi in zip(names, values, np.sqrt(cov.diagonal()),
                                                       low, high)}
    return dict(parameters=parameters, parameter_order=names, covariance=cov.tolist())


def display(value, uncertainty):
    if uncertainty <= 0:
        return f'{value:g} ± {uncertainty:g}'
    exponent = int(np.floor(np.log10(uncertainty)))
    exponent = int(np.floor(np.log10(round(uncertainty, -exponent))))
    decimals = max(0, -exponent)
    return f'{round(value, -exponent):.{decimals}f} ± {uncertainty:.{decimals}f}'


def write_result(path, values, samples, names, chi2, ndof, metadata):
    result = summarize(values, samples, names)
    result.update(metadata, chi2=chi2, ndof=ndof, chi2_ndof=chi2 / ndof,
                  accepted_resamples=len(samples))
    path.write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    for name, estimate in result['parameters'].items():
        print(f"  {name}: {display(estimate['value'], estimate['uncertainty'])}")
    print(f"  chi2/ndof = {chi2:.3g}/{ndof} = {chi2 / ndof:.3g}")
    print(f"  Resamples: {len(samples)}/{metadata['requested_resamples']}")
    return result


def fit_label(module, result):
    chi2, ndof = result['chi2'], result['ndof']
    lines = [rf'{module} fit  $\chi^2/\mathrm{{ndof}} = {chi2:.3g}/{ndof} = {chi2 / ndof:.3g}$']
    for name in result['parameter_order']:
        estimate = result['parameters'][name]
        symbol, unit = PARAMETER_LABELS[name]
        value = display(estimate['value'], estimate['uncertainty']).replace('±', r'\pm')
        if unit:
            value = rf'({value})\,{unit}'
        lines.append(rf'${symbol} = {value}$')
    return '\n'.join(lines)


def inverse_prompt(field, slow, rates, fractions, tau3):
    w = excitation_weight(field, rates, tau3)
    triplet = w * fractions[0] + (1 - w) * fractions[1]
    return 1 + slow * triplet / (tau3 * (1 - triplet))


def edit_with_minuit(module, residual, start, names, bounds, ndof, draw):
    from iminuit import Minuit

    def chi_square(*params):
        pulls = residual(np.asarray(params))
        return float(pulls @ pulls)

    model = Minuit(chi_square, *start, name=names)
    model.errordef = Minuit.LEAST_SQUARES
    model.limits = bounds
    model.migrad()
    if model.valid:
        model.hesse()

    def plot(params):
        ax = plt.gca()
        curve, = draw(ax, params)
        chi2 = chi_square(*params)
        have_errors = (model.valid and model.fmin.has_accurate_covar
                       and np.isclose(chi2, model.fmin.fval, atol=1e-8, rtol=0))
        count = ndof + sum(model.fixed)
        if have_errors:
            estimates = {name: dict(value=value, uncertainty=model.errors[name])
                         for name, value in zip(names, params) if not model.fixed[name]}
            label = fit_label(module, dict(chi2=chi2, ndof=count, parameters=estimates,
                                           parameter_order=estimates))
        else:
            label = rf'{module}  $\chi^2/\mathrm{{ndof}} = {chi2 / count:.3g}$'
        curve.set_label(label)
        ax.legend(loc='best', fontsize=9, frameon=False)

    try:
        model.interactive(plot=plot, raise_on_exception=True)
        return np.asarray(tuple(model.values))
    finally:
        plt.close('all')


def edit_lifetime(module, field, slow, error, start):
    grid = np.linspace(field.min(), field.max(), 250)

    def draw(ax, params):
        ax.errorbar(field, slow, yerr=error, fmt=MODULE_MARKERS.get(module, 'o'),
                    color='#0072B2', ms=4.5, lw=.8, label=module)
        ax.set(xlabel=FIELD_LABEL, ylabel=r'$\tau_{\rm slow}$ ($\mu$s)')
        return ax.plot(grid, lifetime(grid, *params), color='#0072B2', lw=1.5)

    selected = edit_with_minuit(module, lambda params: (lifetime(field, *params) - slow) / error,
                               start, LIFETIME_NAMES, ((1e-8, None), (0, None), (1e-8, None)),
                               len(field) - 3, draw)
    alpha, beta, kappa_e = np.maximum(selected, (1e-8, 0, 1e-8))
    h = np.clip(kappa_e / (1 + kappa_e), 1e-8, 1 - 1e-8)
    return lifetime_fit(field, slow, error, (alpha, beta / (1 + kappa_e), h))


def alpha_editor(module, field, slow, prompt, errors, rates):
    grid = np.linspace(field.min(), field.max(), 250)
    slow_curve = lifetime(grid, *rates)

    def draw(ax, params):
        ax.errorbar(slow, 1 / prompt, xerr=errors[0], yerr=errors[1] / prompt**2,
                    fmt=MODULE_MARKERS.get(module, 'o'), color='#0072B2',
                    ms=4.5, lw=.8, label=module)
        ax.set(xlabel=r'$\tau_{\rm slow}$ ($\mu$s)', ylabel=r'$1/f_{\rm prompt}$')
        with np.errstate(divide='ignore'):
            curve = inverse_prompt(grid, slow_curve, rates, params, T3)
        return ax.plot(slow_curve, curve, color='#0072B2', lw=1.5)

    def edit(residual, start):
        selected = edit_with_minuit(module, residual, start, ALPHA_NAMES,
                                    ((0, 1), (0, 1)), len(field) - 2, draw)
        return np.clip(selected, 0, 1)

    return edit


def save_plot(path, module, field, slow, slow_err, rates, samples, result, alpha_inputs=None):
    grid = np.linspace(field.min(), field.max(), 250)
    slow_curve = lifetime(grid, *rates)
    fig, ax = plt.subplots(figsize=(6.8, 4.4), layout='constrained')
    marker = MODULE_MARKERS.get(module, 'o')
    if alpha_inputs is None:
        ax.errorbar(field, slow, yerr=slow_err, fmt=marker, color='#0072B2',
                    ms=4.5, lw=.8, label=module)
        x_curve = grid
        y_curve = slow_curve
        curves = [lifetime(grid, *sample) for sample in samples]
        ax.set(xlabel=FIELD_LABEL, ylabel=r'$\tau_{\rm slow}$ ($\mu$s)')
    else:
        points, fractions, alpha_samples = alpha_inputs
        norm = field_scale(fig, ax, points.field_kV_cm.max())
        field_points(ax, points.tau_slow_us, 1 / points.f_prompt, points.field_kV_cm,
                     points.tau_slow_us_err, points.f_prompt_err / points.f_prompt**2,
                     marker, norm)

        # Evaluate the band at fixed lifetime, using the central field-to-lifetime mapping.
        x_curve = slow_curve
        y_curve = inverse_prompt(grid, slow_curve, rates, fractions, T3)
        curves = [inverse_prompt(grid, slow_curve, draw_rates, draw_alpha, draw_tau3)
                  for draw_rates, draw_alpha, draw_tau3 in alpha_samples]
        ax.set(xlabel=r'$\tau_{\rm slow}$ ($\mu$s)', ylabel=r'$1/f_{\rm prompt}$')
    low, high = np.quantile(curves, [.16, .84], axis=0)
    ax.fill_between(x_curve, low, high, color='#0072B2', alpha=.17, label='68% resampling band')
    fit_line, = ax.plot(x_curve, y_curve, color='#0072B2', lw=1.5,
                        label=fit_label(module, result))
    handles, _ = ax.get_legend_handles_labels()
    ax.legend(handles=[fit_line, *(handle for handle in handles if handle is not fit_line)],
              loc='best', fontsize=10, frameon=False)
    fig.savefig(path, dpi=200)
    plt.close(fig)


def save_recombination(output, module, field, rates, samples):
    grid = np.unique(np.r_[np.linspace(0, field.max(), 250), field])
    central = escape_probability(grid, rates, T3)
    if len(samples) < 2:
        raise ValueError('fewer than two physical resamples')
    curves = np.array([escape_probability(grid, draw_rates, tau3) for draw_rates, tau3 in samples])
    low, high = np.quantile(curves, [.16, .84], axis=0)
    np.savetxt(output / 'recombination.csv',
               np.column_stack((grid, central, curves.std(axis=0, ddof=1), low, high)),
               delimiter=',', comments='', header='field_kV_cm,R,R_err,R_p16,R_p84')

    fig, ax = plt.subplots(figsize=(6.8, 4.4), layout='constrained')
    ax.plot(grid, central, color='#0072B2', lw=1.5, label=f'{module} inferred curve')
    ax.fill_between(grid, low, high, color='#0072B2', alpha=.17, label='68% resampling band')
    ax.set(xlabel=FIELD_LABEL, ylabel=r'Electron escape fraction $R(E)$')
    ax.legend(loc='best', fontsize=10, frameon=False)
    fig.savefig(output / 'recombination.png', dpi=200)
    plt.close(fig)


def analyze(folder, output, args):
    data, total = load_module(folder)
    print(f'{folder.name}: {len(data)}/{total} fields with slow-lifetime uncertainties')
    field, slow, slow_err = data[['field_kV_cm', 'tau_slow_us', 'tau_slow_us_err']].to_numpy().T
    rates, compact, lifetime_chi2 = lifetime_fit(field, slow, slow_err)
    if args.interactive and args.taw_slow:
        rates, compact, lifetime_chi2 = edit_lifetime(folder.name, field, slow, slow_err, rates)
    alpha_inputs = None
    alpha_failure = None
    if args.alphas:
        try:
            points = prompt_data(data)
            print(f'  Two-fraction fit uses {len(points)}/{len(data)} fields with joint uncertainties')
            selected = data.index.isin(points.index)
            prompt = points.f_prompt.to_numpy()
            errors = (slow_err[selected], points.f_prompt_err.to_numpy(),
                      points.tau_slow_f_prompt_cov.to_numpy())
            editor = None
            if args.interactive:
                editor = alpha_editor(folder.name, field[selected], slow[selected], prompt,
                                      errors, rates)
            fractions, alphas_chi2 = alphas_fit(field[selected], slow[selected], prompt,
                                              errors, rates, T3, editor=editor)
            alpha_inputs = (points, selected, prompt, errors, fractions, alphas_chi2)
        except ValueError as exc:
            alpha_failure = str(exc)
    slow_seed, prompt_seed, tau3_seed = np.random.SeedSequence(SEED).spawn(3)
    slow_rng, prompt_rng, tau3_rng = (np.random.default_rng(seed)
                                    for seed in (slow_seed, prompt_seed, tau3_seed))
    lifetime_samples = []
    recombination_samples = []
    alpha_samples = []
    for tau3 in tau3_rng.normal(T3, TAU3_ERROR_US, args.bootstrap):
        slow_noise = slow_rng.standard_normal(len(field))
        sampled_slow = slow + slow_err * slow_noise
        if np.any(sampled_slow <= 0):
            continue
        try:
            sampled_rates, _, _ = lifetime_fit(field, sampled_slow, slow_err, compact)
        except ValueError:
            continue
        lifetime_samples.append(sampled_rates)
        try:
            escape_probability(0., sampled_rates, tau3)
        except ValueError:
            continue
        recombination_samples.append((sampled_rates, tau3))
        if alpha_inputs is None:
            continue
        _, selected, prompt, errors, fractions, _ = alpha_inputs
        rho = errors[2] / (errors[0] * errors[1])
        sampled_prompt = prompt + errors[1] * (rho * slow_noise[selected]
                         + np.sqrt(1 - rho**2) * prompt_rng.standard_normal(len(prompt)))
        if np.any((sampled_prompt <= 0) | (sampled_prompt >= 1)):
            continue
        try:
            sampled_alpha, _ = alphas_fit(field[selected], sampled_slow[selected],
                                         sampled_prompt, errors, sampled_rates, tau3, fractions)
        except ValueError:
            continue
        alpha_samples.append((sampled_rates, sampled_alpha, tau3))

    output.mkdir(parents=True, exist_ok=True)
    metadata = dict(source=str(folder), requested_resamples=args.bootstrap,
                    assumption='Field measurements are independent conditional on the waveform setup.',
                    lifetime_fields_kV_cm=field.tolist(), saved_fields=total,
                    interactive=args.interactive)
    if args.taw_slow:
        print('  Segreto lifetime fit')
        result = write_result(output / 'tau-slow.json', rates, lifetime_samples, LIFETIME_NAMES,
                              lifetime_chi2, len(field) - 3, metadata)
        save_plot(output / 'tau-slow.png', folder.name, field, slow, slow_err, rates,
                  lifetime_samples, result)
    try:
        save_recombination(output, folder.name, field, rates, recombination_samples)
        print(f'  R(E) resamples: {len(recombination_samples)}/{args.bootstrap}')
    except ValueError as exc:
        print(f'{folder.name}: R(E) unavailable ({exc})', file=sys.stderr)
    if alpha_inputs is not None:
        print('  Two-fraction fit')
        points, selected, _, _, fractions, alphas_chi2 = alpha_inputs
        details = dict(metadata, alpha_fields_kV_cm=field[selected].tolist(),
                       exciton_to_ion_ratio_fixed=EXCITON_TO_ION_RATIO, tau3_us=T3, tau3_error_us=TAU3_ERROR_US,
                       recombination_assumption='R(infinity) = 1; weak triplet-triplet quenching.',
                       sampling='Shared lifetime resample for tau_slow and R(E). Joint Gaussian '
                                'tau_slow and f_prompt in each field. Physical draws retained.')
        try:
            result = write_result(output / 'alphas.json', fractions,
                                  [draw[1] for draw in alpha_samples],
                                  ALPHA_NAMES, alphas_chi2, len(points) - 2, details)
            save_plot(output / 'alphas.png', folder.name, field, slow, slow_err, rates,
                      lifetime_samples, result, (points, fractions, alpha_samples))
        except ValueError as exc:
            alpha_failure = str(exc)
    if alpha_failure:
        raise ValueError(f'two-fraction fit: {alpha_failure}')


def main():
    args = arguments(sys.argv[1:])
    folder = OUT / 'waveform-runs' / args.folder
    modules = sorted(path for path in folder.glob('*/parameters') if path.is_dir())
    if not modules:
        print(f'No saved waveform results at {folder}', file=sys.stderr)
        return 1
    output = folder / 'fit-physics'
    if args.interactive:
        try:
            from PySide6 import QtWidgets
        except ImportError as exc:
            print(f'Interactive mode requires dependencies from HELP ME/requirements-gui.txt ({exc})', file=sys.stderr)
            return 1
        plt.switch_backend('QtAgg')
        app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
        app.setQuitOnLastWindowClosed(True)
    else:
        plt.switch_backend('Agg')
    plt.ioff()
    use_logbook_style()
    failure = False
    for parameters in modules:
        try:
            analyze(parameters.parent, output / parameters.parent.name, args)
        except ValueError as exc:
            failure = True
            print(f'{parameters.parent.name}: {exc}', file=sys.stderr)
    if output.exists():
        print(f'Results: {output}')
    return int(failure)
