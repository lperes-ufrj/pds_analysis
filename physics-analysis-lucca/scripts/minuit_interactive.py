#!/usr/bin/env python3
"""Fit waveforms for one field or a full module scan."""

import argparse
from tempfile import TemporaryDirectory
from functools import partial
from pathlib import Path
import shlex
import sys

from iminuit import Minuit
import numpy as np

from minuit_fit_sources import COVERAGE, MODULES, TEMPLATE_NAMES, fit, load_data, crop_fit_start
from minuit_onset import SHAPE, common_onset, tangent_scan, onset_limits, predictor, shape_limits
from run_output import publish_run


def baseline_from_pretrigger(waveform):
    """Estimate the pedestal and its standard error from the full pre-trigger."""
    observed = waveform['observed']
    pretrigger = observed[(waveform['time'] < .75) & np.isfinite(observed)]
    if pretrigger.size < 2:
        raise ValueError('--baseline requires at least two finite pre-trigger samples (t < 0.75 µs).')
    mean = float(pretrigger.mean())
    sem = float(pretrigger.std(ddof=1) / np.sqrt(pretrigger.size))
    return mean, sem


def build_minuit(row, waveform, kernel, onset_mode=None):
    mask = waveform['mask']
    y = waveform['observed'][mask]
    sigma = waveform['sigma']
    if not np.all(np.isfinite(sigma) & (sigma > 0)):
        raise ValueError('The chosen window contains points without usable fit weights.')

    model = predictor(row, waveform, kernel)
    free = onset_mode == 'free' or (onset_mode is None and row.get('timing_method') == 'continuous')
    names, limits = SHAPE, shape_limits(row)
    if free:
        names = ('t0', *names)
        limits = (onset_limits(row), *limits)
    else:
        model = partial(model, row['t0'])

    rising = row.get('rising', False)
    free_fast = row.get('tau_fast_free', False)
    if free_fast:
        names = (*names, 'tau_fast')
        limits = (*limits, (1e-6, .1 if rising else None))
    intermediate = row.get('intermediate', False)
    starts = dict(row)
    if intermediate:
        base_model = model
        names = (*names, 'Aint', 'tau_int')
        upper = shape_limits(row)[2][1]
        lower = 1e-6 if free_fast else row['tau_fast']
        limits = (*limits, (0., None), (lower, upper))
        if row['tau_fast'] >= upper:
            raise ValueError('The fast lifetime must be below the allowed slow lifetime.')
        slow_seed = row['tau_slow']
        if slow_seed <= row['tau_fast']:
            slow_seed = (row['tau_fast'] + upper) / 2
        int_seed = .365  # µs
        if not row['tau_fast'] < int_seed < slow_seed:
            int_seed = np.sqrt(row['tau_fast'] * slow_seed)
        starts.update(tau_slow=slow_seed, Aint=max(.1 * row['Afast'] * row['tau_fast'] / int_seed, .01),
                      tau_int=int_seed)
        def model(*params):
            return base_model(*params[:-2], Aint=params[-2], tau_int=params[-1])

    if rising:
        # Fold exp(-u/tau) * (1 - exp(-u/tau_rise)) using the same analytic bins.
        base_model = model
        names = (*names, 'tau_rise')
        fast_index = names.index('tau_fast') if free_fast else None
        slow_index = names.index('tau_slow')
        limits = (*limits, (1e-9, .1))
        starts['tau_rise'] = .001

        def model(*params):
            rise = params[-1]
            fast = params[fast_index] if free_fast else row['tau_fast']
            slow = params[slow_index]
            effective_fast = fast * rise / (fast + rise)
            effective_slow = slow * rise / (slow + rise)
            base_params = params[:-1]
            correction = (*base_params[:slow_index], effective_slow, effective_fast)
            return base_model(*base_params) - base_model(*correction)

    if intermediate:
        slow_index = names.index('tau_slow')
        fast_index = names.index('tau_fast') if free_fast else None

    if row.get('fit_baseline'):
        # Add the residual pedestal in normalized detector units, after SPE folding.
        emission_response = model
        names = (*names, 'C')
        mean, sem = baseline_from_pretrigger(waveform)
        starts['C'] = mean
        bounds = (mean - 3 * sem, mean + 3 * sem)
        limits = (*limits, bounds if bounds[0] < bounds[1] else (None, None))
        def model(*params):
            return emission_response(*params[:-1]) + params[-1]

    def cost(*params):
        if rising:
            fast = params[fast_index] if free_fast else row['tau_fast']
            if not fast < params[slow_index]:
                return np.inf
        if intermediate:
            tau_fast = params[fast_index] if free_fast else row['tau_fast']
            if not tau_fast < params[names.index('tau_int')] < params[slow_index]:
                return np.inf
        res = (y - model(*params)[mask]) / sigma
        return float(res @ res)

    cost.ndata = len(y)
    m = Minuit(cost, *(starts[name] for name in names), name=names)
    m.errordef = Minuit.LEAST_SQUARES
    m.limits = limits
    if row.get('fit_baseline'):
        if bounds[0] == bounds[1]:
            m.fixed['C'] = True
        else:
            m.errors['C'] = sem
    for name in names:
        if name == 'C':
            continue
        error = row.get(f'{name}_err', np.nan)
        if name == 't0' and row.get('timing_method') != 'continuous':
            error = fit.DT
        m.errors[name] = error if np.isfinite(error) and error > 0 else max(1e-5, .01 * m.values[name])
    m.strategy = 2
    m.tol = .001
    return m, model


def minimize_fit(minuit):
    minuit.migrad()
    minuit.hesse()
    if not minuit.valid:
        minuit.simplex()
        minuit.migrad()
        minuit.hesse()


def plot_callback(row, waveform, model, *, fit_result, x_scale, y_scale):
    from fit_export import fit_legend
    from field_plots import emission_area_width
    from matplotlib import pyplot as plt

    time = waveform['time']
    y = waveform['observed']
    mask = waveform['mask']
    xmin = row.get('window_start_us', .25)
    xmax = row['window_end_us']
    visible = (time >= .75) & (time <= xmax + .15)
    used = mask & visible

    def show(params):
        ax = plt.gca()
        prediction = model(*params)
        ax.plot(time[visible], y[visible], '.-', color='.17', lw=.8, ms=3,
                label='Mean waveform')
        ax.plot(time[used], prediction[used], color='#D55E00', lw=1.45,
                label=fit_legend(row, fit_result, params))
        if xmin >= .75:
            ax.axvline(xmin, color='.45', lw=.9, ls=':', label=r'$x_{\min}$')
        ax.axvline(xmax, color='.45', lw=.9, ls='--', label=r'$x_{\max}$')
        ax.set(xlim=(.75, xmax+.15), xlabel=r'Time ($\mu$s)',
               ylabel='Normalized amplitude')
        ax.set_xscale(x_scale)
        if y_scale == 'log':
            ax.set_yscale('log', nonpositive='mask')
            ax.set_ylim(bottom=1e-1)
        else:
            ax.set_yscale('linear')
        if row.get('rising'):
            ax.legend(loc='upper left', bbox_to_anchor=(1,1), fontsize=8)
            ax.figure.subplots_adjust(right=.64)
        else:
            ax.legend(loc='upper right' if y_scale == 'linear' else 'lower right', fontsize=8)
        values = dict(zip(fit_result.parameters, params))
        rise = values.get('tau_rise', 0.)
        slow = values['Aslow'] * emission_area_width(values['tau_slow'], rise, row.get('rising'))
        fast = values['Afast'] * emission_area_width(values.get('tau_fast', row['tau_fast']), rise, row.get('rising'))
        total = slow + fast + values.get('Aint', 0.) * values.get('tau_int', 0.)
        label = f"{row['module']}  ·  {row['efield_kVcm']:.3f} kV/cm  ·  {row['template_label']}"
        prompt = rf'$f_{{\rm prompt}} = {fast/total:.4f}$' if total > 0 else r'$f_{\rm prompt}$ unavailable'
        ax.text(.97, .06, f'{label}\n{prompt}', transform=ax.transAxes, ha='right', va='bottom')

    return show


def open_fit(m, plot, in_sequence):
    if not in_sequence:
        m.interactive(plot=plot)
        return False

    from PySide6 import QtCore, QtWidgets

    app = QtWidgets.QApplication.instance()
    stopped = False

    class StopButtonFilter(QtCore.QObject):
        def eventFilter(self, window, event):
            if (event.type() == QtCore.QEvent.Type.Show
                    and isinstance(window, QtWidgets.QWidget) and window.isWindow()
                    and window.windowTitle() == 'iminuit'
                    and window.findChild(QtWidgets.QPushButton, 'stopFitSequence') is None):
                self.add_stop_button(window)
            return False

        def add_stop_button(self, window):
            button = QtWidgets.QPushButton('Stop sequence', window)
            button.setObjectName('stopFitSequence')

            def stop():
                nonlocal stopped
                stopped = True
                window.close()

            button.clicked.connect(stop)
            layout = window.layout()
            controls = layout.itemAt(layout.count() - 1).layout()
            (controls or layout).addWidget(button)
            button.show()

    filter_ = StopButtonFilter()
    app.installEventFilter(filter_)
    try:
        m.interactive(plot=plot)
    finally:
        app.removeEventFilter(filter_)
    return stopped


def field_summary(module, series, data, total_fields, max_field):
    from matplotlib import pyplot as plt
    from matplotlib.ticker import AutoMinorLocator
    from field_plots import field_points, inverse_plot

    fig, axes = plt.subplots(3, 2, figsize=(11.2, 8.4), layout='constrained')
    fig.canvas.manager.set_window_title(f'{module} · {series} · {len(data)}/{total_fields} fields')
    ax_tau, ax_prompt, ax_diff, ax_correlation, ax_integrals, ax_amplitudes = axes.flat
    field_label = r'$E$ (kV/cm)'
    panels = ((ax_tau, 'tau_slow_us', r'$\tau_{\rm slow}$ (µs)'),
              (ax_prompt, 'f_prompt', r'$f_{\rm prompt}$'),
              (ax_diff, 'I_diff', r'$I_{\rm diff}$'))
    for ax, column, ylabel in panels:
        field_points(ax, data, column)
        ax.set(xlabel=field_label, ylabel=ylabel)
    if not data.I_diff.notna().any():
        ax_diff.text(.5, .5, 'Undefined zero-field normalization',
                     ha='center', va='center', transform=ax_diff.transAxes)

    inverse_plot(ax_correlation, {module: data}, max_field, compact=True)
    components = (
        (ax_integrals, ('I_fast', 'I_slow', 'I_int'), 'Integral (norm. amp. × µs)', 'I'),
        (ax_amplitudes, ('Afast', 'Aslow', 'Aint'), 'Normalized amplitude', 'A'),
    )
    for ax, columns, ylabel, symbol in components:
        for column, subscript, marker, color in zip(columns, ('fast', 'slow', 'I'),
                                                    ('o', 's', '^'), ('#D55E00', '#0072B2', '#009E73')):
            if column in data:
                field_points(ax, data, column, marker=marker, color=color,
                             label=rf'${symbol}_{{\rm {subscript}}}$')
        ax.set(xlabel=field_label, ylabel=ylabel)
        ax.legend(frameon=False)
    for ax in axes.flat:
        ax.xaxis.label.set_size(10)
        ax.yaxis.label.set_size(10)
        ax.tick_params(labelsize=8)
        ax.xaxis.set_minor_locator(AutoMinorLocator())
        ax.yaxis.set_minor_locator(AutoMinorLocator())
    return fig


def print_run_configuration(args, datasets, voltages):
    """Report the arguments and the effective settings before opening Qt."""
    row = datasets[voltages[0]][0]
    onset = {
        None: 'Free t0 in each field (default)',
        'scan': 'Shared t0 from archived references',
        'scan2': 'Shared t0 from rising-edge tangents',
        'free': 'Free t0 in each field',
    }[args.onset_mode]
    binning = 'Bin center' if args.bin_average is False else 'Bin average'
    if args.bin_average is None:
        binning += ' (default)'
    selection = f'{len(voltages)} fields' if args.field_kv is None else f'{voltages[0]:g} kV'
    if not args.all_fields and args.field_kv is None:
        selection += ' (default)'
    bounds = sorted({datasets[hv][0]['window_end_us'] for hv in voltages})
    xmax = ', '.join(f'{bound:g}' for bound in bounds) + ' µs'
    if args.xmax is None:
        xmax += ' (archived)'
    print(f"\nWaveform fit · {row['module']}")
    flags = sys.argv[1:]
    if args.module is not None:
        flags.remove(args.module)
    settings = (
        ('Flags', shlex.join(flags) if flags else '(none)'),
        ('Fields', selection),
        ('Template', f"{row['template_label']} · {row['template_run']}"),
        ('SiPM arrays', ', '.join(map(str, row['template_arrays']))),
        ('Sampling', binning),
        ('Onset', onset),
        ('Components', 'Fast, slow with shared rise' if args.rising else 'Fast, intermediate, slow' if args.intermediate else 'Fast, slow'),
        *([('Baseline', 'Post-convolution C bounded by pre-trigger mean ± 3 SEM')] if args.baseline else []),
        ('x_min', 'Initial fitted t0' if args.xmin_t0 else f"{row['window_start_us']:g} µs"),
        ('x_max', xmax),
        ('tau_fast', f"{1000 * row['tau_fast']:g} ns (seed, free)" if row['tau_fast_free']
         else f"{1000 * row['tau_fast']:g} ns (fixed)"),
        ('Time axis', args.x_scale.title() if args.x_scale else 'Linear (default)'),
        ('Amplitude axis', args.y_scale.title() if args.y_scale else 'Log (default)'),
    )
    for name, value in settings:
        print(f'  {name:<15} {value}')
    print(flush=True)


def print_template_catalog():
    for family in ('lucca', 'waffles', 'boza'):
        print(f'-> {TEMPLATE_NAMES[family]}')
        for module in MODULES:
            coverage = COVERAGE[module]
            arrays = ', '.join(map(str, coverage['arrays']))
            print(f"  {module}: {coverage['fields']} fields, SiPM arrays {arrays}")
        print()


def parse_fast_lifetime(parser, argv):
    """Accept a free or fixed fast lifetime using the --taw_fast-* spelling."""
    matches = [flag for flag in argv if flag.startswith('--taw_fast-')]
    if len(matches) > 1:
        parser.error('Choose one --taw_fast-<ns> or --taw_fast-free option.')
    if not matches:
        return argv, None, False
    flag = matches[0]
    value = flag.removeprefix('--taw_fast-')
    if value == 'free':
        return [arg for arg in argv if arg != flag], None, True
    try:
        ns = float(value)
    except ValueError:
        parser.error('Use --taw_fast-<positive ns> or --taw_fast-free.')
    if not np.isfinite(ns) or ns <= 0 or ns * 1e-3 == 0:
        parser.error('The fixed fast lifetime must be finite and positive.')
    return [arg for arg in argv if arg != flag], ns * 1e-3, False


def run_configuration(args, modules, *, interactive, argv):
    """Record the command line and the resolved settings for a run."""
    return {
        'argv': list(argv), 'mode': 'interactive' if interactive else 'batch',
        'modules': list(modules), 'all_modules': set(modules) == set(MODULES),
        'field_kv': args.field_kv, 'template': args.family or 'lucca',
        'binning': 'center' if args.bin_average is False else 'average',
        't0_mode': args.onset_mode or 'free',
        'xmin': 't0' if args.xmin is None else args.xmin,
        'xmax_us': args.xmax,
        'tau_fast': 'free' if args.tau_fast_free else (
            6 if args.tau_fast is None else args.tau_fast * 1000),
        'intermediate': args.intermediate,
        **({'baseline': True, 'baseline_method': 'pretrigger-3sem'} if args.baseline else {}),
        **({'rising': True, 'rise_model': 'formation-factor'} if args.rising else {}),
        'xscale': args.x_scale or 'linear', 'yscale': args.y_scale or 'log',
    }


def main():

    parser = argparse.ArgumentParser(
        description=__doc__, epilog='Fast lifetime: --taw_fast-<ns> or --taw_fast-free (default: fixed at 6 ns).')
    parser.add_argument('module', nargs='?', choices=MODULES)
    parser.add_argument('--interactive', action='store_true',
                        help='Open each fit in the Minuit editor.')
    for module in MODULES:
        parser.add_argument(f'--arapuca-{module.lower()}', dest='selected_modules',
                            action='append_const', const=module, help=f'Fit {module}.')
    parser.add_argument('--arapuca-all', action='store_true', help='Fit all bundled ARAPUCAs.')
    field = parser.add_mutually_exclusive_group()
    field.add_argument('--field-kv', type=float, help='Open one applied cathode voltage in kV.')
    field.add_argument('--all-waveforms', '--all-fields', dest='all_fields', action='store_true',
                       help='Open every waveform in ascending field order (default).')
    templates = parser.add_mutually_exclusive_group()
    templates.add_argument('--lucca', dest='family', action='store_const', const='lucca',
                           help='Use Lucca SPE (default).')
    templates.add_argument('--waffles', '--lpt', dest='family', action='store_const', const='waffles',
                           help='Use Waffles Large Pulses.')
    templates.add_argument('--boza', '--jacob', dest='family', action='store_const', const='boza',
                           help='Use the Boza SPE templates published as Waffles Jacob SPE.')
    binning = parser.add_mutually_exclusive_group()
    binning.add_argument('--bin-center', dest='bin_average', action='store_false',
                         help='Evaluate the discrete-SPE model at the sample center.')
    binning.add_argument('--bin-average', dest='bin_average', action='store_true',
                         help='Average the model across each 16 ns ADC bin (default).')
    parser.set_defaults(bin_average=None)
    lower = parser.add_mutually_exclusive_group()
    lower.add_argument('--xmin', type=float, metavar='US',
                       help='Set a fixed lower fit bound in µs.')
    lower.add_argument('--xmin-t0', action='store_true',
                       help='Refit from the initial fitted t0 (default).', default=None)
    parser.add_argument('--baseline', action='store_true',
                        help='Fit a constant pedestal C within pre-trigger mean ± 3 SEM.')
    parser.add_argument('--rising', action='store_true',
                        help='Fit a shared rise time with free t0 and corrected fast and slow areas.')
    parser.add_argument('--intermediate', action='store_true',
                        help='Fit a third exponential with an intermediate lifetime.')
    parser.add_argument('--xmax', type=float, help='Upper fit bound in µs.')
    onset = parser.add_mutually_exclusive_group()
    onset.add_argument('--t0-scan', '--t0_scan', dest='onset_mode', action='store_const', const='scan',
                       help='Profile all fields and fix one shared onset.')
    onset.add_argument('--t0-scan2', '--t0_scan2', dest='onset_mode', action='store_const', const='scan2',
                       help='Scan one common onset around the rising-edge tangent of each field.')
    onset.add_argument('--t0-free', '--t0_free', '--to-free', '--to_free', dest='onset_mode', action='store_const',
                       const='free', help='Fit the onset as a free parameter at each field (default).')
    x_axis = parser.add_mutually_exclusive_group()
    x_axis.add_argument('--xlabel-linear', '--xscale-linear', dest='x_scale', action='store_const', const='linear',
                        help='Linear waveform time axis (default).')
    x_axis.add_argument('--xlabel-log', '--xscale-log', dest='x_scale', action='store_const', const='log',
                        help='Logarithmic waveform time axis.')
    y_axis = parser.add_mutually_exclusive_group()
    y_axis.add_argument('--ylabel-linear', '--yscale-linear', dest='y_scale', action='store_const', const='linear',
                        help='Linear waveform amplitude axis.')
    y_axis.add_argument('--ylabel-log', '--yscale-log', '--log', dest='y_scale', action='store_const', const='log',
                        help='Logarithmic waveform amplitude axis (default).')
    parser.add_argument('--list-fields', action='store_true', help='Print available voltages and exit.')
    parser.add_argument('--list-templates', action='store_true',
                        help='List available template modules by family and exit.')
    argv, tau_fast, tau_fast_free = parse_fast_lifetime(parser, sys.argv[1:])
    args = parser.parse_args(argv)
    if args.rising:
        if args.onset_mode in ('scan','scan2') or args.intermediate:
            parser.error('--rising requires free t0 and two components. Remove --t0-scan, --t0-scan2 or --intermediate.')
        args.onset_mode = 'free'
    if args.xmin is not None and not np.isfinite(args.xmin):
        parser.error('--xmin must be finite.')
    args.xmin_t0 = args.xmin is None
    args.tau_fast = tau_fast
    args.tau_fast_free = tau_fast_free or (args.rising and tau_fast is None)
    if args.list_templates:
        print_template_catalog()
        return
    selected = args.selected_modules or []
    if args.module and (selected or args.arapuca_all):
        parser.error('Use either the positional module or --arapuca-* flags.')
    if selected and args.arapuca_all:
        parser.error('Use either --arapuca-all or individual --arapuca-* flags.')
    modules = list(MODULES) if args.arapuca_all else list(dict.fromkeys(selected))
    if args.module:
        modules = [args.module]
    if not modules:
        modules = list(MODULES)

    inputs = {}
    for module in modules:
        try:
            datasets = load_data(module, args.xmax, family=args.family)
        except (OSError, ValueError) as error:
            parser.error(str(error))
        if not args.list_fields and args.field_kv is not None and args.field_kv not in datasets:
            parser.error(f'The requested voltage is unavailable for {module}.')
        inputs[module] = datasets
    if args.list_fields:
        for module, datasets in inputs.items():
            fields = ', '.join(f'{hv:g}' for hv in datasets)
            print(f'{module}: {fields}' if len(inputs) > 1 else fields)
        return

    interactive = args.interactive
    import matplotlib
    if interactive:
        from PySide6 import QtWidgets
        matplotlib.use('QtAgg')
        app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
        app.setQuitOnLastWindowClosed(True)
    else:
        matplotlib.use('Agg')
    from matplotlib import pyplot as plt
    from plot_style import use_logbook_style

    use_logbook_style()
    plt.ioff()

    from paths import OUT as results_root

    exports = results_root / 'waveform-runs'
    exports.mkdir(parents=True, exist_ok=True)
    config = run_configuration(args, inputs, interactive=interactive, argv=sys.argv[1:])
    with TemporaryDirectory(prefix='.staging-', dir=exports) as stage:
        run_dir = Path(stage) / 'run'
        run_dir.mkdir()
        for module, datasets in inputs.items():
            stopped = fit_module(parser, args, module, datasets,
                                 in_sequence=len(inputs) > 1, output=run_dir / module,
                                 interactive=interactive)
            if stopped:
                break
        target = publish_run(exports, run_dir, config)
    print(f'Fit exports: {target}', flush=True)


def fit_module(parser, args, module, datasets, *, in_sequence, output, interactive=True):
    from matplotlib import pyplot as plt
    from fit_export import save_waveform, save_correlations
    from field_plots import parameters_by_field, export_parameters, export_inverse

    output.mkdir()
    completed = {}
    x_scale = args.x_scale or 'linear'
    y_scale = args.y_scale or 'log'

    all_waveforms = args.field_kv is None
    voltages = list(datasets) if all_waveforms else [args.field_kv]
    series = 'logbook'
    template_label = next(iter(datasets.values()))[0]['template_label']
    datasets = {hv: (dict(row, bin_average=args.bin_average is not False,
                          tau_fast=row['tau_fast'] if args.tau_fast is None else args.tau_fast,
                          tau_fast_free=args.tau_fast_free, intermediate=args.intermediate, rising=args.rising,
                          fit_baseline=args.baseline), wave, kernel)
                for hv, (row, wave, kernel) in datasets.items()}
    if args.xmin is not None:
        try:
            datasets = {hv: (*crop_fit_start(row, wave, args.xmin), kernel)
                        for hv, (row, wave, kernel) in datasets.items()}
        except ValueError as error:
            parser.error(str(error))
    print_run_configuration(args, datasets, voltages)
    shared = {}
    if args.onset_mode in ('scan','scan2'):
        print(f'Scanning a common t0 over all {len(datasets)} fields of {module} ({series}) …',
              flush=True)
        try:
            scan = tangent_scan if args.onset_mode == 'scan2' else common_onset
            t0, chi2, shared = scan(datasets)
        except ValueError as error:
            parser.error(str(error))
        print(f'Common t0 = {t0:.6f} µs | summed chi2 = {chi2:.2f}', flush=True)

    records = []
    stopped = False
    for number, hv in enumerate(voltages, 1):
        try:
            dataset = shared[hv] if shared else datasets[hv]
            if not shared:
                _, _, initial = common_onset({hv: dataset})
                dataset = initial[hv]
            row, waveform, kernel = dataset
            row['template_label'] = template_label
            m, model = build_minuit(row, waveform, kernel, args.onset_mode or 'free')
        except (OSError, ValueError) as error:
            parser.error(str(error))
        if args.xmin_t0:
            minimize_fit(m)
            # Keep sample selection fixed while the second fit varies its parameters.
            start = m.values['t0'] if 't0' in m.parameters else row['t0']
            previous = m
            try:
                row, waveform = crop_fit_start(row, waveform, start)
                m, model = build_minuit(row, waveform, kernel, args.onset_mode or 'free')
            except ValueError as error:
                parser.error(str(error))
            for name in m.parameters:
                if name != 'C':
                    m.values[name] = previous.values[name]
        minimize_fit(m)
        if number == 1 and 't0' in m.parameters and not row.get('bin_average'):
            print('Sampled model: the onset phase and amplitudes are degenerate within one tick.',
                  flush=True)
        timing = 'free' if 't0' in m.parameters else 'fixed'
        fast_timing = 'free' if row['tau_fast_free'] else 'fixed'
        fitted_fast = m.values['tau_fast'] if row['tau_fast_free'] else row['tau_fast']
        template_id = f" {row['template_run']}"
        print(f"[{number}/{len(voltages)}] {module} ({series}) | {hv:g} kV "
              f"({row['efield_kVcm']:.3f} kV/cm) | {template_label}{template_id} | "
              f"fit window={row['window_start_us']:.3f}–{row['window_end_us']:.3f} µs | "
              f"t0={m.values['t0'] if 't0' in m.parameters else row['t0']:.6f} µs ({timing}) | "
              f"tau_fast={1000*fitted_fast:g} ns ({fast_timing})", flush=True)
        if interactive:
            try:
                plot = plot_callback(row, waveform, model, fit_result=m,
                                     x_scale=x_scale, y_scale=y_scale)
                stopped = open_fit(m, plot, all_waveforms or in_sequence)
            finally:
                plt.close('all')
        if m.valid:
            m.hesse()
        if args.baseline:
            mean, sem = baseline_from_pretrigger(waveform)
            print(f"  C = {m.values['C']:.6g} | pre-trigger mean = {mean:.6g} | SEM = {sem:.6g} "
                  f"| allowed [{mean - 3 * sem:.6g}, {mean + 3 * sem:.6g}]", flush=True)
        if args.rising:
            print(f"  tau_rise = {1000*m.values['tau_rise']:.5g} ns | valid minimum = {m.valid}", flush=True)
            if not m.valid:
                print("  Warning: invalid minimum. Do not use this point for inference.", flush=True)
        records.append(save_waveform(output, row, waveform, model, m, x_scale=x_scale, y_scale=y_scale))
        completed[hv] = row, m
        if stopped:
            break
    fields = [row['efield_kVcm'] for row, _, _ in datasets.values()]
    parameters = parameters_by_field(records)
    export_parameters(output / 'parameters', parameters)
    export_inverse(output / 'inverse-fprompt-vs-tau-slow', {module: parameters}, max_field=max(fields))
    fig = save_correlations(output, completed, (min(fields) + max(fields)) / 2)
    figures = [fig]
    if all_waveforms:
        summary = field_summary(module, f'{series} · {template_label}', parameters, len(voltages), max(fields))
        summary.savefig(output / 'summary.png', dpi=180)
        figures.append(summary)
    if interactive and all_waveforms:
        plt.show(block=True)
    for figure in figures:
        plt.close(figure)
    return stopped


if __name__ == '__main__':
    main()
