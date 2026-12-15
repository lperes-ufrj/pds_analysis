"""Draw aligned comparison panels for saved waveform-fit observables."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from field_plots import FIELD, LIFETIME, MODULE_MARKERS, PARAMETERS
from minuit_fit_sources import MODULES, TEMPLATE_NAMES
from paths import OUT
from plot_style import FIELD_CMAP, field_scale, use_logbook_style

INVERSE = 'inverse-fprompt'
OBSERVABLES = {
    'Afast': (('--Afast', '--afast'), PARAMETERS['Afast'][:2]),
    'Aslow': (('--Aslow', '--aslow'), PARAMETERS['Aslow'][:2]),
    'Ifast': (('--Ifast', '--ifast'), ('I_fast', r'$I_{\rm fast}$')),
    'Islow': (('--Islow', '--islow'), ('I_slow', r'$I_{\rm slow}$')),
    'tau-slow': (('--tau-slow', '--taw_slow'), PARAMETERS['tau_slow'][:2]),
    'tau-fast': (('--tau-fast', '--taw_fast'), PARAMETERS['tau_fast'][:2]),
    'fprompt': (('--fprompt', '--f-prompt'), ('f_prompt', r'$f_{\rm prompt}$')),
    INVERSE: (('--1/fprompt', '--inverse-fprompt'), ('f_prompt', r'$1/f_{\rm prompt}$')),
    'Idiff': (('--Idiff', '--idiff'), ('I_diff', r'$I_{\rm diff}$')),
    't0': (('--t0',), PARAMETERS['t0'][:2]),
    'chi2-ndof': (('--chi2-ndof',), ('chi2_ndof', r'$\chi^2/\mathrm{ndof}$')),
    'Aint': (('--Aint', '--aint'), PARAMETERS['Aint'][:2]),
    'Iint': (('--Iint', '--iint'), ('I_int', r'$I_I$')),
    'tau-int': (('--tau-int', '--taw_int'), PARAMETERS['tau_int'][:2]),
}
COLORS = {
    'C1': '#009E73',
    'C2': '#7B3294',
    'C4': '#AB7700',
    'M5': '#0072B2',
    'M6': '#D55E00',
    'M7': '#276B64',
    'M8': '#30343B',
}


def parse_args(argv):
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog='Default: all available modules and observables. Specify two or three --folder_RUN_NAME flags.',
    )
    parser.add_argument('--folder', action='append', metavar='RUN_NAME',
                        help='Read a folder under results/waveform-runs. Also --folder_RUN_NAME.')
    for module in MODULES:
        name = module.lower()
        parser.add_argument(f'--{name}', f'--arapuca-{name}', action='append_const',
                            const=module, dest='modules', help=f'Include {module}.')
    for key, (flags, (column, _)) in OBSERVABLES.items():
        axis = 'slow lifetime' if key == INVERSE else 'electric field'
        parser.add_argument(*flags, action='append_const', const=key, dest='observables',
                            help=f'Compare {column} versus {axis}.')
    argv = [f'--folder={arg.removeprefix("--folder_")}' if arg.startswith('--folder_') else arg
            for arg in argv]
    args = parser.parse_args(argv)
    folders = args.folder or []
    if len(folders) not in (2, 3) or len(set(folders)) != len(folders):
        parser.error('select two or three distinct run folders')
    for name in folders:
        if not name or Path(name).name != name or name in ('.', '..'):
            parser.error(f'expected a folder name under results/waveform-runs: {name!r}')
    return parser, args


def load_run(root, name, modules):
    folder = root / name
    config = json.loads((folder / 'run-config.json').read_text())
    series = {}
    for module in modules:
        csv_path = folder / module / 'parameters' / 'by-electric-field.csv'
        if not csv_path.is_file():
            continue
        data = pd.read_csv(csv_path)
        data = data.loc[data.valid_minimum & np.isfinite(data.field_kV_cm)].copy()
        data['chi2_ndof'] = data.chi2 / data.ndof.where(data.ndof > 0)
        if not data.empty:
            series[module] = data
    return config, series


def panel_labels(names, configs):
    parts = [name.split('__') for name in names]
    shared = set.intersection(*(set(items) for items in parts))
    labels = []
    for index, (items, config) in enumerate(zip(parts, configs), start=1):
        template = TEMPLATE_NAMES.get(config['template'], config['template'])
        settings = []
        for part in items:
            if part in shared or part.startswith('template-'):
                continue
            if part == 'tau-fast-free':
                settings.append(r'$\tau_{\rm fast}$ free')
            elif part.startswith('tau-fast-'):
                settings.append(r'$\tau_{\rm fast}$ = ' + part.removeprefix('tau-fast-'))
            else:
                settings.append(part)
        if 'tau-fast-free' not in items and not any(p.startswith('tau-fast-') for p in items):
            if any(other.get('tau_fast') != config.get('tau_fast') for other in configs):
                settings.append(r'$\tau_{\rm fast}$ = 6 ns')
        label = f'{index}. {template}'
        labels.append(label + '\n' + ', '.join(settings) if settings else label)
    return labels


def select_points(items, key):
    _, (column, _) = OBSERVABLES[key]
    series = {}
    for module, data in items.items():
        if column not in data:
            continue
        valid = np.isfinite(data[column])
        if key == INVERSE:
            valid &= data[column].gt(0) & np.isfinite(data.tau_slow_us)
        if valid.any():
            series[module] = data.loc[valid]
    return series


def errors_for(data, column):
    errors = data.get(f'{column}_err', pd.Series(np.nan, index=data.index))
    return errors.where(np.isfinite(errors) & errors.ge(0)).to_numpy()


def draw_module(ax, key, module, points, norm):
    inverse = key == INVERSE
    _, (column, _) = OBSERVABLES[key]
    y = points[column].to_numpy()
    yerr = errors_for(points, column)
    if inverse:
        x = points.tau_slow_us.to_numpy()
        xerr = errors_for(points, 'tau_slow_us')
        yerr = yerr / y**2
        y = 1 / y
        missing = ~np.isfinite(xerr) | ~np.isfinite(yerr)
        edge = '#31343A'
    else:
        x = points.field_kV_cm.to_numpy()
        xerr = None
        missing = ~np.isfinite(yerr) if key != 'chi2-ndof' else np.zeros(len(y), dtype=bool)
        edge = COLORS[module]

    has_xerr = xerr is not None and np.isfinite(xerr).any()
    has_yerr = np.isfinite(yerr).any()
    if has_xerr or has_yerr:
        ax.errorbar(x, y, xerr=xerr if has_xerr else None, yerr=yerr if has_yerr else None,
                    fmt='none', ecolor=edge, alpha=.54, lw=.8, capsize=2, zorder=2)
    measured = ~missing
    face = (dict(c=points.field_kV_cm[measured], cmap=FIELD_CMAP, norm=norm)
            if inverse else dict(facecolors=COLORS[module]))
    ax.scatter(x[measured], y[measured], marker=MODULE_MARKERS[module], s=30,
               edgecolors=edge, linewidths=.55, zorder=3, **face)
    if missing.any():
        ax.scatter(x[missing], y[missing], marker=MODULE_MARKERS[module], s=30,
                   facecolors='none', edgecolors=edge, linewidths=.9, zorder=3)
    return missing.any()


def save_comparison(output, key, series, labels):
    _, (_, ylabel) = OBSERVABLES[key]
    inverse = key == INVERSE
    present = {module for panel in series for module in panel}
    separate_m7 = 'M7' in present and len(present) > 1
    rows = 2 if separate_m7 else 1
    fig, axes = plt.subplots(rows, len(series), squeeze=False,
                             sharex='row' if inverse else True, sharey='row',
                             figsize=(4.9 * len(series) + inverse * .5, 7.2 if separate_m7 else 4.6),
                             layout='constrained')
    max_field = max(data.field_kV_cm.max() for panel in series for data in panel.values())
    norm = Normalize(0, max_field if max_field > 0 else 1.)
    any_missing = False
    for row, row_axes in enumerate(axes):
        for index, (ax, panel, label) in enumerate(zip(row_axes, series, labels)):
            data = {module: points for module, points in panel.items()
                    if not separate_m7 or (module == 'M7') == (row == 1)}
            for module, points in data.items():
                any_missing |= draw_module(ax, key, module, points, norm)
            if not data:
                ax.text(.5, .5, 'No available data', transform=ax.transAxes, ha='center')
            if row == 0:
                ax.set_title(label, fontsize=10, pad=9, wrap=True)
            if index == 0:
                row_label = 'M7 · Quartz Filter\n' + ylabel if row == 1 else ylabel
                ax.set_ylabel(row_label)
            if row == rows - 1 or inverse:
                ax.set_xlabel(LIFETIME if inverse else FIELD)

    if inverse:
        field_scale(fig, list(axes.flat), norm.vmax)
    handles = [Line2D([], [], marker=MODULE_MARKERS[module], linestyle='none', markersize=5,
                      markerfacecolor='white' if inverse else COLORS[module],
                      markeredgecolor='.2' if inverse else COLORS[module],
                      label='M7 · Quartz Filter' if module == 'M7' else module)
               for module in MODULES if module in present]
    fig.legend(handles=handles, loc='outside upper center', ncols=len(handles),
               fontsize=9, frameon=False)
    if any_missing:
        fig.supxlabel('Open markers indicate fixed parameters or unavailable uncertainties',
                      fontsize=8, color='.35')
    fig.savefig(output / f'{key}.png', dpi=180)
    plt.close(fig)


def main():
    parser, args = parse_args(sys.argv[1:])
    modules = [module for module in MODULES if not args.modules or module in args.modules]
    configurations, data_by_run = [], []
    for name in args.folder:
        try:
            config, data = load_run(OUT / 'waveform-runs', name, modules)
        except (OSError, ValueError, AttributeError, KeyError) as exc:
            parser.error(f'{name}: {exc}')
        if not data:
            parser.error(f'{name}: no usable data for the selected modules')
        missing = [module for module in modules if module not in data]
        if missing:
            print(f'{name}: no usable data for {", ".join(missing)}', file=sys.stderr)
        configurations.append(config)
        data_by_run.append(data)

    keys = [key for key in OBSERVABLES if not args.observables or key in args.observables]
    comparisons = {}
    for key in keys:
        panels = [select_points(items, key) for items in data_by_run]
        if any(panels):
            comparisons[key] = panels
        elif args.observables:
            parser.error(f'{key}: unavailable in the selected modules and runs')

    identity = dict(runs=args.folder, modules=modules)
    fingerprint = sha256(json.dumps(identity).encode()).hexdigest()[:10]
    templates = '-vs-'.join(config['template'] for config in configurations)
    selection = '-'.join(module.lower() for module in modules) if args.modules else 'all'
    output = OUT / 'comparisons' / f'{templates}__arapuca-{selection}__{fingerprint}'
    output.mkdir(parents=True, exist_ok=True)
    labels = panel_labels(args.folder, configurations)
    (output / 'comparison.json').write_text(json.dumps(identity, indent=2) + '\n')
    use_logbook_style()
    for key, panels in comparisons.items():
        save_comparison(output, key, panels, labels)
        print(output / f'{key}.png')
    return 0
