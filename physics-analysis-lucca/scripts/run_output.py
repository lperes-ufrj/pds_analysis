"""Consolidate waveform exports that use the same fit settings."""

import fcntl
import json
import os
from shutil import copy2, copytree

from minuit_fit_sources import MODULES


def run_name(config):
    """Give equivalent commands the same readable prefix."""
    def number(value):
        return str(value).removesuffix('.0')

    xmin = 'xmin-t0' if config['xmin'] == 't0' else f"xmin-{number(config['xmin'])}us"
    names = [f"template-{config['template']}", f"bin-{config['binning']}",
             f"t0-{config['t0_mode']}", xmin]
    selection = 'all' if config['all_modules'] else '-'.join(
        module.lower() for module in MODULES if module in config['modules'])
    names.append(f'arapuca-{selection}')
    if config['field_kv'] is not None:
        names.append(f"field-{number(config['field_kv'])}kV")
    if config['xmax_us'] is not None:
        names.append(f"xmax-{number(config['xmax_us'])}us")
    if config['tau_fast'] == 'free':
        names.append('tau-fast-free')
    elif config['tau_fast'] != 6:
        names.append(f"tau-fast-{number(config['tau_fast'])}ns")
    if config['xscale'] != 'linear':
        names.append(f"xscale-{config['xscale']}")
    if config['yscale'] != 'log':
        names.append(f"yscale-{config['yscale']}")
    if config.get('intermediate'):
        names.append('intermediate')
    if config.get('rising'):
        names.append('rising-formation' if config.get('rise_model') == 'formation-factor' else 'rising')
    if config.get('baseline'):
        names.append('baseline-3sem' if config.get('baseline_method') == 'pretrigger-3sem' else 'baseline')
    return '__'.join(names)


def _matching_runs(exports, config):
    key = run_name(dict(config, all_modules=True))
    for path in sorted(exports.glob('template-*')):
        if not path.is_dir() or path.is_symlink():
            continue
        try:
            previous = json.loads((path / 'run-config.json').read_text())
            previous_key = run_name(dict(previous, all_modules=True))
        except (FileNotFoundError, ValueError, KeyError, TypeError):
            continue
        if previous_key == key:
            yield path, previous


def _parameter_table(folder, module):
    return folder / module / 'parameters' / 'by-electric-field.csv'


def _copy_extra(source, destination):
    """Keep extra outputs when their paths do not conflict."""
    if destination.exists():
        if source.is_dir() and destination.is_dir():
            for child in source.iterdir():
                _copy_extra(child, destination / child.name)
        elif not (source.is_file() and destination.is_file()
                  and source.read_bytes() == destination.read_bytes()):
            raise ValueError(f'Compatible runs contain different extra outputs at {destination.name}.')
    elif source.is_dir():
        copytree(source, destination)
    else:
        copy2(source, destination)


def publish_run(exports, staged, config):
    """Merge staged modules with the latest saved module for each matching run.

    An empty staging folder can consolidate existing matching runs without fitting.
    A refitted module supersedes any physics products derived from its old waveforms.
    """
    from pandas import read_csv
    from field_plots import export_inverse

    directory_fd = os.open(exports, os.O_RDONLY)
    try:
        fcntl.flock(directory_fd, fcntl.LOCK_EX)
        previous = dict(_matching_runs(exports, config))
        new_modules = [module for module in MODULES if _parameter_table(staged, module).is_file()]
        module_argv = {module: config['argv'] for module in new_modules}
        module_mode = {module: config['mode'] for module in new_modules}
        for module in MODULES:
            if module in new_modules:
                continue
            candidates = [path for path in previous if _parameter_table(path, module).is_file()]
            if not candidates:
                continue
            source = max(candidates, key=lambda path: _parameter_table(path, module).stat().st_mtime_ns)
            copytree(source / module, staged / module)
            physics = source / 'fit-physics' / module
            if physics.is_dir():
                copytree(physics, staged / 'fit-physics' / module)
            old_config = previous[source]
            module_argv[module] = old_config.get('module_argv', {}).get(module, old_config.get('argv', []))
            module_mode[module] = old_config.get('module_mode', {}).get(module, old_config['mode'])

        modules = [module for module in MODULES if module in module_argv]
        if not modules:
            raise ValueError('No completed waveform fits to publish.')
        config = dict(config, modules=modules, all_modules=len(modules) == len(MODULES),
                      module_argv=module_argv, module_mode=module_mode)
        target = exports / run_name(config)
        if target.exists() and target not in previous:
            raise ValueError(f'Cannot replace run with missing or incompatible metadata: {target}')

        managed = {*MODULES, 'run-config.json', 'fit-physics', 'inverse-fprompt-vs-tau-slow.png'}
        for path in previous:
            for child in path.iterdir():
                if child.name not in managed:
                    _copy_extra(child, staged / child.name)
            physics = path / 'fit-physics'
            if physics.is_dir():
                for child in physics.iterdir():
                    if child.name not in MODULES:
                        (staged / 'fit-physics').mkdir(exist_ok=True)
                        _copy_extra(child, staged / 'fit-physics' / child.name)

        if len(modules) > 1:
            combined = {module: read_csv(_parameter_table(staged, module)) for module in modules}
            export_inverse(staged / 'inverse-fprompt-vs-tau-slow', combined)
        (staged / 'run-config.json').write_text(json.dumps(config, indent=2, allow_nan=False) + '\n')

        backups = []
        try:
            for path in previous:
                backup = staged.parent / f'previous-{len(backups)}'
                path.rename(backup)
                backups.append((path, backup))
            staged.rename(target)
        except BaseException:
            for path, backup in reversed(backups):
                backup.rename(path)
            raise
        return target
    finally:
        os.close(directory_fd)
