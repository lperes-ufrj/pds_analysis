"""Custom causal emission models. Isolated output, shared waveform inputs and exports."""
import ast
import json
import math
import re
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from iminuit import Minuit
from scipy.signal import fftconvolve

import field_plots as plots
import fit_export
import minuit_interactive as wf
from paths import OUT
from plot_style import use_logbook_style

DEFAULT = 'Afast*exp(-(t-t0)/tau_fast) + Aslow*exp(-(t-t0)/tau_slow)'
BASE = ('Aslow', 'Afast', 'tau_slow', 'tau_fast')
AREAS = ('I_fast', 'I_slow', 'I_int')
FUNCS = {name: getattr(np, name) for name in
         ('exp', 'expm1', 'log', 'log1p', 'sqrt', 'abs', 'sin', 'cos', 'tanh')}
OPS = {ast.Add: np.add, ast.Sub: np.subtract, ast.Mult: np.multiply,
       ast.Div: np.divide, ast.Pow: np.float_power, ast.USub: np.negative,
       ast.UAdd: np.positive}
NODES, WEIGHTS = np.polynomial.legendre.leggauss(16)
ROOT = OUT / 'random_fits'


class Expression:
    """Evaluate only arithmetic, numeric constants and named unary functions."""
    def __init__(self, text, allowed):
        self.names = set()
        if not text or len(text) > 1500:
            raise ValueError('Enter a formula of 1–1500 characters.')
        try:
            self.tree = ast.parse(text.strip().replace('^', '**'), mode='eval').body
        except SyntaxError as exc:
            raise ValueError(f'Invalid expression: {text}') from exc
        if sum(1 for _ in ast.walk(self.tree)) > 300:
            raise ValueError('Formula too complex.')
        self.evaluate = self.build(self.tree)
        unknown = self.names - set(allowed)
        if unknown:
            raise ValueError('Undefined in formula: ' + ', '.join(sorted(unknown)))

    def build(self, node):
        if isinstance(node, ast.Name):
            self.names.add(node.id)
            return lambda env: env[node.id]
        if isinstance(node, ast.Constant) and type(node.value) in (float, int):
            value = float(node.value)
            if math.isfinite(value):
                return lambda env: value
        if isinstance(node, ast.BinOp) and type(node.op) in OPS:
            left, right, op = self.build(node.left), self.build(node.right), OPS[type(node.op)]
            return lambda env: op(left(env), right(env))
        if isinstance(node, ast.UnaryOp) and type(node.op) in OPS:
            arg, op = self.build(node.operand), OPS[type(node.op)]
            return lambda env: op(arg(env))
        if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
                and node.func.id in FUNCS and len(node.args) == 1 and not node.keywords):
            arg, op = self.build(node.args[0]), FUNCS[node.func.id]
            return lambda env: op(arg(env))
        raise ValueError('Use arithmetic, parameter names and supported math functions only.')


def validate(spec):
    if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_. -]{0,47}', spec['name']):
        raise ValueError('Choose a name of up to 48 letters, digits, spaces, dots, - or _.')
    reserved = set(BASE) | set(AREAS) | set(FUNCS) | {
        't', 't0', 'f_prompt', 'field_kV_cm', 'voltage_kV', 'chi2', 'ndof',
        'module', 'valid_minimum', 'chi2_ndof', 'I_diff', 'I_fast_slow_cov',
        'tau_slow_f_prompt_cov', 'parameters', 'cost', 'summary', 'integrals', 'fprompt',
        'tau_int_ns', 'tau_fast_ns', 'tau_slow_us', 't0_us'}
    reserved.update(col for col, _, _ in plots.PARAMETERS.values())
    taken = {n.casefold() for n in reserved if n not in ('Aint', 'tau_int')}
    for name, (start, lo, hi, fixed) in spec['extra'].items():
        if (not re.fullmatch('[A-Za-z][A-Za-z0-9_]{0,29}', name)
                or name.casefold() in taken or name.endswith('_err')):
            raise ValueError('Invalid or reserved parameter: '+name)
        taken.add(name.casefold())
        if not all(math.isfinite(n) for n in (start,lo,hi) if n is not None):
            raise ValueError('Nonfinite parameter: '+name)
        if (lo is not None and start < lo or hi is not None and start > hi
                or lo is not None and hi is not None and lo >= hi):
            raise ValueError('Check start and bounds for '+name)
    model = Expression(spec['model'], [*BASE, *spec['extra'], 't', 't0'])
    unused = set(spec['extra']) - model.names
    if unused:
        raise ValueError('Remove unused parameter rows: '+', '.join(sorted(unused)))
    if 't' not in model.names:
        raise ValueError('The emission model must depend on t (µs).')
    allowed = (model.names - {'t'}) | {'t0'}
    eqs = {}
    for key in AREAS:
        text = spec['equations'].get(key, '').strip()
        if text:
            eqs[key] = Expression(text, allowed)
        elif key != 'I_int':
            raise ValueError('Define '+key+' or set it to 0 for an absent component.')
    eqs['f_prompt'] = Expression(spec['equations']['f_prompt'], allowed | set(eqs))
    return model, eqs


def folder_name(spec):
    s = spec['settings']
    modules = s['modules']
    tags = [spec['name'], 'template-'+s['template'], 'bin-'+s['binning'],
            't0-'+s['t0_mode'], 'xmin-'+('t0' if s['xmin'] is None else f"{s['xmin']:g}us"),
            'xmax-'+('default' if s['xmax'] is None else f"{s['xmax']:g}us"),
            'arapuca-'+('-'.join(modules).lower() if modules else 'all'),
            'field-'+('all' if s['field'] is None else f"{s['field']:g}kV"),
            'tau-fast-'+('free' if s['free'] else f"{s['fast']:g}ns"),
            'xscale-'+s['xscale'], 'yscale-'+s['yscale']]
    return '__'.join(tags)


def prediction(expr, row, time, kernel, params):
    t0 = params['t0']
    dt = time[1]-time[0]
    light = np.zeros_like(time)
    if row['bin_average']:
        # Clip the integration interval at the causal onset, keeping the full bin denominator.
        left = np.maximum(time-dt/2, t0)
        half = np.maximum(time+dt/2-left, 0.)/2
        mask = half > 0
        samples = left[mask,None] + half[mask,None]*(1+NODES)
        values = expr.evaluate(dict(params, t=samples))
        light[mask] = (values @ WEIGHTS)*half[mask]/dt
    else:
        mask = time >= t0
        light[mask] = expr.evaluate(dict(params, t=time[mask]))
    return fftconvolve(kernel, light, axes=-1)[:len(time)]*dt


def build(spec, expr, row, wave, kernel):
    s = spec['settings']
    if spec['model'].strip() == DEFAULT:
        return wf.build_minuit(row, wave, kernel, s['t0_mode'])
    initial, limits = {}, {}
    if s['t0_mode'] == 'free':
        initial['t0'], limits['t0'] = row['t0'], wf.onset_limits(row)
    for name, lim in zip(BASE, (*wf.shape_limits(row), (1e-6, None))):
        if name in expr.names and (name != 'tau_fast' or s['free']):
            initial[name], limits[name] = row[name], lim
    for name, (start, lo, hi, fixed) in spec['extra'].items():
        initial[name], limits[name] = start, (lo,hi)
    names = tuple(initial)
    if not any(not spec['extra'].get(n,[False])[-1] for n in names):
        raise ValueError('At least one parameter must be free.')
    mask = wave['mask']
    y, sigma = wave['observed'][mask], wave['sigma']
    if not np.all(np.isfinite(sigma) & (sigma>0)):
        raise ValueError('Unusable fit weights.')

    def model(*p):
        params = {'t0':row['t0'], 'tau_fast':row['tau_fast'], **dict(zip(names,p))}
        with np.errstate(all='ignore'):
            return prediction(expr, row, wave['time'], kernel, params)

    def cost(*p):
        with np.errstate(all='ignore'):
            res = (y-model(*p)[mask])/sigma
            chi = float(res@res)
            return chi if np.isfinite(chi) else np.inf

    cost.ndata = len(y)
    if not np.isfinite(cost(*initial.values())):
        raise ValueError('Nonfinite model at the initial parameter values.')
    m = Minuit(cost, *initial.values(), name=names)
    m.limits = list(limits.values())
    for name in names:
        if name in spec['extra']:
            m.fixed[name] = spec['extra'][name][-1]
        m.errors[name] = max(1e-5,abs(initial[name])*.01)
    m.strategy, m.tol = 2, .001
    return m, model


def derived(record, eqs):
    values = {'t0': record['t0_us'], 'tau_fast':record['tau_fast_us'], **record['parameters']}
    out = {k:record[k] for k in ('module','voltage_kV','field_kV_cm','chi2','ndof','valid_minimum')}
    for k,v in values.items():
        col,_,scale = plots.PARAMETERS.get(k,(k,k,1))
        out[col] = v*scale
        out[col+'_err'] = record['parameter_errors'].get(k,np.nan)*scale

    def evaluate(p):
        env = dict(p)
        with np.errstate(all='ignore'):
            for name, eq in eqs.items():
                env[name] = float(eq.evaluate(env))
        return np.array([env[n] for n in eqs])

    central = evaluate(values)
    out.update(zip(eqs,central))
    if not np.all(np.isfinite(central)):
        print('Warning: undefined derived quantity at',record['voltage_kV'],'kV')
    cov = record['parameter_covariance']
    if cov:
        names, V = cov['names'], np.asarray(cov['matrix'])
        jac = []
        for name in names:
            val = values[name]
            step = np.cbrt(np.finfo(float).eps)*max(abs(val),1e-4)
            jac.append((evaluate(dict(values,**{name:val+step})) -
                        evaluate(dict(values,**{name:val-step})))/(2*step))
        J = np.asarray(jac).T
        C = J @ V @ J.T
        out.update(zip((k+'_err' for k in eqs),np.sqrt(np.maximum(0,C.diagonal()))))
        out['I_fast_slow_cov'] = C[0,1]
        if 'tau_slow' in names:
            out['tau_slow_f_prompt_cov'] = V[names.index('tau_slow')] @ J[-1]
    return out


def run_module(base, module, spec, expr, eqs):
    from matplotlib import pyplot as plt
    s = spec['settings']
    folder = base/module
    folder.mkdir()
    datasets = wf.load_data(module, s['xmax'], family=s['template'])
    if s['field'] is not None and s['field'] not in datasets:
        raise ValueError(f'Voltage unavailable for {module}.')
    for hv,(row,wave,kernel) in list(datasets.items()):
        row = dict(row,bin_average=s['binning']=='average',tau_fast=s['fast']/1000,
                   tau_fast_free=s['free'],intermediate=False,custom_names=list(spec['extra']))
        if s['xmin'] is not None:
            row,wave = wf.crop_fit_start(row,wave,s['xmin'])
        datasets[hv] = row,wave,kernel
    scan = s['t0_mode']
    if scan != 'free':
        _,_,datasets = (wf.tangent_scan if scan=='scan2' else wf.common_onset)(datasets)
    rows, completed, stopped = [], {}, False
    for hv in (list(datasets) if s['field'] is None else [s['field']]):
        print(f'{module} · {hv:g} kV', flush=True)
        row,wave,kernel = (wf.common_onset({hv:datasets[hv]})[2][hv] if scan=='free' else datasets[hv])
        m, model = build(spec,expr,row,wave,kernel)
        if s['xmin'] is None:
            wf.minimize_fit(m)
            row,wave = wf.crop_fit_start(row,wave,m.values['t0'] if 't0' in m.parameters else row['t0'])
            previous = m
            m,model = build(spec,expr,row,wave,kernel)
            m.values[:] = list(previous.values)
        wf.minimize_fit(m)
        if s['interactive']:
            def show(params):
                ax = plt.gca()
                mask = wave['mask']
                ax.plot(wave['time'],wave['observed'],'.',ms=3,color='.2')
                ax.plot(wave['time'][mask],model(*params)[mask],color='#d55e00',
                        label=fit_export.fit_legend(row,m,params))
                ax.set(xscale=s['xscale'],yscale=s['yscale'],xlim=(.75,row['window_end_us']+.15),
                       xlabel='Time (µs)',ylabel='Normalized amplitude')
                if s['yscale']=='log':
                    ax.set_ylim(bottom=.1)
                ax.legend(fontsize=8)
            stopped = wf.open_fit(m,show,True)
            plt.close('all')
        if m.valid:
            m.hesse()
        record = fit_export.save_waveform(folder,row,wave,model,m,x_scale=s['xscale'],y_scale=s['yscale'])
        rows.append(derived(record,eqs))
        completed[hv] = row,m
        print(f"  valid={m.valid}   chi2/ndof={record['chi2']:.4g}/{record['ndof']}")
        if stopped:
            break
    data = pd.DataFrame(rows).sort_values('field_kV_cm')
    plots.add_integral_difference(data)
    params = folder/'parameters'
    plots.export_parameters(params,data)
    for name in spec['extra']:
        if name not in plots.PARAMETERS:
            _,ax = plt.subplots(figsize=(6.4,4),layout='constrained')
            plots.field_points(ax,data,name)
            plots.save_field_plot(ax,params,name,name)
    fields = [r['efield_kVcm'] for r,_,_ in datasets.values()]
    plt.close(fit_export.save_correlations(folder,completed,(max(fields)+min(fields))/2))
    if 'tau_slow_us' in data:
        plots.export_inverse(folder/'inverse-fprompt-vs-tau-slow',{module:data})
    summary = data.copy()
    if 'tau_slow_us' not in summary:
        summary['tau_slow_us'] = np.nan
    fig = wf.field_summary(module,spec['name'],summary,len(fields),max(fields))
    if 'tau_slow_us' not in data:
        for i in (0,3):
            ax = fig.axes[i]
            ax.clear()
            ax.set_axis_off()
            ax.text(.5,.5,'No slow lifetime in model',ha='center',transform=ax.transAxes)
    fig.savefig(folder/'summary.png',dpi=180)
    plt.close(fig)
    return data,stopped


def main(spec):
    expr,eqs = validate(spec)
    settings = spec['settings']
    import matplotlib
    if settings['interactive']:
        from PySide6.QtWidgets import QApplication
        matplotlib.use('QtAgg')
        app = QApplication.instance() or QApplication([])
        app.setQuitOnLastWindowClosed(True)
    else:
        matplotlib.use('Agg')
    use_logbook_style()
    ROOT.mkdir(exist_ok=True,parents=True)
    dest = ROOT/folder_name(spec)
    if dest.exists():
        raise ValueError('A fit with these settings already exists. Choose a different name.')
    with TemporaryDirectory(dir=ROOT,prefix='.stage-') as temp:
        base = Path(temp)/'run'
        base.mkdir()
        results = {}
        for module in settings['modules'] or wf.MODULES:
            results[module],stopped = run_module(base,module,spec,expr,eqs)
            if stopped:
                break
        if len(results)>1 and all('tau_slow_us' in d for d in results.values()):
            plots.export_inverse(base/'inverse-fprompt-vs-tau-slow',results)
        config = dict(spec,modules=list(results),stopped=stopped)
        (base/'run-config.json').write_text(json.dumps(config,indent=2))
        base.rename(dest)
    print('Fit exports:',dest,flush=True)


if __name__ == '__main__':
    try:
        main(json.loads(sys.argv[1]))
    except (OSError,ValueError,KeyError) as exc:
        sys.exit(str(exc))
