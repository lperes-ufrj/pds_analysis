"""Read-only Matplotlib views of PDS text exports."""
import json
from pathlib import Path

from PySide6.QtWidgets import (QWidget, QVBoxLayout, QHBoxLayout, QComboBox,
                               QPushButton, QLabel, QSizePolicy)
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT
from matplotlib.figure import Figure
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

import compare_runs as cr
from fit_export import PARAMETER_LABELS, RISE_LEGEND, FORMATION_LEGEND
from physics_fits import display, fit_label, lifetime, escape_probability
from plot_style import use_logbook_style, field_scale

RUNS = Path(__file__).resolve().parents[1] / 'results' / 'waveform-runs'
PHYSICS = {'tau-slow.json': 'Segreto fit', 'alphas.json': 'Triplet fractions',
           'recombination.csv': 'R(E)'}
WAVE = 'Waveform + pulls'
NAMES = dict(zip(cr.OBSERVABLES, ['A fast', 'A slow', 'I fast', 'I slow', 'τ slow',
    'τ fast', 'Prompt fraction', '1 / f prompt', 'I diff', 'Onset', 'χ² / ndof',
    'A intermediate', 'I intermediate', 'τ intermediate']))


def read(path):
    return json.loads(path.read_text())


def fill(box, items, preferred=None):
    old = preferred or box.currentData()
    box.blockSignals(True)
    box.clear()
    for key, title in items:
        box.addItem(title, key)
    box.setCurrentIndex(max(0, box.findData(old)))
    box.blockSignals(False)


class Viewer(QWidget):
    def __init__(self):
        super().__init__()
        use_logbook_style()
        self.fig = Figure(layout='constrained')
        self.canvas = FigureCanvasQTAgg(self.fig)
        self.canvas.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Ignored)
        self.canvas.setMinimumSize(290, 230)
        self.toolbar = NavigationToolbar2QT(self.canvas, self, coordinates=False)
        self.toolbar.setStyleSheet('QToolBar {background:white; border:none; spacing:2px}')
        self.source, self.module, self.view, self.field = [QComboBox() for _ in range(4)]
        layout = QVBoxLayout(self)
        layout.setContentsMargins(10, 8, 10, 5)
        for boxes in [[self.source], [self.module, self.view, self.field]]:
            line = QHBoxLayout()
            for box in boxes:
                box.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
                box.setMinimumContentsLength(5)
                line.addWidget(box, 2 if box is self.view else 1)
            layout.addLayout(line)
        tools = QHBoxLayout()
        tools.addWidget(self.toolbar)
        tools.addStretch()
        self.xlog, self.ylog = QPushButton('Log X'), QPushButton('Log Y')
        for button in [self.xlog, self.ylog]:
            button.setCheckable(True)
            button.setStyleSheet('QPushButton:checked {background:#007668; color:white}')
            button.clicked.connect(self.scale)
            tools.addWidget(button)
        reset = QPushButton('Reset')
        reset.clicked.connect(self.draw)
        tools.addWidget(reset)
        layout.addLayout(tools)
        layout.addWidget(self.canvas, 1)
        self.note = QLabel()
        self.note.setWordWrap(True)
        self.note.setObjectName('hint')
        layout.addWidget(self.note)
        self.source.currentIndexChanged.connect(lambda: self.load())
        self.module.currentIndexChanged.connect(lambda: self.options())
        self.view.currentIndexChanged.connect(self.draw)
        self.field.currentIndexChanged.connect(self.draw)
        self.axes = []

    def refresh(self, path=None, module=None, key=None, field=None):
        runs = sorted(RUNS.glob('*/run-config.json'), key=lambda p:p.stat().st_mtime, reverse=True)
        custom = sorted((RUNS.parent/'random_fits').glob('*/run-config.json'))
        comps = sorted((RUNS.parent/'comparisons').glob('*/comparison.json'))
        fill(self.source, [(str(p.parent), ('Compare  ·  ' if p in comps else 'Custom  ·  ' if p in custom else '') + p.parent.name)
                           for p in runs + custom + comps if not p.parent.name.startswith('.')], str(path) if path else None)
        self.load(module, key, field)

    def error(self, text):
        self.fig.clear()
        self.axes = []
        self.toolbar.update()
        self.note.setText(str(text))
        self.canvas.draw_idle()

    def load(self, module=None, key=None, field=None):
        self.data = []
        self.source.setToolTip(self.source.currentText())
        if not self.source.currentData():
            return self.error('No saved runs yet.')
        self.folder = Path(self.source.currentData())
        try:
            self.comparison = (self.folder/'comparison.json').exists()
            info = read(self.folder/'comparison.json') if self.comparison else dict(
                runs=[self.folder.name], modules=list(cr.MODULES))
            self.custom = self.folder.parent.name == 'random_fits'
            self.extra = read(self.folder/'run-config.json').get('extra',{}) if self.custom else {}
            root = self.folder.parent if self.custom else RUNS
            for name in info['runs']:
                if Path(name).name != name or name in ('.','..'):
                    raise ValueError('Invalid run name.')
                tables = {}
                for m in cr.MODULES:
                    csv = root/name/m/'parameters/by-electric-field.csv'
                    if m in info['modules'] and csv.exists():
                        df = pd.read_csv(csv).sort_values('field_kV_cm')
                        if 'tau_slow_us' not in df:
                            df['tau_slow_us'] = np.nan
                        df['chi2_ndof'] = df.chi2 / df.ndof.where(df.ndof > 0)
                        if self.comparison:
                            df = df[df.valid_minimum]
                        if not df.empty:
                            tables[m] = df
                if not (root/name).is_dir():
                    raise ValueError('Missing comparison source: ' + name)
                self.data.append(tables)
            self.names = info['runs']
            modules = [m for m in cr.MODULES if any(m in t for t in self.data)]
            if not modules:
                raise ValueError('No field tables in this run.')
            if len(modules)>1:
                modules.insert(0 if self.comparison else len(modules), 'All')
            fill(self.module, [(m,m) for m in modules], module or ('All' if self.comparison else None))
            self.options(key, field)
        except (ValueError, KeyError, OSError, AttributeError) as exc:
            self.data = []
            for box in [self.module, self.view, self.field]:
                fill(box, [])
            self.error(exc)

    def options(self, key=None, field=None):
        m = self.module.currentData()
        if not m or not self.data:
            return
        self.items = [{k:v for k,v in d.items() if m in (k,'All')} for d in self.data]
        choices = []
        fields = []
        if not self.comparison and m != 'All':
            self.physics = self.folder/'fit-physics'/m
            for row in self.items[0][m].itertuples():
                stem = f'{row.voltage_kV:g}kV'
                if (self.folder/m/'residuals'/f'{stem}.csv').exists():
                    fields.append((stem, f'{row.voltage_kV:g} kV · {row.field_kV_cm:.3f} kV/cm'))
            if fields:
                choices.append((WAVE, WAVE))
            choices.extend((name, label) for name,label in PHYSICS.items() if (self.physics/name).exists())
        choices.extend((k, label) for k,label in NAMES.items()
                       if any(cr.select_points(t,k) for t in self.items))
        if not self.custom and any('C' in d for panel in self.items for d in panel.values()):
            choices.append(('extra:C','Baseline C'))
        if any('tau_rise_ns' in d for panel in self.items for d in panel.values()):
            choices.append(('extra:tau_rise_ns','τ rise (ns)'))
        choices.extend(('extra:'+k,k) for k in self.extra
                       if any(k in d for panel in self.items for d in panel.values())
                       and k not in ('Aint','tau_int'))
        fill(self.field, fields, field)
        fill(self.view, choices, key)
        self.draw()

    def draw(self):
        self.fig.clear()
        self.axes = []
        self.toolbar.update()
        key = self.view.currentData()
        self.field.setVisible(key == WAVE)
        self.note.setText('Use the toolbar to zoom, pan, edit axis limits or save a copy.')
        if not key or not self.data:
            return self.error('No data available.')
        try:
            if key == WAVE:
                self.waveform()
            elif key.startswith('extra:'):
                self.extra_parameter(key[6:])
            elif key in PHYSICS:
                self.model(key)
            else:
                self.parameters(key)
            self.xlog.setChecked(self.axes[0].get_xscale() == 'log')
            self.ylog.setChecked(self.axes[0].get_yscale() == 'log')
            self.canvas.draw_idle()
        except (ValueError, KeyError, OSError, TypeError, IndexError, AttributeError, ZeroDivisionError) as exc:
            self.error(exc)

    def scale(self):
        for dim, button in [('x',self.xlog), ('y',self.ylog)]:
            log = button.isChecked()
            if log and any(not np.isfinite(getattr(ax.dataLim,'minpos'+dim)) for ax in self.axes if ax.has_data()):
                button.setChecked(False)
                self.note.setText('Log scale requires positive values in each panel.')
                log = False
            for ax in self.axes:
                if getattr(ax,'get_'+dim+'scale')() == ('log' if log else 'linear'):
                    continue
                getattr(ax,'set_'+dim+'scale')('log' if log else 'linear')
                ax.autoscale(axis=dim)
        self.toolbar.update()
        self.canvas.draw_idle()

    def waveform(self):
        module, stem = self.module.currentData(), self.field.currentData()
        base = self.folder/module
        data = pd.read_csv(base/'residuals'/(stem+'.csv'))
        meta = read(base/'parameters'/(stem+'.json'))
        ax, pull = self.fig.subplots(2, sharex=True, height_ratios=[3,1])
        self.axes = [ax]
        fit = data[data.used_in_fit]
        ax.plot(data.time_us, data.waveform, '.', ms=3, color='.22', label='Mean waveform')
        params = meta['parameters']
        errors = meta['parameter_errors']
        ndof = meta['ndof']
        ratio = f"{meta['chi2']/ndof:.3g}" if ndof else 'undefined'
        lines = [f"χ²/ndof = {ratio} ({meta['chi2']:.3g}/{ndof})"]
        values = dict({'t0': meta['t0_us'], 'tau_fast': meta['tau_fast_us']}, **params)
        for name, symbol in PARAMETER_LABELS.items():
            if name not in values:
                continue
            unit = ' ns' if name in ('tau_fast','tau_int','tau_rise') else ' µs' if name in ('t0','tau_slow') else ''
            factor = 1000 if unit==' ns' else 1
            val = values[name]*factor
            err = errors.get(name)
            value = display(val,err*factor) if err else f'{val:.5g}'
            suffix = ' (fixed)' if name not in params else '' if err else ' (no error estimate)'
            lines.append(f'{symbol} = {value}{unit}{suffix}')
        for name,val in params.items():
            if name not in PARAMETER_LABELS:
                err = errors.get(name)
                value = display(val,err) if err else f'{val:.5g}'
                lines.append(f'{name} = {value}')
        if meta.get('rising'):
            lines.extend(FORMATION_LEGEND if meta.get('rise_model') == 'formation-factor' else RISE_LEGEND)
        ax.plot(fit.time_us, fit.fit, color='#d55e00', lw=1.6, label='\n'.join(lines))
        ax.set(ylabel='Normalized amplitude', yscale='log', xlim=(.75,meta['xmax_us']+.15))
        ax.set_ylim(.01,max(1.2, data.waveform.max()*1.3))
        ax.legend(fontsize=8, loc='upper left', bbox_to_anchor=(1,1))
        pull.axhline(0, color='.45', lw=.8)
        pull.plot(fit.time_us, fit.pull, '.', ms=3, color='#0072b2')
        pull.set(xlabel='Time (µs)', ylabel='Pull')
        valid = 'Valid minimum' if meta['valid_minimum'] else 'Warning: invalid minimum'
        self.note.setText(f"{valid}   ·   Fit window {meta['xmin_us']:.3f} – {meta['xmax_us']:.3f} µs   ·   Pull = residual / σ")

    def extra_parameter(self,name):
        from field_plots import field_points
        panel = self.items[0]
        separate = 'M7' in panel and len(panel)>1
        self.axes = list(self.fig.subplots(2 if separate else 1,1,squeeze=False,sharex=True).flat)
        for module,d in panel.items():
            ax = self.axes[int(separate and module=='M7')]
            field_points(ax,d,name,marker=cr.MODULE_MARKERS[module],color=cr.COLORS[module],label=module)
        for ax in self.axes:
            ax.set_ylabel(r'$\tau_{\rm rise}$ (ns)' if name=='tau_rise_ns' else name)
            ax.legend(fontsize=9)
        self.axes[-1].set_xlabel(cr.FIELD)

    def parameters(self,key):
        series = [cr.select_points(t,key) for t in self.items]
        present = {m for panel in series for m in panel}
        rows = 2 if 'M7' in present and len(present)>1 else 1
        inverse = key == cr.INVERSE
        axes = self.fig.subplots(rows,len(series),squeeze=False,sharex='row',sharey='row')
        norm = Normalize(0,max(d.field_kV_cm.max() for panel in series for d in panel.values()) or 1)
        missing = False
        labels = cr.panel_labels(self.names,[read(RUNS/n/'run-config.json') for n in self.names]) if self.comparison else []
        for i, line in enumerate(axes):
            for j,ax in enumerate(line):
                for m,d in series[j].items():
                    if rows==1 or (m=='M7')==(i==1):
                        missing |= cr.draw_module(ax,key,m,d,norm)
                if not ax.has_data():
                    ax.text(.5,.5,'No data',ha='center',transform=ax.transAxes)
                if j==0:
                    ax.set_ylabel(('M7\n' if i else '')+cr.OBSERVABLES[key][1][1],fontsize=11)
                if i==rows-1:
                    ax.set_xlabel(cr.LIFETIME if inverse else cr.FIELD,fontsize=11)
                if labels and not i:
                    ax.set_title(labels[j],fontsize=9)
        self.axes = list(axes.flat)
        if inverse:
            field_scale(self.fig,self.axes,norm.vmax)
        handles = [Line2D([],[],marker=cr.MODULE_MARKERS[m],ls='',color=cr.COLORS[m] if not inverse else '.2',
                          label=m) for m in cr.MODULES if m in present]
        self.fig.legend(handles=handles,loc='outside upper center',ncols=len(handles),fontsize=9,frameon=False)
        if missing:
            self.note.setText('Open markers indicate fixed parameters or unavailable uncertainties.')
        if not self.comparison and any(not d.valid_minimum.all() for d in series[0].values()):
            self.note.setText('Includes results with invalid minima. Inspect individual fits before interpreting.')

    def model(self,key):
        ax = self.fig.subplots()
        self.axes = [ax]
        m = self.module.currentData()
        if key=='recombination.csv':
            data = pd.read_csv(self.physics/key)
            ax.plot(data.field_kV_cm,data.R,color=cr.COLORS[m],label=m)
            ax.fill_between(data.field_kV_cm,data.R_p16,data.R_p84,alpha=.2,color=cr.COLORS[m],label='16–84%')
            ax.set(xlabel=cr.FIELD,ylabel='R(E)')
        else:
            result = read(self.physics/key)
            alpha = key=='alphas.json'
            fields = result['alpha_fields_kV_cm' if alpha else 'lifetime_fields_kV_cm']
            d = self.items[0][m]
            d = d[np.isclose(d.field_kV_cm.to_numpy()[:,None],fields).any(axis=1)]
            cr.draw_module(ax,cr.INVERSE if alpha else 'tau-slow',m,d,Normalize(0,d.field_kV_cm.max()))
            grid = np.linspace(min(result['lifetime_fields_kV_cm']),max(result['lifetime_fields_kV_cm']),250)
            if alpha:
                field_scale(self.fig,ax,d.field_kV_cm.max())
                ax.set(xlabel=cr.LIFETIME,ylabel=r'$1/f_{\rm prompt}$')
                tau_path = self.physics/'tau-slow.json'
                if not tau_path.exists() or not (self.physics/'recombination.csv').exists():
                    self.note.setText('Lifetime parameters unavailable or from a different run. Showing data only.')
                    return
                rates = read(tau_path)
            else:
                rates = result
                ax.set(xlabel=cr.FIELD,ylabel=cr.LIFETIME)
            slow = lifetime(grid,*[rates['parameters'][n]['value'] for n in rates['parameter_order']])
            x,y = grid,slow
            if alpha:
                r = result['exciton_to_ion_ratio_fixed']
                stored = pd.read_csv(self.physics/'recombination.csv')
                values = [rates['parameters'][n]['value'] for n in rates['parameter_order']]
                if not np.allclose(stored.R, escape_probability(stored.field_kV_cm,values,result['tau3_us'])):
                    self.note.setText('Lifetime and R(E) exports disagree. Showing data only.')
                    return
                rec = 1-escape_probability(grid,values,result['tau3_us'])
                exc, recomb = [result['parameters'][n]['value'] for n in result['parameter_order']]
                trip = (r*exc+rec*recomb)/(r+rec)
                x,y = slow,1+slow*trip/(result['tau3_us']*(1-trip))
            ax.plot(x,y,color='#d55e00',lw=1.6,label=fit_label(m,result))
            self.note.setText('Central curve from saved parameters. Bootstrap draws are not stored.')
        ax.legend(fontsize=8)
