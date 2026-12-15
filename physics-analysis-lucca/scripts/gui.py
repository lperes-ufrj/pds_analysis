"""Standalone Qt launcher for the three PDS analysis commands."""
from pathlib import Path
from data_viewer import Viewer, WAVE, PHYSICS
from random_editor import RandomEditor
import math
import re
import shlex
import sys

from PySide6.QtCore import Qt, QProcess, QTimer, QUrl
from PySide6.QtGui import QPainter, QPixmap, QDesktopServices, QTextCursor
from PySide6.QtWidgets import (
    QTreeView, QHeaderView, QFileSystemModel, QFrame, QSplitter, QTextBrowser, QGraphicsView, QGraphicsScene,
    QApplication, QCheckBox, QComboBox, QFormLayout, QGridLayout, QGroupBox,
    QHBoxLayout, QLabel, QLineEdit, QMessageBox, QPlainTextEdit, QPushButton,
    QScrollArea, QSpinBox, QTabWidget, QVBoxLayout, QWidget,
)

ROOT = Path(__file__).resolve().parents[1]
RUNS = ROOT / 'results' / 'waveform-runs'
MODULES = 'C1 C2 C4 M5 M6 M7 M8'.split()
METRICS = 'Afast Aslow Aint Ifast Islow Iint tau-fast tau-slow tau-int fprompt 1/fprompt Idiff t0 chi2-ndof'.split()
PROGRAMS = ('run_analysis.py', 'fit-physics.py', 'compare.py')


def combo(*values):
    box = QComboBox()
    box.addItems(values)
    box.setMinimumContentsLength(12)
    box.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
    return box


def choices(layout, title, labels):
    group = QGroupBox(title + '   ·   Leave blank for all')
    grid = QGridLayout(group)
    buttons = {}
    for i, name in enumerate(labels):
        buttons[name] = QCheckBox(name)
        grid.addWidget(buttons[name], i // 7, i % 7)
    layout.addWidget(group)
    return buttons


def selected(buttons):
    return [name for name, button in buttons.items() if button.isChecked()]


def row(*items):
    layout = QHBoxLayout()
    layout.setSpacing(9)
    for item in items:
        layout.addWidget(item)
    return layout


def number(edit, label, positive=False):
    raw = edit.text().strip()
    try:
        value = float(raw)
        if math.isfinite(value) and (value > 0 if positive else value >= 0):
            return value
    except ValueError:
        pass
    raise ValueError(f'{label} must be a {"positive" if positive else "nonnegative"} number.')


STYLE = """
QWidget {color:#1b3148; font-size:14px}
QWidget#app {background:#f2f5f8}
QLabel#title {font-size:23px; font-weight:700; color:#112d43}
QLabel#section {font-size:12px; font-weight:700; color:#486279; letter-spacing:1px}
QLabel#hint {color:#536b7f; font-size:13px}
QFrame#sidebar, QTabWidget::pane {background:white; border:1px solid #d6dfe7; border-radius:9px}
QTabBar::tab {background:transparent; padding:10px 13px; color:#4c6377; border-bottom:3px solid transparent}
QTabBar::tab:selected {color:#006d62; border-bottom:3px solid #008875; font-weight:bold}
QTabBar::tab:hover {background:#e4f0f1}
QScrollArea, QWidget#page, QTextBrowser, QTreeView {background:white; border:none}
QTreeView {font-size:13px; outline:none; selection-background-color:#d5eee9; selection-color:#105b52}
QTreeView::item {height:29px; border-radius:4px}
QTreeView::item:hover {background:#edf4f7}
QGroupBox {background:#f1f6f8; border:0; border-radius:8px; padding:28px 6px 6px}
QGroupBox::title {subcontrol-origin:margin; left:14px; top:10px; color:#445f73; font-size:13px}
QCheckBox {spacing:6px; min-height:23px}
QCheckBox::indicator {width:16px; height:16px}
QLineEdit, QComboBox, QSpinBox, QPushButton {background:white; border:1px solid #c7d4df;
    border-radius:6px; padding:5px 9px; min-height:21px; selection-background-color:#007766; selection-color:white}
QLineEdit:focus, QComboBox:focus, QSpinBox:focus {border-color:#008776}
QPushButton:hover {background:#e4f4f0; border-color:#89bdb6}
QPushButton:pressed {background:#d3ebe9}
QPushButton#run {background:#007668; color:white; border-color:#007668; font-weight:bold; min-width:86px}
QPushButton#run:hover {background:#006056}
QPushButton:disabled, QLineEdit:disabled, QPushButton#run:disabled {background:#e9eef2; color:#8796a4; border-color:#e1e8ee}
QPlainTextEdit {background:#162d40; color:#e3f0f5; font-family:monospace; font-size:12px;
    padding:8px; border:none; border-radius:7px}
QSplitter::handle {background:transparent}
"""


def label(text, style='hint'):
    item = QLabel(text)
    item.setObjectName(style)
    item.setWordWrap(True)
    return item


class Figure(QGraphicsView):
    def __init__(self):
        super().__init__()
        self.setScene(QGraphicsScene(self))
        self.setDragMode(QGraphicsView.ScrollHandDrag)
        self.setRenderHint(QPainter.SmoothPixmapTransform)
        self.setTransformationAnchor(QGraphicsView.AnchorUnderMouse)
        self.auto = True
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.setVerticalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.setFrameShape(QFrame.NoFrame)

    def fit(self):
        self.auto = True
        if self.scene().items():
            self.fitInView(self.sceneRect(), Qt.KeepAspectRatio)

    def zoom(self, factor):
        if 0.005 < self.transform().m11() * factor < 30:
            self.auto = False
            self.scale(factor, factor)

    def wheelEvent(self, event):
        self.zoom(1.15 if event.angleDelta().y() > 0 else 1/1.15)
        event.accept()

    def resizeEvent(self, event):
        super().resizeEvent(event)
        if self.auto:
            self.fit()


class Launcher(QWidget):
    def __init__(self):
        super().__init__()
        self.setObjectName('app')
        self.setWindowTitle('PDS Analysis')
        size = self.screen().availableGeometry()
        self.resize(min(1240, size.width()-32), min(835, size.height()-46))
        self.setStyleSheet(STYLE)
        main = QVBoxLayout(self)
        main.setContentsMargins(18, 12, 18, 14)
        main.setSpacing(10)
        header = row(label('PDS Analysis', 'title'))
        header.addStretch()
        toggle = QPushButton('Folders')
        toggle.clicked.connect(lambda: self.sidebar.setVisible(self.sidebar.isHidden()))
        refresh = QPushButton('Refresh runs')
        refresh.clicked.connect(self.refresh)
        header.addWidget(toggle)
        header.addWidget(refresh)
        main.addLayout(header)
        split = QSplitter(Qt.Horizontal)
        split.setHandleWidth(14)
        main.addWidget(split)
        self.sidebar = QFrame()
        self.sidebar.setObjectName('sidebar')
        self.sidebar.setMinimumWidth(205)
        split.addWidget(self.sidebar)
        side = QVBoxLayout(self.sidebar)
        side.setContentsMargins(12, 16, 12, 12)
        side.addWidget(label('PROJECT FILES', 'section'))
        self.location = combo('Results', 'Waveform runs', 'Comparisons', 'Inputs', 'Project')
        side.addWidget(self.location)
        self.files = QFileSystemModel(self)
        self.files.setReadOnly(True)
        self.tree = QTreeView()
        self.tree.setModel(self.files)
        self.tree.setHeaderHidden(True)
        self.tree.setIndentation(14)
        self.tree.setAnimated(False)
        self.tree.setSortingEnabled(True)
        self.tree.sortByColumn(0, Qt.AscendingOrder)
        for col in range(1, 4):
            self.tree.hideColumn(col)
        self.tree.header().setStretchLastSection(False)
        self.tree.header().setSectionResizeMode(0, QHeaderView.ResizeToContents)
        self.tree.setHorizontalScrollMode(QTreeView.ScrollPerPixel)
        self.location.currentIndexChanged.connect(self.browse)
        self.browse(0)
        self.tree.selectionModel().currentChanged.connect(self.select_file)
        self.tree.doubleClicked.connect(self.open_file)
        side.addWidget(self.tree, 1)
        side.addWidget(label('Select a figure to preview it. Double-click a file to open it externally.'))
        explore = QPushButton('Explore data')
        explore.clicked.connect(lambda: self.explore(self.tree.currentIndex()))
        side.addWidget(explore)
        self.use = QPushButton('Use selected run')
        self.use.setEnabled(False)
        self.use.clicked.connect(self.use_run)
        side.addWidget(self.use)
        reveal = QPushButton('Open folder')
        reveal.clicked.connect(self.open_directory)
        side.addWidget(reveal)
        right = QSplitter(Qt.Vertical)
        right.setHandleWidth(10)
        split.addWidget(right)
        split.setSizes([305, 880])
        split.setStretchFactor(1, 1)
        self.tabs = QTabWidget()
        right.addWidget(self.tabs)
        self.waveform(self.page('Waveform fit'))
        self.physics(self.page('Physics fit'))
        self.comparison(self.page('Comparison'))
        self.figure_page()
        self.viewer = Viewer()
        self.tabs.addTab(self.viewer, 'Explore')
        self.help_page()
        self.refresh()
        console = QWidget()
        layout = QVBoxLayout(console)
        layout.setContentsMargins(0, 0, 0, 0)
        right.addWidget(console)
        right.setSizes([590, 145])
        right.setStretchFactor(0, 1)
        self.log = QPlainTextEdit()
        self.log.setReadOnly(True)
        self.log.setMaximumBlockCount(5000)
        self.state = QLabel('Ready')
        self.run = QPushButton('Run')
        self.run.setObjectName('run')
        self.run.clicked.connect(lambda: self.launch())
        self.preview = QPushButton('Preview command')
        self.preview.clicked.connect(lambda: self.launch(preview=True))
        self.stop = QPushButton('Stop')
        self.stop.clicked.connect(self.cancel)
        self.stop.setEnabled(False)
        controls = row(self.state, self.preview, self.stop, self.run)
        controls.setStretch(0, 1)
        layout.addLayout(controls)
        layout.addWidget(self.log, 1)
        self.log.setPlainText('Output will appear here. Rerunning a module replaces its results for the same settings.')
        self.process = None
        self.tabs.currentChanged.connect(self.buttons)
        self.tabs.setCurrentWidget(self.viewer)
        self.buttons()

    def buttons(self):
        index = self.tabs.currentIndex()
        active = self.process is None and index < 3
        self.run.setText(('Run fit', 'Run fit', 'Compare', 'Run', 'Run', 'Run')[index])
        self.run.setEnabled(active)
        self.preview.setEnabled(active)

    def browse(self, index):
        self.directory = [RUNS.parent, RUNS, RUNS.parent/'comparisons', ROOT/'inputs', ROOT][index]
        self.tree.setRootIndex(self.files.setRootPath(str(self.directory)))
        if hasattr(self, 'use'):
            self.use.setEnabled(False)

    def open_directory(self):
        index = self.tree.currentIndex()
        path = Path(self.files.filePath(index)) if index.isValid() else self.directory
        QDesktopServices.openUrl(QUrl.fromLocalFile(str(path if path.is_dir() else path.parent)))

    def open_file(self, index):
        path = Path(self.files.filePath(index))
        if path.is_file():
            QDesktopServices.openUrl(QUrl.fromLocalFile(str(path)))

    def use_run(self):
        self.refresh()
        if self.tabs.currentIndex() == 2:
            if self.chosen in [b.currentText() for b in self.folders]:
                return
            box = next((b for b in self.folders if not b.currentText()), None)
            if box is None:
                QMessageBox.information(self, 'Comparison', 'Clear a run before adding another.')
                return
            box.setCurrentText(self.chosen)
        elif re.fullmatch(r'[\w.-]+', self.chosen):
            self.source.setCurrentText(self.chosen)
            self.tabs.setCurrentIndex(1)
        else:
            QMessageBox.warning(self, 'Run name', 'Physics fits do not accept spaces in run names.')

    def explore(self, index):
        path = Path(self.files.filePath(index))
        for root in [RUNS, RUNS.parent/'random_fits', RUNS.parent/'comparisons']:
            if path.is_relative_to(root) and path != root:
                parts = path.relative_to(root).parts
                module = next((part for part in parts if part in MODULES), None)
                key = path.name if path.name in PHYSICS else None
                field = None
                if path.parent.name in ('residuals','parameters','waveforms') and path.stem.endswith('kV'):
                    key, field = WAVE, path.stem
                elif path.name == 'by-electric-field.csv':
                    key = 'tau-slow'
                elif root.name == 'comparisons' and path.suffix=='.png':
                    key = path.stem
                self.viewer.refresh(root/parts[0],module,key,field)
                break
        self.tabs.setCurrentWidget(self.viewer)

    def select_file(self, index):
        path = Path(self.files.filePath(index))
        parts = path.relative_to(RUNS).parts if path.is_relative_to(RUNS) else ()
        self.chosen = parts[0] if parts else ''
        self.use.setEnabled(bool(parts) and (RUNS/self.chosen).is_dir())
        if path.name in PHYSICS or path.name in ('by-electric-field.csv','comparison.json','run-config.json') or (
                (parts or path.is_relative_to(RUNS.parent/'random_fits')) and path.stem.endswith('kV') and path.suffix in ('.csv','.json')):
            self.explore(index)
            return
        if path.suffix.lower() not in ('.png', '.jpg', '.jpeg', '.bmp', '.webp'):
            return
        pix = QPixmap(str(path))
        if pix.isNull():
            self.caption.setText('Cannot load ' + path.name)
            self.figure.scene().clear()
        else:
            self.caption.setText(path.name)
            self.caption.setToolTip(str(path))
            scene = self.figure.scene()
            scene.clear()
            scene.addPixmap(pix)
            scene.setSceneRect(scene.itemsBoundingRect())
        self.tabs.setCurrentIndex(3)
        self.figure.fit()

    def figure_page(self):
        layout = self.page('Figures')
        self.caption = label('Select an image from the project folders.')
        self.caption.setMinimumWidth(0)
        self.figure = Figure()
        tools = row(self.caption)
        tools.setStretch(0, 1)
        for text, callback in [('−', lambda: self.figure.zoom(.8)), ('+', lambda: self.figure.zoom(1.25)), ('Fit', self.figure.fit)]:
            button = QPushButton(text)
            button.clicked.connect(callback)
            tools.addWidget(button)
        layout.addLayout(tools)
        layout.addWidget(self.figure, 1)

    def help_page(self):
        layout = self.page('Help')
        docs = ROOT / 'HELP ME'
        picker = combo('Quick start', 'Command reference', 'Installation', 'Random function fit')
        reader = QTextBrowser()
        reader.setOpenLinks(False)
        reader.anchorClicked.connect(lambda url: picker.setCurrentIndex(1 if url.fileName()=='flags.md' else 0))
        reader.document().setDefaultStyleSheet("""
            body {color:#19394b; font-size:15px}
            h1 {color:#10534e; font-size:23px; margin-bottom:14px}
            h2 {font-size:17px; color:#006e64; margin-top:18px}
            code, pre {font-family:Menlo; font-size:12px; background-color:#eff5f6}
            p,li {margin-bottom:8px}
        """)
        def display(index):
            try:
                if index == 2:
                    text = '# Installation\n\nFrom the project root, install the GUI and analysis dependencies.\n\n'
                    text += '```sh\npython3 -m pip install -r "HELP ME/requirements-gui.txt"\n```\n'
                    for title,name in [('Analysis','requirements.txt'),('Interface','requirements-gui.txt')]:
                        text += f'\n## {title}\n\n' + ''.join(f'- {line}\n' for line in (docs/name).read_text().splitlines() if line and not line.startswith('-r'))
                else:
                    text = (docs/('README.md','flags.md',None,'random-fit.md')[index]).read_text()
                reader.setMarkdown(text)
                reader.verticalScrollBar().setValue(0)
            except OSError as exc:
                reader.setPlainText(str(exc))
        picker.currentIndexChanged.connect(display)
        display(0)
        layout.addWidget(picker)
        layout.addWidget(reader, 1)

    def page(self, title):
        area = QScrollArea()
        area.setWidgetResizable(True)
        page = QWidget()
        page.setObjectName('page')
        area.setWidget(page)
        self.tabs.addTab(area, title)
        layout = QVBoxLayout(page)
        layout.setContentsMargins(18, 16, 18, 16)
        layout.setSpacing(13)
        return layout

    def waveform(self, layout):
        self.modules = choices(layout, 'ARAPUCAs', MODULES)
        grid = QGridLayout()
        grid.setHorizontalSpacing(16)
        grid.setVerticalSpacing(10)
        grid.setColumnStretch(1, 1)
        grid.setColumnStretch(3, 1)
        layout.addLayout(grid)
        self.template = combo('Lucca', 'Boza', 'Waffles')
        self.onset = combo('Free', 'Scan', 'Scan2')
        self.bins = combo('Average', 'Center')
        self.xscale = combo('Linear', 'Log')
        self.yscale = combo('Log', 'Linear')
        self.voltage, self.minimum, self.maximum, self.fast = [QLineEdit() for _ in range(4)]
        for edit, hint in zip((self.voltage, self.minimum, self.maximum, self.fast),
                              ('All fields', 'Fitted t0', 'Module default', '6')):
            edit.setPlaceholderText(hint)
        self.free = QCheckBox('Free')
        self.free.toggled.connect(self.fast.setDisabled)
        self.extra = QCheckBox('Intermediate component')
        self.native = QCheckBox('Interactive Minuit')
        for i, (label, widget) in enumerate([
            ('Template', self.template), ('Voltage (kV)', self.voltage),
            ('Onset t₀', self.onset), ('Bin model', self.bins),
            ('Start (µs)', self.minimum), ('End (µs)', self.maximum),
            ('Time axis', self.xscale), ('Amplitude axis', self.yscale),
        ]):
            grid.addWidget(QLabel(label), i // 2, 2 * (i % 2))
            grid.addWidget(widget, i // 2, 2 * (i % 2) + 1)
        grid.addWidget(QLabel('τ fast (ns)'), 4, 0)
        grid.addLayout(row(self.fast, self.free), 4, 1)
        grid.addWidget(self.extra, 4, 2, 1, 2)
        fields, templates = QPushButton('List fields'), QPushButton('List templates')
        fields.clicked.connect(lambda: self.launch('--list-fields'))
        templates.clicked.connect(lambda: self.launch('--list-templates'))
        layout.addLayout(row(self.native, fields, templates))
        self.random = QCheckBox('Random function fit')
        self.editor = RandomEditor()
        self.editor.hide()
        self.random.toggled.connect(self.editor.setVisible)
        self.random.toggled.connect(self.extra.setDisabled)
        self.random.toggled.connect(lambda checked: self.extra.setVisible(not checked))
        layout.addWidget(self.random)
        layout.addWidget(self.editor)
        layout.addStretch()

    def physics(self, layout):
        form = QFormLayout()
        form.setFieldGrowthPolicy(QFormLayout.AllNonFixedFieldsGrow)
        form.setSpacing(12)
        layout.addLayout(form)
        self.source = combo()
        self.model = combo('Both fits', 'Triplet fractions', 'Slow lifetime')
        self.samples = QSpinBox()
        self.samples.setRange(2, 2147483647)
        self.samples.setValue(2000)
        self.inspect = QCheckBox('Interactive Minuit')
        form.addRow('Waveform run', self.source)
        form.addRow('Fit', self.model)
        form.addRow('Bootstrap samples', self.samples)
        form.addRow(self.inspect)
        layout.addStretch()

    def comparison(self, layout):
        form = QFormLayout()
        form.setFieldGrowthPolicy(QFormLayout.AllNonFixedFieldsGrow)
        form.setSpacing(12)
        layout.addLayout(form)
        self.folders = [combo() for _ in range(3)]
        for label, box in zip(('Run 1', 'Run 2', 'Run 3 (optional)'), self.folders):
            form.addRow(label, box)
        self.compare_modules = choices(layout, 'ARAPUCAs', MODULES)
        self.metrics = choices(layout, 'Observables', METRICS)
        layout.addStretch()

    def refresh(self):
        self.viewer.refresh()
        names = sorted(p.name for p in RUNS.glob('*') if p.is_dir() and not p.name.startswith('.'))
        for box in [self.source, *self.folders]:
            current = box.currentText()
            box.clear()
            available = [n for n in names if re.fullmatch(r'[\w.-]+', n)] if box is self.source else names
            box.addItems(['', *available])
            box.setCurrentText(current)

    def arguments(self, action=None):
        tab = self.tabs.currentIndex()
        args = [PROGRAMS[tab]]
        if tab == 0:
            args += ['--arapuca-' + m.lower() for m in selected(self.modules)]
            args.append('--' + self.template.currentText().lower())
            if action:
                return args + [action]
            for flag, box in [('t0', self.onset), ('bin', self.bins),
                              ('xlabel', self.xscale), ('ylabel', self.yscale)]:
                args.append('--' + flag + '-' + box.currentText().lower())
            if self.voltage.text().strip():
                args += ['--field-kv', str(number(self.voltage, 'Voltage'))]
            lower = 0
            if self.minimum.text().strip():
                lower = number(self.minimum, 'Start')
                args += ['--xmin', str(lower)]
            if self.maximum.text().strip():
                upper = number(self.maximum, 'End', True)
                if upper <= lower:
                    raise ValueError('End must exceed start.')
                args += ['--xmax', str(upper)]
            if self.free.isChecked():
                args.append('--taw_fast-free')
            elif self.fast.text().strip():
                args.append('--taw_fast-' + str(number(self.fast, 'Fast lifetime', True)))
            if self.random.isChecked():
                return self.editor.command(dict(
                    modules=selected(self.modules),template=self.template.currentText().lower(),
                    binning=self.bins.currentText().lower(),t0_mode=self.onset.currentText().lower(),
                    xscale=self.xscale.currentText().lower(),yscale=self.yscale.currentText().lower(),
                    field=float(self.voltage.text()) if self.voltage.text().strip() else None,
                    xmin=lower if self.minimum.text().strip() else None,
                    xmax=upper if self.maximum.text().strip() else None,
                    fast=6 if self.free.isChecked() or not self.fast.text().strip() else float(self.fast.text()),
                    free=self.free.isChecked(),interactive=self.native.isChecked()))
            if self.extra.isChecked():
                args.append('--intermediate')
            if self.native.isChecked():
                args.append('--interactive')
        elif tab == 1:
            if not self.source.currentText():
                raise ValueError('Select a waveform run.')
            args += ['--folder', self.source.currentText(), '--bootstrap', str(self.samples.value())]
            args += [[], ['--alphas'], ['--taw_slow']][self.model.currentIndex()]
            if self.inspect.isChecked():
                args.append('--interactive')
        else:
            names = [b.currentText() for b in self.folders if b.currentText()]
            if len(names) < 2 or len(set(names)) != len(names):
                raise ValueError('Select two or three distinct runs.')
            for name in names:
                args += ['--folder', name]
            args += ['--' + m.lower() for m in selected(self.compare_modules)]
            args += ['--' + m for m in selected(self.metrics)]
        return args

    def launch(self, action=None, preview=False):
        if self.process is not None:
            return
        try:
            args = self.arguments(action)
        except ValueError as error:
            QMessageBox.warning(self, 'Check settings', str(error))
            return
        self.log.setPlainText(shlex.join([sys.executable, *args]) + '\n')
        if preview:
            return
        self.command = args
        self.output_text = ''
        proc = self.process = QProcess(self)
        proc.setWorkingDirectory(str(ROOT))
        proc.setProcessChannelMode(QProcess.MergedChannels)
        proc.readyReadStandardOutput.connect(self.read_output)
        proc.finished.connect(self.finished)
        proc.errorOccurred.connect(self.failed)
        self.buttons()
        self.stop.setEnabled(True)
        self.state.setText('Running…')
        proc.start(sys.executable, ['-u', *args])

    def read_output(self):
        self.log.moveCursor(QTextCursor.End)
        chunk = bytes(self.process.readAllStandardOutput()).decode(errors='replace')
        self.output_text = (self.output_text + chunk)[-65536:]
        self.log.insertPlainText(chunk)

    def failed(self, error):
        if error == QProcess.FailedToStart:
            self.log.appendPlainText(self.process.errorString())
            self.finished(1)

    def finished(self, code, status=QProcess.NormalExit):
        self.read_output()
        self.process.deleteLater()
        self.process = None
        self.state.setText('Stopped' if not self.stop.isEnabled() else
                           'Completed' if code == 0 and status == QProcess.NormalExit else 'Failed — see output')
        self.stop.setEnabled(False)
        self.buttons()
        self.refresh()

        if self.state.text() == 'Completed':
            self.show_results()

    def show_results(self):
        args = self.command
        modules = [a.split('-')[-1].upper() for a in args if a.startswith('--arapuca-')]
        for line in reversed(self.output_text.splitlines()):
            if line.startswith('Fit exports: '):
                path = Path(line.split(': ',1)[1])
                module = next((m for m in modules or MODULES if (path/m).is_dir()),None)
                self.viewer.refresh(path,module,WAVE)
            elif line.startswith('Results: ') and args[0]==PROGRAMS[1]:
                output = Path(line.split(': ',1)[1])
                key = 'alphas.json' if '--alphas' in args else 'tau-slow.json'
                module = next((m for m in MODULES if (output/m/key).exists()),None)
                self.viewer.refresh(output.parent,module,key)
            elif args[0]==PROGRAMS[2] and line.endswith('.png'):
                self.viewer.refresh(Path(line).parent,'All',Path(line).stem)
            else:
                continue
            self.tabs.setCurrentWidget(self.viewer)
            return

    def cancel(self):
        proc = self.process
        self.stop.setEnabled(False)
        self.state.setText('Stopping…')
        proc.terminate()
        QTimer.singleShot(3000, lambda: proc.kill() if self.process is proc else None)

    def closeEvent(self, event):
        if self.process is not None:
            event.ignore()
            QMessageBox.information(self, 'Analysis running', 'Stop the current analysis before closing.')
        else:
            event.accept()


if __name__ == '__main__':
    app = QApplication(sys.argv)
    app.setStyle("Fusion")
    if hasattr(app.styleHints(), 'setColorScheme'):
        app.styleHints().setColorScheme(Qt.ColorScheme.Light)
    window = Launcher()
    window.show()
    sys.exit(app.exec())
