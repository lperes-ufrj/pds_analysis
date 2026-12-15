"""Equation controls for the waveform tab."""
import json
from PySide6.QtWidgets import (QWidget, QVBoxLayout, QHBoxLayout, QFormLayout,
    QLineEdit, QPushButton, QLabel, QTableWidget, QTableWidgetItem, QHeaderView,
    QCheckBox)
from random_fit import DEFAULT, ROOT, folder_name, validate


class RandomEditor(QWidget):
    def __init__(self):
        super().__init__()
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0,0,0,0)
        form = QFormLayout()
        form.setFieldGrowthPolicy(QFormLayout.AllNonFixedFieldsGrow)
        self.name = QLineEdit()
        self.name.setPlaceholderText('Name under results/random_fits')
        self.model = QLineEdit(DEFAULT)
        form.addRow('Fit name', self.name)
        form.addRow('Emission L(t)', self.model)
        layout.addLayout(form)
        note = QLabel('Times in µs. Emission is zero before t0. The selected template is convolved automatically. '
                      'Use * for products. Add a row for each new parameter.')
        note.setWordWrap(True)
        note.setObjectName('hint')
        layout.addWidget(note)
        line = QHBoxLayout()
        line.addWidget(QLabel('Additional parameters'))
        line.addStretch()
        for text,action in [('Add parameter',self.add),('Remove row',self.remove)]:
            button = QPushButton(text)
            button.clicked.connect(action)
            line.addWidget(button)
        layout.addLayout(line)
        self.table = QTableWidget(0,5)
        self.table.setHorizontalHeaderLabels(['Name','Initial','Minimum','Maximum','Fixed'])
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.table.setFixedHeight(100)
        self.table.hide()
        layout.addWidget(self.table)
        self.edit = QCheckBox('Redefine integrals or prompt fraction')
        layout.addWidget(self.edit)
        self.eqs = {}
        derived = QFormLayout()
        derived.setFieldGrowthPolicy(QFormLayout.AllNonFixedFieldsGrow)
        for key, value in [('I_fast','Afast*tau_fast'),('I_slow','Aslow*tau_slow'),
                           ('I_int',''),('f_prompt','I_fast/(I_fast+I_slow)')]:
            box = self.eqs[key] = QLineEdit(value)
            box.setReadOnly(True)
            if not value:
                box.setPlaceholderText('Optional intermediate integral')
            self.edit.toggled.connect(lambda checked,b=box:b.setReadOnly(not checked))
            derived.addRow(key,box)
        self.defaults = {k:b.text() for k,b in self.eqs.items()}
        self.edit.toggled.connect(self.toggle)
        layout.addLayout(derived)
        note = QLabel('Default integrals include only fast and slow. Include extra light explicitly in the equations. '
                      'Set the integral of a removed component to 0.')
        note.setObjectName('hint')
        note.setWordWrap(True)
        layout.addWidget(note)

    def toggle(self, enabled):
        if enabled:
            for k,v in getattr(self,'custom',{}).items():
                self.eqs[k].setText(v)
        else:
            self.custom = {k:b.text() for k,b in self.eqs.items()}
            for k,v in self.defaults.items():
                self.eqs[k].setText(v)

    def add(self):
        i = self.table.rowCount()
        self.table.insertRow(i)
        for j in range(4):
            self.table.setItem(i,j,QTableWidgetItem(''))
        self.table.setCellWidget(i,4,QCheckBox())
        self.table.show()
        self.table.setCurrentCell(i,0)
        self.table.editItem(self.table.item(i,0))

    def remove(self):
        i = self.table.currentRow()
        if i >= 0:
            self.table.removeRow(i)
        self.table.setVisible(bool(self.table.rowCount()))

    def command(self, settings):
        extra = {}
        for i in range(self.table.rowCount()):
            name,start,lo,hi = [self.table.item(i,j).text().strip() for j in range(4)]
            if not name or name in extra or not start:
                raise ValueError(f'Provide a unique name and initial value in row {i+1}.')
            extra[name] = [float(start),float(lo) if lo else None,float(hi) if hi else None,
                           self.table.cellWidget(i,4).isChecked()]
        spec = dict(name=self.name.text().strip(),model=self.model.text().strip(),extra=extra,
                    equations={k:b.text().strip() for k,b in self.eqs.items()},settings=settings)
        validate(spec)
        if (ROOT/folder_name(spec)).exists():
            raise ValueError('This fit already exists. Choose another name.')
        return ['scripts/random_fit.py', json.dumps(spec,separators=(',',':'))]
