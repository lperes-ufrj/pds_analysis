"""Compare zero-field HESSE correlations conditional on the Scan2 onset."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from paths import SCAN2_OUT as output
import fit_correlations as figures

figures.use_logbook_style()
frame = pd.read_csv(output / 'fits.csv', float_precision='round_trip')
zero = frame.loc[frame.field_kV.eq(0)].set_index(['module', 'method'])
parameters = ('A_slow', 'A_fast', 'tau_slow')
matrices = {}
rows = []
for module in ('M5', 'M8'):
    for method in ('sampled', 'bin-average'):
        matrix = figures.waveform_matrix(module, method, zero)
        np.testing.assert_allclose(matrix, matrix.T)
        np.testing.assert_allclose(np.diag(matrix), 1.)
        assert np.linalg.eigvalsh(matrix).min() > 0
        matrices[module, method] = matrix
        print(module, method, matrix[np.triu_indices(3, k=1)])
        for i, x in enumerate(parameters):
            for j, y in enumerate(parameters):
                rows.append({'module': module, 'method': method, 'row': x, 'column': y,
                             'rho': matrix[i, j], 't0_us': zero.loc[(module, method), 't0_us']})
pd.DataFrame(rows).to_csv(output / 'waveform-correlations-zero-field.csv', index=False)
figures.plot(matrices, [r'$A_{\rm slow}$', r'$A_{\rm fast}$', r'$\tau_{\rm slow}$'],
             'waveform-correlations-zero-field')
