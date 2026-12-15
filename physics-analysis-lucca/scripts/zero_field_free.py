"""Refit zero-field waveforms locally from the Scan2 solution with a free onset."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from paths import SCAN2_OUT as output
from matrices import matrix_plot, use_logbook_style
import matrices
from minuit_fit_sources import load_data
from minuit_interactive import build_minuit

fits = pd.read_csv(output / 'fits.csv', float_precision='round_trip').query('field_kV==0')
results, correlations, plot_data = [], [], {}
for p in fits.itertuples():
    row, wave, kernel = load_data(p.module)[0]
    average = p.method == 'bin-average'
    row.update(t0=p.t0_us, tangent_reference_us=p.tangent_us, Aslow=p.Aslow,
               Afast=p.Afast, tau_slow=p.tau_slow, bin_average=average)
    m, model = build_minuit(row, wave, kernel, 'free')
    m.errors['t0'] = .0001
    np.testing.assert_allclose(m.fcn(m.values), p.chi2)
    m.migrad(ncall=4000)
    m.hesse()
    t0, slow, fast, tau = m.values[:]
    if average:
        assert m.valid and m.accurate and not m.fmin.has_parameters_at_limit
        correlation = np.asarray(m.covariance.correlation())
        assert np.linalg.eigvalsh(correlation).min() > 0
        plot_data[p.module] = correlation
        for i, first in enumerate(m.parameters):
            for j, second in enumerate(m.parameters):
                correlations.append(dict(module=p.module, method=p.method, row=first,
                                         column=second, rho=correlation[i,j]))
    else:
        # Sub-tick timing shifts can be compensated by rescaling amplitudes.
        # Use an interior point of the same sampled onset interval.
        t = wave['time']
        i = np.searchsorted(t,t0)
        shift = .5*(t[i-1]+t[i])-t0
        np.testing.assert_allclose(model(t0,slow,fast,tau),
                                   model(t0+shift,slow*np.exp(-shift/tau),
                                         fast*np.exp(-shift/row['tau_fast']),tau),
                                   atol=1e-12)
    results.append(dict(module=p.module,method=p.method,t0_seed_us=p.t0_us,
                        t0_fit_us=t0,chi2_seed=p.chi2,chi2_fit=m.fval,valid_minimum=m.valid,
                        accurate_hesse=m.accurate,forced_posdef=m.fmin.has_made_posdef_covar,
                        rho_t0_Afast=correlation[0,2] if average else np.nan))
summary = pd.DataFrame(results)
print(summary.to_string(index=False))
summary.to_csv(output / 'zero-field-free-fit.csv',index=False)
pd.DataFrame(correlations).to_csv(output / 'zero-field-free-correlations.csv',index=False)
use_logbook_style()
matrix_plot(plot_data,[r'$t_0$',r'$A_{\rm slow}$',r'$A_{\rm fast}$',r'$\tau_{\rm slow}$'],
            'zero-field-free-correlations','Singular Hessian\nFree sub-bin onset')
