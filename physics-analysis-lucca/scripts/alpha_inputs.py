import numpy as np
import pandas as pd

from paths import SCAN2_OUT as OUT
from minuit_fit_sources import load_data
from minuit_interactive import build_minuit
from observables import case_covariance

def inputs(module, method):
    d = pd.read_csv(OUT/'fits.csv',float_precision='round_trip').query('module == @module and method == @method').sort_values('field_kV')
    data = load_data(module)
    covs = []
    for p in d.itertuples():
        row, w, k = data[p.field_kV]
        row = dict(row,t0=p.t0_us,Aslow=p.Aslow,Afast=p.Afast,tau_slow=p.tau_slow,
                   bin_average=method=='bin-average')
        m, _ = build_minuit(row,w,k,'scan')
        chi = m.fcn(m.values)
        np.testing.assert_allclose(chi,p.chi2,rtol=1e-10)
        m.hesse()
        cov = case_covariance(m,m.values[:])
        F,S = p.I_fast,p.I_slow
        grad = np.array([-F*p.tau_slow, S*p.tau_fast_us, -F*p.Aslow])/(F+S)**2
        np.testing.assert_allclose([cov[2,2],grad@cov@grad],[p.tau_slow_err**2,p.f_prompt_err**2],rtol=5e-5)
        covs.append(cov[2]@grad)
    return (*d[['efield_kVcm','tau_slow','f_prompt','tau_slow_err','f_prompt_err']].values.T, np.array(covs))

