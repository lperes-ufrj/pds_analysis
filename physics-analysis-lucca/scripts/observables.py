import numpy as np

from minuit_interactive import build_minuit
from minuit_fit_sources import fit


def case_covariance(m, params):
    if m.fmin is None or not m.valid or not m.accurate or not m.fmin.has_posdef_covar:
        return np.full((3,3), np.nan)
    covariance = np.asarray(m.covariance)
    if not np.allclose(m.values[:], params, rtol=1e-7, atol=1e-9):
        raise RuntimeError('HESSE changed the central fit parameters.')
    return covariance


def record(row, waveform, kernel):
    m, _ = build_minuit(row, waveform, kernel, 'scan')
    params = np.asarray(m.values[:])
    As, Af, tau = params
    at_bounds = any(abs(value-limit) <= 1e-7*max(1.,abs(limit))
                    for name,value in zip(m.parameters,params)
                    for limit in m.limits[name] if np.isfinite(limit))
    chi = m.fcn(m.values)
    if at_bounds:
        covariance = np.full((3,3), np.nan)
    else:
        m.hesse()
        covariance = case_covariance(m, params)
    tau_f = row['tau_fast']
    fast, slow = Af*tau_f, As*tau
    total = fast+slow
    jac = np.array([[0,tau_f,0],[tau,0,As]], dtype=float)
    cov_area = jac @ covariance @ jac.T
    prompt_var = np.nan
    if total > 0:
        grad = np.array([slow,-fast]) / total**2
        prompt_var = grad @ cov_area @ grad
    return dict(module=row['module'], field_kV=row['field_kV'], efield_kVcm=row['efield_kVcm'],
                run=str(row['run']).zfill(6), channels={'M5': '2050;2051', 'M8': '2080;2081'}[row['module']],
                template='Lucca SPE', x_min_us=.25, x_max_us=row['window_end_us'],
                t0_us=row['t0'], tau_fast_us=tau_f, tau_slow=tau, Aslow=As, Afast=Af,
                tau_slow_err=np.sqrt(covariance[2,2]), I_fast=fast, I_slow=slow,
                I_fast_err=np.sqrt(cov_area[0,0]), I_slow_err=np.sqrt(cov_area[1,1]),
                cov_fast_slow=cov_area[0,1], f_prompt=fast/total if total>0 else np.nan,
                f_prompt_err=np.sqrt(max(prompt_var,0)) if np.isfinite(prompt_var) else np.nan,
                chi2=chi, ndof_conditional=m.ndof, shape_at_bound=at_bounds,
                covariance_accurate=np.isfinite(covariance).all())


def derived(data):
    data = data.copy()
    zero = data.loc[data.field_kV.eq(0)].iloc[0]
    F,S,F0,S0 = data.I_fast, data.I_slow, zero.I_fast, zero.I_slow
    if F0 > 0 and S0 > 0:
        data['I_diff'] = S / S0 - F / F0
        covariance = data.cov_fast_slow
        a,b = -1/F0, 1/S0
        az,bz = F/F0**2, -S/S0**2
        variance = (a*a*data.I_fast_err**2 + b*b*data.I_slow_err**2 + 2*a*b*covariance
                    + az**2*zero.I_fast_err**2 + bz**2*zero.I_slow_err**2 + 2*az*bz*zero.cov_fast_slow)
        data['I_diff_err'] = np.sqrt(variance.clip(lower=0))
        data.loc[data.field_kV.eq(0),'I_diff_err'] = 0.
    else:
        data['I_diff'] = np.nan
        data['I_diff_err'] = np.nan
    positive = data.f_prompt.where(data.f_prompt > 0)
    data['inverse_fprompt'] = 1 / positive
    data['inverse_fprompt_err'] = data.f_prompt_err / positive**2
    return data

