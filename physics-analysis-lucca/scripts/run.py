from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

from paths import SCAN2_OUT as out
from alpha_inputs import inputs
from alpha_model import fit, stable_draw, T3
from minuit_fit_sources import load_data
from minuit_onset import tangent_scan
from observables import record, derived

def alphas(case):
    E,t,f,st,sf,c=inputs(*case)
    rates,_,pars,_,chi=fit(E,t,f,st,sf,c,T3)
    rho=c/(st*sf)
    rng=np.random.default_rng([25112026,int(case[0][-1])])
    draws=[]
    for tau in np.random.default_rng(25112026).normal(T3,.020,2000):
        z,w=rng.normal(size=(2,len(t)))
        draws.append(stable_draw(E,t+st*z,f+sf*(rho*z+np.sqrt(1-rho**2)*w),st,sf,c,tau)[0])
    draws=np.asarray(draws)
    se=draws.std(axis=0,ddof=1)
    return dict(module=case[0],method=case[1],alpha_exc=pars[0],sigma_exc=se[0],alpha_rec=pars[1],sigma_rec=se[1],chi2=chi,boundary_fraction=((draws<1e-6)|(draws>1-1e-6)).any(axis=1).mean())


def run(case):
    mod,method=case
    datasets={hv:(dict(r,bin_average=method=='bin-average'),w,k) for hv,(r,w,k) in load_data(mod).items()}
    t0,chi,aligned=tangent_scan(datasets)
    result=derived(pd.DataFrame([dict(record(r,w,k),template='Lucca SPE',method=method,template_run=r['template_run'],
                 tangent_us=r['tangent_reference_us']) for r,w,k in aligned.values()]))
    np.testing.assert_allclose(result.chi2.sum(),chi)
    return result

if __name__=='__main__':
    out.mkdir(parents=True, exist_ok=True)
    cases=[(m,s) for m in ('M5','M8') for s in ('sampled','bin-average')]
    with ProcessPoolExecutor(4) as pool:
        d=pd.concat(pool.map(run,cases))
        d.to_csv(out/'fits.csv',index=False)
        a=list(pool.map(alphas,cases))
    pd.DataFrame(a).to_csv(out/'alphas.csv',index=False)
