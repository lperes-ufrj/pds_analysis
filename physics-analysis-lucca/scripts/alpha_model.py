import numpy as np
from scipy.optimize import curve_fit, least_squares

T3 = 2.10
R = .21

def lifetime(E, a, b, k):
    return 1/(a+b*E/(E+k))

def weights(E, rates, tau):
    a,b,k = rates
    recomb = b/(a+b-1/tau)*k/(k+E)
    return R/(R+recomb)

def odds(p, weight, tau):
    trip = weight*p[0]+(1-weight)*p[-1]
    return trip/((1-trip)*tau)

def fit(E, t, f, st, sf, cov, tau):
    rates = curve_fit(lifetime,E,t,p0=[.66,.12,.15],sigma=st,
                      absolute_sigma=True,bounds=(0,np.inf))[0]
    weight = weights(E,rates,tau)
    def residual(p):
        slope = odds(p,weight,tau)
        variance = (sf/f**2)**2+(slope*st)**2+2*slope*cov/f**2
        return (1/f-1-t*slope)/np.sqrt(variance)
    single = least_squares(residual,[.87],bounds=(0,1))
    double = least_squares(residual,[.80,.92],bounds=(0,1))
    assert single.success and double.success and double.cost <= single.cost+1e-7
    return rates,single.x,double.x,2*single.cost,2*double.cost

def stable_draw(E,t,f,st,sf,c,tau):
    # h=k/(1+k) in field units of kV/cm includes both unsaturated and step limits.
    def residual(par):
        a,d,h=par
        g=np.divide(E,h+(1-h)*E,out=np.zeros_like(E),where=E>0)
        return (1/(a+d*g)-t)/st
    lo=(1e-8,0,0)
    hi=(np.inf,np.inf,1)
    solutions=[least_squares(residual,[.68,.09,h],bounds=(lo,hi),max_nfev=400) for h in (.001,.7)]
    obj=min((o for o in solutions if o.success),key=lambda o:o.cost)
    a,d,h=obj.x
    # At zero field the step limit is approached from positive k.
    scale=d+(a-1/tau)*(1-h)
    c0=d/scale
    frac=np.divide(h,h+E*(1-h),out=np.ones_like(E),where=E>0)
    w=.21/(.21+c0*frac)
    def delta(p):
        x=w*p[0]+(1-w)*p[1]
        y=tau*(1-x)
        return ((1/f-1)*y-t*x)/np.sqrt((sf*y/f**2)**2+(st*x)**2+2*c*x*y/f**2)
    result=least_squares(delta,[.75,.89],bounds=(0,1),max_nfev=800)
    if not result.success:
        result=least_squares(delta,[.72,.72],bounds=(0,1),max_nfev=4000)
    assert result.success
    return result.x,c0
