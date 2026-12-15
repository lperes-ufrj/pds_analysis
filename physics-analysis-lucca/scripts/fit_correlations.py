import numpy as np
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize

from paths import SCAN2_OUT as OUT
from minuit_fit_sources import load_data
from minuit_interactive import build_minuit
from plot_style import use_logbook_style

def waveform_matrix(module,method,frame):
    p=frame.loc[(module,method)]
    row,w,k=load_data(module)[0]
    row=dict(row,t0=p.t0_us,Aslow=p.Aslow,Afast=p.Afast,tau_slow=p.tau_slow,bin_average=method=='bin-average')
    m,_=build_minuit(row,w,k,'scan')
    np.testing.assert_allclose(m.fcn(m.values),p.chi2)
    m.hesse()
    assert m.accurate and m.valid
    return np.asarray(m.covariance.correlation())

def plot(matrices,symbols,name):
    fig,axes=plt.subplots(2,2,figsize=(7.0,5.6),layout='constrained')
    for i,module in enumerate(('M5','M8')):
        for j,method in enumerate(('sampled','bin-average')):
            mat=matrices[module,method]
            ax=axes[i,j]
            im=ax.imshow(mat,cmap='RdBu_r',vmin=-1,vmax=1)
            ax.set_xticks(range(len(symbols)),symbols)
            ax.set_yticks(range(len(symbols)),symbols)
            ax.tick_params(which='both',length=0,pad=4)
            if not i: ax.set_title(('Bin center','Bin average')[j],fontsize=15)
            if not j: ax.set_ylabel(module,labelpad=9)
            for (r,col),v in np.ndenumerate(mat):
                dark=np.dot(im.cmap(im.norm(v))[:3],[.2126,.7152,.0722])<.48
                ax.text(col,r,f'{v:+.3f}',ha='center',va='center',fontsize=13,color='white' if dark else '#151515')
    fig.colorbar(im,ax=axes,shrink=.84,aspect=30,pad=.045,label=r'Fit correlation $\rho$',ticks=[-1,-.5,0,.5,1])
    for ext in ('png','pdf'):
        fig.savefig(OUT/f'{name}.{ext}',dpi=200)
    plt.close(fig)
