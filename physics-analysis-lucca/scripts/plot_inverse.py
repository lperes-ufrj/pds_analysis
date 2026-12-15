from run import out
import sys
from plot_style import use_logbook_style
from matplotlib import pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
from matplotlib.lines import Line2D
import pandas as pd
d=pd.read_csv(out/'fits.csv')
use_logbook_style()
fig,axes=plt.subplots(1,2,figsize=(10,4.2),layout='constrained')
cmap=plt.get_cmap('cividis')
norm=Normalize(0,d.efield_kVcm.max())
for ax,(mod,marker) in zip(axes,[('M5','s'),('M8','o')]):
    for method in ['sampled','bin-average']:
        s=d[(d.module==mod)&(d.method==method)]
        colors=cmap(norm(s.efield_kVcm))
        avg=method=='bin-average'
        ax.errorbar(s.tau_slow,s.inverse_fprompt,xerr=s.tau_slow_err,yerr=s.inverse_fprompt_err,fmt='none',ecolor='.68',lw=.8)
        ax.scatter(s.tau_slow,s.inverse_fprompt,s=36,marker=marker,edgecolors='.2' if avg else colors,facecolors=colors if avg else 'none',linewidths=.7 if avg else 1.4,zorder=3)
    ax.set(xlabel=r'Slow lifetime $\tau_{\rm slow}$ ($\mu$s)',ylabel=r'$1/f_{\rm prompt}$')
    ax.text(.04,.94,mod,transform=ax.transAxes,va='top')
hs=[Line2D([],[],ls='none',marker='o',mec='.15',mfc=c,label=l) for c,l in [('none','Bin center'),('.2','Bin average')]]
fig.legend(handles=hs,loc='outside upper center',ncol=2,frameon=False)
fig.colorbar(ScalarMappable(norm,cmap),ax=axes,label='Electric field (kV/cm)',pad=.02)
for ext in ['pdf','png']:fig.savefig(out/f'inverse.{ext}',dpi=185)
