import numpy as np
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize

from paths import SCAN2_OUT as OUT
from minuit_fit_sources import load_data
from minuit_interactive import build_minuit
from plot_style import use_logbook_style

def matrix_plot(data,labels,file,left_note):
    fig,axes=plt.subplots(len(data),2,figsize=(7.3,2.85*len(data)),layout='constrained',squeeze=False)
    mapper=ScalarMappable(Normalize(-1,1),cmap='RdBu_r')
    for i,(module,mat) in enumerate(data.items()):
        for j,ax in enumerate(axes[i]):
            if i==0: ax.set_title(['Bin center','Bin average'][j],fontsize=15)
            if j==0: ax.set_ylabel(module,labelpad=10)
            if j==0 or mat is None:
                ax.set(xlim=(0,1),ylim=(0,1),aspect='equal',xticks=[],yticks=[])
                ax.set_facecolor('#f5f5f5')
                ax.text(.5,.5,left_note if j==0 else 'Unidentified\nformation fractions',
                        ha='center',va='center',fontsize=12,linespacing=1.5)
                continue
            ax.imshow(mat,cmap=mapper.cmap,norm=mapper.norm)
            ax.set_xticks(np.arange(len(mat)),labels)
            ax.set_yticks(np.arange(len(mat)),labels)
            ax.tick_params(which='both',length=0)
            for (r,c),val in np.ndenumerate(mat):
                rgb=mapper.to_rgba(val)[:3]
                color='white' if np.dot(rgb,[.2126,.7152,.0722])<.48 else '#161616'
                ax.text(c,r,f'{val:+.2f}',ha='center',va='center',color=color,fontsize=12)
    fig.colorbar(mapper,ax=axes,shrink=.82,aspect=32,pad=.045,label=r'Fit correlation $\rho$',ticks=[-1,-.5,0,.5,1])
    for ext in ('png','pdf'): fig.savefig(OUT/f'{file}.{ext}',dpi=190)
    plt.close(fig)
