"""Overlay the free-onset best fits on each waveform in the original fit window."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from run import out as OUT, load_data
from minuit_interactive import build_minuit
from fit_export import fit_legend
from plot_style import use_logbook_style
use_logbook_style()
data=pd.read_csv(OUT/'fits.csv',float_precision='round_trip')
with PdfPages(OUT/'waveform-fits.pdf') as pdf:
    for mod in ('M5','M8'):
        sets=load_data(mod)
        fields=sorted(sets)
        for pos in range(0,len(fields),6):
            fig,axes=plt.subplots(3,2,figsize=(13.4,12.5),layout='constrained')
            for ax,hv in zip(axes.flat,fields[pos:pos+6]):
                row,w,k=sets[hv]
                mask=w['mask'] & (w['time']>=.82)
                t=w['time'][mask]
                ax.plot(t,w['observed'][mask],'.',ms=2.7,color='.23',label='Mean waveform')
                for rec in data[(data.module==mod)&(data.field_kV==hv)].itertuples():
                    avg=rec.method=='bin-average'
                    settings=dict(row, bin_average=avg, t0=rec.t0_us, Aslow=rec.Aslow,
                                  Afast=rec.Afast, tau_slow=rec.tau_slow)
                    fit,model=build_minuit(settings,w,k,'scan')
                    fit.hesse()
                    pred=model(*fit.values)
                    label = fit_legend(settings, fit, fit.values, 'Bin average' if avg else 'Bin center')
                    ax.plot(t,pred[mask],'-' if avg else '--',lw=1.25,
                            color='#D55E00' if avg else '#0072B2',label=label)
                ax.text(.97,.92,f'{mod}    {rec.efield_kVcm:.3f} kV/cm',transform=ax.transAxes,ha='right',va='top',fontsize=10)
                ax.set(xlabel=r'Time ($\mu$s)',ylabel='Normalized amplitude')
                handles, labels = ax.get_legend_handles_labels()
                ax.legend(handles[1:], labels[1:], loc='upper center',
                          bbox_to_anchor=(.5,-.24), ncols=2, fontsize=7, frameon=False)
            for ax in list(axes.flat)[len(fields[pos:pos+6]):]:
                ax.set_visible(False)
            hs,ls=axes.flat[0].get_legend_handles_labels()
            fig.legend(hs[:1],ls[:1],loc='outside upper center',frameon=False,fontsize=10)
            if pos==0: fig.savefig(OUT/f'{mod}-waveforms.png',dpi=160)
            pdf.savefig(fig)
            plt.close(fig)
