"""Single-channel template fit for M7 (channels 2070 / 2071): ONE exponential.

Same machinery as fitting_leozin.py (data loading, causal SPE kernel,
bin-averaged exponential, forward-fold), but the light model has a single
component:

  1. light emitted, one exponential starting at t0:
         I(t) = A * exp(-(t - t0)/tau)
     t     time [us]
     t0    start of the light [us]          (free)
     A     amplitude at t = t0              (free)
     tau   effective lifetime [us]          (free)

  2. put on the 16 ns grid as the AVERAGE over each bin [t_k, t_k + dt)
     (see bin_average()); dt = 0.016 us.

  3. convolve with the unit-area causal kernel built from the M7 SPE
     template, times dt.  Because the kernel has unit area, A * tau is the
     physical integral of the light.
"""
import os
from pathlib import Path
import sys
import re
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
import dunestyle.matplotlib as dunestyle
from iminuit import Minuit
from iminuit.cost import LeastSquares
from scipy.signal import fftconvolve


SELECTED_CHANNEL = 2070   # M7: 2070 or 2071
assert SELECTED_CHANNEL in (2070, 2071), 'este script e so para o M7'

SAMPLE = 16  # ns

SELECTION_FOLDER = Path("/home/leoperes/pds_analysis/coincidence/selected_waveforms/no_coinc_save_membrane_r292kV_noise500_post2000_full12000")

TEMPLATE_FOLDER = Path("/home/leoperes/pds_analysis/reference/spe_templates/lucca")

output_folder = "/home/leoperes/pds_analysis/output/fit/waveform_fits/single_channel_binned_m7"
os.makedirs(f'{output_folder}/fit', exist_ok=True)
os.makedirs(f'{output_folder}/covariance', exist_ok=True)

CHANNEL_CONFIG = {
    2070: 'template_39365_M7_1.txt',
    2071: 'template_39365_M7_2.txt',
}

TIME_ARRAY = np.arange(0, 1024 * SAMPLE, SAMPLE) / 1000  # us
time_array = TIME_ARRAY


def make_causal_kernel(template, n_baseline=5):
    """Resposta impulsional: baseline subtraida, subida no indice 0, area 1."""

    k = np.nan_to_num(np.asarray(template, dtype=float), nan=0.0)

    rise = int(np.argmax(np.abs(np.diff(k))))

    if rise > n_baseline:
        k = k - np.median(k[:rise - n_baseline])

    k = np.roll(k, -rise)

    # o roll enrola o pre-pulso para o fim; zera para nao virar copia atrasada
    if rise > 0:
        k[-rise:] = 0.0

    dt = SAMPLE / 1000.0

    return k / (k.sum() * dt)


# media de A*exp(-(t - t0)/tau) dentro de cada bin [t_k, t_k + dt)
#   = A*tau/dt * [exp(-(lo - t0)/tau) - exp(-(hi - t0)/tau)]
#   lo = max(t_k, t0), hi = t_k + dt; bin que acaba antes de t0: zero
def bin_average(A, tau, t0):
    dt = TIME_ARRAY[1] - TIME_ARRAY[0]
    out = np.zeros_like(TIME_ARRAY)
    for k, t_k in enumerate(TIME_ARRAY):
        lo = max(t_k, t0)
        hi = t_k + dt
        if hi <= t0:
            continue
        out[k] = A * tau / dt * (np.exp(-(lo - t0) / tau) - np.exp(-(hi - t0) / tau))
    return out


# assinatura do LeastSquares: x primeiro, depois os parametros com os nomes
# de seed e LIMITS. O kernel vem da global FIT_KERNEL.
def model(t, t0, A, tau):
    dt = TIME_ARRAY[1] - TIME_ARRAY[0]
    I = bin_average(A, tau, t0)
    full_model = fftconvolve(I, FIT_KERNEL, mode='full')[:len(TIME_ARRAY)] * dt
    return np.interp(t, TIME_ARRAY, full_model)


# incerteza por amostra: 'noise' = std do sinal em t > 8 us;
# 'csv' = coluna mean_uncertainty + piso do pre-pulso
YERR_MODE = 'noise'
PRE_PULSE_MAX = 0.5   # us


def fit_uncertainty(waveform, waveform_err, mask):
    """yerr por amostra dentro da janela de fit (waveform ja normalizada)."""

    if YERR_MODE == 'csv' and waveform_err is not None:
        sigma_pre = np.std(waveform[time_array < PRE_PULSE_MAX])
        return np.sqrt(waveform_err[mask]**2 + sigma_pre**2)

    noise_region = time_array > 8

    return np.std(
        waveform[noise_region] - np.mean(waveform[noise_region])
    ) * np.ones(int(mask.sum()))


def _annotate_chi2(chi2, ndf):
    plt.gca().text(0.98, 0.95, f'$\\chi^2$/ndf = {chi2:.1f} / {ndf} = {chi2 / ndf:.2f}',
                   transform=plt.gca().transAxes, ha='right', va='top')


INTERACTIVE = sys.stdin.isatty()   # painel interativo do Minuit em todo campo


run_to_efield = {

    # Zero-field reference
    39510: 0.0,

    # Increasing HV scan
    39511: 0.028571,
    39512: 0.057143,
    39514: 0.085714,
    39515: 0.114286,
    39516: 0.142857,
    39517: 0.171429,
    39518: 0.200000,
    39519: 0.228571,
    39521: 0.257143,
    39522: 0.285714,
    39523: 0.314286,
    39525: 0.342857,
    39526: 0.371429,
    39527: 0.400000,
    39528: 0.428571,
    39529: 0.444857,
   # 39787: 0.5, bad

    # Decreasing HV scan
    39500: 0.444857,
    39501: 0.400000,
    39502: 0.342857,
    39503: 0.285714,
    39504: 0.228571,
    39506: 0.171429,
    39507: 0.114286,
    39508: 0.057143,

    # Higher HV scan
    43380: 0.685,
    43381: 0.685,
    43383: 0.586,
    43384: 0.586,
    43386: 0.771,
    43387: 0.771,
    43389: 0.44,
    43390: 0.44,
    41523: 0.834,

}

csv_files = sorted(SELECTION_FOLDER.glob("channel_*_run_*.csv"))
print(f"Found {len(csv_files)} CSV files.")


pattern = re.compile(
    r"^channel_(?P<channel>\d+)_(?P<kind>[a-z_]+?)_scan_run_"
    r"(?P<run>\d+)_(?P<tag>.+)\.csv$"
)

sample = []

for csv_file in csv_files:
    match = pattern.fullmatch(csv_file.name)
    if match is None:
        continue
    sample.append((int(match["channel"]), int(match["run"]), csv_file))

sample = np.array(sample)

file = sample[0:, 2]
channel = sample[0:, 0].astype(int)
run = sample[0:, 1].astype(int)

mask = np.isin(channel, [SELECTED_CHANNEL])

TEMPLATE = np.loadtxt(TEMPLATE_FOLDER / CHANNEL_CONFIG[SELECTED_CHANNEL])
FIT_KERNEL = make_causal_kernel(TEMPLATE)

mean_waveforms_arr = []
mean_uncertainties_arr = []

for i in range(len(file)):
    if not mask[i]:
        continue
    run_number = run[i]
    if run_number not in run_to_efield:
        print(f"Run {run_number} not found in run_to_efield mapping.")
        continue
    efield = run_to_efield[run_number]
    df = pd.read_csv(file[i])

    mean = df["mean"].dropna()
    mean_unc = df["mean_uncertainty"].dropna()
    mean_waveforms_arr.append((efield, run_number, mean.values))
    mean_uncertainties_arr.append((efield, run_number, mean_unc.values))

# ordena por campo: E = 0 primeiro (define norm_factor) e a semente passa
# de um campo para o proximo
order = sorted(range(len(mean_waveforms_arr)),
               key=lambda j: (mean_waveforms_arr[j][0], mean_waveforms_arr[j][1]))
mean_waveforms_arr = [mean_waveforms_arr[j] for j in order]
mean_uncertainties_arr = [mean_uncertainties_arr[j] for j in order]

fit_results = {}
fit_stats = {}

initial_guesses = {
    't0':  1.0,
    'A':   1.0,    # A*tau = integral (kernel de area 1)
    'tau': 1.3,    # us
}

limits = {
    't0':  (0.9, 1.4),
    'A':   (0, 100),
    'tau': (0.005, 2.0),
}

# semente do ajuste sequencial, atualizada a cada campo
seed = dict(initial_guesses)
LIMITS = limits

FIT_MIN = 0.25   # us
FIT_MAX = 3.5    # us

for idx, (efield, run_number, waveform) in enumerate(mean_waveforms_arr):

    field = f'{efield:.3f}kVcm_run{run_number}'

    if efield == 0:
        norm_factor = waveform.max()

    waveform = waveform / norm_factor
    waveform_err = mean_uncertainties_arr[idx][2]

    if waveform_err is not None:
        waveform_err = waveform_err / norm_factor

    fit_mask = (time_array > FIT_MIN) & (time_array < FIT_MAX)

    x = time_array[fit_mask]
    y = waveform[fit_mask]
    yerr = fit_uncertainty(waveform, waveform_err, fit_mask)

    cost = LeastSquares(x, y, yerr, model)

    m = Minuit(cost, **seed)

    for _name, _lim in LIMITS.items():
        m.limits[_name] = _lim

    if INTERACTIVE:
        def _plot_plain(args, _cost=cost, _m=m):
            _cost.visualize(args)
            plt.yscale('log')
            plt.ylim(1e-3, 1.5)   # baseline <= 0 nao aparece em log
            _annotate_chi2(_cost(*args), len(_cost.data) - _m.nfit)

        m.interactive(plot=_plot_plain)

    m.migrad()
    m.hesse()

    # semeia o proximo campo; se o ajuste falhou, mantem a semente anterior
    if m.valid:
        seed = m.values.to_dict()
    else:
        print(f'[aviso] {field}: minimo invalido, semente nao atualizada')

    parameters = m.values
    errors = m.errors

    chisquared = m.fval
    ndof = len(x) - m.nfit
    chi2_ndof = chisquared / ndof

    fit_results[field] = m

    fit_stats[field] = {
        'chi2': chisquared,
        'ndof': ndof,
        'chi2_ndof': chi2_ndof,
        'valid': bool(m.valid),
        'accurate': bool(m.accurate),
    }

    print(f'--- {field} ---')
    print(m)

    fig, ax = plt.subplots()

    ax.scatter(time_array, np.abs(waveform), s=3)

    legend = (
        rf"$\tau$ = {parameters['tau']:.3f} ± {errors['tau']:.3f}" "\n"
        rf"$A$ = {parameters['A']:.3f} ± {errors['A']:.3f}" "\n"
        rf"$\chi^2$/ndof = {chi2_ndof:.2f}"
    )

    ax.plot(x, model(x, *m.values), color='red', lw=1, label=legend)

    ax.set_xlim(0.25, 5)
    ax.set_ylim(0.01, 1)
    ax.set_yscale('log')
    ax.set_xlabel('time [us]')
    ax.axvspan(FIT_MIN, FIT_MAX, color='gray', alpha=0.5)
    ax.legend()
    ax.set_ylabel('Amplitude [ADC]')
    ax.set_title(field)

    fig.savefig(f'{output_folder}/fit/fit_{field}_{SELECTED_CHANNEL}_log.png', dpi=300)
    plt.close(fig)

    # matriz de correlacao entre os parametros livres
    free = [p for p in m.parameters if not m.fixed[p]]
    corr = np.array([[m.covariance[a, b] / (m.errors[a] * m.errors[b])
                      for b in free] for a in free])

    fig, ax = plt.subplots(figsize=(6, 5))
    im = ax.imshow(corr, cmap='RdBu_r', vmin=-1, vmax=1)
    ax.set_xticks(range(len(free)))
    ax.set_xticklabels(free, rotation=45, ha='right')
    ax.set_yticks(range(len(free)))
    ax.set_yticklabels(free)
    for a in range(len(free)):
        for b in range(len(free)):
            ax.text(b, a, f'{corr[a, b]:+.2f}', ha='center', va='center',
                    color='white' if abs(corr[a, b]) > 0.6 else 'black', fontsize=9)
    fig.colorbar(im, ax=ax, label='correlation')
    ax.set_title(field, fontsize=12)
    ax.tick_params(which='both', length=0)
    fig.tight_layout()
    fig.savefig(f'{output_folder}/covariance/corr_{field}_{SELECTED_CHANNEL}.png', dpi=300)
    plt.close(fig)

    print('covariancia (HESSE):')
    print(m.covariance)


# ============================================================
# resumo em funcao do campo
#
#   I      = A * tau             integral da luz
#   r(E)   = I(E) / I(0)
#   phi(E) = A(E) / A(0)
#
# sigma_I com a covariancia do HESSE: grad = (dI/dA, dI/dtau) = (tau, A)
# ============================================================

PARS = ['A', 'tau']

summary_folder = f'{output_folder}/summary'
os.makedirs(summary_folder, exist_ok=True)


def _propagate(m, grad):
    C = np.array([[m.covariance[a, b] for b in PARS] for a in PARS])
    g = np.array([grad[p] for p in PARS])
    return float(np.sqrt(g @ C @ g))


rows = []
for efield, run_number, _ in mean_waveforms_arr:
    field = f'{efield:.3f}kVcm_run{run_number}'
    if field not in fit_results:
        continue
    m = fit_results[field]
    A, tau = m.values['A'], m.values['tau']

    rows.append({
        'field': field, 'efield': efield, 'run': run_number,
        'valid': bool(m.valid),
        'chi2_ndof': fit_stats[field]['chi2_ndof'],
        't0': m.values['t0'], 't0_err': m.errors['t0'],
        'A': A, 'A_err': m.errors['A'],
        'tau': tau, 'tau_err': m.errors['tau'],
        'I': A * tau, 'I_err': _propagate(m, {'A': tau, 'tau': A}),
    })

summary = pd.DataFrame(rows).sort_values(['efield', 'run']).reset_index(drop=True)

# referencia E = 0 (o primeiro run a campo zero)
ref = summary[summary['efield'] == 0].iloc[0]


def _ratio(col):
    val = summary[col] / ref[col]
    err = val * np.sqrt((summary[f'{col}_err'] / summary[col])**2
                        + (ref[f'{col}_err'] / ref[col])**2)
    err[summary['field'] == ref['field']] = 0.0
    return val, err


summary['phi'], summary['phi_err'] = _ratio('A')
summary['r'], summary['r_err'] = _ratio('I')

for _, r in summary[~summary['valid']].iterrows():
    print(f'[aviso] {r["field"]}: ajuste invalido, entra no resumo assim mesmo')

summary.to_csv(f'{summary_folder}/summary_ch{SELECTED_CHANNEL}.csv', index=False)
print(summary.to_string())


def _plot_vs_field(cols, labels, ylabel, fname):
    fig, ax = plt.subplots()
    for col, label in zip(cols, labels):
        ax.errorbar(summary['efield'], summary[col], yerr=summary[f'{col}_err'],
                    fmt='o', ms=4, capsize=2, label=label)
    ax.set_xlabel('E [kV/cm]')
    ax.set_ylabel(ylabel)
    ax.set_title(f'channel {SELECTED_CHANNEL}')
    if len(cols) > 1:
        ax.legend()
    fig.savefig(f'{summary_folder}/{fname}_ch{SELECTED_CHANNEL}.png', dpi=300)
    plt.close(fig)


_plot_vs_field(['tau'], [r'$\tau$'], r'$\tau$ [us]', 'tau_vs_E')
_plot_vs_field(['I'], [r'$I$'], r'$I = A \tau$', 'I_vs_E')
_plot_vs_field(['phi', 'r'],
               [r'$\varphi = A(E)/A(0)$', r'$r = I(E)/I(0)$'],
               'ratio to E = 0', 'ratios_vs_E')

print(f'resumo salvo em {summary_folder}')
