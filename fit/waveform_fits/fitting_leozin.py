"""Single-channel template fit with bin-averaged exponentials.

Your script, with the source of fitting_bertolini_binned.py. Every change is
marked with  # [MUDANCA]  so you can find it with a search.

What the model does, step by step (all inside model()):

  1. light emitted by the argon, two exponentials starting at t0:
         I(t) = Af * exp(-(t - t0)/tau_fast) + As * exp(-(t - t0)/tau_slow)
     t        time [us]
     t0       start of the light [us]  (free)
     Af, As   fast and slow amplitudes at t = t0  (free)
     tau_fast fast lifetime, FIXED at 0.006 us (6 ns)
     tau_slow slow lifetime [us]  (free)

  2. put it on the 16 ns grid as the AVERAGE over each bin [t_k, t_k + dt)
     instead of the value at t_k (this is the whole fix, see bin_average()).
     dt = 0.016 us is the sampling period, t_k = k * dt the sample times.

  3. convolve with the unit-area causal kernel built from the SPE template
     (make_causal_kernel, unchanged), times dt.
"""
import argparse
import os
from pathlib import Path
import sys
import re
import matplotlib.pyplot as plt
import scipy as sci
import pandas as pd
import numpy as np
import dunestyle.matplotlib as dunestyle
from iminuit import Minuit
from iminuit.cost import LeastSquares
from scipy.signal import fftconvolve


SELECTED_CHANNEL = 2070
SELECTED_TEMPLATE = 'lucca'
INTERACTIVE = sys.stdin.isatty()   # painel interativo do Minuit em todo campo
FIT_MAX = 4.5  # us (4.5 com lucca)

SAMPLE = 16  # ns

TIME_WINDOW = 1024 * SAMPLE / 1000  # us

NYQUIST_FREQUENCY = 1 / (2 * SAMPLE / 1000)   # = 31.25 → MHz

FREQUENCY_WINDOW = 1 / TIME_WINDOW

SELECTION_FOLDER = Path("/home/leoperes/pds_analysis/coincidence/selected_waveforms/coinc_M3-M4_vs_M5-M6_save_M7-M8_anone_r292kV_noise500_post2000_full12000")

# [MUDANCA] pasta dos templates (os arquivos de CHANNEL_CONFIG sao da Francesca)
TEMPLATE_FOLDER = Path("/home/leoperes/pds_analysis/reference/spe_templates/"+SELECTED_TEMPLATE)

# [MUDANCA] pasta de saida dos plots
output_folder = "/home/leoperes/pds_analysis/output/fit/waveform_fits/single_channel_binned"
os.makedirs(f'{output_folder}/fit', exist_ok=True)
os.makedirs(f'{output_folder}/covariance', exist_ok=True)   # [MUDANCA] matrizes de correlacao

if SELECTED_TEMPLATE == 'lucca':
    CHANNEL_CONFIG = {
        2080: 'template_39366_M8_1.txt',
        2081: 'template_39366_M8_2.txt',
        2070: 'template_39365_M7_1.txt',
        2071: 'template_39365_M7_2.txt',
        2060: 'template_43355_M6_1.txt',
        2061: 'template_43355_M6_2.txt',
        2050: 'template_43354_M5_1.txt',
        2051: 'template_43354_M5_2.txt',
    }
elif SELECTED_TEMPLATE == 'jacob':
    CHANNEL_CONFIG={
        1010: 'template_99999_C1_1.txt',      
        1011: 'template_99999_C1_2.txt',      
        1020: 'template_99999_C2_1.txt',      
        1021: 'template_99999_C2_2.txt',      
        1030: 'template_99999_C3_1.txt',    
        1040: 'template_99999_C4_1.txt',    
        1041: 'template_99999_C4_2.txt',    
        1050: 'template_99999_C5_1.txt',
        1060: 'template_99999_C6_1.txt',
        1061: 'template_99999_C6_2.txt',
        1070: 'template_99999_C7_1.txt',
        1071: 'template_99999_C7_2.txt',
        1080: 'template_99999_C8_1.txt',
        1081: 'template_99999_C8_2.txt',
        2030: 'template_99999_M3_1.txt',
        2031: 'template_99999_M3_2.txt',
        2041: 'template_99999_M4_1.txt',
        2050: 'template_99999_M5_1.txt',
        2051: 'template_99999_M5_2.txt',
        2060: 'template_99999_M6_1.txt',
        2061: 'template_99999_M6_2.txt',
        2070: 'template_99999_M7_1.txt',
        2071: 'template_99999_M7_2.txt',
        2080: 'template_99999_M8_1.txt',
        2081: 'template_99999_M8_2.txt' 
        }

TIME_ARRAY = np.arange(0, 1024 * SAMPLE, SAMPLE) / 1000  # us

def make_causal_kernel(template, n_baseline=5):
    """Resposta impulsional pronta para o forward-fold.

    Tres coisas: (i) subtrai a baseline medida no pre-pulso, (ii) leva a
    origem temporal do kernel para o indice 0, (iii) normaliza para area
    unitaria (sum * dt = 1).

    Por que (ii): o template bruto sobe em ~1 us. Se ele entra como kernel
    com esse atraso proprio, o atraso se soma ao t0 do fit -- contagem dupla.
    Com a subida no indice 0, todo o atraso fica por conta do t0.

    Por que (iii): sem area unitaria a escala de Aslow/Afast fica arbitraria
    (absorve a amplitude em ADC do template) e A*tau deixa de ser a integral
    fisica da componente."""

    k = np.nan_to_num(np.asarray(template, dtype=float), nan=0.0)

    rise = int(np.argmax(np.abs(np.diff(k))))

    if rise > n_baseline:
        k = k - np.median(k[:rise - n_baseline])

    k = np.roll(k, -rise)

    # o roll enrola as amostras de pre-pulso para o fim do array; numa
    # convolucao linear elas virariam uma copia espuria em atraso grande
    if rise > 0:
        k[-rise:] = 0.0

    dt = SAMPLE / 1000.0

    return k / (k.sum() * dt)


# [MUDANCA] media de A*exp(-(t - t0)/tau) dentro de cada bin, escrita amostra
# por amostra (mais lento que a versao vetorizada de pds/source_models.py,
# mas da para seguir cada passo).
#
#   bin k cobre [t_k, t_k + dt)
#   media no bin = (1/dt) * integral de t_k a t_k+dt de A*exp(-(t - t0)/tau)
#                = A*tau/dt * [exp(-(lo - t0)/tau) - exp(-(hi - t0)/tau)]
#   lo = max(t_k, t0)  : so conta a parte do bin depois de t0
#   hi = t_k + dt      : fim do bin
#   bin que acaba antes de t0 (hi <= t0): zero
#
# Somando todos os bins vezes dt da exatamente A*tau, qualquer que seja t0.
# Com o valor no ponto (versao antiga), a soma depende de onde t0 cai dentro
# da amostra, por um fator de ate exp(16/6) ~ 14 para tau = 6 ns.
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


# [MUDANCA] assinatura no formato que o LeastSquares exige: primeiro o x (t),
# depois os parametros com os mesmos nomes de seed e LIMITS. O kernel vem da
# variavel global FIT_KERNEL (o LeastSquares nao passa argumentos extras).
def model(t, t0, Aslow, Afast, tau_slow, tau_fast):
    dt = TIME_ARRAY[1] - TIME_ARRAY[0]

    # fast: bin average (tau_fast ~ 6 ns < 16 ns sample, so this one matters)
    I = bin_average(Afast, tau_fast, t0) + bin_average(Aslow, tau_slow, t0)


    full_model = fftconvolve(I, FIT_KERNEL, mode='full')[:len(TIME_ARRAY)] * dt
    return np.interp(t, TIME_ARRAY, full_model)


# [MUDANCA] o resto que o loop usava e nao estava definido, copiado de
# fitting_bertolini_binned.py

# incerteza por amostra: 'noise' = std do sinal em t > 8 us (o padrao dos
# scripts bertolini); 'csv' = coluna mean_uncertainty + piso do pre-pulso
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
    # painel interativo: o Minuit so mostra FCN (= chi2); acrescenta chi2/ndf
    plt.gca().text(0.98, 0.95, f'$\\chi^2$/ndf = {chi2:.1f} / {ndf} = {chi2 / ndf:.2f}',
                   transform=plt.gca().transAxes, ha='right', va='top')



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
# ============================================================
    43390: 0.44,
    41523: 0.834,

}

csv_files = sorted(SELECTION_FOLDER.glob("channel_*_run_*.csv"))
print(f"Found {len(csv_files)} CSV files.")


pattern = re.compile(
    r"^channel_(?P<channel>\d+)_(?P<kind>[a-z_]+?)_scan_run_"
    r"(?P<run>\d+)_(?P<tag>.+)\.csv$"
)

sample=[]
tags = set()

for csv_file in csv_files:
    match = pattern.fullmatch(csv_file.name)

    #fit_kernel = make_causal_kernel(template)
    if match is None:
            continue

    channel = int(match["channel"])
    run = int(match["run"])
    tags.add(match["tag"])
    sample.append((channel, run, csv_file))

if not sample:
    print('No matching waveform files; skipping fits and summary.')
    sys.exit(0)

sample = np.array(sample)

#print(sample)
file = sample[0:,2]
# [MUDANCA] np.array de uma lista mista vira array de objetos: forca int
channel = sample[0:,0].astype(int)
run = sample[0:,1].astype(int)

#print(file)
time_array = np.arange(0, 1024 * SAMPLE, SAMPLE) / 1000  # us

mask = np.isin(channel, [SELECTED_CHANNEL])

if not mask.any():
    print(f'No waveform files for channel {SELECTED_CHANNEL}; skipping fits and summary.')
    sys.exit(0)

# [MUDANCA] kernel do canal escolhido, a partir do template de CHANNEL_CONFIG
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
    # [MUDANCA] guarda o run junto, para distinguir runs com o mesmo campo
    mean_waveforms_arr.append((efield, run_number, mean.values))
    mean_uncertainties_arr.append((efield, run_number, mean_unc.values))

# [MUDANCA] ordena por campo: o E = 0 tem que vir primeiro (define
# norm_factor) e a semente passa de um campo para o proximo. Os arquivos
# vinham por numero de run, e o 39500 (0.44 kV/cm) vinha antes do 39510.
order = sorted(range(len(mean_waveforms_arr)),
               key=lambda j: (mean_waveforms_arr[j][0], mean_waveforms_arr[j][1]))
mean_waveforms_arr = [mean_waveforms_arr[j] for j in order]
mean_uncertainties_arr = [mean_uncertainties_arr[j] for j in order]

if not mean_waveforms_arr:
    print(f'No runs with a mapped electric field for channel {SELECTED_CHANNEL}; skipping fits and summary.')
    sys.exit(0)

# Se nao houver E = 0, usa uma escala comum dos dados disponiveis.
# As razoes relativas a E = 0 serao omitidas do resumo e dos plots.
norm_factor = mean_waveforms_arr[0][2].max()
if not any(efield == 0 for efield, _, _ in mean_waveforms_arr):
    print('No zero-field run; normalizing to the first available waveform peak and skipping zero-field ratios.')

fit_results = {}
fit_stats = {}
TAU_FAST_FIXED = 0.009

# [MUDANCA] sementes e limites, os de fitting_bertolini_binned.py para M8
initial_guesses = {
    't0': 1.0,
    'Aslow': 1.16,
    'Afast': 17.1,
    'tau_slow': 1.55,
    'tau_fast': TAU_FAST_FIXED,
}

limits = {
    't0':       (0.9, 1.4),   # janela larga: com a media por bin o t0 nao prende na grade
    'Aslow':    (0, 10),
    'Afast':    (0, 400),     # A_f*tau_f agora e a integral fisica, A_f ~3x maior
    'tau_slow': (0.005, 2.0),
    'tau_fast': (0.001, 0.1),
}

# semente do ajuste sequencial, atualizada a cada campo
seed = dict(initial_guesses)
LIMITS = limits

for idx, (efield, run_number, waveform) in enumerate(mean_waveforms_arr):

    # [MUDANCA] o resto do loop usa 'field' (nome de arquivo, titulo, chave):
    # campo + run, porque ha runs repetidos no mesmo campo
    field = f'{efield:.3f}kVcm_run{run_number}'

    if efield == 0:
        norm_factor = waveform.max()

    plt.figure(figsize=(10, 6))

    waveform = waveform / norm_factor
    print(waveform)
    waveform_err = mean_uncertainties_arr[idx][2]

    if waveform_err is not None:
        waveform_err = waveform_err / norm_factor

    plt.scatter(
            time_array,
            np.abs(waveform),
            s=3
        )

    plt.xlim(0.25, 4)
    plt.ylim(0.01, 1)
    plt.yscale('log')
    plt.xlabel('time [us]')
    plt.ylabel('Amplitude [ADC]')
    plt.title(f'{efield} kV/cm')   # [MUDANCA] o campo esta em kV/cm, nao kV
    plt.close()

    """"
    Xmin e Xmax do fit
    """

    FIT_MIN = 0.25    # us


    mask = (time_array > FIT_MIN) & (time_array < FIT_MAX)

    x = time_array[mask]
    y = waveform[mask]
    yerr = fit_uncertainty(waveform, waveform_err, mask)

    cost = LeastSquares(x, y, yerr, model)

    m = Minuit(
        cost,
        **seed
    )

    for _name, _lim in LIMITS.items():
        m.limits[_name] = _lim

    #m.fixed['tau_fast'] = True

    # painel interativo em todo campo (--batch desliga)
    if INTERACTIVE:
        def _plot_plain(args, _cost=cost, _m=m):
            _cost.visualize(args)
            plt.yscale('log')
            plt.ylim(1e-3, 1.5)   # baseline <= 0 nao aparece em log
            _annotate_chi2(_cost(*args), len(_cost.data) - _m.nfit)

        m.interactive(plot=_plot_plain)

    m.migrad()
    m.hesse()

    # semeia o proximo campo com este resultado; se o ajuste falhou, mantem
    # a semente anterior em vez de propagar um minimo ruim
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

    ax.scatter(
        time_array,
        np.abs(waveform),
        s=3
    )

    legend = (
        rf"$\tau_s$ = {parameters['tau_slow']:.3f} ± {errors['tau_slow']:.3f}" "\n"
        rf"$\tau_f$ = {parameters['tau_fast']:.3f} ± {errors['tau_fast']:.3f}" "\n"
        rf"$A_s$ = {parameters['Aslow']:.3f} ± {errors['Aslow']:.3f}" "\n"
        rf"$A_f$ = {parameters['Afast']:.3f} ± {errors['Afast']:.3f}" "\n"
        rf"$\chi^2$/ndof = {chi2_ndof:.2f}"
    )


    ax.plot(
        x,
        model(x, *m.values),
        color='red',
        lw=1,
        label=legend
    )

    ax.set_xlim(0.25, 5)
    ax.set_ylim(0.01, 1)
    ax.set_yscale('log')
    ax.set_xlabel('time [us]')
    # add a shadow on fit region
    ax.axvspan(FIT_MIN, FIT_MAX, color='gray', alpha=0.5)
    ax.legend()
    ax.set_ylabel('Amplitude [ADC]')
    ax.set_title(field)

    fig.savefig(f'{output_folder}/fit/fit_{field}_{SELECTED_CHANNEL}_log.png',
        dpi=300
    )

    plt.close(fig)

    # [MUDANCA] matriz de correlacao entre os parametros livres deste campo.
    #   m.covariance[i, j] = cov(p_i, p_j), estimada pelo HESSE
    #   rho_ij = cov(p_i, p_j) / (sigma_i * sigma_j), entre -1 e +1
    #   +1: os dois sobem juntos; -1: um sobe quando o outro desce;
    #    0: independentes. tau_fast e fixo, entao sai da matriz.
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
    ax.tick_params(which='both', length=0)   # sem os ticks do estilo DUNE na matriz
    fig.tight_layout()
    fig.savefig(f'{output_folder}/covariance/corr_{field}_{SELECTED_CHANNEL}.png', dpi=300)
    plt.close(fig)

    print('covariancia (HESSE):')
    print(m.covariance)


# ============================================================
# [MUDANCA] resumo em funcao do campo
#
#   I_s = A_s * tau_s          integral da componente lenta
#   I_f = A_f * tau_f          integral da componente rapida
#   F_prompt = I_f / (I_s + I_f)
#   phi(E)   = A_s(E) / A_s(0)
#   r_f(E)   = I_f(E) / I_f(0)
#
# Incertezas: propagacao linear com a covariancia completa do HESSE
# (sigma_f^2 = grad^T C grad). tau_fast fixo tem linha/coluna zero em C,
# entao entra sem incerteza. As razoes phi e r_f tratam o ajuste em E e o
# de E = 0 como independentes; no proprio ponto E = 0 a razao e 1 exata.
# ============================================================

PARS = ['Aslow', 'Afast', 'tau_slow', 'tau_fast']

summary_folder = f'{output_folder}/summary'
os.makedirs(summary_folder, exist_ok=True)


def _propagate(m, grad):
    C = np.array([[m.covariance[a, b] for b in PARS] for a in PARS])
    g = np.array([grad[p] for p in PARS])
    return float(np.sqrt(g @ C @ g))


rows = []
grads = {}   # gradientes de I_s e I_f por ajuste, para I_f/I_f0 - I_s/I_s0
for efield, run_number, _ in mean_waveforms_arr:
    field = f'{efield:.3f}kVcm_run{run_number}'
    if field not in fit_results:
        continue
    m = fit_results[field]
    As, Af = m.values['Aslow'], m.values['Afast']
    ts, tf = m.values['tau_slow'], m.values['tau_fast']

    Is, If = As * ts, Af * tf
    S = Is + If
    F = If / S

    g_Is = {'Aslow': ts, 'Afast': 0.0, 'tau_slow': As, 'tau_fast': 0.0}
    g_If = {'Aslow': 0.0, 'Afast': tf, 'tau_slow': 0.0, 'tau_fast': Af}
    # dF/dIs = -If/S^2, dF/dIf = Is/S^2
    g_F = {p: (-If * g_Is[p] + Is * g_If[p]) / S**2 for p in PARS}
    g_S = {p: g_Is[p] + g_If[p] for p in PARS}
    grads[field] = (g_Is, g_If)

    rows.append({
        'field': field, 'efield': efield, 'run': run_number,
        'valid': bool(m.valid),
        'As': As, 'As_err': m.errors['Aslow'],
        'tau_s': ts, 'tau_s_err': m.errors['tau_slow'],
        'tau_f': tf, 'tau_f_err': m.errors['tau_fast'],
        'Is': Is, 'Is_err': _propagate(m, g_Is),
        'If': If, 'If_err': _propagate(m, g_If),
        'Itot': S, 'Itot_err': _propagate(m, g_S),
        'Fprompt': F, 'Fprompt_err': _propagate(m, g_F),
    })

if not rows:
    print(f'No fit results for channel {SELECTED_CHANNEL}; skipping summary.')
    sys.exit(0)

summary = pd.DataFrame(rows).sort_values(['efield', 'run']).reset_index(drop=True)

# referencia E = 0 (o primeiro run a campo zero)
zero_field = summary[summary['efield'] == 0]
ref = zero_field.iloc[0] if not zero_field.empty else None


def _ratio(col):
    if ref is None:
        missing = pd.Series(np.nan, index=summary.index)
        return missing, missing.copy()
    val = summary[col] / ref[col]
    err = val * np.sqrt((summary[f'{col}_err'] / summary[col])**2
                        + (ref[f'{col}_err'] / ref[col])**2)
    err[summary['field'] == ref['field']] = 0.0
    return val, err


summary['phi'], summary['phi_err'] = _ratio('As')
summary['r_f'], summary['r_f_err'] = _ratio('If')
summary['r_s'], summary['r_s_err'] = _ratio('Is')
summary['r_tot'], summary['r_tot_err'] = _ratio('Itot')

# D = I_f/I_f0 - I_s/I_s0. I_s e I_f saem do mesmo ajuste e sao
# correlacionados, entao a soma em quadratura dos erros das razoes nao
# serve: propaga com a covariancia do ajuste em E e, separada, com a do
# ajuste em E = 0 (independentes entre si). No E = 0, D = 0 exato.
summary['D'] = summary['r_f'] - summary['r_s']
if ref is not None:
    _m0 = fit_results[ref['field']]
    _g0_Is, _g0_If = grads[ref['field']]
    D_err = []
    for _, r in summary.iterrows():
        if r['field'] == ref['field']:
            D_err.append(0.0)
            continue
        g_Is, g_If = grads[r['field']]
        gE = {p: g_If[p] / ref['If'] - g_Is[p] / ref['Is'] for p in PARS}
        g0 = {p: -r['If'] / ref['If']**2 * _g0_If[p]
                 + r['Is'] / ref['Is']**2 * _g0_Is[p] for p in PARS}
        D_err.append(np.hypot(_propagate(fit_results[r['field']], gE),
                              _propagate(_m0, g0)))
    summary['D_err'] = D_err
else:
    summary['D_err'] = np.nan

# 1/F_prompt = 1 + I_s/I_f; sigma = sigma_F / F^2
summary['invF'] = 1.0 / summary['Fprompt']
summary['invF_err'] = summary['Fprompt_err'] / summary['Fprompt']**2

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


_plot_vs_field(['Is'], [r'$I_s$'], r'$I_s = A_s \tau_s$', 'Is_vs_E')
_plot_vs_field(['If'], [r'$I_f$'], r'$I_f = A_f \tau_f$', 'If_vs_E')
_plot_vs_field(['Fprompt'], [r'$F_{prompt}$'],
               r'$F_{prompt} = I_f / (I_s + I_f)$', 'Fprompt_vs_E')
if ref is not None:
    _plot_vs_field(['phi', 'r_f'],
                   [r'$\varphi = A_s(E)/A_s(0)$', r'$r_f = I_f(E)/I_f(0)$'],
                   'ratio to E = 0', 'ratios_vs_E')
_plot_vs_field(['tau_s'], [r'$\tau_s$'], r'$\tau_s$ [us]', 'tau_slow_vs_E')
_plot_vs_field(['tau_f'], [r'$\tau_f$'], r'$\tau_f$ [us]', 'tau_fast_vs_E')

# integrais normalizadas ao E = 0, como integrals_normalized.png do
# fitting_bertolini_avg.py
if ref is not None:
    fig, ax = plt.subplots()
    for col, fmt, label in [('r_s', 'o', r'$I_s$'),
                            ('r_f', 's', r'$I_f$'),
                            ('r_tot', '^', r'$I_s + I_f$'),
                            ('D', 'v', r'$I_f/I_f^{0} - I_s/I_s^{0}$')]:
        ax.errorbar(summary['efield'], summary[col], yerr=summary[f'{col}_err'],
                    fmt=fmt, ms=4, label=label)
    ax.axhline(1.0, color='gray', ls=':', lw=0.8)
    ax.axhline(0.0, color='gray', ls=':', lw=0.8)
    ax.set_xlabel('Electric Field [kV/cm]')
    ax.set_ylabel('Integral / (E = 0)')
    ax.set_title(f'channel {SELECTED_CHANNEL}')
    ax.legend()
    fig.savefig(f'{summary_folder}/integrals_normalized_ch{SELECTED_CHANNEL}.png', dpi=300)
    plt.close(fig)

# 1/F_prompt contra tau_s, cor = campo
fig, ax = plt.subplots()
ax.errorbar(summary['tau_s'], summary['invF'],
            xerr=summary['tau_s_err'], yerr=summary['invF_err'],
            fmt='none', ecolor='gray', elinewidth=0.8, capsize=2, zorder=1)
sc = ax.scatter(summary['tau_s'], summary['invF'], c=summary['efield'],
                cmap='viridis', s=30, zorder=2)
fig.colorbar(sc, ax=ax, label='E [kV/cm]')
ax.set_xlabel(r'$\tau_s$ [us]')
ax.set_ylabel(r'$1/F_{prompt}$')
ax.set_title(f'channel {SELECTED_CHANNEL}')
fig.savefig(f'{summary_folder}/invFprompt_vs_tau_slow_ch{SELECTED_CHANNEL}.png', dpi=300)
plt.close(fig)

print(f'resumo salvo em {summary_folder}')
