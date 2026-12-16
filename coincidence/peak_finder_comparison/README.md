# Legacy vs MLR peak finder

Comparison of the current peak finder of the waveform selection (smoothed
local maxima, `WaveformAnalyzer::findPeak` with `algorithm = legacy`) with the
multiple-linear-regression (MLR) finder of
[arXiv:2304.12441](https://arxiv.org/abs/2304.12441) (`algorithm = mlr`, see
`../README.md`, "MLR peak finder").

| script | what it does |
|---|---|
| `toy_study.py` | toy waveforms built from the saved selection products, both finders, summary JSON |
| `plot_toy_study.py` | figures of the toy study |
| `compare_on_data.py` | both finders on real waveforms (ROOT input list, optionally the saved coincidence CSV), decision matrix and displays of every kind of disagreement |

## What the saved data contain

`coincidence/saved_coincidences/<tag>/` holds, per run, the CSV of
coincidences found by `run_coincidence` (event, saved channel, waveform index,
time differences, the two trigger waveforms) and a text summary. 17 coincidence
configurations over the runs 039510-043389.

`coincidence/selected_waveforms/<tag>/` holds, per run and channel, the
quality-cut summary (`selection_cuts_*.txt`), the per-waveform summary of the
selected waveforms (`fprompt_<CH>_*.csv`: baseline, amplitude, integral,
pulse start, fprompt), the per-tick mean/median waveform (`channel_<CH>_*.csv`)
and plots. 26 samples.

Neither contains raw waveforms: those are only in the ROOT files on dCache. The
toy study therefore builds its waveforms from the saved products, and
`compare_on_data.py` is the script to run on the real waveforms at FNAL.

In the saved selections the peak cuts matter: for the default M7/M8 sample
(`coinc_M3-M4_vs_M5-M6_save_M7-M8_a0_rnone_noise500_post2000_full12000`) the
"significant additional peak outside the signal region" cut rejects 21 % of the
saved waveforms in every run (29531 of 138409 in run 039510, 8208 of 57855 in
041523) and "primary peak outside" another 4-6 %.

## Toy study

Each toy waveform is

    adc[n] = round(B + sum_j a_j q_j(n - v_j) + e[n])

| symbol | meaning | units, value or source |
|---|---|---|
| `n` | sample | tick of 16 ns, 0-1023 |
| `B` | baseline | 2380 ADC, typical M8 noise median |
| `a_1` | main-pulse amplitude | ADC, drawn from the measured `amplitude` of the 32378 selected channel-2080 waveforms of run 039510 (median 1840, 5-95 %: 610-6490) |
| `v_1` | main-pulse peak tick | 90 + (measured `pulse_start` - its median) |
| `a_2`, `v_2` | pile-up amplitude and peak tick | ADC, log-uniform in [50, 5000]; `dt = v_2 - v_1` uniform in [-30, 900] ticks |
| `q_j` | pulse shape | run 039510 (0 kV) mean waveform + `w` (292 kV mean - 0 kV mean), `w ~ N(0, 0.5)`, plus a uniform sub-tick shift in [-0.5, 0.5) |
| `e[n]` | white noise | Gaussian, RMS 9.56 ADC (final-selection baseline noise of 2080, run 039510) |
| `h_min` | significance threshold | max(500 ADC, 10 x noise RMS) = 500 ADC, as configured |

A waveform should be rejected when the pile-up peak is outside the signal
interval [50, 110) and `a_2 >= h_min`. Both finders see the same int16
waveforms; the MLR finder uses the same 0 kV template for every toy. Numbers
below: channel 2080, 20000 single-pulse, 40000 pile-up and 10000 mismatch toys
(`--shape-spread 0`: toys with exactly the template shape).

| | legacy | MLR | MLR, `--shape-spread 0` |
|---|---|---|---|
| single pulse, rejected (should be 0) | 0.88 % | 0.22 % | 0.01 % |
| pile-up on the falling edge (20 <= dt < 60), `a_2 >= 500`: rejected | 79.6 % | 94.0 % | 99.5 % |
| same, `a_2 < 500`: rejected (should be 0) | 30.2 % | 2.9 % | 0.0 % |
| pile-up on the tail (60 <= dt < 200), `a_2 >= 500`: rejected | 99.8 % | 97.4 % | 99.6 % |
| same, `a_2 < 500`: rejected | 48.2 % | 1.6 % | 0.0 % |
| far pile-up (dt >= 200), `a_2 >= 500`: rejected | 95.7 % | 99.4 % | 99.9 % |
| same, `a_2 < 500`: rejected | 5.3 % | 1.0 % | 0.1 % |
| 292 kV pulses, 0 kV template, rejected | 0.09 % | 0.01 % | |
| primary tick - true tick, RMS | 1.1 ticks | 0.6 ticks | 0.14 ticks |
| primary amplitude / true - 1, RMS | 0.3 % | 2.3 % | 0.1 % |
| time per waveform, C++ | 8 us | 60 us | |

With a lower threshold, `h_min = 150 ADC` (15 x noise RMS), the legacy finder
rejects 55 % of single-pulse toys (noise wiggles of the 11-tick average on the
pulse tail become local maxima above 150 ADC), the MLR finder 6 % (0.01 %
without shape fluctuations).

What the numbers say:

* The legacy threshold is on the *height above the baseline* of a local
  maximum. A small pile-up on the tail of the main pulse adds its height to
  the tail, so 30-50 % of waveforms with a sub-threshold pile-up 20-200 ticks
  after the main pulse are rejected. A large pile-up on the rising/falling edge
  often makes no local maximum, so 20 % of those are kept.
* The MLR threshold is on the pulse's own fitted amplitude, so the rejection
  is a step at `h_min` wherever the pile-up is (figure 1), and the threshold can
  be lowered towards the noise (figure 3), which the legacy finder cannot do.
* The price is template dependence. Shape fluctuations of the pulses around
  the template (`w`) leave structure in the residual that the finder can model
  as small extra pulses on the tail: they matter at 150 ADC (6 %), not at
  500 ADC (0.2 %). The tail-region efficiency (97.4 %) and the primary
  amplitude spread (2.3 %) come from the same source. Per-field templates, or
  the paper's pulse-shape recognition (`learn_template`, figure 5: mean
  absolute error to the true shape 0.018 -> 0.008 in 5 iterations), reduce it.
* Pile-up closer than ~20 ticks (320 ns) to the main pulse is not separable by
  either finder; it is inside the signal interval anyway.

Position optimiser. The paper's eq. 2.10 moves every pulse while scanning the
shift of pulse j; the default here (`mlr_optimizer = local`) moves only pulse j
and refits the amplitudes. Same toys, `--optimizer paper` vs `local`:

| | local (default) | paper |
|---|---|---|
| single pulse, rejected | 0.22 % | 0.26 % |
| falling-edge pile-up, `a_2 >= 500`: rejected | 94.0 % | 90.3 % |
| same, `a_2 < 500`: rejected | 2.9 % | 4.5 % |
| tail pile-up, `a_2 >= 500`: rejected | 97.4 % | 96.2 % |
| same, `a_2 < 500`: rejected | 1.6 % | 0.65 % |

The toy shape fluctuations are a model (`w ~ N(0, 0.5)`, about +-4.5 % of the
peak on the tail); the real ones are unknown until the comparison runs on data.

Figures (written by `plot_toy_study.py`):

* `fig1_rejection_vs_amplitude.png` rejection vs `a_2` for three `dt` ranges
* `fig2_rejection_vs_dt.png` rejection vs `dt` for sub- and supra-threshold pile-up
* `fig3_low_threshold.png` both finders with `h_min = 150 ADC`
* `fig4_single_pulse_resolution.png` primary amplitude and tick
* `fig5_shape_learning.png` paper section 2.4 on toys
* `example_*.png` displays: legacy misses an edge pile-up, legacy over-rejects a
  tail pile-up, both reject, and an MLR mistake

Reproduce (any machine, no ROOT):

```bash
S=coincidence/selected_waveforms/coinc_M3-M4_vs_M5-M6_save_M7-M8_a0_rnone_noise500_post2000_full12000
python coincidence/peak_finder_comparison/toy_study.py --sample-a $S --run-a 039510 \
    --sample-b $S --run-b 041523 --channel 2080 --output-dir output/peak_finder_comparison/toys
python coincidence/peak_finder_comparison/plot_toy_study.py output/peak_finder_comparison/toys
```

About 4 minutes on 4 cores.

## On real waveforms (FNAL)

```bash
python coincidence/peak_finder_comparison/compare_on_data.py \
    coincidence/input_lists/input_run039510.txt \
    --coincidence-csv coincidence/saved_coincidences/coinc_M3-M4_vs_M5-M6_save_M7-M8_a0_rnone/coincidence_scan_run_039510_coinc_M3-M4_vs_M5-M6_save_M7-M8_a0_rnone.csv \
    --channel 2080 --channel 2081 --max-waveforms 20000 \
    --output-dir output/peak_finder_comparison/run039510
```

It writes the decision matrix (both keep, both reject, legacy only, MLR only)
and displays of up to 20 waveforms of each disagreement kind; reading those is
how to tell which finder is right on data. The full selection with the MLR
finder is `bin/plot_wfs_coincidence ... --config coincidence/waveform_intervals_mlr.ini`.
