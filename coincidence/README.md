# Group coincidence

`run_coincidence` pairs left and right channels by default. With
`--channels-coincident CH ...` it uses one group of channels instead: a
coincidence is pulses on at least `--min-coincident-channels K` (default
`all`) distinct channels of the group, the latest at most `--window-ticks`
after the earliest (t0). Saved channels are matched as in left/right mode,
with the pulse between t0 − window and the latest group pulse + window.

```bash
bin/run_coincidence coincidence/input_lists/input_run039510.txt --run 039510 \
  --channels-coincident 2030 2031 2040 2041 --min-coincident-channels 3 \
  --channels-to-save 2080 2081
```

The CSV keeps the left/right columns, filled with the group's earliest and
latest pulses, so `plot_wfs_coincidence` reads it unchanged. Two more
columns give the group: `n_coincident_channels` and `coincident_channels`
(`2030;2031;2040`). In the pipeline, use `TRIGGER=group_coinc`
(see `pipeline/README.md`). `make -C coincidence test-group-coincidence`
checks the window boundaries, repeated pulses on one channel, the amplitude
cut, the saved-pulse limits and overlapping groups on synthetic waveforms.

# Selection without coincidence

`only_selection.cpp` (`bin/only_selection`) takes every waveform of the
channels given with `--channel` (any channel with a section in the interval
INI, cathode or membrane) and applies the quality cuts of
`plot_wfs_coincidence` (the shared `evaluateCoin1p0vSelection` in
`coincidence_lib.cpp`). Its outputs have the same names and formats, with
the label `only_selection_scan_run_RUN_TAG`:

```bash
make -C coincidence only_selection
bin/only_selection coincidence/input_lists/input_run039510.txt \
  --channel 2080 --channel 2081 --tag my_test \
  --norm-rate-adc-threshold-file analysis/RateAnalysis_data_292kV/equalized_run_039510_thresholds.txt
```

Outputs go to `coincidence/selected_waveforms/TAG/` unless `--output-dir` is
given. Options beyond those of `plot_wfs_coincidence`:

| Option | Effect |
|---|---|
| `--norm-rate-adc-threshold-file FILE` | rate-equalization amplitude cut of `run_coincidence`; channels without a finite threshold are skipped |
| `--require-peak` | also reject waveforms without a significant peak |
| `--max-waveforms N` | at most N waveforms per channel, after the rate cut |
| `--max-plot-waveforms N` | waveforms in the before-cuts density plot (default 20000) |
| `--channels-per-pass N` | channels held in memory at once, one pass over the input per group (default 4; 0 = all) |

The cut summary adds the rate-cut counts and a per-channel table. Channels
without a SiPM type in `coincidence_lib.cpp` (2010-2041) get no prompt
fraction. In the
pipeline, use a cut set with `TRIGGER=no_coinc` (see `pipeline/README.md`).

# Peak finding without coincidence

`run_peak_finder.cpp` reads the `WaveformTree` trees in an input list, restricts
processing to the channels requested with `--channel` (all channels by default),
rejects saturated waveforms, and calls the existing `WaveformAnalyzer::findPeak`
on the nonsaturated waveforms. There is no coincidence CSV, event pairing,
channel-role restriction, rate threshold, or noise/post-signal/baseline-adjusted
amplitude cut. Each entry in the requested channels is processed once, including
entries with identical waveform identifiers in different files.

The final waveform population requires:

```text
!saturated
&& peak.found
&& !peak.primary_outside_signal_region
&& !peak.additional_outside_signal_region
```

At least one significant peak must exist, and all significant peaks must lie
inside the configured half-open signal interval. Multiple peaks inside are
allowed. Saturated waveforms and waveforms without a detected peak are retained
in the audit CSV but excluded from plots and waveform statistics. Saturation
means **any raw, unsmoothed ADC sample is greater than or equal to 16383** by
default. This test covers the entire waveform and occurs before baseline
subtraction and peak finding. Use `--saturation-adc N` to change the threshold
(an integer from 1 to 32767).

The plots show `ADC - baseline`, while the saturation threshold is applied to
raw ADC. A waveform clipped at 16383 with baseline 2782.5 therefore has a
plotted plateau at 13600.5. Different baselines produce different plateau
heights even at the same raw ADC limit. Regenerate outputs after changing the
filter; previously saved plots keep the selection used when they were created.

## Build and run

Requires ROOT, `root-config`, Make, and a C++17 compiler. From the repository root:

```bash
make -C coincidence run_peak_finder
bin/run_peak_finder coincidence/input_lists/input_run039510.txt \
  --run 039510 \
  --channel 2070 \
  --config coincidence/waveform_intervals.ini \
  --output-dir coincidence/peak_finder_results
```

For a single channel, use `--channel 2070`. Repeat the option for several
channels, e.g. `--channel 2070 --channel 2071`. Omit it to process all channels.
Unrequested channels are skipped before ADC loading and interval lookup and
do not appear in the output CSV or plots. The summary records the requested
channels and skipped-entry count. A requested channel with no entries produces
an empty CSV and a summary without selected-waveform plots.

For a different saturation threshold, for example:

```bash
bin/run_peak_finder coincidence/input_lists/input_run039510.txt \
  --run 039510 --channel 2070 --saturation-adc 16000
```

Use a list pointing to accessible ROOT files. List entries may be absolute
paths or paths relative to the list itself; blank lines and `#` comments are
ignored. Required branches are `event`, `channel`, `waveform_index`,
`timestamp`, and `adc` (`std::vector<short>`). Channels passed to the peak finder need
appropriate noise and signal intervals in the INI file. An absent/incompatible
branch or missing interval causes an error rather than silently skipping data.

`--run` is a required six-digit output label, as in `run_coincidence`; use one
run per input list. `--timestamp ID` optionally sets the analysis subdirectory;
otherwise the program generates `YYYYMMDD_HHMMSS` in local time. The default
configuration and output base resolve relative to the installed executable
(`bin/../coincidence/`). Use `waveform_intervals_xe.ini` for the Xe windows.

## Run all samples

From the repository root, process every `input_runNNNNNN.txt` list in
`coincidence/input_lists/`:

```bash
./coincidence/run_peak_finder_all.sh
```

The batch defaults to **channels 2080 and 2081**, with the raw saturation
threshold of 16383. It builds `run_peak_finder` when needed, generates one
timestamp for the whole batch, and writes all runs under
`coincidence/peak_finder_results/TIMESTAMP/`. It continues after individual
failures, prints successful/failed run lists, and returns a nonzero status if
any run failed. The `wrong_input_...` files and nested directories are excluded.

Supply an optional timestamp to name the batch, or override the channel list:

```bash
./coincidence/run_peak_finder_all.sh my_batch --channel 2070 --channel 2071
./coincidence/run_peak_finder_all.sh --all-channels
```

`--input-dir`, `--config`, `--output-dir`, and `--saturation-adc` are also
available. For Xe samples, select their input directory and matching intervals:

```bash
./coincidence/run_peak_finder_all.sh xe_batch \
  --input-dir coincidence/input_lists/xe_input_lists \
  --config coincidence/waveform_intervals_xe.ini
```

## Peak finder and statistics

The shared peak finder in `coincidence_lib.cpp` is unchanged:

- Baseline: median of the configured noise interval.
- Smoothing: `PEAK_SMOOTHING_WINDOW = 10`. Its existing indexing averages
  samples `n-5` through `n+5` inclusive (11 interior samples), truncating at edges.
- Peak threshold: `max(500 ADC, 10 * noiseRms)`, where `noiseRms` is the
  population standard deviation about the noise mean. Both numbers can be
  changed in the INI file with an optional `[peak_finder]` section
  (`min_height_adc`, `min_height_sigma`); `plot_wfs_coincidence` uses the
  same finder, and its full-waveform amplitude cut (default 10000 ADC) is set
  with `--max-full-range-amplitude`.
- Candidates: interior local maxima with `smoothed[n] > smoothed[n-1]` and
  `smoothed[n] >= smoothed[n+1]`, at or above the threshold.
- Primary peak: highest candidate; additional outside peaks are flagged when
  the primary is inside the signal window.

Plots and statistics use **unsmoothed**, noise-median-subtracted samples on
their original sample grid. They include the mean, standard error of the mean
(`s / sqrt(N)`, zero for one waveform), median, and linearly interpolated 16th
and 84th percentiles. The shaded band shows the percentile interval. Waveform
lengths must agree within each selected channel. Selected waveforms are held
in memory for the per-sample quantiles; rejected ADC vectors are not retained.
No prompt-fraction calculation or SiPM manufacturer mapping is needed.

The plotting/statistics implementation is shared with `plot_wfs_coincidence`
through `waveform_plotting.cpp/.hpp`; its original selection remains unchanged.

## Outputs

Files are written under `OUTPUT_DIR/TIMESTAMP/`. Let `LABEL` be
`peak_scan_run_RUN_TIMESTAMP`:

| File | Contents |
|---|---|
| `LABEL.csv` | One row per waveform in requested channels, including saturated and no-peak records |
| `LABEL.txt` | Provenance, channel/saturation/peak settings, totals, and per-channel counts |
| `channel_CHANNEL_LABEL.csv` | Per-sample statistics for selected waveforms |
| `all_waveforms_CHANNEL_LABEL_peak_selection.png` | Selected-waveform log-count density with mean and median |
| `mean_median_waveforms_LABEL.pdf` / `.png` | Channel panels with mean, median, and 16–84% band |

The audit CSV records the global `chain_entry`, event/channel/waveform identity,
timestamp, `saturated`, `peak_search_performed`, peak detection flag, primary
peak tick and smoothed amplitude, candidate count, the two outside-signal flags,
and `selected`. Saturated records have `saturated=1`, `peak_search_performed=0`,
and `selected=0`; their peak fields retain the no-peak defaults because peak
finding was skipped. The `no_peak` summary count includes only nonsaturated
waveforms actually passed to the peak finder. With no detected
peak, `peak_tick=-1`, `peak_amplitude_adc=0`, and `selected=0`. Boolean columns
use `0`/`1`. `waveform_index_save` refers directly to the ROOT `waveform_index`;
it does not imply coincidence selection. When the primary peak is outside,
the existing finder leaves `additional_outside_signal_region=0`.

An empty tree or zero selected waveforms produces a CSV and text summary and
exits successfully; there are no selected-waveform plots/statistics to write.
Outputs are written incrementally, so a later error may leave partial output.

## Integration checks

With PyROOT available to Python:

```bash
make -C coincidence test-peak-finder
```

Tests generate temporary ROOT fixtures and check multi-file scanning, repeated
identifiers, no-coincidence selection, smoothing/threshold boundaries, signal
window boundaries, multiple peaks, selected statistics/plots, empty populations,
missing input branches, missing channel configuration, inclusive raw-ADC
saturation boundaries, custom saturation thresholds, single/multiple channel
filters, skipped channels without configuration, and invalid option values.

# MLR peak finder (multiple linear regression)

`WaveformAnalyzer::findPeak` can use the pulse finder of W. Schmailzl et al.,
*SiPM Signal Processing via Multiple Linear Regression*,
[arXiv:2304.12441](https://arxiv.org/abs/2304.12441), instead of the smoothed
local maxima. Select it in the interval INI:

```ini
[peak_finder]
algorithm = mlr          ; legacy (default) | mlr
[channel_2080]
...
mlr_template = mlr_templates/template_2080.txt   ; relative to the INI file
```

`waveform_intervals_mlr.ini` is `waveform_intervals.ini` with this section, the
default MLR settings and a template for every channel. Use it with `--config`
in `plot_wfs_coincidence`, `only_selection` or `run_peak_finder`, or with
`INTERVALS=coincidence/waveform_intervals_mlr.ini` in a pipeline cut set (the
sample tag gets `_iv-mlr`). `run_coincidence` ignores the peak finder. With the
default INI nothing changes.

The model of a waveform is an offset plus scaled, shifted copies of one pulse
template (paper eqs. 2.6-2.9):

    f(n) = x0 + sum_j x_j p[n - v_j + s]

| symbol | meaning | units, typical value |
|---|---|---|
| `n` | sample index | tick of 16 ns, 0-1023 |
| `f(n)` | model of `adc[n] - b` | ADC |
| `b` | noise median of the waveform (as legacy) | ADC, ~2380 for M8 |
| `p[k]` | pulse template, `max|p| = 1` | dimensionless, K ~ 1030 ticks |
| `s` | template peak index, `argmax|p|` | ticks, 13-36 depending on channel |
| `v_j` | peak tick of pulse j | ticks |
| `x_j` | amplitude of pulse j, its own peak height | ADC |
| `x0` | offset left after baseline subtraction | ADC, ~0 |

For fixed `v` the amplitudes are linear least squares, solved through the
normal equations `A^T A x = A^T y` (paper eq. 3.1) with a Cholesky
factorisation. Pulses are found by z-score peak detection on the waveform and
then on the residual `y - A x`, filtered by amplitude and moved by a position
optimiser (paper Fig. 4). A pile-up pulse on the tail of the main pulse is
therefore found in the residual once the main pulse is modelled, and its
amplitude is its own, not its height above the baseline.

A fitted pulse is a significant peak when `x_j >= max(min_height_adc,
min_height_sigma * noise RMS)` (500 ADC and 10 by default, as in the legacy
finder). The primary peak and the two outside-signal flags are defined as
before, so every program and CSV keeps its format.

Templates: `make_mlr_templates.py` normalises the per-channel mean waveform
(`channel_<CH>_*.csv`) of a selected sample. `mlr_templates/` holds the run
039510 (0 kV) means of 28 channels (2020, 2030, 2031 and 2041 borrow a
neighbour, see the INI) and `mlr_templates/run041523_292kV/` the M7/M8 means
at 292 kV. The shape changes with the drift field (up to 9 % of the peak for
M8 between 0 and 292 kV), so for a field scan the run's own template is the
better choice; `pds.mlr_peak_finder.learn_template` implements the paper's
pulse-shape recognition (section 2.4) to learn it from the waveforms.

Code:

| file | content |
|---|---|
| `mlr_peak_finder.hpp/.cpp` | C++ implementation (no ROOT), used by `WaveformAnalyzer` |
| `../pds/mlr_peak_finder.py` | Python reference, same steps, plus `learn_template` |
| `../pds/legacy_peak_finder.py` | Python port of the legacy finder |
| `tests/test_mlr_peak_finder.cpp` | `make -C coincidence test-mlr-peak-finder` |
| `tests/compare_cpp_python.py` | checks that the C++ and Python results agree |
| `peak_finder_comparison/` | comparison of the two finders, see its README |

The C++ finder takes about 60 us per waveform against 8 us for the legacy one
(single core).
