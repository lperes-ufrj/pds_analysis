# Command reference

Run commands from the project root. **Preview command** shows the exact options selected in the app.

## Waveform fit

```sh
python3 run_analysis.py --arapuca-m8 --field-kv 0 --interactive
```

### Data selection

- `--arapuca-m8` selects M8. Repeat for other modules. The default includes C1, C2, C4, M5, M6, M7 and M8.
- `--field-kv 0` selects one cathode voltage in kV. Leave it out for all fields.
- `--lucca` (default), `--boza` or `--waffles` select the template family.
- `--list-fields` and `--list-templates` list available inputs.

### Model and window

- `--t0-free` fits each onset independently. This is the default.
- `--t0-scan` uses archived references. `--t0-scan2` uses rising-edge tangents. Both fix a common onset.
- `--xmin-t0` starts the final fit at the first fitted onset. Use `--xmin 0.25` or `--xmax 4.5` to set bounds in µs.
- `--bin-average` averages over 16 ns. Use `--bin-center` to sample at the center.
- `--taw_fast-6` fixes the fast lifetime in ns. Use `--taw_fast-free` to fit it.
- `--intermediate` adds a third exponential with a 365 ns starting lifetime. Its integral enters the prompt-fraction denominator.
- `--interactive` opens Minuit. Batch and interactive runs share the same output naming.
- `--xlabel-linear` and `--ylabel-log` are the default scales. Both accept linear or log.

### Baseline

Use `--baseline` to fit a signed constant C after convolution. For each waveform, C starts at the mean of the finite pre-trigger samples (t < 0.75 µs). Its bounds are the mean ± 3 SEM, where SEM is the sample standard deviation divided by the square root of the sample count. The estimate uses the full pre-trigger, regardless of the fit window. C is excluded from the light integrals. Outputs end in `__baseline-3sem`.

### Shared rise

Use `--rising` with two components and free onset. It is incompatible with `--intermediate`, `--t0-scan` and `--t0-scan2`. The fast and shared rise times are both free up to 100 ns. Their default seeds are 6 ns and 1 ns. Use `--taw_fast-N` to fix the fast lifetime in ns.

For each component after onset, the emission is `A_j*exp(-u/tau_j)*(1-exp(-u/tau_rise))` with `u=t-t0`. Both components vanish before onset.

- `I_fast = Afast*tau_fast^2/(tau_fast + tau_rise)`
- `I_slow = Aslow*tau_slow^2/(tau_slow + tau_rise)`
- `f_prompt = I_fast/(I_fast + I_slow)`

The field table reports the rise in ns. The covariance propagation includes the shared rise. Outputs carry the `__rising-formation` tag to distinguish them from the earlier difference-of-exponentials fits.

## Physics fit

```sh
python3 fit-physics.py --folder_RUN_NAME --bootstrap 2000
```

Replace RUN_NAME with a folder under `results/waveform-runs`.

- `--taw_slow` fits the Segreto lifetime curve.
- `--alphas` fits triplet formation fractions using the inferred escape probability.
- Omit both flags to run both models. Add `--interactive` to inspect them in Minuit.
- `--bootstrap` sets the number of resamples. The default is 2000.

## Comparison

```sh
python3 compare.py --folder_RUN_1 --folder_RUN_2 --m5 --m8 --1/fprompt
```

Select two or three runs. Use lowercase module flags. Leave all observables blank for the full set.

- Amplitudes and integrals · `--Afast`, `--Aslow`, `--Aint`, `--Ifast`, `--Islow`, `--Iint`
- Timing · `--t0`, `--tau-fast`, `--tau-slow`, `--tau-int`
- Derived quantities · `--fprompt`, `--1/fprompt`, `--Idiff`, `--chi2-ndof`

Only inverse prompt fraction uses slow lifetime on the horizontal axis. Other observables use electric field.

## Saved results

- **Waveform runs** · The run manifest records the settings for each module. Residual CSVs contain the measured samples, model, fit mask and pulls. The parameters folder contains per-field JSON and a field table.
- **Physics fits** · Each module has a folder under `fit-physics`. The original PNGs retain resampling bands. Explore reconstructs central predictions from saved parameters.
- **Comparisons** · Explore reads the source runs listed in the comparison manifest. If those runs change, the original PNG preserves the earlier comparison.

## Uncertainty conventions

Integral and prompt-fraction errors use the fitted covariance. The normalized difference includes its zero-field normalization. Open markers indicate fixed values or missing errors.

The fraction fit propagates the joint slow-lifetime and prompt-fraction covariance and the radiative lifetime uncertainty. It holds the exciton-to-ion ratio at 0.21 and treats fields as independent conditional on the waveform settings.
