# Random function fit

In **Waveform fit**, choose the modules, template, timing, fit window and axes. Select **Random function fit** and enter a name.

## Edit the emission model

Times in the formula are in **µs**. The fast lifetime control above the editor uses **ns**. The model is zero before `t0`. The program averages over the bin or samples its center, then convolves the result with the selected SPE template.

```
Afast*exp(-(t-t0)/tau_fast) + Aslow*exp(-(t-t0)/tau_slow)
```

For a third exponential, append `+ a0*exp(-(t-t0)/tau_new)`. Add two rows with initial values for `a0` and `tau_new`. For example, start at 0.01 and 0.365 respectively. Give the lifetime a positive lower bound. Leave **Fixed** unchecked to fit it.

Use arithmetic and `exp`, `expm1`, `sqrt`, `log`, `log1p`, `abs`, `sin`, `cos` or `tanh`. Use explicit multiplication.

## Define the measured quantities

The default uses only the fast and slow areas. For the example above, select **Redefine integrals or prompt fraction** and set

```
I_fast   = Afast*tau_fast
I_slow   = Aslow*tau_slow
I_int    = a0*tau_new
f_prompt = I_fast/(I_fast+I_slow+I_int)
```

Enter only the right side. Set an absent component's area to zero. Formulas are evaluated from the fitted parameters. Additional terms are never automatically assigned to fast or slow light.

## Results

**Run fit** saves under `results/random_fits`. The folder starts with your name followed by the waveform settings. Explore reads the field table and saved waveforms.

Scan and Scan2 use the standard two-exponential onset profile, then hold that onset fixed for the custom fit. Free onset is refitted with the custom model. Custom bin averages use 16-point Gauss–Legendre quadrature over the active part of each bin. Check convergence separately for very narrow or rapidly oscillating terms.

Derived errors use the local Jacobian and the full available fit covariance. Without a usable covariance, the associated error bars are omitted.
