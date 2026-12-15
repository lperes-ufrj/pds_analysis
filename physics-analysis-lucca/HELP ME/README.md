# PDS Analysis

Start with a saved run or fit a new waveform. Launch the app from the project root with `python3 scripts/gui.py` in your analysis environment.

## 1. Explore a saved run

Choose **Explore**, then select a run, module and observable. Try **M8 → Waveform + pulls → 0 kV**. The lower panel shows the residual divided by its uncertainty.

- Drag with **Pan** or draw a rectangle with **Zoom**.
- Use **Edit axes** (the curve icon) to enter exact limits. **Log X** and **Log Y** switch scales.
- **Reset** restores the plot. **Save** writes a copy. Viewing a run never refits it.

Select a CSV in the sidebar to explore its data. Select a PNG to see the original export in **Figures**.

## 2. Fit a waveform

In **Waveform fit**, select a module and template. Leave voltage blank for every field. Select **Interactive Minuit** to inspect the fit in a separate window.

Check **Preview command**, then select **Run fit**. When the fit finishes, Explore opens the saved data.

**Before rerunning** · Matching settings share a folder. Refitting a module replaces its waveform outputs and clears its previous physics fits.

## 3. Fit the physics model

Select a waveform folder and click **Use selected run**. In **Physics fit**, choose both models or just one. For the triplet fractions, use a field scan with joint uncertainties.

## 4. Compare methods

Open **Comparison** and choose two or three runs. Leave modules and observables blank to include all available results. M7 appears in a separate row.

See the [command reference](flags.md) for defaults, data locations and uncertainty conventions.
