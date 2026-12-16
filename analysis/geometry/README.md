# Solid-angle normalisation of the X-ARAPUCA light

The left/right coincidence (M3|M4 with M5|M6, studying M7, M8; or M1|M2 with
M7|M8, studying M5, M6) does not give every module the same events. The light a
module collects is set mostly by where the muon passes, not by its energy. This
folder holds a geometric model of that, a toy of the trigger, and a selection
that gives each module a standard light collection.

**Status: the module positions are placeholders** (see [Missing inputs](#missing-inputs)).
The numbers below show the size of the effect and how robust it is to the
placeholder choices. They are not final values.

| File | Content |
|---|---|
| `pdvd_visibility.py` | solid angle, point and track visibility, Rayleigh factor, line clipping, cosmic generator, `tracks_csv_visibility()` for Pandora tracks |
| `pdvd_xa_geometry.json` | module positions and sizes (placeholder), frame, cathode and field-cage transparency |
| `trigger_bias_toy.py` | toy of the coincidence trigger with cosmic muons |

## Model

Frame: LArSoft PDVD, cm. x is vertical (drift), cathode at x = 0, anodes at
x = ±341.51; y from −336 to 336; z from 0 to 300 (slides 22–23 of the March 2025
workshop).

**Solid angle of a module window.** For a point at perpendicular distance h (cm)
from the window plane, with the window spanning [x1, x2] × [y1, y2] (cm) in
in-plane coordinates measured from the foot of the perpendicular:

    Omega = F(x2, y2) − F(x1, y2) − F(x2, y1) + F(x1, y1)
    F(x, y) = arctan( x·y / (h · sqrt(x² + y² + h²)) )

- Omega: solid angle in sr. It tends to 2π on the window and to A·h/d³ far away.
- A = 65.3 × 65.3 cm² is the active window (slide 36), so the half sides are 32.65 cm.
- d (cm) is the distance from the point to the window centre.

The code was checked against the on-axis closed form 4·arcsin(a²/(a²+h²))
(a = half side, cm), which agrees to 1e-15, and against a Monte Carlo with 2 M
isotropic rays (0.07703 against 0.07715).

**Point visibility** is the fraction of photons emitted isotropically at r that
reach module i on a direct path:

    v_i(r) = Σ_k  Omega_k/(4π) · exp(−d_k/λ_R − d_k/λ_abs) · A(θ_k) · T_FC · T_cath

- k runs over n × n tiles of the window. Omega_k (sr) is the exact solid angle of
  tile k. d_k (cm) is the distance to the tile centre, and cos θ_k = h/d_k is the
  incidence angle on the tile.
- λ_R is the Rayleigh scattering length: 99.1 cm at 128 nm (Babicz et al. 2020,
  [arXiv:2002.09346](https://arxiv.org/abs/2002.09346)). It scales roughly as
  wavelength⁴, which gives 591 cm at 200 nm.
- λ_abs is the absorption length (cm). It depends on purity, and the default is ∞.
- A(θ) is the angular acceptance of the dichroic filter and WLS stack beyond the
  projected area. It is dimensionless and unknown, and the default is 1.
- T_FC is the transparency of the field-cage bars in front of the membrane
  modules. It is dimensionless and unknown, and the default is 1.
- T_cath is the cathode transparency for light that crosses x = 0. It is
  dimensionless, and the default is 0 (opaque).

With λ_R = λ_abs = ∞ the model is the pure solid angle. With a finite λ_R it is
the direct light only, because a Rayleigh-scattered photon is not lost: it
arrives later and from another direction.

**Track visibility and expected light:**

    G_i = ∫ v_i(r(s)) ds                     (cm; s = path length along the track inside the active volume)
    N_i = Y_γ · (dE/dx) · ε_i · G_i          (photoelectrons on module i)

- Y_γ is the scintillation yield. It is about 4×10⁴ photons/MeV at zero field
  for a MIP and drops with field.
- dE/dx is 2.1 MeV/cm for a minimum-ionising muon (PDG). It stays within about
  10 % for crossing cosmic muons of 1–100 GeV.
- ε_i is the module's photon detection efficiency, about 2.5 %.

The geometry-corrected light that can be compared between modules is

    Ŝ_i = S_i / (G_i · dE/dx)       (PE per MeV-equivalent, ∝ Y_γ · ε_i)

where S_i is the measured light of module i in PE. The light-weighted distance
⟨d⟩_i = ∫ v_i d ds / ∫ v_i ds (cm) is the mean source-to-module path of the
detected photons. It sets how much Rayleigh scattering, and so the wavelength
mix, matters for that module.

**About muon energy.** For crossing cosmic muons, dE/dx barely depends on energy
(relativistic rise ≈ 10 %). So "low-energy muon near the module against
high-energy muon far away" is really "short or close path against long or far
path". The kinematic variables that matter are track geometry, and dE/dx only
through these two cases:

- stopping muons (Bragg peak, higher LET, different singlet/triplet ratio);
- radiative losses (showers, δ-rays) from high-energy muons.

Both should be removed, not corrected.

## Toy of the coincidence trigger

The toy generates 1.5 M straight lines with dN/dcos θ ∝ cos³θ on a horizontal
plane, where θ is the zenith angle. That is a cos²θ angular flux times the
projection. The normalisation is J = 166.7 m⁻² s⁻¹ (1 cm⁻² min⁻¹, PDG, sea level).
65,176 of the lines cross the active volume, which is 8.8 kHz in all.

| Result (placeholder geometry) | Value |
|---|---|
| single-module muon rate, any light | 6.0–6.1 kHz |
| single-module rate at G > 0.1 cm | 5.0 kHz, which matches the ~5 kHz target of the rate equalisation, so G_thr ≈ 0.1 cm ≈ 200 PE at ε = 2.5 % |
| coincidence (M3\|M4)&(M5\|M6) rate at that threshold | 2.5 kHz |
| G(M8) of triggered tracks, 10 / 50 / 90 % | 0.13 / 0.49 / 1.93 cm (factor 15 between the 10 % and 90 % points) |
| G(M7)/G(M8), same event, median (10–90 %) | 1.15 (1.05–1.71) |
| ⟨G(M7)⟩/⟨G(M8)⟩ (config A); ⟨G(M5)⟩/⟨G(M6)⟩ (config B) | 1.28; 1.28 |
| bias of ⟨G(M8)⟩ if LY drops to q = 0.5 with the threshold fixed in PE | 1.12 |
| direct-light transmission M8 at 128 nm / 200 nm | 0.17 / 0.67, so a 200 nm component is enhanced ×3.8 in the direct light |

The sensitivity to the placeholders is in `sensitivity_placeholder_geometry.csv`
in the project files. Moving the modules 10–35 cm behind the field cage, to
z = 100, or 20 cm towards the cathode changes ⟨G7⟩/⟨G8⟩ only within 1.25–1.29
and the field bias at q = 0.5 within 1.12–1.13. The Rayleigh enhancement moves
more, from 3.5 to 4.6, because it depends on the distance to the window.

What follows from the toy:

1. At the equalised threshold the coincidence accepts nearly every muon that
   crosses both drift volumes. It does not pick the clean diagonal of slide 3.
   Each module averages over a very wide range of geometries.
2. The modules on one wall do not see the same light: in this geometry M7 gets
   about 28 % more than M8 from the same events. A raw LY ratio between modules
   mixes PDE with geometry.
3. If the threshold is kept fixed in ADC while the field lowers the light yield,
   the trigger keeps closer tracks. The measured S(E)/S(0) is then too high, by
   12 % at q = 0.5. Re-equalising the rate at each field (as the
   `equalized_run_*` thresholds do) removes most of this, because the rate is
   muon dominated. Check that the thresholds were redone per run.
4. For the third continuum: the photons that reach a membrane module travel
   about 2.4–2.6 m, two to three Rayleigh lengths at 128 nm. A 160–325 nm
   component therefore survives about 4 times better than 128 nm in the direct
   light. Its apparent weight depends on ⟨d⟩, which differs between modules and
   between selections. This is a handle, but only if ⟨d⟩ is controlled.

## Selection for a standard light collection

The options are listed in order of preference.

1. **Event-by-event correction with matched TPC tracks.** Compute G_i from the
   Pandora track (`tracks_csv_visibility()` reads the `tracks.csv` of
   `analysis/EvalSelectionWithCharge/plot_tracks_PDS_coincSelection.C`) and use
   Ŝ_i = S_i/(G_i · dE/dx). Keep tracks that:
   - cross both faces of the active volume (no stopping muons; this also fixes t0
     at the cathode crossing);
   - have no shower or large δ-ray activity;
   - have length > 50 cm in the module's drift volume.
2. **Standard-candle band** (the same cut for every module):
   G_i ∈ G₀ ± 15 % and ⟨d⟩_i ∈ [d₁, d₂]. Here G₀ (cm) is the reference visibility
   and d₁, d₂ (cm) bound the light-weighted distance. In the toy, G₀ = 1.0 cm and
   ⟨d⟩ in 200–300 cm keep 1.9 % of triggers (47 Hz), and the RMS/mean of G drops
   from 1.45 to 0.09. Equal ⟨d⟩ also equalises the Rayleigh and wavelength mix
   and the direct-to-scattered timing between modules. This also needs tracks.
3. **Without tracks**, the best possible is to equalise the trigger rate per
   field (point 3 above), compare a module only with itself across fields, and
   treat module-to-module ratios as geometry × PDE. Near-vertical tracks at a
   fixed distance from the wall are a poor candle (RMS/mean 0.23–0.79) unless z
   is also known.

## Missing inputs

- **Module positions.** The OpDet centres and normals in the PDVD GDML used for
  production (geometry v4/v5) are needed. The positions here come from the
  slide-38 sketch: membrane pairs centred at x = ±259.6 cm with the v4 spacing
  of 75.8 cm, z = 150 cm, 20 cm behind the active-volume face. The cathode
  modules C1–C8 are not included. Get them with `lar -c` and a geometry dump, or
  from the GDML file in `dunecore`, and replace `pdvd_xa_geometry.json`.
- **Track-to-flash matching.** `plot_tracks_PDS_coincSelection.C` exports
  Pandora tracks, but the PDS–TPC timing constants are still placeholders there.
  Without them the light cannot be tied to a track.
- Cathode transparency, field-cage bar shadowing and the X-ARAPUCA angular
  acceptance are unknown. They enter as T_cath, T_FC and A(θ).
- Light produced in the LAr between the field cage and the membrane is not
  modelled. That LAr is at zero field at every HV, so it dilutes the field
  dependence of tracks that pass near the walls.
