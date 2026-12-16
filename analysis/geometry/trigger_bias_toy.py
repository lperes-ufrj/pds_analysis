"""Toy: geometric bias of the left/right X-ARAPUCA coincidence for cosmic muons.

    python analysis/geometry/trigger_bias_toy.py [--n 1500000] [--gap 20] [--out DIR]

Generates straight cosmic-muon lines, computes the track visibility G_i (cm) of
every membrane module (see pdvd_visibility.py for the equations and symbols),
applies the coincidence trigger of coincidence/run_coincidence.cpp in
visibility units and prints:

  * single-module muon rate vs threshold, to translate the rate-equalised
    threshold (~5 kHz target, analysis/RateAnalysis_data_292kV/) into G units;
  * spread of G(M8) and of G(M7)/G(M8) for triggered events;
  * bias of <G(M8)> when the light yield drops by a factor q (field) while the
    trigger threshold stays fixed in PE;
  * direct-light Rayleigh transmission at 128 nm and 200 nm for M5-M8.

Trigger in G units: module i fires when G_i > G_thr, with
    G_thr = N_thr / (Y_gamma * dE/dx * eps)
    N_thr    threshold in photoelectrons on the module
    Y_gamma  photons per MeV (~4e4 at zero field for a MIP)
    dE/dx    2.1 MeV/cm (minimum-ionising muon in LAr)
    eps      module photon detection efficiency (~0.025)
Muon flux: J = 1 cm^-2 min^-1 = 166.7 m^-2 s^-1 through a horizontal plane
(PDG, sea level), angular flux ~ cos^2(zenith).
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pdvd_visibility as pv  # noqa: E402

MODS = [f"M{i}" for i in range(1, 9)]
FLUX_HZ_M2 = 166.7


def simulate(det, n_gen, seed, step=4.0, margin=1500.0):
    rng = np.random.default_rng(seed)
    p0, p1, cth = pv.sample_cosmic_muons(n_gen, det, rng, plane_margin_cm=margin)
    q0, q1, ok = pv.clip_segment(p0, p1, det.active_volume)
    q0, q1, cth = q0[ok], q1[ok], cth[ok]
    L = np.linalg.norm(q1 - q0, axis=1)
    keep = L > 1.0
    q0, q1, cth, L = q0[keep], q1[keep], cth[keep], L[keep]
    nstep = np.maximum(np.ceil(L / step).astype(int), 1)
    idx = np.repeat(np.arange(len(L)), nstep)
    start = np.cumsum(nstep) - nstep
    k = np.arange(nstep.sum()) - np.repeat(start, nstep)
    t = (k + 0.5) / nstep[idx]
    pts = q0[idx] + t[:, None] * (q1 - q0)[idx]
    ds = (L / nstep)[idx]
    out = {"cos_zenith": cth, "length_cm": L,
           "x0": q0[:, 0], "y0": q0[:, 1], "z0": q0[:, 2],
           "x1": q1[:, 0], "y1": q1[:, 1], "z1": q1[:, 2]}
    out["L_top"] = np.bincount(idx, ds * (pts[:, 0] > 0), len(L))
    out["L_bot"] = L - out["L_top"]
    lr200 = float(pv.rayleigh_length_cm(200.0))
    for m in MODS:
        mod = det.modules[m]
        vg = pv.point_visibility(pts, mod, det, n_tiles=1)
        vr = pv.point_visibility(pts, mod, det, n_tiles=2, rayleigh_cm=pv.RAYLEIGH_128NM_CM)
        v2 = pv.point_visibility(pts, mod, det, n_tiles=2, rayleigh_cm=lr200)
        d = np.linalg.norm(pts - mod.center, axis=1)
        G = np.bincount(idx, vg * ds, len(L))
        out[f"G_{m}"] = G
        out[f"GR128_{m}"] = np.bincount(idx, vr * ds, len(L))
        out[f"GR200_{m}"] = np.bincount(idx, v2 * ds, len(L))
        with np.errstate(invalid="ignore", divide="ignore"):
            out[f"dmean_{m}"] = np.bincount(idx, vg * d * ds, len(L)) / G
        dmin = np.full(len(L), np.inf)
        np.minimum.at(dmin, idx, d)
        out[f"dmin_{m}"] = dmin
    box = det.active_volume
    area_m2 = (box["y"][1] - box["y"][0] + 2 * margin) * (box["z"][1] - box["z"][0] + 2 * margin) / 1e4
    return pd.DataFrame(out), FLUX_HZ_M2 * area_m2 / n_gen


def trigger(df, g, left=("M3", "M4"), right=("M5", "M6")):
    lft = np.zeros(len(df), bool)
    rgt = np.zeros(len(df), bool)
    for m in left:
        lft |= df[f"G_{m}"].values > g
    for m in right:
        rgt |= df[f"G_{m}"].values > g
    return lft & rgt


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--n", type=int, default=1_500_000, help="generated muon lines")
    ap.add_argument("--seed", type=int, default=20261216)
    ap.add_argument("--gap", type=float, default=None, help="override membrane_gap_cm")
    ap.add_argument("--g-thr", type=float, default=0.1,
                    help="trigger threshold in G units (cm); 0.1 reproduces the ~5 kHz equalised rate")
    ap.add_argument("--out", type=Path, default=None, help="write the per-track table (CSV) here")
    args = ap.parse_args()
    det = pv.load_geometry(**({} if args.gap is None else {"membrane_gap_cm": args.gap}))
    sim, w = simulate(det, args.n, args.seed)
    print(f"{len(sim)} tracks in the active volume; {len(sim) * w:.0f} Hz total")
    for g in (0.01, 0.1, 0.3, 1.0):
        print(f"  single-module rate above G={g}: M3 {(sim.G_M3 > g).sum() * w:.0f} Hz, "
              f"M8 {(sim.G_M8 > g).sum() * w:.0f} Hz")
    base = sim[trigger(sim, args.g_thr)]
    r = base.G_M7 / base.G_M8
    print(f"trigger (M3|M4)&(M5|M6) at G>{args.g_thr}: {len(base) * w:.0f} Hz, n={len(base)}")
    print(f"  G(M8) p10/p50/p90 = {np.percentile(base.G_M8, [10, 50, 90]).round(3)} cm")
    print(f"  G(M7)/G(M8) median {r.median():.3f}, <G7>/<G8> {base.G_M7.mean() / base.G_M8.mean():.3f}")
    for q in (0.8, 0.6, 0.5):
        s = sim[trigger(sim, args.g_thr / q)]
        print(f"  q={q}: <G(M8)> bias {s.G_M8.mean() / base.G_M8.mean():.3f} (threshold fixed in PE)")
    for m in ("M7", "M8"):
        t128 = base[f"GR128_{m}"].sum() / base[f"G_{m}"].sum()
        t200 = base[f"GR200_{m}"].sum() / base[f"G_{m}"].sum()
        print(f"  {m}: direct-light transmission 128 nm {t128:.3f}, 200 nm {t200:.3f}")
    if args.out:
        args.out.mkdir(parents=True, exist_ok=True)
        sim.assign(triggered=trigger(sim, args.g_thr)).to_csv(args.out / "toy_tracks.csv", index=False)


if __name__ == "__main__":
    main()
