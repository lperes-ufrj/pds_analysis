#!/usr/bin/env python3
"""Legacy vs multiple-linear-regression (MLR) peak finder on data-driven toy waveforms.

The saved selection products contain no individual raw waveforms, so the
comparison uses toys built entirely from them:

    adc[n] = round(B + sum_j a_j * q_j(n - v_j) + e[n])

    B       baseline, 2380 ADC (M8 noise median, fprompt_*.csv "baseline")
    a_j     pulse amplitude (ADC).  The primary a_1 is drawn from the measured
            per-waveform "amplitude" column of fprompt_<CH>_*.csv (selected
            waveforms, i.e. the real amplitude spectrum, 600 - 6500 ADC)
    v_j     peak tick of pulse j (ticks of 16 ns).  v_1 = 90 + (pulse_start - median),
            pulse_start from the same CSV; v_j for pile-up pulses from the scan
    q_j     pulse shape: the channel's mean selected waveform at the run's field,
            normalised to 1, plus w * (field-B shape - field-A shape) with
            w ~ N(0, shape_spread) to emulate shape fluctuations, shifted by a
            uniform sub-tick jitter in [-0.5, 0.5) ticks (linear interpolation)
    e[n]    white Gaussian noise of RMS sigma_noise, the measured final-selection
            baseline noise of the channel (selection_cuts_*.txt, 9.6 ADC for 2080)

Studies (each finder sees the same int16 waveforms):

    single    one pulse per waveform: false-rejection rate, amplitude and tick
    pileup    primary + one pile-up pulse at dt = v_2 - v_1 in [-30, 900] ticks with
              a_2 log-uniform in [50, 5000] ADC: rejection probability vs (dt, a_2);
              truth "should reject" = v_2 outside the signal interval [50, 110)
              and a_2 >= h_min (500 ADC)
    mismatch  pulses generated with the 292 kV shape, fitted with the 0 kV
              template (worst-case template mismatch): false-rejection rate
    learn     paper section 2.4: learn the 292 kV shape from toys, starting
              from the 0 kV template

Usage
-----
    python coincidence/peak_finder_comparison/toy_study.py \
        --sample-a selected_waveforms/<tag at field A> --run-a 039510 \
        --sample-b selected_waveforms/<tag at field B> --run-b 041523 \
        --channel 2080 --output-dir OUT [--n-single 20000 --n-pileup 40000]
"""
from __future__ import annotations

import argparse
import json
import re
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from pds import legacy_peak_finder as legacy  # noqa: E402
from pds import mlr_peak_finder as mlr  # noqa: E402

NOISE = (0, 50)     # noise interval [n0, n1) (ticks), waveform_intervals.ini
SIGNAL = (50, 110)  # signal interval [s0, s1) (ticks)
N_SAMPLES = 1024    # ticks per waveform
BASELINE = 2380.0   # ADC


# ----------------------------------------------------------------------------- inputs

def read_channel_mean(sample: Path, channel: int, run: str) -> np.ndarray:
    path = next(sample.glob(f"channel_{channel}_*run_{run}_*.csv"))
    return np.genfromtxt(path, delimiter=",", names=True)["mean"]


def read_amplitudes(sample: Path, channel: int, run: str) -> tuple[np.ndarray, np.ndarray]:
    path = next(sample.glob(f"fprompt_{channel}_*run_{run}_*.csv"))
    data = np.genfromtxt(path, delimiter=",", names=True)
    return data["amplitude"], data["pulse_start"]


def read_noise(sample: Path, channel: int, run: str) -> float:
    path = next(sample.glob(f"selection_cuts_*run_{run}_*.txt"))
    match = re.search(rf"Channel {channel}: ([0-9.]+) ADC", path.read_text())
    return float(match.group(1))


class ShapeModel:
    """Truth pulse shapes: q = pA + w (pB - pA), peak-aligned, with sub-tick jitter."""

    def __init__(self, mean_a: np.ndarray, mean_b: np.ndarray):
        ta = mlr.PulseTemplate.from_mean_waveform(mean_a)
        tb = mlr.PulseTemplate.from_mean_waveform(mean_b)
        # align on the peak; pad both to a common grid
        lead = max(ta.peak, tb.peak)
        size = lead + max(ta.size - ta.peak, tb.size - tb.peak)
        self.pa = np.zeros(size)
        self.pb = np.zeros(size)
        self.pa[lead - ta.peak:lead - ta.peak + ta.size] = ta.shape
        self.pb[lead - tb.peak:lead - tb.peak + tb.size] = tb.shape
        self.peak = lead

    def pulse(self, w: float, jitter: float, b_weight: float = 0.0) -> np.ndarray:
        """Shape on the template grid; b_weight = 1 gives the field-B shape."""
        base = self.pa + (b_weight + w) * (self.pb - self.pa)
        grid = np.arange(base.size, dtype=float)
        return np.interp(grid - jitter, grid, base, left=0.0, right=base[-1])

    def add(self, y: np.ndarray, tick: int, amplitude: float, shape: np.ndarray) -> None:
        lo = max(0, tick - self.peak)
        hi = min(y.size, tick - self.peak + shape.size)
        if hi > lo:
            y[lo:hi] += amplitude * shape[lo - tick + self.peak:hi - tick + self.peak]


# ----------------------------------------------------------------------------- toys

def make_waveforms(rng, model: ShapeModel, amplitudes, starts, sigma, n, kind, cfg):
    """Returns adc (n x 1024 int16) and the truth table."""
    adc = np.empty((n, N_SAMPLES), dtype=np.int16)
    truth = {k: np.zeros(n) for k in ("a1", "v1", "a2", "v2")}
    start_median = np.median(starts)
    for i in range(n):
        y = np.zeros(N_SAMPLES)
        k = rng.integers(amplitudes.size)
        a1 = amplitudes[k]
        v1 = 90 + int(round(starts[k] - start_median))
        b_weight = 1.0 if kind == "mismatch" else 0.0
        shape = model.pulse(rng.normal(0, cfg["shape_spread"]), rng.uniform(-0.5, 0.5), b_weight)
        model.add(y, v1, a1, shape)
        truth["a1"][i], truth["v1"][i] = a1, v1
        truth["v2"][i] = -1
        if kind == "pileup":
            dt = rng.integers(-30, 901)
            v2 = int(np.clip(v1 + dt, 0, N_SAMPLES - 1))
            a2 = 10 ** rng.uniform(np.log10(50), np.log10(5000))
            shape2 = model.pulse(rng.normal(0, cfg["shape_spread"]), rng.uniform(-0.5, 0.5))
            model.add(y, v2, a2, shape2)
            truth["a2"][i], truth["v2"][i] = a2, v2
        adc[i] = np.round(BASELINE + y + rng.normal(0, sigma, N_SAMPLES)).astype(np.int16)
    return adc, truth


# ----------------------------------------------------------------------------- finders

_TEMPLATE = None
_CFG = None


def _init(template_shape, cfg_dict):
    global _TEMPLATE, _CFG
    _TEMPLATE = mlr.PulseTemplate(template_shape)
    _CFG = mlr.MLRConfig(**cfg_dict)


def _run_one(adc):
    leg = legacy.find_peak(adc, NOISE, SIGNAL)
    b = legacy.noise_baseline(adc, NOISE)
    sigma = legacy.noise_rms(adc, NOISE)
    smoothed = legacy.smooth(adc, b)
    fit = mlr.fit_waveform(adc.astype(float) - b, _TEMPLATE, sigma, _CFG)
    return {
        "leg_found": leg.found, "leg_tick": leg.tick, "leg_amp": leg.amplitude,
        "leg_rej": leg.rejected, "sigma": sigma,
        "smoothed": smoothed.astype(np.float32),
        "pos": fit.positions, "amp": fit.amplitudes,
    }


def run_finders(adc, template, cfg, processes=4):
    with Pool(processes, initializer=_init, initargs=(template.shape, cfg.as_dict())) as pool:
        return pool.map(_run_one, list(adc), chunksize=64)


def mlr_flags(res, h_min):
    """MLR selection flags for an arbitrary significance threshold h_min (ADC)."""
    pos, amp = res["pos"], res["amp"]
    sig = amp >= h_min
    if not sig.any():
        return False, False, -1, 0.0
    k = int(np.argmax(np.where(sig, amp, -np.inf)))
    tick = int(pos[k])
    outside = lambda t: t < SIGNAL[0] or t >= SIGNAL[1]  # noqa: E731
    primary_out = outside(tick)
    extra_out = (not primary_out) and any(outside(t) for t, s in zip(pos, sig) if s and t != tick)
    return primary_out, extra_out, tick, float(amp[k])


def legacy_flags(res, h_min):
    """Legacy flags recomputed from the smoothed waveform for another threshold (ADC)."""
    s = res["smoothed"].astype(float)
    mid = s[1:-1]
    ticks = np.nonzero((mid > s[:-2]) & (mid >= s[2:]) & (mid >= h_min))[0] + 1
    if ticks.size == 0:
        return False, False
    tick = int(ticks[np.argmax(s[ticks])])
    outside = lambda t: t < SIGNAL[0] or t >= SIGNAL[1]  # noqa: E731
    primary_out = outside(tick)
    return primary_out, (not primary_out) and any(outside(t) for t in ticks if t != tick)


# ----------------------------------------------------------------------------- main

def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sample-a", type=Path, required=True)
    ap.add_argument("--run-a", required=True)
    ap.add_argument("--sample-b", type=Path, required=True)
    ap.add_argument("--run-b", required=True)
    ap.add_argument("--channel", type=int, default=2080)
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--n-single", type=int, default=20000)
    ap.add_argument("--n-pileup", type=int, default=40000)
    ap.add_argument("--n-mismatch", type=int, default=10000)
    ap.add_argument("--shape-spread", type=float, default=0.5,
                    help="std of w, the field-B admixture of each toy pulse")
    ap.add_argument("--low-threshold", type=float, default=150.0,
                    help="second significance threshold for the threshold-scan (ADC)")
    ap.add_argument("--optimizer", choices=("local", "paper"), default="local",
                    help="MLR position optimiser (MLRConfig.optimizer)")
    ap.add_argument("--processes", type=int, default=4)
    ap.add_argument("--seed", type=int, default=20230424)
    ap.add_argument("--dump-cpp", type=int, default=2000,
                    help="pile-up waveforms written for the C++ cross-check")
    args = ap.parse_args(argv)
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)

    ch = args.channel
    mean_a = read_channel_mean(args.sample_a, ch, args.run_a)
    mean_b = read_channel_mean(args.sample_b, ch, args.run_b)
    amplitudes, starts = read_amplitudes(args.sample_a, ch, args.run_a)
    sigma = read_noise(args.sample_a, ch, args.run_a)
    template = mlr.PulseTemplate.from_mean_waveform(mean_a)
    cfg = mlr.MLRConfig(optimizer=args.optimizer)
    model = ShapeModel(mean_a, mean_b)
    rng = np.random.default_rng(args.seed)
    conf = {"shape_spread": args.shape_spread}
    h_min = max(cfg.min_height_adc, cfg.min_height_sigma * sigma)
    print(f"channel {ch}: sigma_noise={sigma} ADC, template K={template.size} s={template.peak}, "
          f"{amplitudes.size} measured amplitudes, h_min={h_min} ADC")

    results = {"channel": ch, "sigma_noise_adc": sigma, "h_min_adc": h_min,
               "config": cfg.as_dict(), "shape_spread": args.shape_spread}
    arrays = {}
    for kind, n in (("single", args.n_single), ("pileup", args.n_pileup), ("mismatch", args.n_mismatch)):
        adc, truth = make_waveforms(rng, model, amplitudes, starts, sigma, n, kind, conf)
        t0 = time.time()
        res = run_finders(adc, template, cfg, args.processes)
        dt = time.time() - t0
        leg_rej = np.array([r["leg_rej"] for r in res])
        mlr_out = np.array([mlr_flags(r, h_min) for r in res], dtype=object)
        mlr_rej = np.array([bool(f[0] or f[1]) for f in mlr_out])
        mlr_low = np.array([any(mlr_flags(r, args.low_threshold)[:2]) for r in res])
        leg_low = np.array([any(legacy_flags(r, args.low_threshold)) for r in res])
        arrays[kind] = dict(
            truth=truth, leg_rej=leg_rej, mlr_rej=mlr_rej, mlr_low=mlr_low, leg_low=leg_low,
            leg_tick=np.array([r["leg_tick"] for r in res]),
            leg_amp=np.array([r["leg_amp"] for r in res]),
            mlr_tick=np.array([f[2] for f in mlr_out], dtype=int),
            mlr_amp=np.array([f[3] for f in mlr_out], dtype=float),
            fits=[(r["pos"], r["amp"]) for r in res],
        )
        results[f"{kind}_n"] = n
        results[f"{kind}_python_seconds_per_waveform"] = dt * args.processes / n
        if kind != "pileup":
            results[f"{kind}_reject_legacy"] = float(leg_rej.mean())
            results[f"{kind}_reject_mlr"] = float(mlr_rej.mean())
            results[f"{kind}_reject_legacy_{args.low_threshold:g}adc"] = float(leg_low.mean())
            results[f"{kind}_reject_mlr_{args.low_threshold:g}adc"] = float(mlr_low.mean())
        if kind == "pileup":
            np.save(out / "pileup_adc_head.npy", adc[:args.dump_cpp])
            with open(out / "pileup_for_cpp.txt", "w") as f:
                for row in adc[:args.dump_cpp]:
                    f.write(f"{ch} " + " ".join(map(str, row.tolist())) + "\n")
            arrays["pileup_adc_examples"] = adc[:args.dump_cpp]
        print(f"{kind}: {n} waveforms, {dt:.1f} s")

    np.save(out / "toy_arrays.npy", {k: {kk: vv for kk, vv in v.items() if kk != "fits"} if isinstance(v, dict) else v
                                     for k, v in arrays.items()}, allow_pickle=True)
    summarize(arrays, results, h_min, args.low_threshold)
    import pickle
    with open(out / "toy_results.pkl", "wb") as f:
        pickle.dump({"arrays": arrays, "template": template.shape, "model_pa": model.pa,
                     "model_pb": model.pb, "model_peak": model.peak, "sigma": sigma,
                     "h_min": h_min, "low": args.low_threshold}, f)

    # paper section 2.4: learn the field-B shape starting from the field-A template
    learn_rng = np.random.default_rng(args.seed + 1)
    adc, _ = make_waveforms(learn_rng, model, amplitudes, starts, sigma, 300, "mismatch", conf)
    ys = [a.astype(float) - legacy.noise_baseline(a, NOISE) for a in adc]
    sig = [legacy.noise_rms(a, NOISE) for a in adc]
    truth_b = mlr.PulseTemplate.from_mean_waveform(mean_b)

    def mae(t: mlr.PulseTemplate) -> float:
        # paper eq. 3.8 on the peak-aligned common range
        lo = min(t.peak, truth_b.peak)
        hi = min(t.size - t.peak, truth_b.size - truth_b.peak)
        a = t.shape[t.peak - lo:t.peak + hi]
        b = truth_b.shape[truth_b.peak - lo:truth_b.peak + hi]
        return float(np.mean(np.abs(a - b)))

    learned = template
    curve = [(0, mae(template))]
    for block in range(4):
        learned = mlr.learn_template(ys, learned, sig, cfg, learning_rate=0.5, n_iterations=5)
        curve.append(((block + 1) * 5, mae(learned)))
    results["learn_mae_vs_iteration"] = curve
    np.save(out / "learned_template.npy", learned.shape)
    with open(out / "toy_results.json", "w") as f:
        json.dump(results, f, indent=2, default=float)
    print(json.dumps({k: v for k, v in results.items() if k != "config"}, indent=1, default=float))
    return 0


def summarize(arrays, results, h_min, low):
    p = arrays["pileup"]
    t = p["truth"]
    dt = t["v2"] - t["v1"]
    outside = (t["v2"] < SIGNAL[0]) | (t["v2"] >= SIGNAL[1])
    should = outside & (t["a2"] >= h_min)
    below = outside & (t["a2"] < h_min)
    for name, sel in (("near_20_60", (dt >= 20) & (dt < 60)), ("tail_60_200", (dt >= 60) & (dt < 200)),
                      ("far_200_900", dt >= 200)):
        results[f"pileup_eff_legacy_{name}"] = float(p["leg_rej"][sel & should].mean())
        results[f"pileup_eff_mlr_{name}"] = float(p["mlr_rej"][sel & should].mean())
        results[f"pileup_overreject_legacy_{name}"] = float(p["leg_rej"][sel & below].mean())
        results[f"pileup_overreject_mlr_{name}"] = float(p["mlr_rej"][sel & below].mean())
    s = arrays["single"]
    tr = s["truth"]
    ok = (s["mlr_tick"] >= 0) & (tr["a1"] > 0)
    lk = (s["leg_tick"] >= 0) & (tr["a1"] > 0)
    results["single_mlr_found"] = float(np.mean(s["mlr_tick"] >= 0))
    results["single_legacy_found"] = float(np.mean(s["leg_tick"] >= 0))
    results["single_mlr_amp_rel_bias"] = float(np.mean(s["mlr_amp"][ok] / tr["a1"][ok] - 1))
    results["single_mlr_amp_rel_rms"] = float(np.std(s["mlr_amp"][ok] / tr["a1"][ok] - 1))
    results["single_legacy_amp_rel_bias"] = float(np.mean(s["leg_amp"][lk] / tr["a1"][lk] - 1))
    results["single_legacy_amp_rel_rms"] = float(np.std(s["leg_amp"][lk] / tr["a1"][lk] - 1))
    results["single_mlr_tick_rms"] = float(np.std(s["mlr_tick"][ok] - tr["v1"][ok]))
    results["single_legacy_tick_rms"] = float(np.std(s["leg_tick"][lk] - tr["v1"][lk]))


if __name__ == "__main__":
    raise SystemExit(main())
