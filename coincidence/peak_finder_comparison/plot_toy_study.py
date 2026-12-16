#!/usr/bin/env python3
"""Figures of the toy comparison (toy_study.py output).

    python coincidence/peak_finder_comparison/plot_toy_study.py TOY_DIR [--output-dir DIR]

Symbols used on the figures:
    a_2      true amplitude of the pile-up pulse (ADC, peak height)
    dt       v_2 - v_1, pile-up peak tick minus main-pulse peak tick (ticks of 16 ns)
    h_min    significance threshold, max(500 ADC, 10 * sigma_noise) = 500 ADC
    P(rej)   fraction of waveforms rejected by the two peak cuts
"""
from __future__ import annotations

import argparse
import json
import pickle
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from pds import mlr_peak_finder as mlr  # noqa: E402
from compare_on_data import COLOR_LEGACY, COLOR_MLR, display  # noqa: E402

GRID = "#e6e6e6"
TEXT2 = "#6b6b6b"
SIGNAL = (50, 110)


def style(ax):
    ax.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#9c9c9c")
    ax.tick_params(colors=TEXT2)


def binned_rate(x, flag, edges):
    idx = np.digitize(x, edges) - 1
    rate, err, centers = [], [], []
    for i in range(len(edges) - 1):
        sel = idx == i
        n = sel.sum()
        if n < 10:
            continue
        p = flag[sel].mean()
        rate.append(p)
        err.append(np.sqrt(max(p * (1 - p), 1.0 / n) / n))
        centers.append(np.sqrt(edges[i] * edges[i + 1]) if edges[0] > 0 else 0.5 * (edges[i] + edges[i + 1]))
    return np.array(centers), np.array(rate), np.array(err)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("toy_dir", type=Path)
    ap.add_argument("--output-dir", type=Path)
    args = ap.parse_args(argv)
    out = args.output_dir or args.toy_dir
    out.mkdir(parents=True, exist_ok=True)
    d = pickle.load(open(args.toy_dir / "toy_results.pkl", "rb"))
    res = json.load(open(args.toy_dir / "toy_results.json"))
    p = d["arrays"]["pileup"]
    t = p["truth"]
    dt = t["v2"] - t["v1"]
    h_min, low = d["h_min"], d["low"]
    outside = (t["v2"] < SIGNAL[0]) | (t["v2"] >= SIGNAL[1])

    # ---- Fig 1: rejection probability vs pile-up amplitude, three dt ranges
    edges = np.logspace(np.log10(50), np.log10(5000), 19)
    ranges = [("falling edge, 20 <= dt < 60", (dt >= 20) & (dt < 60)),
              ("tail, 60 <= dt < 200", (dt >= 60) & (dt < 200)),
              ("far, dt >= 200", dt >= 200)]
    fig, axes = plt.subplots(1, 3, figsize=(13, 4), sharey=True)
    for ax, (name, sel) in zip(axes, ranges):
        sel = sel & outside
        for flag, color, lab in ((p["leg_rej"], COLOR_LEGACY, "legacy"), (p["mlr_rej"], COLOR_MLR, "MLR")):
            x, r, e = binned_rate(t["a2"][sel], flag[sel], edges)
            ax.errorbar(x, r, e, color=color, lw=2, marker="o", ms=4, capsize=0, label=lab)
        ax.axvline(h_min, color="#9c9c9c", ls="--", lw=1)
        ax.text(h_min * 1.05, 0.04, "h_min = 500 ADC\n(ideal: step here)", color=TEXT2, fontsize=8)
        ax.set_xscale("log")
        ax.set_title(name, fontsize=10)
        ax.set_xlabel("pile-up amplitude a_2 (ADC)")
        style(ax)
    axes[0].set_ylabel("P(waveform rejected by the peak cuts)")
    axes[0].legend(frameon=False)
    fig.suptitle("Pile-up rejection vs pile-up amplitude, M8 channel 2080 toys (main pulse from the measured spectrum)",
                 fontsize=11)
    fig.tight_layout()
    fig.savefig(out / "fig1_rejection_vs_amplitude.png", dpi=130)
    plt.close(fig)

    # ---- Fig 2: rejection probability vs dt, below / above threshold
    dt_edges = np.array([-30, -10, 0, 10, 20, 30, 40, 50, 60, 80, 100, 130, 160, 200, 250, 300, 400, 500, 650, 800, 901])
    fig, axes = plt.subplots(1, 2, figsize=(12, 4), sharey=True)
    for ax, (name, sel) in zip(axes, [("a_2 in [150, 400] ADC: should be kept", (t["a2"] >= 150) & (t["a2"] < 400)),
                                      ("a_2 in [700, 3000] ADC: should be rejected (if outside the signal interval)",
                                       (t["a2"] >= 700) & (t["a2"] < 3000))]):
        for flag, color, lab in ((p["leg_rej"], COLOR_LEGACY, "legacy"), (p["mlr_rej"], COLOR_MLR, "MLR")):
            x, r, e = binned_rate(dt[sel], flag[sel], dt_edges)
            ax.errorbar(x, r, e, color=color, lw=2, marker="o", ms=4, label=lab)
        ax.axvspan(SIGNAL[0] - 90, SIGNAL[1] - 90, color="#f0f0f0", lw=0)
        ax.text(25, 0.9, "shaded: pile-up peak inside\nthe signal interval [50, 110)", fontsize=8, color=TEXT2)
        ax.set_title(name, fontsize=10)
        ax.set_xlabel("dt = v_2 - v_1 (ticks of 16 ns)")
        style(ax)
    axes[0].set_ylabel("P(waveform rejected by the peak cuts)")
    axes[0].legend(frameon=False)
    fig.tight_layout()
    fig.savefig(out / "fig2_rejection_vs_dt.png", dpi=130)
    plt.close(fig)

    # ---- Fig 3: lower threshold (150 ADC) for both finders
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    sel = outside & (dt >= 20)
    for flag, color, lab in ((p["leg_low"], COLOR_LEGACY, f"legacy, h_min = {low:g} ADC"),
                             (p["mlr_low"], COLOR_MLR, f"MLR, h_min = {low:g} ADC")):
        x, r, e = binned_rate(t["a2"][sel], flag[sel], edges)
        ax.errorbar(x, r, e, color=color, lw=2, marker="o", ms=4, label=lab)
    ax.axvline(low, color="#9c9c9c", ls="--", lw=1)
    s = res
    ax.text(0.98, 0.05,
            f"single-pulse toys rejected:\nlegacy {100 * s[f'single_reject_legacy_{low:g}adc']:.1f} %, "
            f"MLR {100 * s[f'single_reject_mlr_{low:g}adc']:.1f} %",
            transform=ax.transAxes, ha="right", fontsize=8, color=TEXT2)
    ax.set_xscale("log")
    ax.set_xlabel("pile-up amplitude a_2 (ADC), dt >= 20 ticks")
    ax.set_ylabel("P(waveform rejected)")
    ax.set_title(f"Lower significance threshold, {low:g} ADC", fontsize=10)
    ax.legend(frameon=False, loc="center right")
    style(ax)
    fig.tight_layout()
    fig.savefig(out / "fig3_low_threshold.png", dpi=130)
    plt.close(fig)

    # ---- Fig 4: single pulses, amplitude and tick of the primary
    sg = d["arrays"]["single"]
    st = sg["truth"]
    ok = (sg["mlr_tick"] >= 0) & (st["a1"] > 0)
    lk = (sg["leg_tick"] >= 0) & (st["a1"] > 0)
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.8))
    bins = np.linspace(-0.15, 0.15, 61)
    axes[0].hist(sg["leg_amp"][lk] / st["a1"][lk] - 1, bins, histtype="step", color=COLOR_LEGACY, lw=2,
                 label=f"legacy (smoothed max), rms {100 * res['single_legacy_amp_rel_rms']:.1f} %")
    axes[0].hist(sg["mlr_amp"][ok] / st["a1"][ok] - 1, bins, histtype="step", color=COLOR_MLR, lw=2,
                 label=f"MLR (fitted x_1), rms {100 * res['single_mlr_amp_rel_rms']:.1f} %")
    axes[0].set_xlabel("primary amplitude / true a_1 - 1")
    axes[0].legend(frameon=False, fontsize=8)
    tb = np.arange(-12.5, 13)
    axes[1].hist(sg["leg_tick"][lk] - st["v1"][lk], tb, histtype="step", color=COLOR_LEGACY, lw=2,
                 label=f"legacy, rms {res['single_legacy_tick_rms']:.1f} ticks")
    axes[1].hist(sg["mlr_tick"][ok] - st["v1"][ok], tb, histtype="step", color=COLOR_MLR, lw=2,
                 label=f"MLR, rms {res['single_mlr_tick_rms']:.1f} ticks")
    axes[1].set_xlabel("primary tick - true peak tick (ticks of 16 ns)")
    axes[1].legend(frameon=False, fontsize=8)
    for ax in axes:
        style(ax)
        ax.set_ylabel("waveforms")
    fig.suptitle("Single-pulse toys: primary peak", fontsize=11)
    fig.tight_layout()
    fig.savefig(out / "fig4_single_pulse_resolution.png", dpi=130)
    plt.close(fig)

    # ---- Fig 5: pulse-shape recognition (paper section 2.4)
    tmpl = mlr.PulseTemplate(d["template"])
    learned = mlr.PulseTemplate(np.load(args.toy_dir / "learned_template.npy"))
    pb = mlr.PulseTemplate(d["model_pb"])
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.8))
    for tt, color, lab, ls in ((tmpl, "#9c9c9c", "start: 0 kV mean waveform", "-"),
                               (pb, "#1a1a1a", "truth of the toys: 292 kV shape", "--"),
                               (learned, COLOR_MLR, "learned (20 iterations)", "-")):
        x = np.arange(tt.size) - tt.peak
        axes[0].plot(x, tt.shape, color=color, ls=ls, lw=1.8, label=lab)
    axes[0].set_xlim(-40, 500)
    axes[0].set_xlabel("tick - template peak tick")
    axes[0].set_ylabel("p (normalised)")
    axes[0].legend(frameon=False, fontsize=8)
    curve = np.array(res["learn_mae_vs_iteration"])
    axes[1].plot(curve[:, 0], 1e3 * curve[:, 1], color=COLOR_MLR, marker="o", lw=2)
    axes[1].set_xlabel("iteration")
    axes[1].set_ylabel("mean |p - p_true| x 1e3 (paper eq. 3.8)")
    axes[1].set_ylim(0, None)
    for ax in axes:
        style(ax)
    fig.suptitle("Pulse-shape recognition (paper section 2.4) on 300 toy waveforms", fontsize=11)
    fig.tight_layout()
    fig.savefig(out / "fig5_shape_learning.png", dpi=130)
    plt.close(fig)

    # ---- example displays: one per disagreement kind, chosen from the first pile-up toys
    examples = p["pileup_adc_examples"] if "pileup_adc_examples" in p else d["arrays"]["pileup_adc_examples"]
    conf = {"noise": (0, 50), "signal": SIGNAL, "template": tmpl}
    cfg = mlr.MLRConfig()
    picks = {
        "legacy_misses_edge": lambda i: (20 <= dt[i] < 60) and t["a2"][i] > 700 and not p["leg_rej"][i] and p["mlr_rej"][i],
        "legacy_overrejects_tail": lambda i: (60 <= dt[i] < 300) and t["a2"][i] < 400 and p["leg_rej"][i] and not p["mlr_rej"][i],
        "both_reject_far": lambda i: dt[i] > 300 and t["a2"][i] > 800 and p["leg_rej"][i] and p["mlr_rej"][i],
        "mlr_wrong": lambda i: p["mlr_rej"][i] != bool(outside[i] and t["a2"][i] >= h_min),
    }
    for name, cond in picks.items():
        for i in range(len(examples)):
            if cond(i):
                display(out / f"example_{name}.png", examples[i], conf, cfg,
                        f"toy {i}: main a_1 = {t['a1'][i]:.0f} ADC at {t['v1'][i]:.0f}, "
                        f"pile-up a_2 = {t['a2'][i]:.0f} ADC at {t['v2'][i]:.0f}")
                break
    print("figures written to", out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
