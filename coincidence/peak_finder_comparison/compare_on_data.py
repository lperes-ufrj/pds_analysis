#!/usr/bin/env python3
"""Run the legacy and the MLR peak finder on real waveforms and compare them.

Reads the WaveformTree of the ROOT files of an input list (local paths or
root:// URLs, as coincidence/input_lists/), keeps either the waveforms of a
saved coincidence CSV (columns event, channel, waveform_index_save, as written
by run_coincidence) or every waveform of the requested channels, and runs

    legacy  pds/legacy_peak_finder.py  (= WaveformAnalyzer::findPeak, algorithm = legacy)
    mlr     pds/mlr_peak_finder.py     (= WaveformAnalyzer::findPeak, algorithm = mlr)

with the intervals, thresholds and templates of the INI file.  Only the two
peak cuts are compared (primary outside the signal interval, additional
significant peak outside it); the noise, post-signal and full-range cuts do
not depend on the peak finder.

Outputs in OUTPUT_DIR:
    peak_compare_<label>.csv      one row per waveform: identifiers, both results,
                                  the MLR pulse list "tick:amplitude;..."
    peak_compare_<label>.txt      decision matrix per channel
    displays_<label>/             waveform displays of disagreements (both kinds)

Example (FNAL, run 039510, M8 waveforms saved by the default coincidence):

    python coincidence/peak_finder_comparison/compare_on_data.py \
        coincidence/input_lists/input_run039510.txt \
        --coincidence-csv coincidence/saved_coincidences/coinc_M3-M4_vs_M5-M6_save_M7-M8_a0_rnone/coincidence_scan_run_039510_coinc_M3-M4_vs_M5-M6_save_M7-M8_a0_rnone.csv \
        --channel 2080 --channel 2081 --max-waveforms 20000 \
        --output-dir output/peak_finder_comparison
"""
from __future__ import annotations

import argparse
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tests"))
from pds import legacy_peak_finder as legacy  # noqa: E402
from pds import mlr_peak_finder as mlr  # noqa: E402
from compare_cpp_python import read_ini  # noqa: E402

COLOR_MLR = "#257de0"     # categorical slot 1
COLOR_LEGACY = "#f47230"  # categorical slot 2
COLOR_DATA = "#4d4d4d"


def read_input_list(path: Path) -> list[str]:
    files = []
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        if "://" not in line and not Path(line).is_absolute():
            line = str((path.parent / line).resolve())
        files.append(line)
    return files


def read_keys(csv_path: Path, channels: set[int]) -> set[tuple[int, int, int]]:
    keys = set()
    with csv_path.open() as f:
        for row in csv.DictReader(f):
            ch = int(row["channel"])
            if not channels or ch in channels:
                keys.add((int(row["event"]), ch, int(row["waveform_index_save"])))
    return keys


def iterate_waveforms(files, channels, keys, max_waveforms):
    import uproot

    seen = set()
    per_channel = Counter()
    for path in files:
        with uproot.open(path) as f:
            tree = f["WaveformTree"]
            for batch in tree.iterate(["event", "channel", "waveform_index", "adc"],
                                      library="np", step_size="200 MB"):
                for ev, ch, wi, adc in zip(batch["event"], batch["channel"],
                                           batch["waveform_index"], batch["adc"]):
                    ch = int(ch)
                    if channels and ch not in channels:
                        continue
                    key = (int(ev), ch, int(wi))
                    if keys is not None and key not in keys:
                        continue
                    if key in seen:
                        continue
                    if max_waveforms and per_channel[ch] >= max_waveforms:
                        continue
                    seen.add(key)
                    per_channel[ch] += 1
                    yield key, np.asarray(adc, dtype=np.int16)
                if max_waveforms and channels and all(per_channel[c] >= max_waveforms for c in channels):
                    return


def display(path: Path, adc, conf, cfg, title):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    b = legacy.noise_baseline(adc, conf["noise"])
    y = adc.astype(float) - b
    s = legacy.smooth(adc, b)
    pl = legacy.find_peak(adc, conf["noise"], conf["signal"], cfg.min_height_adc, cfg.min_height_sigma)
    pm, fit = mlr.find_peak(adc, conf["template"], conf["noise"], conf["signal"], cfg, return_fit=True)
    fig, (ax, axr) = plt.subplots(2, 1, figsize=(9, 6), sharex=True, gridspec_kw={"height_ratios": [3, 1]})
    ax.axvspan(*conf["signal"], color="#e8e8e8", lw=0, label="signal interval")
    ax.plot(y, color=COLOR_DATA, lw=1, label="waveform - baseline")
    ax.plot(s, color=COLOR_LEGACY, lw=1.5, label="legacy: 11-tick average")
    ax.plot(fit.model, color=COLOR_MLR, lw=1.5, label="MLR fit")
    for t in pl.ticks:
        ax.plot(t, s[t], "v", color=COLOR_LEGACY, ms=8)
    for v, x in zip(fit.positions, fit.amplitudes):
        marker = "o" if x >= fit.h_min else "x"
        ax.plot(v, x + fit.offset, marker, color=COLOR_MLR, ms=8, mfc="none" if marker == "o" else None)
    ax.axhline(fit.h_min, color="#9c9c9c", lw=1, ls="--", label=f"h_min = {fit.h_min:.0f} ADC")
    ax.set_ylabel("ADC - baseline")
    ax.set_title(f"{title}\nlegacy rejects: {pl.rejected}   MLR rejects: {pm.rejected}", fontsize=10)
    ax.legend(fontsize=8, frameon=False)
    axr.plot(fit.residual, color=COLOR_MLR, lw=1)
    axr.axhline(0, color="#9c9c9c", lw=1)
    axr.set_ylabel("residual")
    axr.set_xlabel("tick (16 ns)")
    ax.set_xlim(0, adc.size)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input_list", type=Path)
    ap.add_argument("--coincidence-csv", type=Path, help="restrict to these saved waveforms")
    ap.add_argument("--channel", type=int, action="append", default=[])
    ap.add_argument("--ini", type=Path,
                    default=Path(__file__).resolve().parents[1] / "waveform_intervals_mlr.ini")
    ap.add_argument("--max-waveforms", type=int, default=0, help="per channel, 0 = all")
    ap.add_argument("--max-displays", type=int, default=20, help="per disagreement kind")
    ap.add_argument("--label", default=None)
    ap.add_argument("--output-dir", type=Path, required=True)
    args = ap.parse_args(argv)

    cfg, channel_conf = read_ini(args.ini)
    channels = set(args.channel)
    keys = read_keys(args.coincidence_csv, channels) if args.coincidence_csv else None
    files = read_input_list(args.input_list)
    label = args.label or args.input_list.stem.replace("input_", "")
    out = args.output_dir
    disp = out / f"displays_{label}"
    disp.mkdir(parents=True, exist_ok=True)

    matrix = defaultdict(Counter)
    shown = Counter()
    with (out / f"peak_compare_{label}.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["event", "channel", "waveform_index",
                         "legacy_found", "legacy_tick", "legacy_amplitude", "legacy_count",
                         "legacy_primary_outside", "legacy_additional_outside",
                         "mlr_found", "mlr_tick", "mlr_amplitude", "mlr_count",
                         "mlr_primary_outside", "mlr_additional_outside", "mlr_offset", "mlr_pulses"])
        for (ev, ch, wi), adc in iterate_waveforms(files, channels, keys, args.max_waveforms):
            conf = channel_conf[ch]
            pl = legacy.find_peak(adc, conf["noise"], conf["signal"], cfg.min_height_adc, cfg.min_height_sigma)
            pm, fit = mlr.find_peak(adc, conf["template"], conf["noise"], conf["signal"], cfg, return_fit=True)
            writer.writerow([ev, ch, wi, int(pl.found), pl.tick, f"{pl.amplitude:.2f}", pl.peak_count,
                             int(pl.primary_outside_signal_region), int(pl.additional_outside_signal_region),
                             int(pm.found), pm.tick, f"{pm.amplitude:.2f}", pm.peak_count,
                             int(pm.primary_outside_signal_region), int(pm.additional_outside_signal_region),
                             f"{fit.offset:.2f}",
                             ";".join(f"{v}:{x:.1f}" for v, x in zip(fit.positions, fit.amplitudes))])
            kind = ("legacy_rejects" if pl.rejected else "legacy_keeps") + "_" + \
                   ("mlr_rejects" if pm.rejected else "mlr_keeps")
            matrix[ch][kind] += 1
            if pl.rejected != pm.rejected and shown[kind] < args.max_displays:
                shown[kind] += 1
                display(disp / f"{kind}_ev{ev}_ch{ch}_wf{wi}.png", adc, conf, cfg,
                        f"run {label}  event {ev}  channel {ch}  waveform {wi}")

    lines = [f"Peak finder comparison, {label}", f"INI: {args.ini}",
             f"MLR settings: {cfg.as_dict()}", ""]
    for ch in sorted(matrix):
        m = matrix[ch]
        n = sum(m.values())
        lines += [f"channel {ch}: {n} waveforms",
                  f"  both keep      {m['legacy_keeps_mlr_keeps']:8d}",
                  f"  both reject    {m['legacy_rejects_mlr_rejects']:8d}",
                  f"  legacy only    {m['legacy_rejects_mlr_keeps']:8d}   (rejected by legacy, kept by MLR)",
                  f"  MLR only       {m['legacy_keeps_mlr_rejects']:8d}   (kept by legacy, rejected by MLR)",
                  f"  rejected: legacy {(m['legacy_rejects_mlr_rejects'] + m['legacy_rejects_mlr_keeps']) / max(n, 1):.4f}"
                  f"  MLR {(m['legacy_rejects_mlr_rejects'] + m['legacy_keeps_mlr_rejects']) / max(n, 1):.4f}", ""]
    (out / f"peak_compare_{label}.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
