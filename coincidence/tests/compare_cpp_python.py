#!/usr/bin/env python3
"""Cross-check the C++ and Python implementations of both peak finders.

    bin/test_mlr_peak_finder coincidence/waveform_intervals_mlr.ini --dump IN OUT
    python coincidence/tests/compare_cpp_python.py IN OUT [--ini coincidence/waveform_intervals_mlr.ini]

IN has one waveform per line (channel, then the ADC samples); OUT is the C++
result per line.  The Python finders (pds/legacy_peak_finder.py,
pds/mlr_peak_finder.py) run with the same template and settings, read from the
INI file, and the script reports how often the selection flags, the primary
tick and the fitted pulse lists agree.
"""
from __future__ import annotations

import argparse
import configparser
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from pds import legacy_peak_finder as legacy  # noqa: E402
from pds import mlr_peak_finder as mlr  # noqa: E402


def read_ini(path: Path):
    parser = configparser.ConfigParser(inline_comment_prefixes=None, comment_prefixes=("#", ";"))
    parser.read(path)
    pf = parser["peak_finder"] if parser.has_section("peak_finder") else {}
    cfg = mlr.MLRConfig()
    mapping = {"mlr_lag": ("lag", int), "mlr_z_threshold": ("z_threshold", float),
               "mlr_influence": ("influence", float), "mlr_adaptive_std": ("adaptive_std", lambda v: bool(int(v))),
               "mlr_pulse_filter_adc": ("pulse_filter_adc", float),
               "mlr_pulse_filter_sigma": ("pulse_filter_sigma", float),
               "mlr_opt_left": ("opt_left", int), "mlr_opt_right": ("opt_right", int),
               "mlr_max_shift": ("max_shift", int), "mlr_restarts": ("n_restarts", int),
               "mlr_inner_iterations": ("n_inner", int), "mlr_min_separation": ("min_separation", int),
               "mlr_optimizer": ("optimizer", str), "min_height_adc": ("min_height_adc", float),
               "min_height_sigma": ("min_height_sigma", float)}
    for key, (attr, cast) in mapping.items():
        if key in pf:
            setattr(cfg, attr, cast(pf[key]))
    channels = {}
    for section in parser.sections():
        if section.startswith("channel_"):
            sec = parser[section]
            interval = lambda name: tuple(int(v) for v in sec[name].split(":"))  # noqa: E731
            template = None
            if "mlr_template" in sec:
                template = mlr.PulseTemplate.load(path.parent / sec["mlr_template"].strip())
            channels[int(section[8:])] = {"noise": interval("noise"), "signal": interval("signal"),
                                          "template": template}
    return cfg, channels


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("waveforms", type=Path)
    ap.add_argument("cpp_output", type=Path)
    ap.add_argument("--ini", type=Path,
                    default=Path(__file__).resolve().parents[1] / "waveform_intervals_mlr.ini")
    args = ap.parse_args(argv)
    cfg, channels = read_ini(args.ini)

    n = flags_leg = flags_mlr = tick_mlr = pulses_same = 0
    max_amp_diff = 0.0
    for wf_line, out_line in zip(args.waveforms.open(), args.cpp_output.open()):
        values = np.array(wf_line.split(), dtype=int)
        ch, adc = int(values[0]), values[1:].astype(np.int16)
        c = channels[ch]
        cpp_leg, cpp_mlr, cpp_pulses = out_line.split("|")
        cl = cpp_leg.split()
        cm = cpp_mlr.split()
        pl = legacy.find_peak(adc, c["noise"], c["signal"], cfg.min_height_adc, cfg.min_height_sigma)
        pm, fit = mlr.find_peak(adc, c["template"], c["noise"], c["signal"], cfg, return_fit=True)
        n += 1
        flags_leg += (int(cl[4]), int(cl[5]), int(cl[1])) == (pl.primary_outside_signal_region,
                                                              pl.additional_outside_signal_region, pl.tick)
        flags_mlr += (int(cm[4]), int(cm[5])) == (pm.primary_outside_signal_region,
                                                  pm.additional_outside_signal_region)
        tick_mlr += int(cm[1]) == pm.tick
        cpp_list = [(int(p.split(":")[0]), float(p.split(":")[1])) for p in cpp_pulses.split()]
        if [v for v, _ in cpp_list] == fit.positions.tolist():
            pulses_same += 1
            if cpp_list:
                max_amp_diff = max(max_amp_diff, max(abs(a - b) for (_, a), b in zip(cpp_list, fit.amplitudes)))
    print(f"waveforms: {n}")
    print(f"legacy flags and primary tick identical: {flags_leg}/{n}")
    print(f"MLR flags identical: {flags_mlr}/{n}; primary tick identical: {tick_mlr}/{n}")
    print(f"MLR pulse positions identical: {pulses_same}/{n}; largest amplitude difference "
          f"when identical: {max_amp_diff:.3g} ADC")
    return 0 if (flags_leg == n and flags_mlr >= 0.995 * n) else 1


if __name__ == "__main__":
    raise SystemExit(main())
