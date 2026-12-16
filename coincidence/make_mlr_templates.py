#!/usr/bin/env python3
"""Build MLR pulse templates from the mean waveforms of a selected sample.

plot_wfs_coincidence / only_selection write, per channel and run, a
``channel_<CH>_<LABEL>.csv`` file with the per-tick mean of the selected,
baseline-subtracted waveforms (columns sample, mean, mean_uncertainty, median,
percentile_16, percentile_84).  The template of the multiple-linear-regression
peak finder is that mean, normalised to its peak and cropped before the rise:

    p[k] = m[k0 + k] / max(m)

    m    mean waveform, ADC - baseline, one value per 16 ns tick
    k0   last tick before the peak with m / max(m) < lead_fraction (0.005)

Usage
-----
    python coincidence/make_mlr_templates.py SAMPLE_DIR --run 039510 \
        [--channels 2070 2071 2080 2081] [--output-dir coincidence/mlr_templates]

SAMPLE_DIR is a coincidence/selected_waveforms/<tag> folder.  One file
``template_<CH>.txt`` is written per channel; point the [channel_<CH>] section
of the interval INI to it with ``mlr_template = mlr_templates/template_<CH>.txt``.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pds.mlr_peak_finder import PulseTemplate  # noqa: E402


def read_mean_waveform(path: Path) -> np.ndarray:
    data = np.genfromtxt(path, delimiter=",", names=True)
    return np.asarray(data["mean"], dtype=np.float64)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("sample_dir", type=Path)
    parser.add_argument("--run", required=True, help="six-digit run whose mean waveform is used")
    parser.add_argument("--channels", nargs="*", type=int, help="default: every channel_*.csv of the run")
    parser.add_argument("--output-dir", type=Path,
                        default=Path(__file__).resolve().parent / "mlr_templates")
    parser.add_argument("--lead-fraction", type=float, default=0.005)
    args = parser.parse_args(argv)

    files = sorted(args.sample_dir.glob(f"channel_*_run_{args.run}_*.csv"))
    if not files:
        parser.error(f"no channel_*_run_{args.run}_*.csv in {args.sample_dir}")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for path in files:
        channel = int(path.name.split("_")[1])
        if args.channels and channel not in args.channels:
            continue
        mean = read_mean_waveform(path)
        template = PulseTemplate.from_mean_waveform(mean, args.lead_fraction)
        out = args.output_dir / f"template_{channel}.txt"
        template.save(out, comment=(
            f"channel {channel}; source {args.sample_dir.name}/{path.name}; "
            f"mean peak {mean.max():.1f} ADC at tick {int(mean.argmax())}; "
            f"template peak index s = {template.peak}, K = {template.size} ticks"))
        print(f"{out}: K={template.size} s={template.peak} undershoot={template.shape.min():.4f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
