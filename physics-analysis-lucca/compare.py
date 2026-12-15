#!/usr/bin/env python3
"""Compare observables from two or three saved waveform runs."""

from pathlib import Path
import sys

if __name__ == '__main__':
    sys.path.insert(0, str(Path(__file__).resolve().parent / 'scripts'))
    from compare_runs import main

    sys.exit(main())
