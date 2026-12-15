#!/usr/bin/env python3
"""Fit the scintillation models to a saved waveform run."""

from pathlib import Path
import sys

if __name__ == '__main__':
    sys.path.insert(0, str(Path(__file__).resolve().parent / 'scripts'))
    from physics_fits import main

    sys.exit(main())
