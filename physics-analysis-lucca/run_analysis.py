#!/usr/bin/env python3
"""Run waveform analysis in batch or with the interactive fit editor."""

from pathlib import Path
import sys

if __name__ == '__main__':
    sys.path.insert(0, str(Path(__file__).resolve().parent / 'scripts'))
    from minuit_interactive import main

    main()
