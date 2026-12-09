#!/usr/bin/env python3
"""Run the LC-39A Roman hour.

The measurement code lives in monitorear.cape39a. From the repository root:

    .venv/bin/python scripts/cape_roman.py
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from monitorear.cape39a import ROMAN, main

if __name__ == "__main__":
    main(ROMAN)
