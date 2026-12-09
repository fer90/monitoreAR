#!/usr/bin/env python3
"""Run the LC-39A case study.

The measurement code lives in monitorear.cape39a. From the repository root:

    .venv/bin/python scripts/cape_lc39a.py
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from monitorear.cape39a import main

if __name__ == "__main__":
    main()
