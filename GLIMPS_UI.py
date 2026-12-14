#!/usr/bin/env python3

"""Backwards-compatible entry point (Phase 3 package split).

The GUI implementation lives in ``glimps.ui``. This shim keeps
``python GLIMPS_UI.py`` and ``import GLIMPS_UI`` working exactly as
before by aliasing this module name to the package module in
``sys.modules``.
"""

import multiprocessing
import sys

from glimps import ui as _ui

sys.modules[__name__] = _ui

if __name__ == "__main__":
    multiprocessing.freeze_support()
    _ui.main()
