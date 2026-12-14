#!/usr/bin/env python3

"""Backwards-compatible entry point (Phase 3 package split).

The pipeline implementation lives in ``glimps.pipeline``. This shim
keeps ``python GLIMPS_Pipeline.py ...`` and ``import GLIMPS_Pipeline``
working exactly as before by aliasing this module name to the package
module in ``sys.modules`` — importers and monkeypatchers see the one
real module object either way.
"""

import multiprocessing
import sys

from glimps import pipeline as _pipeline

sys.modules[__name__] = _pipeline

if __name__ == "__main__":
    multiprocessing.freeze_support()
    _pipeline.main()
