"""Shared test setup.

Characterisation tests: these encode the *legacy* (v0.8) behaviour of
GLIMPS_Pipeline as the expected behaviour, except where a Python 2 -> 3
change necessarily alters it (noted in PORTING_NOTES.md).

No test invokes a real external tool; subprocess is mocked where needed.
"""
import os
import sys

import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import GLIMPS_Pipeline as gp  # noqa: E402,F401


class FakeOutput:
    """Stand-in for GLIMPS_Writer: captures .write() / .error() calls."""

    def __init__(self):
        self.written = []
        self.errors = []

    def write(self, s):
        self.written.append(s)

    def error(self, s):
        self.errors.append(s)


@pytest.fixture
def out():
    return FakeOutput()
