"""GLIMPS — Gupta Lab Integrated Microbial Phylogeny and Supermatrix.

Phase 3 package layout:

- ``glimps.pipeline`` — the pipeline implementation (formerly the
  top-level ``GLIMPS_Pipeline.py``).
- ``glimps.ui`` — the Tkinter GUI (formerly the top-level
  ``GLIMPS_UI.py``).

The top-level modules remain as thin compatibility shims that alias
their module names to the package modules, so existing commands and
imports behave exactly as before. This package ``__init__`` is kept
deliberately light (no submodule imports) so that importing
``glimps`` never pulls in tkinter or the pipeline's dependencies.
"""

# The release version of THIS copy of the code. A plain literal, not
# importlib.metadata: a source checkout run where another GLIMPS is
# installed would get that other copy's version. Must match
# pyproject.toml; tests/test_version_consistency.py checks it.
__version__ = "2.0.0"
