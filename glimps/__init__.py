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

__version__ = "0.8.1.dev0"
