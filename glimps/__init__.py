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

def _version():
    """The release version: the installed package metadata when
    GLIMPS is installed (pip/Bioconda/container), else the literal
    below for a source checkout. The literal must match
    pyproject.toml; tests/test_version_consistency.py checks it and
    the other hard-coded copies (CITATION.cff, Bioconda recipe,
    container definitions, .zenodo.json)."""
    try:
        from importlib.metadata import version
        return version("glimps")
    except Exception:
        return "2.0.0"


__version__ = _version()
