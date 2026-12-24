#!/usr/bin/env python3
"""Provenance manifest for a GLIMPS Snakemake batch (Phase 5).

Best-effort by design: records the batch configuration, the full
GLIMPS command line per run, tool versions, and a conda/micromamba
environment export when one is available. Version capture never
fails the batch — a tool that cannot be probed is recorded as
"not captured".
"""
import platform
import subprocess
import sys
from datetime import datetime, timezone

TOOLS = ["cd-hit", "hmmsearch", "hmmbuild", "jackhmmer", "mafft",
         "trimal", "FastTreeMP", "raxmlHPC-PTHREADS", "mmseqs", "iqtree2"]


def glimps_version():
    """The GLIMPS release version, best-effort like everything here:
    the installed package metadata, then the importable package
    (source checkout), then the console script's --version."""
    try:
        from importlib.metadata import version
        return version("glimps")
    except Exception:
        pass
    try:
        from glimps import __version__
        return __version__
    except Exception:
        pass
    return tool_version("glimps")


def tool_version(tool):
    for args in (["--version"], ["-h"]):
        try:
            out = subprocess.run([tool] + args, capture_output=True,
                                 text=True, timeout=15)
            text = (out.stdout or out.stderr).strip().splitlines()
            if text:
                return text[0].strip()
        except Exception:
            continue
    return "not captured"


def env_export():
    for cmd in (["conda", "env", "export"], ["micromamba", "env", "export", "-n", "glimps"]):
        try:
            out = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
            if out.returncode == 0 and out.stdout.strip():
                return "# via: %s\n%s" % (" ".join(cmd), out.stdout)
        except Exception:
            continue
    return "(environment export unavailable)"


def main():
    out_path = sys.argv[1]
    lines = [
        "GLIMPS Snakemake run manifest",
        "glimps version: %s" % glimps_version(),
        "generated: %s" % datetime.now(timezone.utc).isoformat(),
        "platform: %s" % platform.platform(),
        "python: %s" % sys.version.split()[0],
        "",
        "batch configuration and command lines:",
    ]
    lines += ["  " + arg for arg in sys.argv[2:]]
    lines += ["", "tool versions:"]
    lines += ["  %s: %s" % (tool, tool_version(tool)) for tool in TOOLS]
    lines += ["", "environment export:", env_export()]
    with open(out_path, "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
