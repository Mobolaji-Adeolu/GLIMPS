#!/usr/bin/env python3
"""Provenance manifest for a GLIMPS Snakemake batch (Phase 5).

Best-effort by design: records the batch configuration, the full
GLIMPS command line per run, tool versions, and a conda/micromamba
environment export when one is available. Version capture never
fails the batch — a tool that cannot be probed is recorded as
"not captured".
"""
import platform
import re
import subprocess
import sys
from datetime import datetime, timezone

TOOLS = ["cd-hit", "hmmsearch", "hmmbuild", "jackhmmer", "mafft",
         "trimal", "FastTreeMP", "raxmlHPC-PTHREADS", "mmseqs", "iqtree2"]


def glimps_version(command="glimps"):
    """The release version reported by the configured glimps_cmd, so
    the manifest names the copy that ran the batch and not another
    one that happens to be installed. The command goes through the
    shell, as in the run rules (it may hold arguments or a wrapper
    such as "micromamba run ...")."""
    try:
        out = subprocess.run(command + " --version", shell=True,
                             capture_output=True, text=True, timeout=60)
        match = re.search(r"(?m)^GLIMPS (\S+)\s*$", out.stdout)
        if out.returncode == 0 and match:
            return match.group(1)
    except Exception:
        pass
    return "not captured"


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
    # make_manifest.py OUTPUT GLIMPS_CMD [run description ...]
    out_path, glimps_cmd = sys.argv[1:3]
    lines = [
        "GLIMPS Snakemake run manifest",
        "glimps version: %s" % glimps_version(glimps_cmd),
        "generated: %s" % datetime.now(timezone.utc).isoformat(),
        "platform: %s" % platform.platform(),
        "python: %s" % sys.version.split()[0],
        "",
        "batch configuration and command lines:",
    ]
    lines += ["  " + arg for arg in sys.argv[3:]]
    lines += ["", "tool versions:"]
    lines += ["  %s: %s" % (tool, tool_version(tool)) for tool in TOOLS]
    lines += ["", "environment export:", env_export()]
    with open(out_path, "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
