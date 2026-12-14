"""Phase 2 item 3: Prepare_Dependencies tool probing.

Legacy GLIMPS decided a tool was "found" by executing it with no
arguments and checking the exit code; most real tools exit non-zero
with no arguments, so valid tools were silently replaced by bundled
binaries. Phase 2 checks existence + executability instead and never
executes the candidate. The fake tools below exit 3 and drop a marker
file if they are ever run, proving probing does not execute them.
"""
import os
import sys
from types import SimpleNamespace

import pytest

import GLIMPS_Pipeline as gp

TOOL_ATTRS = ["cdhit", "jackhmmer", "hmmbuild", "hmmsearch",
              "clustalo", "trimal", "fasttree", "raxml"]
BARE_NAMES = {"cdhit": "cd-hit", "jackhmmer": "jackhmmer", "hmmbuild": "hmmbuild",
              "hmmsearch": "hmmsearch", "clustalo": "clustalo", "trimal": "trimal",
              "fasttree": "fasttree", "raxml": "raxml"}
BUNDLED_LAYOUT = {"cdhit": ("CD-HIT", "cd-hit"), "jackhmmer": ("HMMer", "jackhmmer"),
                  "hmmbuild": ("HMMer", "hmmbuild"), "hmmsearch": ("HMMer", "hmmsearch"),
                  "clustalo": ("Clustal Omega", "clustalo"), "trimal": ("TrimAl", "trimal"),
                  "fasttree": ("FastTree", "fasttree"), "raxml": ("RAxML", "raxml")}

pytestmark = pytest.mark.skipif(not sys.platform.startswith("linux"),
                                reason="bundled-layout paths in these tests are the Linux ones")


def make_tool(path, marker):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("#!/bin/sh\necho ran >> \"%s\"\nexit 3\n" % marker)
    path.chmod(0o755)
    return str(path)


def fake_args(**overrides):
    args = SimpleNamespace(Threads=2, **{attr: BARE_NAMES[attr] for attr in TOOL_ATTRS})
    for key, value in overrides.items():
        setattr(args, key, value)
    return args


class StubMessenger:
    def __init__(self):
        self.items = []

    def put(self, item):
        self.items.append(item)


def prepare(monkeypatch, dep_dir, args):
    # Phase 2 item 4: parsed args are passed in; Prepare_Dependencies no
    # longer parses sys.argv (via check_arguments) internally.
    return gp.Prepare_Dependencies(str(dep_dir), StubMessenger(), StubMessenger(), args)


def test_custom_paths_honoured_without_execution(tmp_path, monkeypatch):
    marker = tmp_path / "marker.txt"
    paths = {attr: make_tool(tmp_path / "tools" / BARE_NAMES[attr], marker) for attr in TOOL_ATTRS}
    result = prepare(monkeypatch, tmp_path / "deps", fake_args(**paths))
    assert list(result[:8]) == [paths[attr] for attr in TOOL_ATTRS]
    assert result[8] == 2  # Threads passed through
    assert not marker.exists()  # no candidate was executed during probing


def test_missing_custom_paths_fall_back_to_bundled(tmp_path, monkeypatch):
    marker = tmp_path / "marker.txt"
    dep_dir = tmp_path / "deps"
    bundled = {}
    for attr, (subdir, name) in BUNDLED_LAYOUT.items():
        bundled[attr] = make_tool(dep_dir / "Linux" / subdir / name, marker)
    missing = {attr: str(tmp_path / "nope" / attr) for attr in TOOL_ATTRS}
    result = prepare(monkeypatch, dep_dir, fake_args(**missing))
    assert list(result[:8]) == [bundled[attr] for attr in TOOL_ATTRS]
    assert not marker.exists()


def test_bare_names_resolved_via_path(tmp_path, monkeypatch):
    marker = tmp_path / "marker.txt"
    bindir = tmp_path / "bin"
    for attr in TOOL_ATTRS:
        make_tool(bindir / BARE_NAMES[attr], marker)
    monkeypatch.setenv("PATH", str(bindir) + os.pathsep + os.environ.get("PATH", ""))
    result = prepare(monkeypatch, tmp_path / "deps", fake_args())
    assert list(result[:8]) == [BARE_NAMES[attr] for attr in TOOL_ATTRS]
    assert not marker.exists()


def test_unusable_tool_raises_pipeline_error(tmp_path, monkeypatch):
    # Custom path does not exist and no bundled fallback exists either:
    # the same legacy "Unable to execute" message, as a PipelineError.
    missing = {attr: str(tmp_path / "nope" / attr) for attr in TOOL_ATTRS}
    with pytest.raises(gp.PipelineError, match="Unable to execute CD-Hit dependency"):
        prepare(monkeypatch, tmp_path / "deps", fake_args(**missing))


def test_tool_available_units(tmp_path, monkeypatch):
    marker = tmp_path / "marker.txt"
    exe = make_tool(tmp_path / "bin" / "sometool", marker)
    assert gp._tool_available(exe) is True
    assert not marker.exists()
    plain = tmp_path / "bin" / "notexec"
    plain.write_text("x")
    plain.chmod(0o644)
    assert gp._tool_available(str(plain)) is False
    assert gp._tool_available(str(tmp_path / "bin" / "missing")) is False
    assert gp._tool_available("") is False
    assert gp._tool_available(None) is False
    monkeypatch.setenv("PATH", str(tmp_path / "bin"))
    assert gp._tool_available("sometool") is True
    assert gp._tool_available("definitely-not-a-real-tool-xyz") is False
