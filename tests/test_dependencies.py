"""Phase 2 item 3: Prepare_Dependencies tool probing.

Legacy GLIMPS decided a tool was "found" by executing it with no
arguments and checking the exit code; most real tools exit non-zero
with no arguments, so valid tools were silently replaced by bundled
binaries. Phase 2 checks existence + executability instead and never
executes the candidate. The fake tools below exit 3 and drop a marker
file if they are ever run, proving probing does not execute them.

Phase 3 item 4: the bundled binaries are gone, so the bundled-fallback
test was replaced by missing-tool tests: an unresolved tool now
raises PipelineError with the legacy "Unable to execute X
dependency" message naming the first missing tool.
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

pytestmark = pytest.mark.skipif(not sys.platform.startswith("linux"),
                                reason="fake tools in these tests are POSIX shell scripts")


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


def test_missing_tool_raises_pipeline_error(tmp_path, monkeypatch):
    # Phase 3: no bundled fallback remains. With every tool resolvable
    # except RAxML, the error names RAxML (the first missing tool in
    # resolution order).
    marker = tmp_path / "marker.txt"
    paths = {attr: make_tool(tmp_path / "tools" / BARE_NAMES[attr], marker)
             for attr in TOOL_ATTRS if attr != "raxml"}
    paths["raxml"] = str(tmp_path / "nope" / "raxml")
    with pytest.raises(gp.PipelineError, match="Unable to execute RAxML dependency"):
        prepare(monkeypatch, tmp_path / "deps", fake_args(**paths))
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
    # No tool resolvable at all: the first missing tool (CD-Hit)
    # raises the legacy "Unable to execute" message as a PipelineError.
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
