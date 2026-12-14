# GLIMPS Phase 3 — Modernization Notes

Branch: `python3-port`. Phase 3 follows Phases 1–2 (see
`PORTING_NOTES.md` and `PHASE2_NOTES.md`), under BJ's go-ahead of
2026-12-14 ("Proceed with Phase 3"). One logical commit per item;
the full test suite and `py_compile` were run after **every** item
(BJ's standing rule). The bundled `Dependencies/` binaries were
never executed. Every deliberate behaviour change is listed
explicitly in the item that made it; the preserved legacy quirks
(the `OUBZJX` ambiguous-character handling, float `choices=` for
`-d`, the `check_negative` name) were not touched.

## Item 1 — GUI testability (headless construction)

**Problem** (PORTING_NOTES blocker 7): `GUI.__init__` created three
`multiprocessing.Manager().Queue()` objects and entered
`mainloop()` at the end of construction, so the GUI could not be
instantiated in a test at all; it was compile-checked only.

**Change** (`GLIMPS_UI.py`, CRLF endings preserved): two new
keyword-only-in-practice constructor parameters on `GUI`:

- `queue_factory=None` — when `None` (the default), each of the
  three queues is created exactly as before, one
  `multiprocessing.Manager().Queue()` call per queue. Tests may pass
  e.g. `queue.Queue` to avoid spawning manager processes.
- `run_mainloop=True` — when `True` (the default), construction ends
  with `self.parent.mainloop()` exactly as before. Tests pass
  `False` so construction returns.

No other GUI code changed; `main()` calls `GUI(root)` with the
defaults, so behaviour on a real display is unchanged (BJ confirmed
the GUI opens on Windows with the pre-Phase 3 code; the defaults are
pinned by a signature test so the legacy path cannot drift).

**Tests** (`tests/test_ui.py`, +5): constructor-default signature
pin; `AsyncTask` flag conversions (display-free; encodes the legacy
percentage→fraction distribution scaling and the Phylogeny→No_Tree
inversion as-is); `ScriptOutput` tagged writing against a duck-typed
window; and full GUI construction with an injected queue factory,
patched `Prepare_Dependencies`, and `run_mainloop=False`. The
construction test skips cleanly when Tk cannot connect to a display
(headless CI); under `xvfb-run` it constructs the real GUI and
passes. Suite after this item: **74 passed, 2 skipped** in the plain
venv (e2e + GUI construction skip); **5/5 UI tests pass** under
xvfb.

## Item 2 — Field-based HMMER parser (baseline-diff gated)

**Change:** the three HMMER-output parsing loops (`HMM_Clustering`,
`Run_JACKHMMER`, `Marker_HMMSEARCH`) no longer slice hit rows at
fixed columns (`line[60:90]`). A new helper,
`_hmmer_hit_target_id(line)`, recognises a hit row structurally —
leading full-sequence E-value/score and best-domain E-value fields
must parse as floats — and returns the first later field that is a
GLIMPS protein ID (all-digit, ≥10 characters; IDs are assigned as
4-digit genome + 6-digit protein numbers, zero-padded). The
per-genome dedup check now compares the extracted ID against the
genome prefix (`Hit_ID.startswith(ID[1:5])`), equivalent to the
legacy `line[60:].startswith(...)` because the ID token begins the
legacy slice. The surrounding state machines (query tracking,
inclusion-threshold cut-off, exit terms, merge logic) are untouched.

**Baseline diff (the gate):** before the change, a harness ran all
three parsers under the legacy parser on (a) the committed Phase 2
fixtures and (b) fresh HMMER 3.4 output generated in the
`environment.yml` env on the synthetic seed-42 dataset — real
`hmmbuild`/`hmmsearch` (two profiles), real `jackhmmer` (the exact
GLIMPS command), and a real-tools `HMM_Clustering` run whose profiles
cross-hit and merge. After the change the harness was re-run: **all
7 result sets are identical** between the legacy and field-based
parsers (fixture jackhmmer/marker/clustering; real
jackhmmer/marker/clustering; genome dictionary). The regenerated raw
HMMER outputs differ from the baseline copies only in header comment
lines (temp-dir paths, Mc/sec timing); the hit tables are
byte-identical. One layout note: this HMMER build prints the compact
hit table (8 numeric fields before the target name), which the
field-based parser handles without change — the fixed-column parser
happened to work only because the name still lands at column 60.

**Tests:** the committed fixture tests pass unchanged against the
new parser; a new test pins `_hmmer_hit_target_id` on a real-layout
row, the fixture layout, and six non-hit line shapes (header,
divider, `>>` lines, domain rows, statistics). Suite after this
item: **75 passed, 2 skipped** (venv); **76 passed, 1 skipped** with
the Bioconda tools on PATH (the e2e test passes for real under the
new parser).

## Item 3 — Package/module split

**Change:** the two top-level scripts became a package:

- `glimps/pipeline.py` — the pipeline implementation (the former
  `GLIMPS_Pipeline.py`, moved wholesale).
- `glimps/ui.py` — the GUI implementation (the former
  `GLIMPS_UI.py`, moved wholesale, CRLF endings preserved); its two
  internal `import GLIMPS_Pipeline` statements now read
  `import glimps.pipeline as GLIMPS_Pipeline`.
- `glimps/__init__.py` — deliberately light (docstring + version; no
  submodule imports, so `import glimps` never pulls in tkinter).
- `GLIMPS_Pipeline.py` / `GLIMPS_UI.py` are now thin shims that alias
  their module names to the package modules in `sys.modules`
  (`sys.modules[__name__] = _pipeline`), so `python
  GLIMPS_Pipeline.py ...`, `python GLIMPS_UI.py`, `import
  GLIMPS_Pipeline` and `import GLIMPS_UI` all behave exactly as
  before — importers get the one real module object, which also
  keeps the test suite's monkeypatch points (`gp.ParallelAlignment`,
  `gp.Build_Output_Dirs`, `gp.Prepare_Dependencies`, subprocess
  wrappers) working unchanged. `pyproject.toml` now packages
  `glimps` alongside the shim modules, and the `glimps` console
  script points at `glimps.pipeline:main`.

**One internal adjustment:** `GLIMPS_Writer` decided between
terminal output and the GUI messenger queues by testing
`__name__ == '__main__'`, which can never be true inside a package.
It now tests a module-level `_RUNNING_AS_CLI` flag that `main()`
sets on entry. Routing on every entry path (CLI script, console
script, GUI, tests) is identical to the legacy routing; this is an
internal change only, with no observable behaviour difference.

**Deliberately not split further:** a finer decomposition (per-stage
modules) was evaluated and deferred. The pipeline's functions are
patched by name in the test suite and passed to `multiprocessing`
pools (spawn re-imports them by qualified name); a per-stage split
would have to re-plumb every cross-reference through a facade to
keep those semantics, for no behavioural gain. The pipeline/UI
boundary is the split that is clean today.

**Verification:** unit suite unchanged (75 passed, 2 skipped);
tools-env suite 76 passed, 1 skipped (real e2e through the package);
GUI tests 5/5 under xvfb; and a direct `python GLIMPS_Pipeline.py`
CLI run on the synthetic dataset completed end-to-end with stage
messages on the terminal and all five outputs produced (4.4 s),
proving the writer-routing flag and the `sys.argv[0]`-relative
directory logic through the shim.

## Item 4 — Bundled Dependencies/ binaries removed

**Change:** the 42 bundled 2016 binaries under `Dependencies/`
(Linux/OSX/Windows builds of CD-HIT, HMMer, Clustal Omega, trimAl,
FastTree, RAxML and their Windows DLLs, ~33 MB) are deleted from the
`python3-port` branch tree. The `environment.yml` Bioconda
environment is now the only supported tool source.

**Deliberate behaviour change:** `Prepare_Dependencies` no longer
falls back to a bundled copy when a tool cannot be resolved. The
per-platform fallback blocks are gone; thread-count defaulting
(cpu count when `-t 0`) is now platform-independent; and the first
unresolvable tool raises the existing `PipelineError` with the
legacy message (`Unable to execute <tool> dependency. Check
binaries and permissions.`), so the CLI exits 1 and the GUI shows
the message in its output window, exactly as a failed resolution
behaved before when the bundled copy was also unusable. The old
`Operating system unrecognized.` error path is gone with the
platform blocks. `Prepare_Dependencies` keeps its `Dependency_Dir`
parameter (now unused for resolution) so existing callers — the CLI
and the GUI — are untouched. The `--raxml` wording in the README no
longer mentions a bundled fallback. Verified live: with no tools on
PATH the CLI prints the CD-Hit message and exits 1; with the
Bioconda env active the full suite and a real e2e run pass with no
`Dependencies/` directory present at all.

**Tests:** `tests/test_dependencies.py` — the bundled-fallback test
was replaced by a missing-tool test (all tools resolvable except
RAxML → the error names RAxML); the all-missing test still pins the
CD-Hit message; custom-path and PATH-resolution tests unchanged.
Suite after this item: **75 passed, 2 skipped** (venv); **76
passed, 1 skipped** with tools on PATH.

**Docs:** README system requirements, installation (the
`chmod -R +x Dependencies` step replaced by the `environment.yml`
setup), command-line notes, GUI notes and troubleshooting were
rewritten to remove bundled-binary claims; the historical notes
(Phase 2 probing fix, v0.8 bundled fallback) are kept and labelled
as history. `environment.yml`'s header comment updated to match.

**Repository size caveat:** the binaries remain in git history
(they were committed in 2016 and in every snapshot since), so the
repository's clone size does **not** shrink. Removing them from
history would require a history rewrite (e.g. git filter-repo),
which is explicitly out of scope.

## Scope change (BJ, 2026-12-14) — Item 6 deferred, roadmap adopted

BJ's revised roadmap (recorded in `ROADMAP.md`) **removes the
hand-rolled `--resume`/checkpointing item from Phase 3**. Item 6 is
therefore **DEFERRED, not implemented**: resume/checkpointing,
per-stage parallelism and provenance will be delivered by a
Snakemake/Nextflow workflow-engine wrapper in Phase 5, not
hand-built into the pipeline. No resume code was written or pushed.
Phases 4–7 (modern engine, distribution, performance, optional GUI)
are laid out in `ROADMAP.md`.
