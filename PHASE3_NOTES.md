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

## Scope change (BJ, 2026-12-14) — Item 6 deferred, roadmap adopted

BJ's revised roadmap (recorded in `ROADMAP.md`) **removes the
hand-rolled `--resume`/checkpointing item from Phase 3**. Item 6 is
therefore **DEFERRED, not implemented**: resume/checkpointing,
per-stage parallelism and provenance will be delivered by a
Snakemake/Nextflow workflow-engine wrapper in Phase 5, not
hand-built into the pipeline. No resume code was written or pushed.
Phases 4–7 (modern engine, distribution, performance, optional GUI)
are laid out in `ROADMAP.md`.
