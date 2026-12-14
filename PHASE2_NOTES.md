# GLIMPS Phase 2 — Modernization Notes

Branch: `python3-port`. Phase 2 followed the Phase 1 validation and
the Python 2 baseline diff (see `PORTING_NOTES.md`), under BJ's
go-ahead of 2026-12-14 ("Py2 baseline first, then Phase 2").
One logical commit per item; the full test suite and `py_compile` on
both main files were run after **every** batch (BJ's standing rule).
No scientific behaviour, CLI flags/defaults (other than the added
`--seed`), thresholds, or output formats were changed, except the
deliberate changes listed explicitly below. The bundled
`Dependencies/` binaries were never executed.

## Test counts per batch

| Batch | Suite result |
|---|---|
| Phase 2 start (= Part A baseline commit) | 53 passed |
| Item 1 (`--seed`) | 54 passed |
| Item 2 (PipelineError) | 57 passed |
| Item 3 (tool probing) | 62 passed |
| Item 4 (PipelineConfig) | 66 passed |
| Item 5 (HMMER fixtures) | 69 passed |
| Item 6 (e2e regression test) | 69 passed, 1 skipped (e2e; skips without Bioconda tools on PATH). Verified separately with the tools on PATH: the e2e test passes for real |
| Item 7 (CI) | 69 passed, 1 skipped |
| Item 8 (docs) | 69 passed, 1 skipped |

## Item 1 — `--seed` and RAxML logging (commit 8238b33)

- New `--seed` CLI option (integer, default `None`).
- `Run_RAxML(..., Seed=None)`: a supplied seed is used verbatim for
  **both** RAxML searches (ML `-f d` and SH-support `-f J`). With no
  seed, two independent `random.randrange(1, 100000)` draws are made —
  exactly the legacy behaviour — but they are no longer lost: the
  seeds and the full RAxML command lines are written to
  `Logs/RAxML.txt`, returned to `Core_Pipeline`, and recorded at the
  end of `Logs/Pipeline Log.txt` (via a new optional `RAxML_Info`
  parameter to `GLIMPSe_log`).
- Tests: `--seed` default/explicit parsing; a mocked RAxML run with
  `Seed=12345` asserts both `-p` values exactly and the returned/logged
  info.

## Item 2 — PipelineError, non-zero exit on failure (commit 820f4d2)

- All 30 `sys.exit()` calls inside `GLIMPS_Pipeline.py` helper
  functions now `raise PipelineError(<message>)`, where the message is
  byte-identical to what legacy code passed to `Output.error()`
  (the two trimAl sites combine their two error lines into one
  message, so the text presented is unchanged).
- `main()` catches `PipelineError`, presents the message through the
  writer (stderr in CLI use), and `sys.exit(1)`.
- **Deliberate behaviour change:** legacy `sys.exit()` with no
  argument exited with status **0**, so failed runs looked successful
  to scripts and CI (observed in Phase 1 with the 3-genome RAxML
  failure). Failures now exit **1**.
- Judgment call, recorded: `Determine_Protein_Distribution`'s "No
  identified proteins meet protein distribution threshold" abort is
  treated as a **failure** (PipelineError → exit 1), not preserved as
  exit-0 control flow. Rationale: it terminates the run early on the
  error channel with no outputs produced; a calling script should not
  read that as success. The message text is unchanged.
- The HMMBUILD/HMMSEARCH/Clustal wrappers that legacy code designed to
  *return* an error string (not exit) still do so — unchanged.
- GUI (minimal, CRLF preserved): the `Prepare_Dependencies` call in
  `GUI.__init__` and the pipeline thread's `run()` catch
  `PipelineError`, put the same message on the stderr messenger (the
  GUI output window), and exit / report "Fail" exactly as before. The
  GUI's own `sys.exit()` in `Quit()` (user clicking Close) is normal
  control flow and was left alone.
- Tests: former `SystemExit` assertions now assert `PipelineError`
  with the same messages; new `tests/test_pipeline_error.py` asserts
  `main()` exits with code 1 when a stage raises.

## Item 3 — Tool-probing fix (commit 4701a8e)

- **Deliberate behaviour change** (Phase 1 finding):
  `Prepare_Dependencies` no longer decides "found" by executing the
  candidate path with no arguments. Legacy probing silently discarded
  6 of 8 valid Bioconda tools (they exit non-zero with no arguments)
  in favour of the bundled 2016 binaries.
- New `_tool_available()`: a candidate is accepted if it exists and is
  executable — paths checked with `os.path.isfile` +
  `os.access(..., X_OK)`; bare names resolved with `shutil.which`.
  User-supplied paths that pass are honoured; missing/non-executable
  ones fall back to the bundled copy as before; the resolved paths
  are re-verified with the same check and the same "Unable to execute
  X dependency. Check binaries and permissions." messages (now raised
  as `PipelineError`). The now-unused `tempfile` import was removed.
- Tests (`tests/test_dependencies.py`): fake tools that exit 3 and
  drop a marker file if executed prove probing never runs them;
  custom-path honoured, bundled fallback, PATH resolution, and the
  failure message are all covered.

## Item 4 — PipelineConfig; args passed in (commit 5b894db)

- `PipelineConfig` dataclass holds all `Core_Pipeline` parameters.
  Field order is identical to the legacy 32-positional signature
  (`Seed` last), so `PipelineConfig(*legacy_tuple)` works.
- `Core_Pipeline` accepts a single `PipelineConfig`, or — compatibility
  shim — the legacy positional arguments / field-name keywords, which
  are converted to a config. The GUI's two existing positional call
  sites use the shim unchanged.
- `main()` builds the config from the argparse namespace.
- `Prepare_Dependencies` no longer calls `check_arguments()` (which
  parsed `sys.argv`) internally; the parsed namespace is passed in by
  the caller. The CLI passes its parsed args; the GUI passes
  `GLIMPS_Pipeline.default_dependency_args()` (new helper returning the
  CLI defaults). This makes `Prepare_Dependencies` unit-testable
  without monkeypatching `sys.argv`.
- Tests (`tests/test_config.py`): positional-order/defaults/kwargs
  construction, plus an integration test that runs `Core_Pipeline`
  end-to-end via a config on a synthetic 4-genome dataset with all
  tool subprocesses mocked (fabricated CD-HIT `.clstr`, clustalo,
  trimAl and FastTree outputs), asserting the PA matrix (6 families),
  PoCP matrix, 4 × 900 concatenated alignment, final tree and pipeline
  log.

## Item 5 — HMMER parsing fixtures (commit b3a6df6)

- `tests/test_hmmer_parsing.py` builds hit-table rows in the exact
  fixed-column layout the parsers read (10-digit protein ID at
  columns 60:90, space-padded across the slice). Covers:
  `Run_JACKHMMER` (query matching, one-hit-per-genome dedup,
  inclusion-threshold cut-off), `Marker_HMMSEARCH` (multiple marker
  queries, threshold cut-off), and the `HMM_Clustering` merge loop
  (synchronous fake Pool + mocked hmmbuild/hmmsearch; a cross-cluster
  hit merges clusters when the combined genome count is below the
  genome total). The parsers themselves were **not** changed.

## Item 6 — E2E regression test (commit b9de21b)

- `tests/test_e2e.py` is the Phase 1 validation / Part A baseline run
  as a committed test: it regenerates the seed-42 synthetic dataset
  (6 shared families, 150 aa, 8% mutation; 2 unique proteins/genome;
  4 genomes) in `tmp_path`, runs the CLI entry point (core mode,
  `--PAMatrix --POCP --AAI`, `-t 2`, `--seed 42`), and asserts the PA
  matrix (6 families), PoCP and AAI matrices, the 4 × 900 concatenated
  alignment, the final tree (genome names restored), and the seed
  lines in the Pipeline Log.
- It is skipped unless all 8 tools are on `PATH`
  (`shutil.which` check), invokes only PATH tools (never the bundled
  binaries), and the suite stays green without them (69 passed,
  1 skipped in the plain test venv). Verified with the
  `environment.yml` tools on PATH: the test passes for real.

## Item 7 — CI (commit 99ad791)

- `.github/workflows/tests.yml`: pytest on `ubuntu-latest`, Python
  3.10 / 3.11 / 3.12 matrix, on push and pull_request. The e2e test
  skips in CI (no Bioconda tools), so CI runs the unit suite. The
  YAML was validated by parsing it locally; the workflow cannot be
  executed from this VM, so its first real run will be on GitHub.

## Item 8 — Documentation (this commit)

- `README.md`: `--seed` in the options table; reproducibility notes
  (seeds and RAxML command lines are logged; `--seed` for fixed
  runs); the custom tool-path section rewritten for the
  existence/executable behaviour (with the legacy probing kept as a
  historical note); an exit-status note (0 success / 1 failure); the
  requirements-section caveat updated to match; a Development section
  (test suite + CI).
- `PORTING_NOTES.md`: blocker list updated — items 1–5 resolved by
  Phase 2 (with pointers), item 6 partially resolved, items 7–8
  standing; test-run table extended.
- No legacy status note was re-added to the README (BJ removed it
  deliberately during the port).

## Post-Phase 2 fix (2026-12-14): `--raxml` default

Caught while preparing a real-genome run in the Bioconda env: the
`--raxml` default was the bare name `raxml`, but the Bioconda raxml
8.2.13 package installs only `raxmlHPC` / `raxmlHPC-PTHREADS` — there
is no `raxml` executable in the env. With the Phase 2 probing fix the
default therefore fell back to the bundled 2016 binary, which is not
a PTHREADS build (the pipeline passes `-T <threads>`). The default
(in `check_arguments` and in `default_dependency_args`, which the GUI
uses) is now `raxmlHPC-PTHREADS`; the bundled `Dependencies/.../RAxML/raxml`
remains the fallback when that name is absent. Phase 1 validation had
in fact used `raxmlHPC-PTHREADS` explicitly (via shims), and the e2e
test passes `--raxml raxmlHPC-PTHREADS` explicitly, so validated
behaviour is unchanged — this only fixes the default. All other tool
defaults already match their Bioconda executable names.

## Phase 3 backlog (not started)

- Split the two top-level scripts into a package/module structure.
- Drop the bundled `Dependencies/` binaries (rely on
  `environment.yml`/Bioconda) and shrink the repo accordingly.
- Tool upgrades: RAxML-NG or IQ-TREE in place of RAxML 8, MAFFT in
  place of Clustal Omega, MMseqs2 in place of CD-HIT/HMMER clustering
  steps — each needs its own baseline diff before adoption.
- Resume/checkpointing for interrupted runs (currently restart-from-zero).
- GUI testability (headless instantiation; widget construction
  currently creates multiprocessing managers and needs a display).
- `Calculate_AAI`'s multiprocessing stage still has no unit test
  (exercised only by the e2e test when tools are present).
- Replace the fixed-column HMMER parsing with a field-based parser
  (needs a baseline diff; deliberately untouched in Phase 2).
- **Decision for BJ:** the `OUBZJX` ambiguous-character quirk
  (PORTING_NOTES.md) is still preserved as-is, as are the other
  legacy quirks (float `choices=` for `-d`, the `check_negative`
  name). Whether to fix the quirk is a scientific decision that has
  been left untouched by both phases.
