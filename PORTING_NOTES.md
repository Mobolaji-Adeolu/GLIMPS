# GLIMPS Python 3 Port — Porting Notes

Branch: `python3-port` (local only, based on `master` @ aa7dbb1, v0.8)
Status: mechanical, minimal port. Behaviour, top-level file names, and
pipeline stage structure are unchanged. No scientific logic was changed.

## Standing rule (set by BJ, 2026-12-14)

Unit tests are run **after every modification batch**, not just at the end
(same rule as for the Deleterr fork). Test runs for this port, in order:

| Run | After | Result |
|-----|-------|--------|
| 1 | Test suite created (covering the pipeline, UI and README edits made earlier in the port) | 52 passed, **1 failed** — see "Test-expectation correction" below |
| 2 | Test-expectation correction + raw-string regex fix | **53 passed, 0 failed** |
| 3 | `pyproject.toml`, `environment.yml`, `.gitignore` added | **53 passed, 0 failed**; `py_compile` OK |
| 4 | This file added | **53 passed, 0 failed**; `py_compile` OK |
| 5 | `GLIMPS_UI.py` line endings restored to the original CRLF (an edit had converted the whole file to LF, inflating its diff to 561 lines; after restoration the UI diff is 7 lines) | **53 passed, 0 failed**; `py_compile` OK |
| 6 | This table updated with Runs 4–5 (documentation only) | final pre-commit run — result stated in the commit report |

Run the suite yourself with: `.venv/bin/python -m pytest tests/ -q`
(or any pytest in a Python ≥3.10 environment). No test runs a real
external binary; subprocess is mocked in `tests/test_subprocess_wrappers.py`.

## Changes made

### `GLIMPS_Pipeline.py`
1. Shebang `python` → `python3`.
2. `Replacement_Dict.iteritems()` → `.items()` (`Replace_Chars`) — the only
   `iteritems` in either file.
3. Subprocess output is `str`, consistently, via `text=True`:
   - `subprocess.check_output(cmd, stderr=STDOUT, text=True)` — 7 call sites:
     CD-HIT, HMMBUILD, HMMSEARCH (×2: `Run_HMMSEARCH`, `Marker_HMMSEARCH`),
     JACKHMMER, Clustal Omega, RAxML SH step.
   - The multi-line trimAl `check_output([...], text=True)` in
     `Create_Weighted_Alignments` (its output is regex/line parsed).
   - `subprocess.Popen(..., text=True)` — 3 call sites: `Run_FastTree`,
     `Run_FastTree_Full`, `Run_RAxML` (their `communicate()[0]` output is
     written to text-mode log files).
   This ensures every log write and every `splitlines()`/column parse
   operates on `str`, exactly as the Python 2 code assumed.
4. `Create_Trimmed_Alignments`: `Align_In_Keys = Align_In.keys()` →
   `list(Align_In.keys())` (dict views are not indexable in Python 3).
   Covered by a dedicated polymorphic-trimming test.
5. `Core_Pipeline` PhyEco extraction: the nested Trellix
   `is_within_directory` / `safe_extract` helpers were replaced with
   `PhyEco.extractall(Marker_Dir, filter="data")` (Python 3.12+, and
   security backports), falling back — only on `TypeError` (no data
   filter) — to an explicit per-member path-traversal check using
   `os.path.commonpath` before a plain `extractall`.
6. `Marker_HMMSEARCH`: regex literal `" \w.+? "` → `r" \w.+? "`. In
   Python 3 this was an invalid escape sequence (`SyntaxWarning`, and a
   future `SyntaxError`); the raw string matches the identical pattern.
   The other regex in the file, `"(\t\t).*\t(.*)"`, uses valid `\t`
   escapes and was deliberately left alone.

### `GLIMPS_UI.py`
1. Shebang `python` → `python3`.
2. Tkinter imports ported, keeping the legacy module aliases so no call
   site changed: `import tkinter as Tkinter`,
   `from tkinter import scrolledtext as ScrolledText`,
   `from tkinter import filedialog as tkFileDialog`,
   `from tkinter import messagebox as tkMessageBox`,
   `from tkinter import ttk`.

### `README.md` (minimal)
- Python 3.10+ requirement, `python3` commands, `python3-tk` package name,
  and a work-in-progress banner pointing here and at `environment.yml`.

### New files
- `pyproject.toml` — project metadata, `requires-python >=3.10`,
  DendroPy as an optional dependency, `glimps = GLIMPS_Pipeline:main`
  console entry point, setuptools `py-modules` for the two top-level
  modules (no restructuring).
- `environment.yml` — Bioconda environment (python ≥3.10, cd-hit,
  clustalo, hmmer, fasttree, raxml, trimal, dendropy, pytest).
- `.gitignore` — Python artefacts, `.venv/`, and the pipeline's default
  Input/Output/Data/Logs directory names.
- `tests/` — characterisation test suite (see below).

## Python 2 idioms searched for

Searched both source files for: `iteritems`, `iterkeys`, `itervalues`,
`xrange`, `raw_input`, `has_key`, `unicode`, `long(`, `basestring`,
print statements, Python 2 `except X, e` syntax, `urllib2`,
`.keys()[...]` indexing, and non-raw regex escapes.
Found and fixed: `iteritems` (×1), `.keys()` indexing (×1), invalid
`\w` escape (×1), plus the tkinter imports and bytes/str subprocess
handling above. Nothing else was found.
`Genome_IDs = Genome_Dictionary.keys()` in `Concatenate_Alignments` was
checked and left as-is: in Python 3 the view supports the membership
test and iteration the code performs.
`IOError` (caught in `Core_Pipeline`) was left as-is: it is an alias of
`OSError` in Python 3 and behaves identically.

## Test-expectation correction (Run 1 failure)

One Run 1 failure was a **wrong test expectation, not a port bug**, and
the port was *not* changed for it. `Assign_Protein_ID` checks
`char in "OUBZJX"` *before* upper-casing, so:

- lower-case `oubzjx` in an input sequence are simply upper-cased and kept
  (`acdeou` → `ACDEOU`, `bzjx` → `BZJX`);
- upper-case `O/U/B/Z/J/X` are replaced by `-`, which is then dropped
  because only alphabetic characters are written (`AOUBZJXK` → `AK`).

The test in `tests/test_file_functions.py` now encodes this legacy
behaviour as-is, with comments marking it as a legacy quirk. Whether the
*intended* behaviour was "-replacement in the output" is a scientific
question for a later, deliberate fix — not for this port.

## Test coverage

- Pure functions: `Replace_Chars`, `check_negative` (valid / zero /
  negative / non-integer), `Parse_Fasta` (normal, multi-line, `|`+`[`
  headers, duplicate-header overwrite as-is), `Parse_HMM`,
  `Remove_Singletons`, `Parse_Clusters` (synthetic `.clstr`),
  `check_arguments` defaults and explicit args (monkeypatched `sys.argv`).
- File functions: `Create_Prot_Files` (incl. legacy no-overwrite),
  `Process_Genome_Files` (ID assignment, 60-char wrapping, the ambiguous
  character quirk above, unsupported-file reporting, `Genome_ID.tsv`,
  concatenated output), `Insert_Filler_Sequences`,
  `Concatenate_Alignments`, `Calculate_AIs` (incl. gap handling).
- Matrices (hand-computed expectations): `Build_PAMatrix` (list and dict
  input, file contents, returned per-genome strings), `Build_POCP`,
  `Determine_Protein_Distribution` (list/dict, pass/fail thresholds,
  `SystemExit` when nothing passes).
- External-tool wrappers, **subprocess mocked in every case**:
  `CDHIT_Subprocess`, `Run_HMMBUILD`, `Run_HMMSEARCH`, `Run_JACKHMMER`,
  `Marker_HMMSEARCH`, `Align_Proteins`, `Create_Trimmed_Alignments`,
  `Create_Weighted_Alignments`, `Run_FastTree`, `Run_FastTree_Full`,
  `Run_RAxML` — asserting exact command lists and the legacy error paths
  (some exit via `SystemExit`; HMMBUILD/HMMSEARCH/Clustal wrappers return
  an accumulated error string instead). The RAxML seed is asserted for
  shape only (digit string), because it is legacy-random (see below).
  The FastTree-full / RAxML final-tree tests rely on DendroPy being
  absent (true in the test venv), exercising the legacy copy fallback.

## What was NOT changed

- No scientific logic, thresholds, command-line flags, or tool arguments.
- Bundled `Dependencies/` binaries and the PhyEco marker archive remain
  in place, untouched and **never executed** during this port.
- No module/package restructuring; both scripts stay at the top level.
- No push, no fork: this branch exists only in this local copy.

## Remaining known issues / testability blockers

These are pre-existing and deliberately out of scope for a mechanical
port; several also block testing, as noted:

1. `Core_Pipeline` takes 33 positional arguments — untestable end-to-end
   without major scaffolding; not covered by tests.
2. `sys.exit()` deep inside helpers (`make_dir`, `CDHIT_Subprocess`,
   `Determine_Protein_Distribution`, FastTree/RAxML wrappers, …) —
   tests can only assert `SystemExit`; prevents library/GUI reuse.
3. `Prepare_Dependencies` calls `check_arguments()` internally (parses
   `sys.argv` inside a library function) and probes tools by executing
   them — not unit-tested; would run real binaries.
4. HMMER/CD-HIT output parsing uses fixed column slices
   (`line[60:90]`) and a 10-character ID regex — fragile, unchanged;
   the JACKHMMER/HMMSEARCH *parsing* loops are only covered for empty
   output, because realistic synthetic HMMER text depends on those
   exact column offsets.
5. RAxML seed is `random.randrange(1, 100000)`, unseeded and unlogged —
   runs are not reproducible. Unchanged.
6. `multiprocessing.Pool` stages (`HMM_Clustering`,
   `ParallelAlignment`, `Calculate_AAI`) pass queue-based output
   objects to workers — not unit-tested (pool + queue scaffolding);
   listed here as a testability blocker.
7. `GLIMPS_UI` is compile-checked only: importing/instantiating it
   requires a display and constructs multiprocessing managers at
   widget-construction time — not unit-tested.
8. Float `choices=[x * 0.01 ...]` for `--Protein_Distribution`,
   misnamed `check_negative` (zero is allowed — now test-encoded),
   and the ambiguous-character quirk described above.
9. Not verified end-to-end: no full pipeline run was attempted (no
   external tools were executed). First end-to-end run should use the
   `environment.yml` tools on a small known dataset and diff outputs
   against a Python 2 v0.8 baseline if one can still be produced.
