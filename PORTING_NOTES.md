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
| 7 | Phase 1 validation baseline (branch @ 3fcf035, clean tree, before the end-to-end runs below) | **53 passed, 0 failed**; `py_compile` OK |
| 8 | Phase 1 validation section added (documentation only) | result stated in the validation commit report |
| 9 | Python 2 baseline subsection added (documentation only; baseline runs used the unmodified port) | **53 passed, 0 failed**; `py_compile` OK |
| 10 | Phase 2 item 1 (`--seed`) | **54 passed, 0 failed**; `py_compile` OK |
| 11 | Phase 2 item 2 (PipelineError) | **57 passed, 0 failed**; `py_compile` OK |
| 12 | Phase 2 item 3 (tool probing) | **62 passed, 0 failed**; `py_compile` OK |
| 13 | Phase 2 item 4 (PipelineConfig) | **66 passed, 0 failed**; `py_compile` OK |
| 14 | Phase 2 item 5 (HMMER fixtures) | **69 passed, 0 failed**; `py_compile` OK |
| 15 | Phase 2 item 6 (e2e regression test) | **69 passed, 1 skipped** (e2e skips without tools); e2e verified passing with the Bioconda tools on PATH |
| 16 | Phase 2 item 7 (CI workflow) | **69 passed, 1 skipped**; `py_compile` OK |
| 17 | Phase 2 item 8 (documentation) | result stated in the Phase 2 docs commit report |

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
   **Phase 2:** resolved — `PipelineConfig` dataclass (legacy
   positional call kept as a tested shim) and a mocked-tools
   integration test; see PHASE2_NOTES.md item 4.
2. `sys.exit()` deep inside helpers (`make_dir`, `CDHIT_Subprocess`,
   `Determine_Protein_Distribution`, FastTree/RAxML wrappers, …) —
   tests can only assert `SystemExit`; prevents library/GUI reuse.
   **Phase 2:** resolved — helpers raise `PipelineError` with the same
   messages; the CLI prints the message and exits 1 (legacy exited 0
   on failure); see PHASE2_NOTES.md item 2.
3. `Prepare_Dependencies` calls `check_arguments()` internally (parses
   `sys.argv` inside a library function) and probes tools by executing
   them — not unit-tested; would run real binaries.
   **Phase 2:** resolved — parsed args are passed in by the caller,
   and probing is an existence + executable check that never executes
   the candidate; unit-tested with fake tools; see PHASE2_NOTES.md
   items 3–4.
4. HMMER/CD-HIT output parsing uses fixed column slices
   (`line[60:90]`) and a 10-character ID regex — fragile, unchanged;
   the JACKHMMER/HMMSEARCH *parsing* loops are only covered for empty
   output, because realistic synthetic HMMER text depends on those
   exact column offsets.
   **Phase 2:** coverage resolved — realistic fixtures in the exact
   fixed-column layout now cover the JACKHMMER, Marker_HMMSEARCH and
   HMM_Clustering parsing loops; the parser itself remains unchanged
   (a field-based rewrite is Phase 3, gated on a baseline diff); see
   PHASE2_NOTES.md item 5.
   **Phase 3:** resolved — the field-based parser
   (`_hmmer_hit_target_id`) replaced the fixed-column slicing after
   an identical baseline diff on the fixtures and on fresh real
   HMMER output; see PHASE3_NOTES.md item 2.
5. RAxML seed is `random.randrange(1, 100000)`, unseeded and unlogged —
   runs are not reproducible. Unchanged.
   **Phase 2:** resolved — `--seed` option; seeds and full RAxML
   command lines are logged whether or not a seed is supplied; see
   PHASE2_NOTES.md item 1.
6. `multiprocessing.Pool` stages (`HMM_Clustering`,
   `ParallelAlignment`, `Calculate_AAI`) pass queue-based output
   objects to workers — not unit-tested (pool + queue scaffolding);
   listed here as a testability blocker.
   **Phase 2:** partially resolved — `HMM_Clustering` is unit-tested
   via a synchronous fake Pool, and `ParallelAlignment` is exercised
   by the config integration test (real Pool, mocked tools) and by
   the e2e test when tools are present. `Calculate_AAI`'s pool stage
   is still covered only by the e2e test.
7. `GLIMPS_UI` is compile-checked only: importing/instantiating it
   requires a display and constructs multiprocessing managers at
   widget-construction time — not unit-tested.
   **Phase 3:** resolved — injectable queue factory / mainloop guard
   plus GUI tests (construction under a display, clean skip without
   one); see PHASE3_NOTES.md item 1.
8. Float `choices=[x * 0.01 ...]` for `--Protein_Distribution`,
   misnamed `check_negative` (zero is allowed — now test-encoded),
   and the ambiguous-character quirk described above.
9. ~~Not verified end-to-end~~ — **resolved 2026-12-14** for core-genome
   mode: see "Phase 1 validation" below, including the Python 2 v0.8
   baseline diff (no real discrepancies). Still unverified: end-to-end
   runs of the marker (`-m`), target-protein (`-p`) and `Weight`
   filtering modes.

## Phase 1 validation (2026-12-14)

Performed after the port was complete, under BJ's explicit go-ahead.
Phase 2 changes were held throughout; no pipeline code was modified.
(The "no push" note above dates from the port itself; the branch has
since been pushed to GitHub as `Mobolaji-Adeolu/GLIMPS` `python3-port`.)

**Baseline.** Branch `python3-port` @ 3fcf035, clean working tree.
`pytest tests/ -q`: **53 passed**; `py_compile` OK on both files
(Python 3.12.3, `.venv`).

**Environment.** micromamba 2.10.0 (installed under
`~/workspace/tools/micromamba`); the `glimps` environment was created
from `environment.yml` **unmodified**: Python 3.15.3, cd-hit 4.8.1,
HMMER 3.4, clustalo 1.2.4, trimal 1.5.1, FastTree 2.2.0, RAxML 8.2.13,
DendroPy 5.1.3. The bundled `Dependencies/` binaries were **never
executed**.

**Tool-probe finding (validation-relevant).** `Prepare_Dependencies`
probes each tool by executing it with no arguments and treats a
non-zero exit as "not found", silently falling back to the bundled
binary (this behaviour is also documented in the README). Measured
no-argument exit codes for the Bioconda tools: cd-hit 1, jackhmmer 1,
hmmbuild 1, hmmsearch 1, clustalo 1, raxmlHPC 255, trimal 0,
`FastTree -expert` 0. So with PATH alone, 6 of the 8 tools would have
been silently replaced by the bundled 2016 binaries. The end-to-end
runs therefore passed thin shim wrappers (kept in `/tmp`, not in this
repo) via the `--cdhit/--jackhmmer/...` options: a shim exits 0 on a
no-argument probe call and otherwise `exec`s the Bioconda binary
(`raxml` → `raxmlHPC-PTHREADS`, required for `-T`). The shims logged
every invocation; that log is the evidence that all external calls in
both runs went to the system tools.

**Dataset.** Synthetic, deterministically generated (seed 42; generator
was a `/tmp` scratch script, parameters recorded here for
reproducibility): protein FASTA genomes, each with 6 shared families
(150 aa consensus, per-genome copies mutated at 8% using only the 20
standard amino acids) plus 2 unique 130 aa proteins per genome.

**Run 1 — 3 genomes, `--PAMatrix --POCP`.** Every stage through
FastTree completed: iterative CD-HIT clustering, both HMM refinement
rounds, exactly **6 core families** identified (as designed),
PA_Matrix.tsv and PoCP_Matrix.tsv written, concatenated alignment
(3 taxa × 900 sites) and FastTree.nwk produced. The run then **failed
at the RAxML stage**: RAxML 8 reports `TOO FEW SPECIES` — it requires
at least 4 taxa. This is a dataset/RAxML constraint, not a port bug,
and no code was changed for it. Noted legacy behaviour: the failure
path ends in `sys.exit()` with no argument, so the process exit code
was **0 despite the failure** (see blocker 2).

**Run 2 — 4 genomes, `--PAMatrix --POCP --AAI`.** **Completed
end-to-end** ("Pipeline complete in 3.91 seconds"). Verified outputs
in `GLIMPSe Output/`: `Final_Tree.nwk` (valid 4-taxon Newick, genome
names restored; the DendroPy branch of `Run_RAxML` was exercised),
`Concatenated_Alignment.fasta` (4 × 900 sites), `PA_Matrix.tsv`
(6 families × 4 genomes, all present), `PoCP_Matrix.tsv`,
`AAI_Matrix.tsv` (symmetric, diagonal 1, off-diagonal ≈ 0.85, as
expected for 8%-mutated families), and a complete
`Logs/Pipeline Log.txt`. 59 external tool invocations were logged, all
via the system tools (cd-hit 6, clustalo 8, FastTree 3, hmmbuild 14,
hmmsearch 14, jackhmmer 2 probes, RAxML 4, trimal 8). The
multiprocessing AAI stage (blocker 6) ran successfully in this run.

**GUI.** `py_compile` OK. Headless: `tkinter` (Tk 8.6) and the
`GLIMPS_UI` module both import cleanly, but creating a Tk root fails
with `TclError: no display name and no $DISPLAY environment variable`,
so GUI instantiation remains unvalidated (blocker 7 stands).

**Still unverified.** Marker (`-m`), target-protein (`-p`)
and `Weight` alignment-filtering modes, and the `--Single_Copy`,
`--Fast_Cluster`, `--Fast_Phylogeny` and `--No_Tree` flags, were not
exercised end-to-end. The unit suite still mocks all subprocesses.
(The Python 2 baseline diff that was originally missing here has since
been produced — see "Python 2 baseline" below.)

**Verdict.** Phase 1 (mechanical Python 3 port) is **validated** for
core-genome mode: the full pipeline runs end-to-end under Python 3
with current Bioconda tools and produces correct outputs on the
synthetic dataset, in addition to the 53 passing characterisation
tests.

### Python 2 baseline (2026-12-14, added after the validation above)

Produced under BJ's instruction ("do a python 2 baseline to confirm"),
before any Phase 2 changes. Method:

- **Baseline code.** `master` @ aa7dbb1 **cannot be parsed by
  Python 2.7 at all**: the merged Trellix CVE-2007-4559 patch defines
  `safe_extract(..., *, numeric_owner=False)` — Python 3 keyword-only
  syntax — so the file is a `SyntaxError` under Python 2.7. The
  baseline therefore used the parent commit **e0615a8** ("Minor
  Bugfix", 2017 — the last pre-Trellix commit, i.e. v0.8 as released).
  `git diff e0615a8 aa7dbb1` touches only that 20-line tarfile-helper
  block inside `Core_Pipeline`'s marker-mode extraction path, which
  core-genome mode never executes, so the baseline is faithful for
  this comparison. (Clone kept at `~/workspace/glimps-py2-baseline/`.)
- **Environment.** micromamba env `glimps-py2`: Python 2.7.15 with
  DendroPy 4.4.0 (last Python 2 line, so the DendroPy branch of
  `Run_RAxML` was exercised in both runs; the Py3 run used DendroPy
  5.1.3). External tools were the *same* Bioconda binaries as the
  Py3 run (cd-hit 4.8.1, HMMER 3.4, clustalo 1.2.4, trimal 1.5.1,
  FastTree 2.2.0, RAxML 8.2.13) reached through the same no-arg-probe
  shim approach; bundled `Dependencies/` binaries were again never
  executed. Tool invocation counts were identical in both runs
  (59 total: cd-hit 6, clustalo 8, FastTree 3, hmmbuild 14,
  hmmsearch 14, jackhmmer 2, RAxML 4, trimal 8).
- **Dataset.** The Phase 1 generator script was not saved, so it was
  rebuilt to the documented spec (seed 42; 6 shared families, 150 aa
  consensus, 8% per-genome mutation, 20 standard amino acids; 2 unique
  130 aa proteins per genome; 4 genomes) — one rebuild detail was not
  recorded in Phase 1 and was chosen here: a mutated position is
  replaced by a *different* amino acid. The identical generated files
  were fed to both pipelines, so the diff is unaffected.
  (Rebuild + comparator kept at `~/workspace/glimps-baseline-work/`.)
- **Runs.** Both completed end-to-end, core-genome mode,
  `--PAMatrix --POCP --AAI`: Py2 original in 4.94 s, current Py3 port
  (19bd4ac state) in 4.37 s.

Diff, output by output (semantic comparator: matrices parsed and
compared by genome/family name, alignments compared per genome,
tree compared by unrooted bipartitions):

| Output | Result |
|---|---|
| Core family membership (`Data/Proteins/Protein_Family_*.fasta`) | **Identical** — same 6 families, same member sequences per genome |
| Per-family trimmed alignments | **Identical** |
| PA matrix | **Identical** (byte-for-byte) |
| POCP matrix | **Identical** (byte-for-byte) |
| AAI matrix | **Formatting-only** — values equal; Py2 `str(float)` prints 12 significant digits, Py3 prints full repr |
| Concatenated alignment | **Ordering-only** — identical column multiset and identical per-family blocks, but family blocks are concatenated in a different order (Py3: families 1–6 in order; Py2: 5,4,1,6,3,2 — Python 2 dict hash-order in `Concatenate_Alignments` vs Python 3 insertion order). Column order does not affect the downstream tree inference |
| Final tree | **Topology identical** (same unrooted bipartitions); leaf branch lengths equal to within 4.4e-12 (float formatting). The unseeded RAxML seed therefore made no material difference on this dataset |

**Baseline verdict.** No real discrepancy in any deterministic
output. The only differences are Python 2 vs 3 float formatting and
dict-iteration ordering, both expected platform artefacts. The port
is confirmed behaviourally equivalent to the Python 2 original for
core-genome mode on this dataset.
