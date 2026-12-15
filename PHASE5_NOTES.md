# Phase 5 — Distribution

Phase 5 makes the modernised GLIMPS installable, citable and
workflow-friendly: release preparation, a Bioconda recipe, Zenodo
metadata, container definitions, and the Snakemake wrapper that
delivers the resume/provenance item deferred from Phase 3.

**Release actions parked:** the four external release actions —
Zenodo enablement, GitHub release publishing, the Bioconda
submission PR, and the GHCR workflow installation — are
**deferred by BJ (2026-12-14) until development is complete**.
Everything below is prepared in the repository so those actions
are mechanical when he returns to them. Development continues
to Phase 6.

## Item 1 — Release preparation: DONE (prepared, not published)

- `pyproject.toml`: version `0.8.1.dev0` → **1.0.0** (v0.8 was
  the 2016 legacy release; 1.0.0 is the modernised port) and
  the description updated (no longer "work in progress").
- `CHANGELOG.md` (new): the 1.0.0 entry summarises Phases 1–4
  (the port, Phase 2 hardening, Phase 3 structure/MAFFT/
  binaries, Phase 4 modern engine + GPU + the default-engine
  switch) over the 0.8 legacy entry, with the thesis citation.
- `packaging/release-notes-v1.0.0.md` (new): draft GitHub
  release notes for tag **v1.0.0**, including compatibility
  notes (modern tree support semantics; pin `--engine legacy`
  for exact reproduction). Publishing the release itself is
  one of the parked actions above.

## Item 2 — Bioconda recipe: PREPARED and validated locally

- `packaging/bioconda/meta.yaml`: noarch-python recipe for
  glimps 1.0.0. Run requirements mirror `environment.yml`
  (both engines' tools: cd-hit, hmmer, raxml, mafft, trimal,
  fasttree, mmseqs2, iqtree ==2.3.6, dendropy). Test section:
  `glimps --help` smoke test plus the tool-free pytest subset
  (`test_pure_functions.py`, `test_modern_engine.py`,
  `test_pipeline_error.py` — pure/mocked tests that need no
  external tools).
- The source `sha256` is a clearly-marked **placeholder** of
  zeros: the real value can only be computed from the
  published v1.0.0 tag tarball, which does not exist until the
  release is published (parked). The recipe says exactly how
  to fill it in.
- Validation performed in this VM: YAML parse, and a full
  **`conda render`** of the recipe (conda-build installed in a
  scratch env) — rendering completed with `final: true`. A
  full `conda build` was **not** attempted: it would download
  the v1.0.0 tag tarball, which cannot exist pre-release.
  The submission PR to bioconda-recipes is one of the parked
  actions above.

## Item 3 — Zenodo metadata: DONE (file in repo)

- `.zenodo.json` at the repository root: title "GLIMPS:
  core-genome phylogenomics pipeline", creator Adeolu,
  Mobolaji, license GPL-3.0, and the thesis as a related
  identifier (`isDocumentedBy`, MacSphere URL
  https://macsphere.mcmaster.ca/items/cf688d71-fb22-48e3-b530-5af116e77880).
  JSON validated. Minting the DOI requires the parked Zenodo
  enablement + release publication.

## Item 4 — Containers: definitions written, statically validated

- `packaging/container/Dockerfile`: `mambaorg/micromamba`
  base; copies the repo, creates the `environment.yml` env,
  pip-installs the GLIMPS package into it, non-root user,
  entrypoint `micromamba run -n glimps glimps` (the CLI; the
  GUI needs a display and is out of scope for the image).
- `packaging/container/glimps.def`: the Apptainer equivalent
  (same base image, same env, `%runscript` = the CLI).
- **No container runtime exists in this VM** (no docker,
  podman or apptainer), so neither image was built or
  smoke-tested here; both definitions were validated
  statically (structure, section completeness, entrypoint
  JSON parse, and the workflow YAML below parses). The first
  real build happens wherever a runtime is available.
- `packaging/ghcr-publish-workflow.yml`: the GHCR publish
  workflow (build + push on release publication / v* tag),
  kept **inert under `packaging/`** — it becomes live only as
  `.github/workflows/container.yml`, which is one of the
  parked actions above (the project's GitHub App cannot
  create workflow files).

## Item 5 — Snakemake wrapper: DONE and verified end-to-end

`workflow/Snakefile` + `workflow/config.yaml` (+
`workflow/scripts/make_manifest.py`). Evaluated with
Snakemake 9.27.2 (separate eval env; the glimps tool env was
not modified).

**Granularity — stated honestly.** The GLIMPS CLI is
monolithic: one invocation runs every stage, and it exposes
no stage entry points. The wrapper therefore works at
**whole-run granularity**: one rule per configured run plus a
manifest rule. What that genuinely delivers:

- **Batch execution** of multiple configured runs (per-run
  input dir, engine, seed, threads, matrices, extra args).
- **Resume semantics:** a run whose declared outputs are all
  present is skipped on re-invocation; an interrupted run
  leaves missing/incomplete outputs and is restarted cleanly
  with `--rerun-incomplete` (GLIMPS recreates its output
  directory at startup, so a restart is safe). This is the
  deferred Phase 3 resume item, delivered at the granularity
  the CLI permits — there is no mid-run checkpointing, and
  none is claimed.
- **Per-run benchmark files and logs** (`results/benchmarks/`,
  `results/logs/`).
- **A run manifest per batch** (`results/run_manifest.txt`):
  timestamp, platform, the full command line per run (engine
  and seed included), best-effort tool versions, and a
  conda/micromamba environment export when available.
- **Conda provisioning:** each run rule carries
  `conda: environment.yml`, so `--use-conda` provisions the
  tool environment from the same spec as a manual install.

**Wrapper design points found in testing:**

- GLIMPS must be given **absolute** `-i`/`-o` paths: the
  legacy engine's RAxML stage rebuilds a relative output path
  as an absolute path from the filesystem root and fails
  ("RAxML_info ... can not be opened"). The wrapper converts
  both paths with `os.path.abspath`. (A pre-existing legacy
  wart, documented here rather than changed in the engine.)
- Rules are generated inside a function (`_make_run_rule`):
  with a bare for-loop, Snakemake evaluates the shell
  expression lazily and **every generated rule executes the
  last run's command** — observed live as two jobs racing in
  one output directory. Function scope binds each run's
  values correctly; a forced dry-run verifies each rule
  carries its own command.

**Verification transcript (this VM, Snakemake 9.27.2):**

- Config A (one modern run, synthetic 4-genome input):
  completed, 3 of 3 steps; outputs = Final_Tree.nwk +
  PA/PoCP/AAI; the run identified the expected 6 core
  families; manifest written (tool versions "not captured" in
  this eval because the manifest job runs outside the tool
  env — best-effort by design; with the tools on PATH they
  are recorded).
- Interrupt test: a second, legacy run on a larger synthetic
  set (6 genomes × 200 families) was started, observed
  mid-alignment, and killed (Snakemake and the pipeline
  process terminated; declared outputs absent). After
  `--unlock` (stale lock from the kill), re-running with
  `--rerun-incomplete` skipped the completed modern run and
  restarted the legacy run, which then completed (200 core
  families) — after the absolute-path fix above; the first
  resume attempt is what exposed the RAxML relative-path
  failure.
- Clean batch run (both runs + manifest) from scratch:
  completed; an immediate second invocation reports all jobs
  up-to-date (completed work skipped).
- Repo smoke test (`tests/test_snakemake_wrapper.py`):
  skipped when Snakemake is absent; with Snakemake on PATH it
  dry-runs a copied wrapper and asserts both rules appear in
  the DAG — passes.

**Post-verification fix (2026-12-14, from BJ's Phase 5
test):** BJ invoked the wrapper exactly as documented for a
source checkout — `snakemake -s workflow/Snakefile --cores 6`
from the repository root (Snakemake 9.24.0) — and it failed
immediately: the bare `configfile: "config.yaml"` directive
resolves against the *invocation* working directory, not the
Snakefile's directory, so Snakemake looked for
`<repo root>/config.yaml` and raised a WorkflowError. The
verification above had run from inside `workflow/`, where
the bare path happens to resolve — a CWD-sensitivity the
transcript did not cover. Fix: the directive now reads
`configfile: os.path.join(workflow.basedir, "config.yaml")`,
which locates the config beside the Snakefile regardless of
the invocation directory (a `--configfile` on the command
line still overrides/merges as usual). Verified empirically
on Snakemake 9.27.2 (this VM) and 9.24.0 (BJ's version, in a
scratch env): end-to-end synthetic runs pass both from the
repository root (`-s workflow/Snakefile`, including the
skip-completed re-run reporting "Nothing to be done") and
from inside `workflow/` (plain `snakemake`). A regression
test (`test_snakefile_from_repo_root_without_configfile_flag`)
now exercises the from-root, no-`--configfile` invocation in
dry-run mode. Other CWD-sensitive pieces were audited:
`results_dir`, a relative `glimps_cmd`, and a relative
`input_dir` are all interpreted against the invocation
directory (standard Snakemake behaviour, and what the
from-root transcript expects — `results/` under the root);
the manifest script and the `conda:` environment file were
already `workflow.basedir`-joined. The config file's
comments now state both invocations and these path
semantics explicitly.

## Item 6 — Wrap-up

- Suites after all Phase 5 changes: plain venv **100 passed,
  4 skipped** (the skips: both e2e tests without tools, GUI
  construction without a display, and the new Snakemake smoke
  test without Snakemake on PATH — it passes when Snakemake
  is present); Bioconda env **102 passed, 2 skipped** (both
  e2e tests run for real).
- Engine behaviour is untouched by Phase 5: every change is
  packaging, workflow or documentation. The README's
  installation section now states the distribution status
  accurately (prepared channels marked as not yet published),
  and `ROADMAP.md` records Phase 5 as complete with the
  release actions parked.
