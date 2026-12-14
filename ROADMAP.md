# GLIMPS Roadmap

Phases 1–2: complete (faithful Python 3 port; Py2 baseline diff; hardening — seed/logging, PipelineError exit codes, existence-based tool probing, PipelineConfig; CI green).
Phase 3: in progress — GUI testability, field-based HMMER parser (gated on baseline diff), package/module split, drop bundled Dependencies binaries. Hand-rolled resume was REMOVED from Phase 3 scope by BJ's decision (2026-12-14) in favour of a workflow-engine wrapper in Phase 5.

## Phase 4 — Modern engine
- MMseqs2 for the clustering/search steps (replacing the CD-HIT + iterative HMM-round architecture where the baseline diff supports it), including an evaluation of MMseqs2-GPU as an optional `--gpu` path (auto-detect CUDA, silent CPU fallback, GPU results gated on a baseline diff and documented).
- MAFFT for the alignment stage; IQ-TREE 2 for tree inference (with a BEAGLE GPU-likelihood evaluation).
- fastANI offered alongside POCP.
- Head-to-head benchmark against OrthoFinder on the 6-genome Enterobacterales reference set.
- Every adoption gated on a baseline diff; unexplainable differences mean the current tool stays.

## Phase 5 — Distribution
- Bioconda package and container image (Docker/Apptainer).
- Versioned GitHub release + Zenodo DOI (citable software).
- Snakemake or Nextflow wrapper providing resume/checkpointing, per-stage parallelism, and provenance — replacing the hand-rolled resume removed from Phase 3.

## Phase 6 — Performance
- Profile the Phase 4 engine (per-stage timings on the synthetic and 6-genome reference sets), fix the hot spots the profiler actually flags, scaling tests at 25/50 genomes. Identical outputs required; measured improvement or the change is reverted.

## Phase 7 (optional) — GUI
- Only if desktop users become a real audience: ttk refresh, CLI feature parity (seed, tool detection), pre-run validation, stage progress + cancel, in-window results view, PyInstaller launcher.

## Standing decisions
- The OUBZJX ambiguous-character quirk and other preserved legacy quirks remain untouched pending BJ's scientific decision.
- Standing rules: run the unit tests after every modification; never execute the bundled binaries (Phase 3 removes them from the branch); no silent behaviour changes — every deliberate change is documented in its phase notes.
