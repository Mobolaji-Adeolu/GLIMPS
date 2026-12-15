# GLIMPS Roadmap

Phases 1–2: complete (faithful Python 3 port; Py2 baseline diff; hardening — seed/logging, PipelineError exit codes, existence-based tool probing, PipelineConfig; CI green).
Phase 3: complete — GUI testability, field-based HMMER parser (baseline diff identical), package/module split, bundled Dependencies binaries dropped, MAFFT adopted. Hand-rolled resume was REMOVED from Phase 3 scope by BJ's decision (2026-12-14) in favour of a workflow-engine wrapper in Phase 5.
Phase 4: complete (see PHASE4_NOTES.md) — MMseqs2 modern engine and IQ-TREE 2 adopted for the modern engine; MMseqs2-GPU hardware validation CLOSED on BJ's RTX 5070 Ti (2026-12-14: both runs exit 0, PA/PoCP byte-identical, AAI within 1 ULP; merge rounds use a graceful CPU fallback on Blackwell because the Bioconda build's PSSM kernels lack an sm_120 image); fastANI deferred with documented rationale (protein-input mismatch; blanks divergent pairs); OrthoFinder benchmark done (97.1% legacy / 94.0% modern core-family co-clustering; OF fastest but answers a different question). 6-genome: modern 2.06× faster overall on the VM, 1.38× on BJ's desktop (684 s vs 947 s), 18× on family identification; PoCP/AAI within 0.022/0.017 of legacy. **Default engine switched to `modern` by BJ's decision (2026-12-14)**; `--engine legacy` remains fully supported for reproducing pre-Phase-4 results.

## Phase 4 — Modern engine (complete)
- MMseqs2 for the clustering/search steps (replacing the CD-HIT + iterative HMM-round architecture where the baseline diff supports it), including an evaluation of MMseqs2-GPU as an optional `--gpu` path (auto-detect CUDA, silent CPU fallback, GPU results gated on a baseline diff and documented).
- MAFFT for the alignment stage; IQ-TREE 2 for tree inference (with a BEAGLE GPU-likelihood evaluation).
- fastANI offered alongside POCP.
- Head-to-head benchmark against OrthoFinder on the 6-genome Enterobacterales reference set.
- Every adoption gated on a baseline diff; unexplainable differences mean the current tool stays.

## Phase 5 — Distribution (complete; release actions parked)
- Release preparation complete: version 1.0.0, CHANGELOG, draft v1.0.0 release notes (see PHASE5_NOTES.md).
- Bioconda recipe prepared and render-validated (packaging/bioconda/); container definitions written (packaging/container/, statically validated — no runtime in the dev VM); .zenodo.json in the repo root; Snakemake wrapper (workflow/) verified end-to-end including interrupt-and-resume — delivering the deferred Phase 3 resume item at whole-run granularity, with per-run benchmarks and a provenance manifest.
- Parked by BJ's decision (2026-12-14) until development is complete: Zenodo enablement, GitHub release publishing, the Bioconda submission PR, and the GHCR workflow installation.

## Phase 6 — Performance
- Profile the Phase 4 engine (per-stage timings on the synthetic and 6-genome reference sets), fix the hot spots the profiler actually flags, scaling tests at 25/50 genomes. Identical outputs required; measured improvement or the change is reverted.

## Phase 7 (optional) — GUI
- Only if desktop users become a real audience: ttk refresh, CLI feature parity (seed, tool detection), pre-run validation, stage progress + cancel, in-window results view, PyInstaller launcher.

## Standing decisions
- The OUBZJX ambiguous-character quirk and other preserved legacy quirks remain untouched pending BJ's scientific decision.
- Standing rules: run the unit tests after every modification; never execute the bundled binaries (Phase 3 removes them from the branch); no silent behaviour changes — every deliberate change is documented in its phase notes.
