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

## Phase 6 — Performance (complete; see PHASE6_NOTES.md)
- Profiled the modern engine at stage level on the 6-genome reference set: MAFFT 42.8%, FastTree 23.8%, IQ-TREE 23.4%, MMseqs family ID 9.1% — the top three are external tools with science-locked parameters and were left untouched.
- Two provably output-identical Python optimisations adopted (fuzz-verified against the pre-change code, suites green): `Calculate_AIs` precomputed pair-key lookup (21× per alignment in micro-benchmark; the stage grows ~45× from 6→50 genomes even after the fix) and `GenomeID2GenomeName` single-pass rename.
- Reproducibility finding: the modern engine at `-t 4` is not byte-reproducible even unmodified — MMseqs easy-cluster emits rows in nondeterministic order, which the greedy merge rounds amplify to ±0.2% core-family jitter (Phase 4 baseline: 2,697; reruns 2,693/2,690, tree splits identical). Gate applied as function-level exact equivalence + run-level jitter band.
- Scaling measured at 25 and 50 genomes (RefSeq Enterobacterales, manifests in the phase workspace): family ID ~linear in protein count; MAFFT largest absolute cost (978 s → 3,390 s → 10,249 s); **serial FastTree is the first wall — it did not finish at 25 taxa on the dev VM (>70 min CPU vs 544 s at 6 taxa)**; memory modest (~1.0–1.5 GB). Tree stages at 50 not attempted (projection: many hours).
- Reported for BJ's decision, not adopted: FastTreeMP switch (byte-identical tree at 6 genomes, faster; shared with the legacy engine) and a canonical-ordering determinism fix for MMseqs cluster output.
- Phase 6 follow-ups (2026-12-15, after the reassessment in PHASE6_REASSESSMENT.md): FastTreeMP and the determinism fix adopted and verified byte-identical; sorted genome intake adopted (cross-machine reproducibility); modern-engine IQ-TREE model switched to LG+F+I+G4; modern-engine trimAl stage dropped. Dropping the FastTree starting tree from the modern engine was scale-gated for the 25–150 taxon target range and HELD — the at-scale (25-taxon) with/without confirmation could not be completed on the dev VM, so FastTreeMP stays in both engines. See the PHASE6_NOTES.md addendum.

## Phase 7 (optional) — GUI
- Only if desktop users become a real audience: ttk refresh, CLI feature parity (seed, tool detection), pre-run validation, stage progress + cancel, in-window results view, PyInstaller launcher.

## Standing decisions
- The OUBZJX ambiguous-character quirk was decided and fixed in Phase 7 (2026-12-16): the residues are retained end-to-end in the shared input processing (both engines) — see the CHANGELOG. Other preserved legacy quirks remain untouched pending BJ's scientific decision.
- Standing rules: run the unit tests after every modification; never execute the bundled binaries (Phase 3 removes them from the branch); no silent behaviour changes — every deliberate change is documented in its phase notes.
