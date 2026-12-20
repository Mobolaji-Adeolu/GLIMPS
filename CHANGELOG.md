# Changelog

All notable changes to GLIMPS are recorded here. The 2016 legacy
release was **v0.8**; the modernised Python 3 port is released as
**v1.0.0**. Detail lives in `PORTING_NOTES.md` (the port),
`PHASE2_NOTES.md`, `PHASE3_NOTES.md`, `PHASE4_NOTES.md` and
`PHASE5_NOTES.md`.

## [Unreleased] — Phase 7 (2026-12-16)

### Review round 3 (2026-12-17)

- **New `scripts/compare_runs.py` (2026-12-18).** Reads finished output
  folders (no reruns): stage 1 vs stage 2 tree (the condition
  `--No_UFBoot` rests on), how stage 2 stopped (iterations, UFBoot
  convergence notes), IQ-TREE's RAM notes, support counts against
  SH-aLRT >= 80 / UFBoot >= 95, legacy SH-like supports (from RAxML's
  own file when Final_Tree.nwk lost them), and modern-vs-legacy RF
  distance with each differing split. Standard library only.

- **[Changes results — needs BJ's sign-off] `--Fast_Phylogeny` on the
  modern engine now runs as `--No_UFBoot` (2026-12-19, BJ's request).**
  Before, a modern `--Fast_Phylogeny` run skipped IQ-TREE and reported
  the FastTree tree with FastTree's SH-like supports. It now runs the
  IQ-TREE `--fast` stage and scores SH-aLRT on that tree held fixed, so
  the tree, branch lengths and support values change for anyone already
  using the flag with the modern engine. At 50 taxa that tree stage took
  735 s and gave the full-search tree (RF 0), against 4,389 s for
  legacy's FastTree alone. Legacy `--Fast_Phylogeny` is unchanged
  (FastTree, no RAxML). Follow-ons: a modern fast run needs IQ-TREE,
  not FastTree (FastTree only with `--Concordance`); `--No_UFBoot`,
  `--Max_Memory` and `--Concordance` are now accepted alongside it; the
  run manifest records `fast_phylogeny` as `"iqtree-no-ufboot"` for
  modern runs, so resuming a modern fast run started before this change
  is refused instead of finished with a different tree method; the GUI
  shows "Skip UFBoot" as on whenever Fast phylogeny is ticked.

- **Memory estimate corrected for `--No_UFBoot` (2026-12-19, behaviour
  only).** The estimate printed after stage 1 used the default
  configuration's 805 B per pattern per (taxa - 2), which includes
  UFBoot's replicate storage, and read 12.5% high on `--No_UFBoot` runs
  (mod50nouf: printed 13,135.6 MiB, measured 11,675.7 MiB). Those runs
  now use 716 B. Printed text and the warning threshold only; no
  results change.

- **`--Max_Memory` guidance (2026-12-19, behaviour only).** `--help`,
  the GUI field and the README now say how to choose a cap: `-mem`
  budgets IQ-TREE's likelihood vectors, not total memory, so the peak
  runs about 8% above the cap (mod50nouf6g: 6,656 MiB under 6G); set it
  to no more than about 90% of free memory. A capped run's log line now
  says to expect a peak about 8% above the cap. No results change.

- **New `--Max_Memory` (2026-12-18, modern engine, off by default).**
  Passes IQ-TREE's `-mem` cap to both tree stages and the sCF step
  (`-redo` stays last so checkpoint continuation still works). Measured
  on simulated 48 taxa x 12,000 sites, IQ-TREE 2.3.6: peak 342 -> 91 MB,
  34 -> 60 s, identical tree and log-likelihood. After stage 1 the run
  prints an estimate (805 B x (taxa - 2) x patterns, calibrated on the
  50-taxon peak) against available memory (Linux/WSL MemAvailable;
  macOS total RAM) and warns with a suggested cap when it exceeds 90%.
  Advisory only. Not in the resume manifest: the cap changes speed,
  not results. GUI: Performance page.

- **[Legacy engine] `Final_Tree.nwk` keeps its SH-like supports
  (2026-12-18).** RAxML `-f J` writes supports in square brackets after
  branch lengths (`(...):0.07[100]`); DendroPy, used to ladderize the
  final tree and installed by `environment.yml`, reads brackets as
  comments and dropped every value. Legacy final trees made with
  DendroPy installed therefore had no supports (the copy in
  `Data/Phylogenetic Trees/RAxML_fastTreeSH_Support.SH` still has
  them). `RAxML_Brackets_To_Labels` now moves them to node labels
  first. Checked with RAxML 8 on simulated data: before, no labels;
  after, 100/72/100.

- **GUI rewritten.** New window: sidebar pages (Run setup, Outputs,
  Tree & supports, Performance, Tools, Run), a flat ttk theme, live
  tool status, a copyable command preview, a stage tracker and live
  log, Cancel, and remembered settings. Still Tkinter only (no new
  dependency). Design:
  - `glimps/gui_model.py` (no display needed) builds the form from
    `build_parser()`, holds the per-option rules (mirroring
    `Core_Pipeline`'s refusals), validation, settings and the runner.
    `tests/test_ui.py` fails if a CLI option is missing from the form.
  - The GUI runs `python -m glimps.pipeline` in its own process group,
    so validation, logs and exit codes match the CLI and Cancel stops
    every child program (checked: no processes left after a cancelled
    real run).
  - Newly exposed: engine, `--resume`, `--Concordance`, `--No_UFBoot`,
    `--gpu`, `--seed`, `Weight` filtering, MMseqs2 and IQ-TREE paths.
  - Fixed on the way: the old GUI refused to start unless all eight
    legacy tools were installed; never opened the results folder on
    Linux (`sys.platform == 'linux2'` is never true on Python 3);
    swallowed unexpected errors; and offered `--Polymorphic` where the
    pipeline ignores it (now limited to legacy Trim mode).
  - Removed: `AsyncTask` and `ScriptOutput` (the in-process runner).
    `GUI` remains as an alias of the new `App`; `GLIMPS_UI.py` and
    `main()` are unchanged entry points. New `glimps-gui` launcher.
  - CI runs the window tests under `xvfb-run`.

- **`-d` accepts every proportion from 0 to 1.** It used
  `choices=[x * 0.01 ...]`, and 10 of the 101 percentages did not
  match their own floating-point product, so `-d 0.7`, `-d 0.95`,
  `-d 0.57` and seven others were rejected. Values outside 0-1 are
  still refused. The parser is now built by `build_parser()`, which the
  GUI reads, and the `-t` help text no longer repeats `-d`'s.

- **Stage 1 no longer computes SH-aLRT.** Its labels were stripped
  before seeding stage 2 and never reported. On a simulated 48-taxon
  x 40,000-site alignment (IQ-TREE 2.3.6, 2 threads) stage 1 took
  95 s instead of 140 s, with an identical tree and likelihood. Stage
  2 dominates the tree stage, so the total saving is small.
- **`--gpu` now covers the PoCP search** (modern engine). The search
  runs on a padded MMseqs2 database with `--gpu 1`, with the same
  thresholds, and falls back to the CPU `easy-search` if the GPU
  search fails. The GPU uses MMseqs2's ungapped prefilter, which the
  MMseqs2-GPU paper reports as at least as sensitive as the CPU k-mer
  prefilter, so GPU and CPU runs can differ slightly. Not run on a GPU
  here (no device available); covered by mocked tests.
- **MMseqs2 pinned to release 20 (`mmseqs2=20.ae60e`)** in
  `environment.yml`. It was unpinned, so clustering, merge-round and
  PoCP results could shift between installs. Release 20 is the one the
  review rounds were tested with, and is current on Bioconda.
- **[RESULTS-CHANGING, both engines] Paralog choice.** When a genome
  has several copies in a family (default core mode, not
  `--Single_Copy`), the copy kept is now the one with the highest mean
  3-mer Jaccard similarity to the other genomes' members (their
  single-copy members when any exist; at most 50 references), instead
  of the first-listed copy. Ties keep the first copy. Test: g1 given a
  divergent paralog (~65% identity) of 20 genes and a 45% fragment of
  10 more, each listed before the true copy. The old rule put the
  paralog into the alignment for 17 of the 30 genes; the new rule used
  the true ortholog for all 30. Known failure mode: in clusters that
  mix paralogous subfamilies, each genome's copy is picked
  independently, so different genomes' best picks can come from
  different subfamilies, producing a chimera family. Measured on the
  canonical 6-genome set, the rule changed the kept copy in 285
  families; within-family coherence improved in 209 of them and
  worsened in 21.
- **New `--No_UFBoot` flag (modern engine, off by default).** Skips
  UFBoot and the second search: stage 2 becomes `-te <stage 1 tree>
  --alrt 1000`, so SH-aLRT is scored on the stage 1 tree. Measured on
  simulated sets (IQ-TREE 2.3.6, 2 threads): dropping `-B` alone saved
  0-5% (24 taxa 98->99 s; 48 taxa 226->215 s), because the second
  search's 100 unsuccessful iterations are the cost; scoring the
  stage 1 tree took 1-2 s instead of 70-240 s. The stage 1 tree
  equalled the full-search tree in 7 of 7 sets (24-48 taxa; logL
  within 0.001); not yet checked on large real data.
  `Final_Tree.nwk` labels become single SH-aLRT values; the
  interrupted-run guard checks for that label form; `--Concordance`
  labels become SH-aLRT/gCF/sCF. Refused with the legacy engine,
  `--No_Tree` or `--Fast_Phylogeny`. Recorded in the run manifest
  (older manifests without the field resume as "off"). This departs
  from the rule that IQ-TREE runs report both statistics, so it is
  opt-in only.

### Review fixes (2026-12-17)

- **`--resume` keeps IQ-TREE's work.** Previously an interrupted tree
  stage deleted every IQ-TREE file and reran both searches from
  scratch, so the multi-hour support search was always lost. Stage 1
  and stage 2 now have their own markers; a finished stage 1 is
  reused (alpha, seed and command come from its marker) and an
  interrupted stage 2 is continued from `IQTree.ckp.gz` by rerunning
  it without `-redo`. A stage 1 rerun deletes all stage 2 files first.
  If IQ-TREE reports the checkpointed run already finished, the
  existing tree is accepted after the usual support-label check.
- **Concordance is its own resumable stage**; a concordance failure no
  longer throws away the finished tree.
- **Rerunning a stage invalidates every later stage's marker**, so
  artefacts built from an earlier stage's old output are never reused.
- **Tool fingerprints** (path, size, modification time) are recorded
  in the manifest; a changed binary is reported on resume, not refused.
- **Resumed Pipeline Log** states that the total time covers only the
  resumed invocation.
- **Test hygiene:** the suite no longer writes `Run_Manifest.json` and
  `l/Stage_Markers/` into the repository root.
- **[RESULTS-CHANGING for `--Concordance`] Likelihood site concordance.**
  sCF is now computed with `--scfl 100` (likelihood, under the tree
  stage's `LG+F+G4{alpha}`) instead of the parsimony `--scf 100` that
  IQ-TREE warns against. IQ-TREE 2.3.6 refuses `--scfl` with `--gcf`,
  so gCF and sCF run as two calls; their labels are merged by
  bipartition into `Concordance.cf.tree`, labelled
  SH-aLRT/UFBoot/gCF/sCF (four fields; NA where IQ-TREE reports no
  value). On the simulated 6-genome test the change moved one
  branch's sCF from 58.5 to 39.6.
- **[RESULTS-CHANGING] PoCP now uses Qin et al.'s conservation test.**
  Phase 7 adopted Qin's formula but still decided "conserved" by family
  membership (clustering down to 60% identity plus genome-count-limited
  merges), so homologs at 40-60% identity, or split across families,
  were missed and a pair's value could change with the other genomes in
  the run. Conservation is now taken from an all-against-all MMseqs2
  search with Qin's thresholds (e-value < 1e-5, identity > 40%, > 50%
  of the query aligned); `--POCP` requires MMseqs2 in both engines.
  Test with 20 shared homolog pairs at 38-51% identity (16 meeting
  Qin's thresholds) and 30 genome-unique proteins: g1-g2 PoCP 0.774
  (family method, all homologs missed) -> 0.881 (expected ~0.877);
  pairs without such homologs unchanged.
- **Merge audit log (modern engine, diagnostic only).** Every accepted
  merge is written to `Logs/MMseqs_Merges.tsv` with the rule that
  admitted it (`completion` = the 2026-12-16 disjoint-completion rule,
  `below_total` = the legacy rule) and the representatives' alignment
  identity and query/target coverage; each round prints a summary that
  counts completion merges covering < 50% of either representative —
  the signature of two families joined through a shared domain. Merge
  decisions are unchanged.

Five changes from BJ's decisions of 2026-12-16:

- **[RESULTS-CHANGING] PoCP now follows the published method
  (Qin et al. 2014).** `Build_POCP` previously divided conserved
  counts by family-based denominators, which inflated the values.
  It now computes, for genomes A and B, (C_A + C_B) / (T_A + T_B),
  where C_A is the number of A's proteins whose family (cluster)
  contains at least one protein of B, and T_A is A's TOTAL protein
  count — including proteins assigned to no family. The code is
  shared, so both engines change. Canonical 6-genome run,
  Sakai–MG1655: 0.9278 (old) → 0.8076 (published method, recomputed
  from the preserved run artefacts). **PoCP values are not
  comparable with pre-Phase-7 outputs.** The PA and AAI matrices
  are unaffected by this change.
- **[RESULTS-CHANGING] OUBZJX residues are no longer dropped.**
  Input processing replaced every uppercase O, U, B, Z, J and X in
  a protein sequence with a gap character. Those are valid codes
  (B = Asp/Asn, Z = Glu/Gln, J = Leu/Ile, X = unknown,
  U = selenocysteine, O = pyrrolysine) and are now retained
  end-to-end. The dropping code sat in the input processing shared
  by BOTH engines, so the fix changes modern outputs too, wherever
  such residues occur (5 of the 6 canonical proteomes contain
  uppercase U). MAFFT is now invoked with `--anysymbol`, without
  which it rejects U outright; verified output-neutral on
  standard-alphabet alignments. **Legacy outputs no longer match
  the Python 2 baseline on proteins containing these residues —
  that equivalence break is intended.**
- **Dependency checks are engine- and mode-aware.**
  `Prepare_Dependencies` now demands only the tools the selected
  configuration will actually execute (new `Required_Tools`): a
  modern core run needs MMseqs2, MAFFT and IQ-TREE 2 (trimAl only
  for Weight filtering; FastTree only for `--Fast_Phylogeny` or
  `--Concordance`); target mode needs JACKHMMER, marker mode
  HMMSEARCH; the legacy engine keeps its CD-HIT / HMMER / FastTree
  / RAxML requirements per mode and filtering option. A modern run
  no longer fails on a missing CD-HIT.
- **`--resume`: real stage-level resume support.** Every run
  writes `Run_Manifest.json` (engine, mode, parameters, seed and
  per-input-file SHA-256 checksums) into the output directory and
  a completion marker per major stage into `Logs/Stage_Markers/`.
  With `--resume`, stages whose marker and artefacts are intact
  are skipped and the run continues from the first incomplete
  stage; a manifest that does not match the requested
  configuration aborts the run with an error (two runs are never
  silently mixed), as does a directory holding run data but no
  manifest. Without `--resume`, behaviour is unchanged: the output
  directory is recreated from scratch.
- **`--Concordance` (modern engine, opt-in).** Builds one
  FastTreeMP gene tree per accepted family present in ≥ 4 genomes
  (parallelised like the alignment stage) and runs IQ-TREE 2's
  concordance computation against the final tree and supermatrix,
  writing `Concordance.cf.tree` (the species tree with gCF/sCF
  branch labels) and `Concordance.cf.branch` into
  `Data/Phylogenetic Trees/`, with the per-family gene trees kept
  alongside. `Final_Tree.nwk` and its UFBoot/SH-aLRT labels are
  unchanged. The legacy engine, and `--Fast_Phylogeny` /
  `--No_Tree` runs, refuse the flag with a clear error.
- **[RESULTS-CHANGING] Legacy CD-HIT parsing no longer drops the
  final cluster of each `.clstr` file.** `Parse_Clusters` merged
  each accumulated cluster into the result only when the next
  cluster header appeared, so the last cluster of every CD-HIT
  output (each of the 0.9/0.8/0.7/0.6 cascade rounds) was silently
  discarded — a behaviour preserved verbatim from Python 2. The
  trailing cluster is now flushed at end-of-file (BJ's decision,
  2026-12-16). `Parse_Clusters` is used only by the legacy
  engine's `Run_CDHIT`, so modern outputs are unaffected; legacy
  core-family counts may shift wherever a dropped final cluster
  held a multi-genome family.
- **Bug fix (2026-12-17): the legacy tree stage completes again
  on U-bearing datasets.** The OUBZJX fix above restored residues
  that RAxML 8.2.12 cannot parse — it aborts with
  `ERROR: Bad base (U)` on any alignment containing U — so every
  legacy run on a dataset with a selenocysteine protein failed at
  the RAxML step, after FastTree had completed and with all
  family-stage outputs correct (found by the legacy
  re-validation, 2026-12-17; the modern engine was unaffected —
  IQ-TREE accepts U). Both RAxML searches now read a copy of the
  supermatrix, `Data/Phylogenetic Trees/Concatenated_Alignment_RAxML.fasta`,
  in which the residues RAxML rejects are mapped to X (BJ's
  decision, 2026-12-17: in the RAxML input only). The rejected
  set was verified empirically against RAxML 8.2.12 (PROTCATLG):
  of the six restored letters, **U, O and J** abort in either
  case, while B, Z and X are accepted and pass through unchanged.
  The canonical `Concatenated_Alignment.fasta`, the per-family
  alignments and all matrices keep the true residues, and
  FastTree still reads the canonical file.
- **Bug fix (2026-12-17): `--Concordance` completes on the
  canonical dataset.** Latent Phase 7 bug: FastTreeMP roots some
  near-star gene trees onto a single outlier, leaving a root with
  two children (a degree-2 root) where the unrooted tree has a
  trifurcation. IQ-TREE 2.3.6 reads such a tree as rooted, and its
  `--gcf` aborts with `ERROR: Taxon not found in full tree:
  __root__`. On the canonical 6-genome set 10 of the 2,679 gene
  trees are affected, so `--Concordance` could never complete
  there; Phase 7's verification used a 3-family synthetic set that
  never produced a degree-2 root. The pooled gene-trees file
  (`Concordance_Gene_Trees.nwk`) is now written through
  `_Unroot_Gene_Tree`, which dissolves a degree-2 root: one child
  subtree is promoted to root and the other re-attached on an edge
  whose length is the sum of the two dissolved edges, preserving
  every pairwise taxon distance. Only degree-2-rooted trees
  change; all others are written byte-identical, the per-family
  files stay as FastTreeMP wrote them, and `Final_Tree.nwk` is
  untouched. (BJ's instruction, 2026-12-17.)

## [Unreleased] — Phase 6 follow-ups (2026-12-15/16)

- **Bug fixes (2026-12-16, external-review findings, each verified
  against the code before fixing; BJ's decisions of 2026-12-16):**
  - **[RESULTS-CHANGING] Family merge rule (both engines):** the
    merge predicate no longer refuses family-completing merges.
    A primary cluster now absorbs a secondary when their combined
    distinct-genome count is below the genome total, or exactly the
    total with disjoint genome sets (a clean completion). The old
    strict `< total` rule silently cost divergent genomes core
    families that were still reported as core. Replay of the
    canonical 6-genome run: core families 2,683 → 2,680, and
    families covering only 5 of 6 genomes (gap-filled rows in the
    supermatrix) 1,015 → 732. (The plain `<= total` variant was
    priced at 2,719 in the same replay and not adopted — it also
    admits overlapping exact-total merges.)
  - **[RESULTS-CHANGING] AAI:** same-genome (paralog) pairs no
    longer feed the AAI matrix, and the best-matching cross-genome
    pair now represents a family for a genome pair. Previously a
    paralog comparison could overwrite the cross-genome value
    (a 1.0 ortholog comparison was reported as 0.0); worst under
    `--Single_Copy`. This reverses the Phase 6 note that preserved
    the legacy mapping deliberately.
  - **[RESULTS-CHANGING] PA matrix labels:** dropped families are
    now blanked rather than deleted during filtering, so PA row
    `Protein_Family_N` always corresponds to file
    `Protein_Family_N.fasta`. Previously any filter drop shifted
    every later family's label by one. (Row contents and PoCP
    values are unchanged.)
  - **Tree-stage failure handling:** IQ-TREE (both stages),
    FastTree and RAxML exit codes are now checked — a failed or
    killed run raises instead of being accepted on the presence of
    an output file. The modern stage additionally verifies the
    final tree carries SH-aLRT/UFBoot labels, because IQ-TREE
    writes its treefile before the support analyses: an interrupted
    run previously produced a "successful" supportless final tree.
  - **MAFFT failures are fatal:** a failed alignment job raises,
    naming the affected family files. Previously failures were
    only logged — a family could silently vanish from the
    supermatrix, or the run crashed later with an unrelated error.
  - **GUI:** runs now reach the modern engine — configurations
    built without the Phase 4 fields (the GUI's legacy positional
    call) fall back to the CLI's default `mmseqs`/`iqtree2` names
    instead of empty tool paths ("MMseqs Error").
  - **`-d` threshold:** the distribution comparison is
    epsilon-tolerant; a family in exactly 14 of 25 genomes no
    longer fails `-d 0.56` to floating-point rounding
    (25 × 0.56 = 14.000000000000002).
- **Modern engine:** the tree stage is now a **two-stage IQ-TREE 2
  search**, replacing the single FastTree-seeded search. Stage 1:
  `--fast` search, model `LG+F+G4`, `--alrt 1000`, no starting
  tree. Stage 2: seeded from the stage 1 tree with support labels
  stripped (a labelled seed corrupts the output labels), the
  stage 1 fitted gamma alpha held fixed (`LG+F+G4{alpha}`),
  `-B 1000 --alrt 1000`, IQ-TREE's default stopping. Validated by
  the Phase 6 IQ-TREE scaling study: identical tree and likelihood
  to a full search at 25 taxa (RF 0, ΔlogL 0), and supports
  indistinguishable from full-search seed-to-seed noise on
  subsampled testbeds (42 pooled contested branches, zero
  promotions/demotions across the UFBoot 95 threshold). Capped
  ("lean") search variants were tested and rejected — their
  UFBoot values run systematically high and they saved no time at
  full-matrix scale. The FastTree starting tree is dropped from
  the modern engine (its topology itself cost likelihood); it
  remains in the legacy engine and `--Fast_Phylogeny` runs. This
  also supersedes the `LG+F+I+G4` model below: the `+I` component
  cost roughly half the single-search runtime with no likelihood
  or topology change.
- **Sorted genome intake:** genome IDs are assigned in sorted
  file-name order (was raw `os.listdir` order), making runs
  byte-reproducible across machines/filesystems.
- **Modern engine:** IQ-TREE model `LG+G` → `LG+F+I+G4`
  (ModelFinder winner, ΔBIC ≈ 28,900; identical splits, better fit).
- **Modern engine:** the trimAl stage is dropped — `Trim` mode
  concatenates the raw MAFFT alignments. Trimming bought no
  supported split at any stringency tested and cost a full stage.
- **Modern engine:** dropping the FastTree starting tree was
  evaluated and held pending a completed at-scale confirmation
  (25–150 taxa is GLIMPS's target range); FastTreeMP stays.
  (Resolved 2026-12-16 by the two-stage change above.)
- Detail: `PHASE6_NOTES.md` addendum and `PHASE6_REASSESSMENT.md`.

## [1.0.0] — 2026-12-14

The Python 3 revival of the 2016 pipeline (Phases 1–4), in four
steps, each gated on tests and baseline comparisons:

### Phase 4 — modern engine (and default switch)
- New opt-in-then-default **modern engine** (`--engine modern`):
  MMseqs2 cascaded clustering + iterative profile-search merge
  rounds replace the CD-HIT cascade + HMM refinement rounds for
  core-genome identification; IQ-TREE 2 (LG+G, SH-aLRT/UFBoot)
  replaces RAxML 8 for modern-engine tree inference.
- 6-genome Enterobacterales comparison: modern core count
  within +1.9% of legacy, PoCP/AAI within 0.022/0.017, trees
  concordant except intra-*Escherichia/Shigella* resolution;
  2.06× faster overall on the project VM and 1.38× on the
  author's desktop (684 s vs 947 s), 18× on family
  identification. OrthoFinder co-clustering: 97.1% (legacy) /
  94.0% (modern).
- `--gpu` for the modern engine's MMseqs2 steps (CUDA
  auto-detect, logged CPU fallback). Hardware-validated on an
  RTX 5070 Ti: PA/PoCP byte-identical to CPU, AAI within 1 ULP;
  merge-round profile search falls back to CPU on Blackwell
  because the Bioconda MMseqs2 build's PSSM kernels lack an
  sm_120 image (documented in `PHASE4_NOTES.md`).
- fastANI evaluated and **deferred** (protein-input mismatch;
  blanks divergent pairs).
- **Default engine switched to `modern`** (author's decision,
  2026-12-14). `--engine legacy` remains fully supported and
  tested for reproducing pre-Phase-4 results.

### Phase 3 — structure and maintenance
- Code split into the `glimps` package (`glimps.pipeline`,
  `glimps.ui`); the top-level `GLIMPS_Pipeline.py` /
  `GLIMPS_UI.py` remain as compatibility shims.
- **Bundled 2016 `Dependencies/` binaries removed** — tools
  come from the Bioconda environment (`environment.yml`); a
  missing tool is now a clean `PipelineError`, not a silent
  fallback.
- **MAFFT adopted** as the aligner (replacing Clustal Omega;
  baseline diff: PA/PoCP byte-identical, final tree
  byte-identical). `--clustalo` kept as a deprecated alias.
- Field-based HMMER output parsing replaces fixed-column
  slicing (baseline diff identical).
- GUI construction is headlessly testable; behaviour on a real
  display unchanged.

### Phase 2 — hardening
- `--seed` for reproducible runs (RAxML/IQ-TREE seeds and the
  full command line recorded in the Pipeline Log).
- Failures exit **1** (legacy exited 0); helper `sys.exit()`
  calls replaced by a `PipelineError` exception with identical
  messages.
- Tool probing checks existence/executability instead of
  executing candidates (which had silently discarded valid
  system tools).
- `PipelineConfig` dataclass replaces the 33-positional-argument
  core call (legacy positional shim kept and tested).
- `Remove_Changed_Clusters` mixed-type sort fixed (a real-data
  Python 3 `TypeError` found by the author's 6-genome run).

### Phase 1 — the port
- Faithful Python 2 → Python 3 port, validated against a
  Python 2 baseline run of v0.8 (matrices byte-identical;
  tree topology identical).
- Test suite and CI (GitHub Actions, Python 3.10–3.12).
- New README (the 2016 README remains on `master`).

## [0.8] — 2016

Legacy Python 2 release (Gupta Lab): core-genome identification
via CD-HIT iterative clustering + HMM refinement, supermatrix
alignment, FastTree + RAxML tree inference, PA/PoCP/AAI
matrices, PhyEco marker and target-protein modes, Tkinter GUI,
bundled per-OS binaries. Described in Chapter 6 of: Adeolu, M.
(2016). *The Application of Molecular Signatures and
Phylogenomic Techniques to The Classification and Identification
of Prokaryotic Organisms* (Doctoral dissertation).
https://macsphere.mcmaster.ca/items/cf688d71-fb22-48e3-b530-5af116e77880
