# Phase 6 — Performance (modern engine)

Status: COMPLETE (2026-12-15). Two output-identical optimisations
adopted; scaling measured at 6 / 25 / 50 genomes; the headline
result is that the serial FastTree stage, not MAFFT, is the first
scaling wall. Two principled changes are reported for BJ's decision
(FastTreeMP switch; MMseqs determinism fix), not adopted.

Environment for all VM measurements: this dev VM (1.5 shared CPUs,
4 vCPUs visible, 6 GB RAM), Bioconda env (mmseqs2 20.ae60e, MAFFT
7.525, IQ-TREE 2.3.6, FastTree 2.2.0), `-t 4 --seed 42`, flags
`--engine modern --PAMatrix --POCP --AAI` — the Phase 4 baseline
invocation. VM timings are noisy; stage times below are single runs
unless stated, and cross-checked against the Phase 4 baseline run
(total 2326 s), which the Phase 6 profiling run reproduced closely
(total 2285 s).

## Item 1 — Profiling (6-genome Enterobacterales reference set)

Method: a driver (phase workspace `profile_run.py`) monkeypatches
stage-level functions of `glimps.pipeline` with timed wrappers and
runs the CLI unchanged — no repo code was instrumented. Peak RSS is
RUSAGE_CHILDREN at exit.

| Stage | Wall (s) | % of total | Notes |
|---|---|---|---|
| MAFFT alignments (`ParallelAlignment`, 4,483 families) | 978.3 | 42.8% | Phase 4 baseline: 967.4 |
| FastTree (`Run_FastTree`) | 543.9 | 23.8% | baseline 540.2; serial binary (see below) |
| IQ-TREE 2 (`Run_IQTree`) | 534.2 | 23.4% | baseline 581.5; already -T 4, AVX+FMA kernel |
| Family identification (MMseqs total) | 208.1 | 9.1% | baseline 214.2 |
| — easy-cluster cascade (4 steps) | 58.4 | | 21.0 / 13.9 / 11.7 / 11.8 per threshold |
| — merge rounds (2) | 146.5 | | 78.5 + 67.9 |
| trimAl (`Create_Trimmed_Alignments`) | 7.9 | 0.3% | |
| `GenomeID2GenomeName` | 5.8 | 0.3% | optimised (item 2) |
| `Calculate_AAI` | 2.8 | 0.1% | optimised (item 2) — see scaling warning |
| `Protein_Family_Filter` | 2.1 | 0.1% | |
| `Process_Genome_Files` | 1.3 | 0.1% | |
| Concatenate + filler + PA/PoCP matrices | 1.5 | 0.1% | |
| **Total** | **2285.5** | | peak RSS (children) 1,468 MB |

Findings:

1. At 6 genomes the run is dominated by three external tools with
   science-locked parameters (MAFFT `--auto`, FastTree `-slow -spr 6
   -mlacc 3`, IQ-TREE LG+G + 1000 UFBoot + 1000 SH-aLRT). Together
   they are 90% of wall time. No parameter change to any of them is
   output-neutral, so Phase 6 does not touch them (the correctness
   gate forbids it); the wins available at this scale are in the
   Python stages and in scheduling, both small here.
2. The Python stages that are negligible at 6 genomes grow
   superlinearly with genome count: `Calculate_AIs` scans the whole
   genome-pair key set for every sequence pair in every alignment
   (pairs per alignment grow as O(genomes^2), the key set as
   O(genomes^2)); `GenomeID2GenomeName` rescans every file once per
   genome. These are the stages that would dominate at 25–50 genomes,
   and both admit provably output-identical optimisations (item 2).
3. FastTree: the env ships both `fasttree` (serial build; the one
   GLIMPS invokes) and `FastTreeMP` (OpenMP build). Switching the
   invoked binary is a tool change shared with the legacy engine and
   is NOT made here; measured comparison (item 4): FastTreeMP with
   OMP_NUM_THREADS=4 on the baseline concatenated alignment took
   445 s vs the serial binary's ~544 s on this CPU-capped VM, and its
   tree was BYTE-IDENTICAL to the serial output. Reported for BJ's
   decision, not adopted.

### Reproducibility finding (affects the gate itself)

The Phase 6 profiling run (unmodified code) did NOT reproduce the
Phase 4 baseline byte-identically: 2,693 core families vs the
baseline's 2,697; PoCP headline (Sakai–MG1655) 0.926994 vs 0.927096;
AAI max abs diff 2.0e-3; tree splits identical. Investigation:

- Two identical `mmseqs easy-cluster` invocations (same binary, same
  input file, `--threads 4`) produce cluster TSVs that differ in ROW
  ORDER only (sorted contents identical, 28,014 rows each).
- With `--threads 1` the same command is byte-identical across runs.
- Cluster order feeds the greedy merge rounds ("first acceptable hit
  wins, then stop"), so order jitter amplifies into small membership
  differences (±0.15% of core families here). This is the same
  phenomenon Phase 4 recorded as thread-count sensitivity
  (2,700 desktop vs 2,697 VM core families).

Consequence: the Phase 4 baseline is not byte-reproducible by ANY
rerun of the modern engine at `-t 4`, including an unmodified one.
Phase 6 therefore applies the gate in the strongest form that is
meaningful: (a) every optimisation is proven output-identical at the
function level against the pre-change implementation (fuzz corpora,
below); (b) full-run outputs of the optimised code are compared to
the baseline and must sit inside the engine's own run-to-run jitter
(core-family count within ±0.2%, PoCP headline within ~2e-4, tree
splits identical). A principled fix exists (canonical cluster
ordering after each cascade step / deterministic hit ordering) but
it changes which jitter outcome is produced rather than eliminating
differences from the recorded baseline, so it is reported for BJ's
decision, not adopted (see item 4).

## Item 2 — Optimisations

### 2a. `Calculate_AIs` — precomputed pair-key lookup (ADOPTED)

- What: build the genome-pair lookup once per alignment (including
  the legacy scan's same-genome/paralog mapping: first AIs key in
  insertion order containing the genome ID); count identities with a
  generator sum and gap lengths via `len - count('-')` (same integer
  arithmetic, same float division).
- Why: the legacy inner loop scanned all O(G^2) AIs keys for each of
  the O(G^2) sequence pairs in each of the O(F) alignments.
- Evidence of identity: 300-trial fuzz vs the git-HEAD implementation
  (random alignments with paralogs and gaps, 2–8 genomes) — exact
  equality on every trial; the existing unit tests pass unchanged.
- Measured effect: micro-benchmark, one 50-sequence × 450-column
  alignment, 1,225-key AIs dict: 0.573 s → 0.027 s per alignment
  (21×). At 6 genomes the whole AAI stage is 2.8 s, so the 6-genome
  run is unaffected within noise; the win is at scale (item 3).

### 2b. `GenomeID2GenomeName` — single-pass rename (ADOPTED)

- What: one pass per file with a dict lookup on `line[1:5]`,
  replacing one full rescan per genome that mutated lines via
  `list.index`. Equivalence: genome IDs are 4-char strings, so the
  legacy `key in line[1:5]` test on a 4-char slice is equality, a
  line matches at most one key, and a replaced line (starting with a
  genome name) can never match a later key.
- Evidence of identity: 200-trial fuzz vs git-HEAD — byte-identical
  output trees on every trial.
- Measured effect: on the real 6-genome output tree (11,663 files)
  with a 50-genome dictionary: 1.34 s → 0.66 s (2×); the structural
  gain grows linearly with genome count (the legacy cost is
  files × lines × genomes).

### Gate verification (optimised code, 6-genome full run)

Full run with the optimised code (total 2431 s vs 2285 s unmodified —
the difference is VM noise, concentrated in IQ-TREE: 655 s vs 534 s;
MAFFT 981 s vs 978 s; family ID 207 s vs 208 s; Calculate_AAI 2.1 s
vs 2.8 s; GenomeID2GenomeName 4.0 s vs 5.8 s):

| Metric | Phase 4 baseline | Unmodified rerun | Optimised rerun |
|---|---|---|---|
| Core families | 2,697 | 2,693 | 2,690 |
| PoCP headline (Sakai–MG1655) | 0.927096 | 0.926994 | 0.927988 |
| Tree splits vs baseline | — | identical | identical |

The optimised run sits in the same jitter band as the unmodified
rerun (core-family spread across the three runs: 7 families, 0.26%;
the two unmodified-code runs already differ by 4). Stronger than the
run-level comparison, the stage-level checks on IDENTICAL inputs are
exact: `Calculate_AAI` run with HEAD code and with optimised code on
the baseline run's own 7,180-file alignment directory produced
byte-identical `AAI_Matrix.tsv` and byte-identical identities logs
(2.07 s → 0.92 s at this scale), and the two fuzz campaigns (item 2)
prove the changed functions cannot alter any output for any input.
The strict byte-identity gate against the Phase 4 baseline is
unattainable in principle for the modern engine at `-t 4` — it fails
for an unmodified rerun too (see the reproducibility finding); this
is reported, not worked around.

Suites after the change: .venv 100 passed / 6 skipped; Bioconda env
102 passed / 4 skipped (counts unchanged from before the change).

## Item 3 — Scaling study

Datasets (all RefSeq, one assembly per species, Enterobacterales;
the phase workspace manifests `genomes25_manifest.json` /
`genomes50_manifest.json` carry accession, organism, file, protein
count and source URL for every genome, so the sets are reproducible):

- 25 genomes: the 6 reference genomes + 19 more species = 113,445 proteins.
- 50 genomes: the 6 + 44 more species = 221,370 proteins.
  (Pool: 60 one-per-species candidates drawn from 647 NCBI Datasets
  reference assemblies of taxon 91347, Enterobacterales;
  reduced-genome endosymbionts excluded.)

### Per-stage wall times (VM, -t 4, seed 42, optimised code)

| Stage | 6 genomes | 25 genomes | 50 genomes | 6→50 factor |
|---|---|---|---|---|
| Process_Genome_Files | 1.3 s | 5.6 s | 10.8 s | 8.3× |
| Family ID total (MMseqs) | 208.1 s | 663.7 s | 1,456.0 s | 7.0× |
| — cascade | 58.4 s | 223.2 s | n/b* | |
| — merge rounds | 146.5 s | 435.0 s | n/b* | |
| Protein_Family_Filter | 2.1 s | 5.7 s | 12.3 s | 5.9× |
| MAFFT (all families) | 978.3 s | 3,390.0 s | 10,249 s | 10.5× |
| Calculate_AAI (optimised) | 2.1–2.8 s | 21.7 s | 112.0 s | ~45× |
| trimAl | 7.9 s | 13.7 s | 35.5 s | 4.5× |
| Filler + concatenate | ~1.0 s | 6.7 s | 15.2 s | |
| GenomeID2GenomeName (optimised) | 4.0–5.8 s | (in salvage) | 24.3 s | |
| FastTree (serial) | 543.9 s | **did not finish** | not attempted | |
| IQ-TREE 2 | 534.2 s | not reached | not attempted | |

\* The 50-genome run was driven stage-by-stage (see operational
note), which timed family ID as a whole rather than per sub-step.

Families and products: protein-family files 7,180 (6) → 8,321 (25) →
11,621 (50); accepted core families (in ≥80% of genomes) 2,697 →
2,258 → 2,023; concatenated alignment 747,487 columns at 25 genomes,
674,710 at 50. Peak child RSS: 1,468 MB at 6 genomes (that peak is
the IQ-TREE stage); ~1,051 MB at 50 genomes across the non-tree
stages — memory is not the constraint at this scale.

### Scaling characterisation

- **Family ID (MMseqs)** grows ~linearly in total protein count
  (28k → 113k → 221k proteins; 208 → 664 → 1,456 s). Healthy.
- **MAFFT** is the largest absolute cost at every scale and grows
  superlinearly per genome added (10.5× for 8.3× genomes): family
  count grows AND each family's alignment gets wider (up to G
  sequences), and MAFFT's per-family cost grows with both sequence
  count and length. Still embarrassingly parallel across families.
- **Calculate_AAI** has the steepest growth exponent (~45× for 8.3×
  genomes, consistent with its O(F × G² × L) shape) — and this is
  AFTER the item-2 optimisation. With the pre-Phase-6 implementation
  (21× slower per alignment in micro-benchmark) the 50-genome AAI
  stage projects to ~40 minutes (projection from the micro-benchmark
  ratio, not a full run); at 6 genomes nobody would ever have
  noticed either version.
- **Protein_Family_Filter / Remove_Changed_Clusters** stayed small
  (12.3 s at 50 genomes). The suspected O(clusters²) behaviour did
  not materialise at this scale; no change made.
- **FastTree is the wall.** Serial FastTree: 543.9 s at 6 taxa →
  at 25 taxa (747k columns) it did not finish: a serial attempt
  accumulated ~70 minutes of CPU and a FastTreeMP attempt ~40+
  minutes of wall time, both cut short by this VM's service
  restarts (below). Even discounting the restarts, the stage grows
  much faster than any other — FastTree's `-slow -spr 6 -mlacc 3`
  profile machinery is superlinear in taxa × sites and the binary
  GLIMPS invokes is single-threaded. IQ-TREE at 25 taxa was never
  reached (it runs after FastTree in the pipeline).

### Operational note (environment restarts)

This VM restarted repeatedly during the scaling runs (roughly every
1–2 h), killing detached work four times: the first 25-genome run
mid-MAFFT, the second during FastTree, and both 25-taxon tree
salvages (serial and FastTreeMP). Consequences, all labelled above:
the 25-genome per-stage numbers through concatenation are from the
second run's completed stages; its tree stages never completed. The
50-genome run used a resumable stage driver (phase workspace
`stage50.py`) that calls the same pipeline functions in the same
order with the same arguments, persists state after each stage, and
resumes MAFFT via ParallelAlignment's existing skip-if-aligned
behaviour; it survived one mid-MAFFT restart (8,479/11,621
alignments banked) and completed. Its MAFFT total is the sum of the
two invocations (5,613 s measured from alignment-file timestamps for
the killed invocation + 4,636 s recorded for the resume). The
50-genome tree stages were not attempted: serial FastTree at 50 taxa
projects from the 25-taxon behaviour to many hours on this VM
(projection), and IQ-TREE with 1000 UFBoot replicates at 50 taxa
would follow it.

Legacy-engine comparison: not run. Legacy family ID alone took
~3,891 s at 6 genomes (Phase 4, VM); at 25–50 genomes the legacy
CD-HIT + iterative-HMM architecture projects to days (projection
from the 6-genome anchor), so per the phase brief it was not
attempted.

## Item 4 — Recommendations

1. **First redesign target: the tree stage, not the aligner.**
   Anyone running GLIMPS at 25+ genomes will hit FastTree first.
   The cheapest principled step is BJ's decision: switch the invoked
   binary to **FastTreeMP** (same tool, same flags; OpenMP build).
   Evidence: at 6 genomes its tree was byte-identical to the serial
   binary's and it was faster even on this CPU-capped VM (445 s vs
   ~544 s); on an uncapped multicore machine the gain should be
   larger (extrapolation). It is shared with the legacy engine, so
   the decision is BJ's. If FastTreeMP is rejected, expect the
   serial tree stage to dominate total runtime from ~25 genomes up.
2. **Determinism fix (BJ's decision).** Canonical ordering of MMseqs
   cluster output (or deterministic hit ordering in the merge
   rounds) would make modern-engine runs byte-reproducible at any
   thread count. It changes current outputs by roughly the jitter
   band (±0.2% of core families), so it cannot pass the Phase 4
   baseline gate and was not adopted — but without it, no two runs
   at `-t 4` are byte-identical, which matters for publication-grade
   reproducibility.
3. **What to expect at 100+ genomes (extrapolation from the
   measured 6/25/50 trend, labelled as such):** family ID ~1 h,
   MAFFT several hours (dominant cost; parallelises across families,
   so more cores help directly), AAI ~10 min with the optimised
   code, matrices/trim/concat in the minutes range, memory still
   modest (~1–2 GB). The tree stage is the unknown: budget hours
   for FastTree-class inference at 100 taxa × ~600k sites, and
   consider `--Fast_Phylogeny`-style or reduced-bootstrap settings
   only as a deliberate scientific trade-off, not a default.
4. **Deferred cheap wins (not adopted, in rough value order):**
   - Largest-first (LPT) ordering of ParallelAlignment tasks:
     reduces tail latency when a few huge families land late in the
     queue; changes only scheduling/log order, but it is shared with
     the legacy engine's stage, so it needs the same decision as
     FastTreeMP.
   - Running MMseqs with `--threads 1` would restore determinism
     for the cascade but at a large speed cost — inferior to the
     canonical-ordering fix in (2).
   - Nothing else in the Python stages is worth touching at
     measured scales: after item 2, every remaining Python stage is
     ≤2% of the 50-genome non-tree total.

## Wrap-up

- Code changes: item 2a + 2b only (one commit; suites .venv
  100 passed / 6 skipped, env 102 passed / 4 skipped — unchanged
  counts). Legacy engine untouched.
- Scaling artefacts (datasets, manifests, stage drivers, run logs)
  live in the phase workspace `~/workspace/glimps-phase6/`.

---

# Addendum (2026-12-15): FastTreeMP adoption + MMseqs determinism fix

Both Phase 6 follow-up decisions were adopted on 2026-12-15 and are
implemented, verified and pushed (commits `fb79346` FastTreeMP,
`3bbc04c` determinism; remote `91ef9f4` / `c1f2e25`).

## FastTreeMP (shared FastTree stage, both engines)

- Default `--fasttree` is now `FastTreeMP`; the run's thread count is
  passed via `OMP_NUM_THREADS` (FastTreeMP's actual interface — the
  binary has no thread flag; the serial binary ignores the variable).
  The GUI default and the Snakemake manifest probe follow.
- Verification (stage level, stored baseline alignments, VM and
  BJ-Desktop): FastTreeMP trees are **byte-identical** to the serial
  binary's pre-change trees for BOTH engines — legacy alignment
  sha256 `4766468b…`, modern alignment `cc5ae8d2…`, reproduced exactly
  on both machines. On the VM the stage took 439–458 s vs 544–560 s
  serial at 4 threads (the 6-taxon tree search parallelises poorly;
  the win grows with taxon count — see the reassessment scaling data).

## Determinism fix (modern engine)

Canonical ordering at the three points where MMseqs output order
leaks into results: (i) `Parse_MMseqs_Clusters` returns clusters
sorted by representative ID with members representative-first, then
by ID; (ii) merge rounds sort each query's hits by (e-value, target
ID) before the greedy scan; (iii) `Calculate_AAI` iterates the
alignment directory in sorted order (summation order). The legacy
CD-HIT path is untouched. Two unit tests pin the behaviour.

Verification (6-genome modern set, seed 42, `--PAMatrix --POCP --AAI`):

- VM, two consecutive `-t 4` runs: PA, PoCP, concatenated alignment,
  FastTree tree and final tree byte-identical; AAI identical after
  fix (iii) (before it, AAI differed by ≤1 ULP — max 2.2e-16 in 4
  cells — from summation order alone).
- BJ-Desktop, two consecutive `-t 12` runs: byte-identical on every
  output. A `-t 1` run matched the `-t 12` runs on PA/PoCP/AAI,
  concatenated alignment and the FastTree tree; the final IQ-TREE
  tree differed only in one SH-aLRT support value (99.7 vs 99.9) —
  topology and all branch lengths identical. That residual is an
  IQ-TREE parallel-RELL artefact, not MMseqs jitter.
- Sort overhead: +0.09 s per 6-genome run measured on the real
  cascade outputs (~0.004% of runtime).
- Suites after both changes: VM .venv 103 passed / 6 skipped, VM env
  105 passed / 4 skipped, desktop env 109 passed.

## New canonical baseline — and its one boundary

Canonical 6-genome modern outcome (VM): **2,683 core families**;
PoCP headline (Sakai–MG1655) **0.9277546777546778**; PA sha256
`ee820b16…`, PoCP `b9d3c4f9…`, final tree `bb4950b0…`. This sits
0.5% below the Phase 4 baseline (2,697) — inside the spirit of the
old ±0.2% jitter band but below its observed range (2,690–2,700, a
four-sample estimate); the deterministic e-value-first hit ordering
legitimately lands on a different merge outcome than any jittered
run. That shift was expected and approved.

Boundary found during desktop verification: reproducibility holds
**per input-directory enumeration**. `Process_Genome_Files` assigns
genome IDs in unsorted `os.listdir` order, which differs between
filesystems (VM: alphabetical; BJ-Desktop: Sakai first), permuting
the protein-ID space and hence the clustering outcome (desktop
native order: 2,693 core families, PoCP headline 0.9268546186826037,
internally fully reproducible). Proof: a desktop run with the intake
enumeration sorted (driver-level experiment, no code change)
reproduced the VM canonical outputs byte-for-byte — PA, PoCP,
concatenated alignment, FastTree tree and final tree all identical,
AAI differing only by the deliberate ≤1-ULP summation-order fix.
Sorting the intake enumeration is the one-line follow-on that would
make GLIMPS byte-reproducible across machines; it changes genome-ID
assignment on machines whose enumeration is not already sorted, so
it is recorded here as a recommendation, not applied.

# Addendum 2 (2026-12-15): reassessment follow-ups applied

BJ's decision after the reassessment (PHASE6_REASSESSMENT.md):
"Push the reassessment and apply the recommended fixes." Applied,
each as its own commit with the suites run after it (BJ's standing
rule). Framing (BJ, 2026-12-15): GLIMPS is primarily built for
**25–150 taxa**; scaling recommendations are judged on speed in
that range, and small-N results are anchors, not the design point.

## Fixes applied

1. **Sorted genome intake** (reassessment rec 2). `Process_Genome_
   Files` now enumerates `sorted(os.listdir(...))`. This closes the
   boundary recorded in the addendum above: ID assignment is now a
   pure function of file names on every filesystem. Scale-neutral.
   New unit test pins the assignment against a mocked unsorted
   listdir. (Commit c57c20d.)
2. **Modern IQ-TREE model LG+G → LG+F+I+G4** (rec 8). ModelFinder
   winner on the test supermatrix (224 models; BIC 8,593,436 vs
   LG+G4 8,622,373; ΔBIC ≈ 28,900, mostly the +F frequencies).
   The fit gain grows with sites × taxa, i.e. with exactly the
   25–150 range; per-evaluation cost rises modestly (see the
   verification run below). Legacy does not use IQ-TREE.
   (Commit 9af21c6.)
3. **Modern engine drops the trimAl stage** (rec 4). "Trim" mode in
   the modern engine now concatenates the raw MAFFT alignments
   (`Use_Raw` flag on Concatenate/Insert_Filler; `Untrimmed` log
   branch). Trimming bought no supported split at -gt 0.5,
   -automated1 or -gt 0.9, cost a stage growing with families ×
   sites, and -gt 0.9 silently deleted a family outright. Scope
   note: rec 4 is unscoped in the reassessment, but this round's
   constraint was legacy-unchanged, so the drop is modern-only;
   the legacy Trim/Weight paths are byte-identical to before. The
   modern Polymorphic invariant-removal lived inside the trimming
   stage and goes with it. One cost moves downstream: the
   supermatrix grows ~4–5% (899,472 sites here vs ~863k trimmed),
   which IQ-TREE pays for. (Commit 6e0a01d.)

## FastTree drop: SCALE-GATED, HELD (rec 3 not applied)

Rec 3 itself was contingent on a ≥15-taxon confirmation. BJ's gate:
proceed only if IQ-TREE without a starting tree is not slower at
scale. The confirmation was attempted on the largest available
supermatrix — the VM 25-genome study set (25 taxa, 747,487 sites,
squarely in the target range) — and **could not be completed on
the dev VM**:

- The scale25 study never produced a FastTree tree (its tree stage
  was killed in Phase 6), so the starting tree had to be generated:
  FastTreeMP with the pipeline's exact flags took >54 min without
  finishing (attempt 1 killed by a VM restart at ~1,476 s in the
  ML-lengths phase; attempt 2 stopped at 3,264 s in ML-NNI round
  3 of 9 when the gate was called). The FastTree stage alone is a
  ~1–2 h VM cost at 25 taxa (desktop anchor: 948 s at 15 taxa).
- The no-start IQ-TREE arm (LG+F+I+G4, -B 1000, --alrt 1000) died
  ~1 min in during +I+G parameter optimisation, before any timing
  could be taken; with the starting tree ungenerated, the
  with-start arm could not run at all. Two full arms at this scale
  are multi-hour VM jobs each, across a VM that restarts every
  1–2 h.

Verdict: no evidence that no-start is not slower at 25–150 taxa,
so per the gate the drop is **held** — FastTreeMP stays in the
modern engine (and legacy, unchanged). The price of the hold is
bounded and known: the FastTree stage's superlinear cost stays in
the run. Revisit when the pair of arms can be run on hardware
that finishes them (e.g. the desktop at 12 threads), or with a
deliberately reduced bootstrap count for the comparison only.
Gate artefacts: `~/workspace/glimps-phase6/gate25/` (supermatrix,
driver, logs).

## What these fixes do and don't do at 25–150 taxa

- **IQ-TREE remains the dominant cost in the target range**
  (reassessment §3/§6) and none of these fixes changes that:
  at 25 taxa the tree stage is the run. Rec 6 stands as the open
  scaling item (price reduced bootstrap counts, `-bnni`, or a
  FastTree-only exploratory mode before any 50–100-genome work).
- The trimAl drop removes one families × sites stage entirely
  but hands ~4–5% more sites to IQ-TREE; net effect at scale is
  roughly neutral-to-positive on time and positive on data
  retention (no silent family loss).
- LG+F+I+G4 buys fit quality (ΔBIC ≈ 28,900 at 6 taxa; the gap
  grows with sites) at a per-evaluation cost increase visible in
  the 6-taxon run below (IQ-TREE 534.2 s pre-fix profile →
  1,942.44 s, confounded by the +4.2% untrimmed sites and VM
  contention; the honest reading is "materially slower per run at
  small N, in exchange for the model the data actually supports" —
  at 25–150 taxa the alternative is running the wrong model for
  hours, not minutes).
- The intake sort and determinism fix together make results
  reproducible by construction at any scale, which is the
  precondition for trusting any future at-scale comparison.

## Correctness standard (supersedes the Phase 6 gate)

Per reassessment rec 1, byte-equivalence to legacy/Phase 4 outputs
is **retired as the primary gate** for engine work. The standard
is now: (a) split-level agreement with the reference topology
(RF ≤ 2 on the test set, E. coli/Shigella complex declared
unresolved), (b) PA/PoCP/AAI agreement within stated tolerances,
(c) byte-identity only as an environment-fixed regression check.

## Verification run — new modern canonical baseline

Full modern-engine run, final code, VM, 6-genome Phase 4 reference
set, `--PAMatrix --POCP --AAI -t 4 --seed 42` (wall 3,678 s;
artefacts in `~/workspace/glimps-phase6/verify_final/`):

- **Core families: 2,683** — identical to the pre-fix canonical
  baseline (the VM's enumeration was already sorted, so the
  intake fix is a no-op here, as designed).
- **PoCP headline (Sakai–MG1655): 0.9277546777546778** —
  byte-identical to canonical. PA/PoCP matrices unchanged.
- **AAI:** max abs diff vs canonical 3.3e-15 (Sakai–Shigella) —
  within the ≤1e-12 tolerance; AAI is computed on the untrimmed
  alignments now, so exact agreement was not expected and the
  near-identity reflects how little -automated1 removed here.
- **Final tree: RF = 0 vs the pre-fix canonical tree** — all
  three splits identical ({Klebsiella,Yersinia}, {K,Y,Salmonella},
  {Sakai,Shigella}), supports 100/100 throughout. The model
  change moved branch lengths only, as the reassessment predicted.
- Supermatrix: 899,472 sites (untrimmed) vs ~863k trimmed.
- Stage times vs the pre-fix Phase 6 profile (same VM, -t 4):
  family ID 210.97 s (profile 208.1), MAFFT 1,031.08 s (978.3),
  FastTreeMP 480.1 s (serial FastTree was 543.9; the MP switch
  predates this round), IQ-TREE 1,942.44 s (534.2 — LG+F+I+G4
  plus +4.2% sites; see the caveat above), total pipeline
  3,676.09 s (2,285.5 — the delta is the IQ-TREE model cost).
- Suites on final code: venv 106 passed / 6 skipped; micromamba
  env 108 passed / 4 skipped (baseline 103/6 and 105/4; +3 tests:
  sorted intake, raw concatenation, untrimmed log branch).

# Addendum 3 (2026-12-16): seven verified bug fixes

An external code review (Claude) raised seven claims against the
branch; each was verified against the code with reproductions
before fixing (verification artefacts:
`~/workspace/glimps-phase6/claude_verify/`). BJ's decisions of
2026-12-16: fix claims 1–7, merge fix in both engines, with the
merge predicate in Claude's disjoint-completion form. Regression
tests: `tests/test_bugfix_claims.py` (25 tests).

1. **Merge predicate (both engines, RESULTS-CHANGING).** The rule
   `combined distinct-genome count < Genome_Num` refused every
   family-completing merge, silently costing divergent genomes core
   families that were still reported as core (simulation: 18/60
   families lost at ~63% identity, 60/60 at ~50%, both engines).
   Now `_Merge_Allowed`: combined < total, or combined == total
   with disjoint genome sets. Priced in replay of the canonical
   run (control reproduced 2,683 exactly): disjoint variant
   2,680 core / 732 five-of-six families; plain `<= total` 2,719 /
   805 (not adopted — 332 of its 578 boundary admissions had
   overlapping genome sets); baseline 2,683 / 1,015.
2. **Tree-tool exit codes (IQ-TREE both stages, FastTree, RAxML)**
   are checked, and the modern stage verifies the final tree
   carries SH-aLRT/UFBoot labels — IQ-TREE writes its treefile
   before the support analyses, so an interrupted run previously
   produced a "successful" supportless final tree.
3. **GUI** configurations (no Phase 4 fields) fall back to the
   CLI's `mmseqs`/`iqtree2` defaults instead of empty tool paths.
4. **MAFFT failures are fatal** and name the failed family files
   (previously logged only — partial failure silently dropped
   families from the supermatrix).
5. **AAI (RESULTS-CHANGING):** paralog pairs are skipped and the
   best-matching cross-genome pair represents a family (previously
   a paralog value could overwrite the cross-genome value — the
   Phase 6 legacy-semantics preservation, reversed by BJ's
   decision).
6. **PA matrix labels (RESULTS-CHANGING for file correspondence):**
   filter drops are blanked, not deleted, so PA row N matches file
   N. Row contents and PoCP values are unchanged.
7. **`-d` comparison is epsilon-tolerant** (25 × 0.56 =
   14.000000000000002 no longer excludes a 14-of-25 family).

Not touched (BJ's scope): engine-blind dependency demands (8a),
the PoCP denominator definition (8b, a methods question), and the
output-directory wipe on re-run (8c). Also flagged, untouched: the
`-d` expression counts proteins, not distinct genomes.

## Verification run — post-bugfix modern baseline

Full modern-engine run, fixed code, VM, 6-genome Phase 4 reference
set, `--PAMatrix --POCP --AAI -t 4 --seed 42` (artefacts in
`~/workspace/glimps-phase6/verify_bugfix/`; the first attempt was
killed by a VM restart during IQ-TREE stage 2 — its harvested
numbers agree with the completed relaunch, wall 1,897 s):

- **Core families: 2,679** (was 2,683). The replay predicted 2,680
  for the disjoint variant; the −1 is round-2 feedback — round 1's
  new merges change round 2's search inputs, which the replay
  (reusing preserved round-2 hits) cannot model.
- **PoCP headline (Sakai–MG1655): 0.9277546777546778** —
  byte-identical to canonical, as designed (fix 6 preserves PoCP;
  the headline pair's shared-family count is merge-insensitive).
  Other cells moved with the family set (e.g. MG1655–Yersinia
  0.6749 → 0.7248 — the divergent genome regaining families).
- **Supermatrix: 908,521 sites** (was 899,472; +9,049 from
  completed families contributing real sequence).
- **AAI:** all off-diagonal pairs moved (fixes 1+5); max abs diff
  0.0316 (Shigella–Yersinia).
- **Final tree: RF = 2 vs the previous canonical tree.** The two
  deep splits ({Klebsiella,Yersinia}, {K,Y,Salmonella}) are
  unchanged at 100/100; the changed split is inside the
  E. coli/Shigella complex (old: {Sakai,Shigella} at 100/100; new:
  the complex sits near-polytomy with {MG1655,Shigella} at
  92.6/93) — the complex the Phase 6 reassessment already
  identified as contested. All internal labels two-field.
- Suites on final code: venv 144 passed / 6 skipped; micromamba
  env 146 passed / 4 skipped (baselines 119/6 and 121/4; +25
  bugfix regression tests).

# Addendum 4 (2026-12-17): second external review round adopted

BJ's decision (2026-12-17): adopt all four commits of the second
review patch (`glimps_review_fixes_2026-12-17.patch`, written against
3a78930), with the PoCP change's concatenated all-genome search **as
written** (the per-pair alternative was considered and not chosen),
plus the one-line `_Merge_Record` label fix found during verification.
Applied on top of afb7f84 (the RAxML-sanitisation fix). Commits 1, 2
and 4 applied cleanly; commit 3 met README context drift only — the
RAxML fix had added a sentence to the RAxML bullet that the patch's
context predated. Resolved by keeping the current RAxML bullet
(sanitisation sentence intact) and replacing the PoCP bullet with the
patch's text; every other file in commit 3 applied cleanly.

The four changes:

1. **IQ-TREE checkpoint resume.** `--resume` no longer deletes the
   tree stage's work: stage 1 and stage 2 have their own markers, a
   finished stage 1 is reused (alpha/seed/command from its marker),
   an interrupted stage 2 is continued from `IQTree.ckp.gz` by
   rerunning IQ-TREE without `-redo`, a stage rerun invalidates every
   later stage's marker, concordance is its own stage, and the
   manifest records advisory tool fingerprints (path/size/mtime).
2. **Likelihood site concordance.** sCF is computed with `--scfl 100`
   under the tree stage's model (IQ-TREE's recommended method; it
   warns against the parsimony `--scf` shipped in Phase 7) and merged
   with gCF by bipartition into four-field labels
   SH-aLRT/UFBoot/gCF/sCF. Results-changing for `--Concordance` only.
3. **PoCP by Qin et al.'s search criteria.** Conservation is decided
   by an all-against-all MMseqs2 search (in place of Qin's BLASTP)
   with Qin's thresholds — e-value < 1e-5, identity > 40%, > 50% of
   the query aligned, re-checked strictly in code — instead of by
   family membership, which missed 40–60%-identity homologs and made
   a pair's value depend on the other genomes in the run. Totals are
   the full proteome counts. `--POCP` requires MMseqs2 in both
   engines. Results-changing for the PoCP matrix in both engines.
4. **Merge audit log.** Every accepted modern-engine merge is logged
   to `Logs/MMseqs_Merges.tsv` with the admitting rule and the
   representatives' identity/coverage; diagnostic only. The label
   fix: `_Merge_Record` now classifies "completion" by disjointness
   and union size — the same quantities `_Merge_Allowed` uses —
   instead of the sum of set sizes, which mislabelled overlapping
   pairs whose sizes summed to the total.

Verification verdicts (independent check of the patch before
adoption): the claimed problems were real in each case (the shipped
`--resume` discarded the multi-hour support search; IQ-TREE itself
warns against `--scf`; Qin et al. 2014's text specifies a search
criterion, not family membership); the patch's new tests fail on the
unpatched code and pass on the patched code. The brief's suite
totals were ~4 short in every configuration; the reconciled counts
are below.

Suites on the adopted code: venv **204 passed / 9 skipped**,
micromamba env **209 passed / 4 skipped** (baselines at afb7f84:
180/9 and 185/4; +21 patch tests, +3 label-fix tests in each). One
env-suite run failed 4 real-tool tests before these counts were
recorded: the VM's /tmp tmpfs was full (leftover verification
scratch), so MAFFT could not write temp files. After clearing /tmp
the full env suite passed as above; the failures were environmental,
not code.

Canonical re-verification (VM, modern engine, 6-genome Phase 4
reference set, `--PAMatrix --POCP --AAI --Concordance -t 4
--seed 42`; artefacts in `~/workspace/glimps-phase6/verify_review2/`):

- **Core families: 2,679 — unchanged.** The supermatrix is
  byte-identical to the Phase 7 verification run (md5
  77ea30b3b9536a73fa9ee2faeb232483), as are `PA_Matrix.tsv` and
  `AAI_Matrix.tsv`.
- **PoCP headline re-pinned: Sakai–MG1655 = 0.8068746694870439**
  under Qin's search criteria, superseding 0.8076150185087255
  (family-membership method). Max cell change across the matrix:
  0.0142 (Sakai–Klebsiella). The moves are small on this
  closely-related set, where families miss few 40–60% homologs.
- **Kill-and-resume, verified end to end.** The run was SIGKILLed
  during IQ-TREE stage 2 (checkpoint live at 10,664 bytes, no
  stage-2/tree markers). The `--resume` relaunch skipped all four
  completed stages, logged "IQ-TREE stage 1 already complete
  (resume); skipping." and "Continuing IQ-TREE stage 2 from its
  checkpoint (resume)...", left the stage 1 treefile byte-identical
  (md5 4e30709e0f812bf7d8cd06b38e716a50 before and after), ran
  stage 2 without `-redo`, and IQ-TREE's own log records
  "CHECKPOINT: Resuming analysis from …/IQTree.ckp.gz". The
  resulting `Final_Tree.nwk` is **byte-identical to the
  uninterrupted Phase 7 verification tree** — the reviewer's
  checkpoint-fidelity claim, previously resting on their evidence
  alone, is now verified.
- **`--Concordance` fails at canonical scale — latent Phase 7 bug,
  not a regression from this patch.** The `--gcf` call aborts with
  `ERROR: Taxon not found in full tree: __root__`: 10 of the 2,679
  FastTreeMP gene trees have a degree-2 (bifurcating) root —
  near-star families rooted onto a single outlier — and IQ-TREE
  2.3.6 treats those as rooted trees, which its concordance code
  cannot reconcile with the unrooted species tree. The `--gcf`
  invocation and the gene-tree building are unchanged in kind from
  Phase 7 (the pre-patch command differs only in the dropped
  `--scf`), so the pre-patch code fails identically on this set;
  Phase 7's verification used a 3-family synthetic set and never
  produced a degree-2 root. Commit 2's own machinery was verified
  separately, without code changes: with the 10 rooted trees
  withheld from a diagnostic copy of the gene-trees file, the gCF
  call succeeds, `_Concordance_Model` recovers `LG+F+G4{0.4103}`,
  the `--scfl` call succeeds, and `_Merge_Concordance_Trees`
  produces four-field labels with numeric gCF/sCF on every branch
  (100/100/71.5/54.4, 100/100/96.5/49.7, 93.7/89/28.3/41.8;
  artefacts in `verify_review2/concordance_diag/`). The sole
  blocker is the rooted gene trees entering `--gcf`. A fix —
  e.g. unrooting gene trees (collapsing the degree-2 root into a
  trifurcation) when they are written — is BJ's decision; none is
  applied here. Until then, `--Concordance` cannot complete on
  this dataset, though the tree stage itself completes and the
  concordance failure no longer discards it.


# Addendum 5 (2026-12-17): concordance gene-tree unrooting fix

BJ's instruction (2026-12-17): "Push now, and fix the concordance
gene-tree rooting too." The round-2 adoption (Addendum 4) was
pushed first — remote head `393f3ca` on `python3-port` (all 10
files read back byte-identical) — then the fix below was applied
on top.

**The fix.** `Run_Concordance` writes the pooled gene-trees file
(`Concordance_Gene_Trees.nwk`, the file the `--gcf` call consumes)
through a new helper, `_Unroot_Gene_Tree`. A tree whose root has
exactly two children (a degree-2 root) is rewritten as the
unrooted trifurcation it represents: one child subtree is promoted
to root and the other is re-attached to it on an edge whose length
is the SUM of the two dissolved edges, so every pairwise distance
between taxa is preserved. Every other tree is written
byte-identical; the per-family files under
`Concordance_Gene_Trees/` stay exactly as FastTreeMP wrote them,
and `Final_Tree.nwk` is untouched.

**Evidence for the shape and the label rule.** Inspected all 2,679
canonical per-family trees: exactly 10 have degree-2 roots, all of
the form `((subtree):L, outlier:L);` (FastTreeMP splits the root
edge evenly between a near-star subtree and a single outlier; one
of the 10 joins two subtrees). Because the gene trees are built
with `FastTreeMP -nosupport`, **no tree carries an internal-node
label** (0 of 2,679) and none has a root suffix — so no label
handling arises in practice. The rule implemented for a labelled
tree, stated in the helper's docstring: the promoted child's node
label is dropped with its dissolved edge (an unrooted root carries
no label), the re-attached child keeps its label, and any root
label/length after the closing paren is dropped (the root stem
lies on no path between two taxa, so no distance changes). A
missing edge length counts as 0 in the sum; when neither dissolved
edge has a length, the merged edge gets none. The sum is rounded
to 10 decimal places before printing (FastTreeMP prints at most
9, so this removes binary float noise without touching input
precision). A two-taxon tree is returned unchanged — it has no
trifurcation to rewrite to, and gene trees here always have
>= 4 taxa.

**Tests.** New `tests/test_concordance_unroot.py` (16 tests):
degree-2 roots with leaf/subtree and subtree/subtree children, the
leaf-first orientation, verbatim splicing of the promoted
subtree's children, the real Protein_Family_1452 tree, degree-3
roots and fully bifurcating trees unchanged byte-for-byte, the
label cases above, a root-suffix case, 3-taxon and 2-taxon
degenerates, absent root edge lengths (neither / one), non-tree
input, and an integration test in which `Run_Concordance` (stand-in
FastTree executable emitting the rooted near-star shape, real
IQ-TREE) completes with the pooled file unrooted and the
per-family file untouched. Suites: venv **219 passed / 10
skipped**, micromamba env **225 passed / 4 skipped** (baselines
204/9 and 209/4; the new file adds 15 pure tests plus the
integration test, which skips only where IQ-TREE is off PATH).

**Canonical end-to-end proof.** The `verify_review2` output
directory was copied to `~/workspace/glimps-phase6/verify_unroot/`
and rerun with `--resume` and the identical configuration (modern
engine, `--PAMatrix --POCP --AAI --Concordance -t 4 --seed 42`);
every earlier stage skipped from its marker and only the
concordance stage executed (131 s). The stage **completed**:
"Concordance factors computed from 2679 gene trees", with the run
logging "unrooted 10 gene tree(s)". The pooled file contains zero
degree-2 roots; exactly 10 of its lines are rewrites, each matched
to one rooted per-family tree (families 391, 487, 772, 1452, 1469,
1490, 1527, 1658, 1689, 1877 — the diagnosed set), and
`Final_Tree.nwk` is byte-identical to the pre-fix run (md5
fe04d5f98d05606aaa623b8602e8092a). `Concordance.cf.tree` carries
four-field SH-aLRT/UFBoot/gCF/sCF labels on every internal branch:

| Branch (split) | Label | Diagnostic (10 trees withheld) |
|---|---|---|
| Klebsiella+Yersinia | 100/100/71.2/54.4 | 100/100/71.5/54.4 |
| that clade + Salmonella | 100/100/96.1/49.7 | 100/100/96.5/49.7 |
| Sakai + that clade | 93.7/89/28.2/41.8 | 93.7/89/28.3/41.8 |

SH-aLRT, UFBoot and sCF are identical to the diagnostic run; gCF
moves by 0.1–0.4 points, exactly the effect of restoring the 10
previously withheld trees to the gCF denominators (2,679 instead
of 2,669 gene trees).


# Addendum 6 (2026-12-17): third external review round adopted

BJ's decisions: adoption approved before verification (2026-12-17
02:57 / 06:49); verification completed the same morning with all
five commits verified; BJ confirmed adoption on 2026-12-17 with
"adopt all five — no guard", i.e. the optional paralog chimera
guard suggested by verification was explicitly declined. The five
commits were applied as written (local 2bbc6e5, 812aab3, 6933688,
7bc27eb, 1516240), plus two documentation touches from the
verification report (local c409084): the paralog CHANGELOG/README
text now also discloses the known chimera failure mode, and the
Run_IQTree docstring's stage 1 line no longer shows the dropped
--alrt 1000.

**Commit 1 — stage 1 drops --alrt.** Stage 1's support labels were
stripped before stage 2 seeding and never reported. Verification
on the canonical supermatrix: identical log-likelihood, alpha and
label-stripped tree, stage 1 ~41% faster.

**Commit 2 — PoCP --gpu (modern engine, off by default).** The
Qin-criteria PoCP search can run on MMseqs2-GPU, falling back
loudly to the CPU search on failure. The CPU path is unchanged:
the canonical PoCP matrix is byte-identical to Addendum 4's.
**GPU toolchain caveat:** on BJ-Desktop the GPU path never
actually executes — the Bioconda MMseqs2 20.ae60e build ships no
CUDA kernels for the RTX 5070 Ti (Blackwell), so every GPU search
fails in the prefilter ("no kernel image is available") and the
fallback runs. This is a toolchain limitation, not a code defect
(the same limitation applies to the merge rounds' pre-existing
GPU mode), and it is why CPU-vs-GPU numerical equality of the
PoCP search remains unverified: no GPU result exists to compare
against. If a future MMseqs2 build adds Blackwell kernels, the
flag works as written.

**Commit 3 — MMseqs2 pinned to release 20 (20.ae60e)** in
environment.yml. Both the VM and desktop environments already ran
exactly that build, so the pin preserves the verified toolchain
rather than changing it.

**Commit 4 — paralog choice [RESULTS-CHANGING, both engines].**
_Keep_Best_Paralogs keeps, per genome, the copy with the highest
mean 3-mer Jaccard similarity to the other genomes' members
instead of the first-listed copy. Canonical impact (modern run
below): core families unchanged at 2,679; the kept copy changed
in 285 families; supermatrix 908,522 -> 907,850 sites (-672);
PA and PoCP matrices byte-identical; AAI shifts slightly upward
(Sakai-MG1655 0.9787 -> 0.9819, max cell change 0.0034).
Verification's coherence check: within-family coherence improved
in 209 of the 285 changed families and worsened in 21 — the
worsened cases are the disclosed chimera failure mode (mixed
paralogous subfamilies whose per-genome picks land in different
subfamilies), now stated in the CHANGELOG and README.

**Commit 5 — --No_UFBoot (modern engine, off by default).** Stage
2 becomes a fixed-tree SH-aLRT scoring (-te <stage 1 tree>
--alrt 1000) with no second search and no UFBoot, for large
trees where the support search dominates runtime. Combinations
with the legacy engine, --No_Tree and --Fast_Phylogeny are
refused; the flag is recorded in the run manifest and changing
it on --resume is refused. Under --Concordance the labels are
three-field SH-aLRT/gCF/sCF. -te holds the stage 1 topology
fixed; branch lengths are re-optimised on it.

**Suites.** venv 237 passed / 11 skipped, micromamba env
244 passed / 4 skipped — exactly the verification counts (the
two documentation touches change no test outcomes).

**Canonical re-verification (shipped tree).** Modern engine,
canonical 6-genome RefSeq set, --PAMatrix --POCP --AAI -t 4
--seed 42, output in ~/workspace/glimps-phase6/verify_round3_adopt/:
core families 2,679; supermatrix 907,850 sites; PA_Matrix.tsv and
PoCP_Matrix.tsv byte-identical to the Addendum 4 run (PoCP
headline Sakai-MG1655 = 0.8068746694870439); AAI_Matrix.tsv
Sakai-MG1655 = 0.9818742014251008 (max cell change 0.0034 vs the
pre-round-3 matrix).

## Addendum 7 — GUI rewrite adoption (2026-12-17)

Claude's GUI rewrite patch (2 commits, commissioned by BJ and
sequenced after review round 3) was verified claim-by-claim
(2026-12-17) and adopted as-is. Applied with
`git am --keep-cr` onto `dc58f1b` (the old `glimps/ui.py` had
CRLF line endings; the only application warning was the
expected quoted-CRLF notice, no hand-repair).

**Commit 1 — `-d` accepts every proportion; `build_parser()`.**
The `-d` choices list was built as float products
(`x * 0.01`), and ten of the 101 values did not equal their own
parsed text, so argparse rejected them outright: **0.35, 0.41,
0.47, 0.57, 0.69, 0.70, 0.82, 0.83, 0.94, 0.95**.
`check_proportion` now validates any number in [0, 1].
`build_parser()` returns the parser and `check_arguments()`
uses it, giving the CLI and GUI one source for defaults,
choices and option names; CLI behaviour is otherwise identical
(the only `--help` difference is the corrected `-t` text, which
previously repeated the `-d` proportion text). All ten values
verified parsing on the shipped tree.

**Commit 2 — GUI rewrite.** New `glimps/gui_model.py` holds
everything testable without a display: the form is generated
from `build_parser()`, `PAGES` adds only page/section/label/help
and applicability rules mirroring `Core_Pipeline`'s refusals,
plus validation, saved settings, stage detection and a
subprocess runner that launches the CLI in its own process
group (Cancel terminates the whole group). `glimps/ui.py` only
draws widgets (Theme, one row class per field kind, App; `GUI`
kept as an alias, `glimps-gui` console launcher added). Every
CLI option is exposed — engine, `--resume`, `--Concordance`,
`--No_UFBoot`, `--gpu`, `--seed`, Weight filtering, MMseqs2 and
IQ-TREE paths newly included; inapplicable options are greyed
out with the reason and never passed. The Tools page calls
`Required_Tools` directly (verified in agreement with the
pipeline on 14/14 configurations). `tests/test_ui.py` carries
123 tests including a form-coverage test proven by mutation to
fail when a CLI option is missing from the form; a cancelled
run leaves zero live or zombie processes. Old-GUI bugs fixed
en route: the eight-legacy-tool startup refusal, the results
folder never opening on Linux (`'linux2'` check), swallowed
errors, and `--Polymorphic` offered where the pipeline ignores
it (now legacy-Trim only).

**Suites (patched tree).** Baselines at `dc58f1b`: venv
237 passed / 11 skipped, env 244 / 4, 248 tests collected.
Patched: 471 collected — venv headless 458 passed / 13 skipped,
venv under xvfb 461 / 10, micromamba env headless 465 / 6,
env under xvfb 468 / 3 — exactly the verification counts in
all four configurations.

**Smoke checks (shipped tree).** `--help` shows the corrected
`-t` text; `-d 0.70` (and all ten formerly rejected values)
parses; the `glimps-gui` entry point (`glimps.ui:main`)
resolves.

**Outstanding (BJ only, unverified by design).** The GUI has
been exercised only on Linux (headless and under Xvfb). BJ
still needs to open it once on Windows — appearance and the
Cancel path (`taskkill /T`) there have never been run.

## Addendum 8 — Legacy SH-like supports fix (2026-12-18)

An external review of the 50-taxa scaling memo (LEGACY_SCALING_
COMPARISON.md) found that legacy `Final_Tree.nwk` files carried
no support values at all. **Bug:** `raxmlHPC -f J` writes its
SH-like supports in square brackets after the branch lengths
(`(...):0.07[100]`). `Run_RAxML` parses that tree with DendroPy
to ladderize it, and DendroPy's Newick reader treats `[...]`
as comments — so whenever DendroPy was installed (it is in
`environment.yml`), every support was silently dropped on the
way to `Final_Tree.nwk`. Blast radius: only the legacy default
tree path (FastTree → RAxML `-f J`); without DendroPy the
fallback copies the raw `.SH` file and the supports survive in
bracket form. The FastTree and IQ-TREE pass-throughs write
plain node labels and were never affected.

**Fix:** `RAxML_Brackets_To_Labels` rewrites each bracketed
support to an internal-node label before the DendroPy parse —
`(...):0.07[100]` → `(...)100:0.07`, the form IQ-TREE also
uses, which DendroPy keeps and writes. One commit (pipeline.py
+13/−1) plus `tests/test_raxml_support_labels.py`, whose input
is verbatim RAxML 8 `-f J` output; two of its three tests fail
on the unpatched tree, and the third documents the bug itself.

**Verification (2026-12-18, before adoption).** The conversion
was exercised on the scaling study's real `.SH` files, not
only the fixture: leg50's 47 bracketed supports → 47 labels,
leg15c's 12 → 12, multisets equal, all branch lengths
byte-preserved, root tails untouched, and a DendroPy round-trip
of the converted strings keeps every label. Both study final
trees were confirmed label-free pre-fix (0 internal labels,
0 brackets) against 47 and 12 bracketed supports in their
`.SH` files.

**Suites (patched tree).** venv headless 459 passed / 15
skipped (baseline 458/13 at the GUI adoption: +1 pass, +2
DendroPy skips — the repo `.venv` has no dendropy); micromamba
env headless 468 passed / 6 skipped (baseline 465/6: +3).

**Note on the scaling study artefacts.** The leg50 and leg15c
`Final_Tree.nwk` files collected in
`~/workspace/glimps-phase6/scaling50/` predate this fix and
contain no supports; their supports are in
`Data/Phylogenetic Trees/RAxML_fastTreeSH_Support.SH` in the
same run folders. Any legacy final tree produced with DendroPy
installed before 2026-12-18 is likewise support-free.

## Addendum 9 — Claude round 5: `--Max_Memory`, the memory estimate, and `scripts/compare_runs.py` (2026-12-18)

**Adopted:** Claude's two round-5 commits, cut against `51b65fb`
(the supports-fix head) and applied with `git am -3`. Zero
conflicts — not even in CHANGELOG, the one overlap BJ flagged;
the local tree was confirmed content-identical to that base for
every touched file before applying.

**`--Max_Memory` (modern engine, off by default).** Passes
IQ-TREE's `-mem` to stage 1, stage 2 and the sCF step; `-redo`
stays last in both stage commands, which the stage-2 checkpoint
continuation relies on (it drops the last element). Values are
validated by `check_memory_limit` (a number with an M or G
suffix, normalised to upper case; anything else is an argparse
error). Refused with the legacy engine, `--No_Tree` or
`--Fast_Phylogeny` — the GUI field ("IQ-TREE memory cap", text,
Performance page) mirrors exactly that scope via
`_modern_full_tree` and runs the same validator on form input.

**Memory estimate.** After stage 1, `Run_IQTree` prints stage
2's expected peak — 805 B × (taxa − 2) × distinct patterns,
parsed from the stage-1 log — against available memory
(Linux/WSL `MemAvailable`; macOS total RAM). Above 90% of
available it warns and suggests a cap of 75% of available.
Advisory only; it never blocks a run. Against mod50's real
stage-1 log (50 taxa, 356,462 patterns) the function returns
13,135.6 MiB vs the measured 13,137.2 MiB peak (0.01%).

**Manifest omission (design decision, tested).** `--Max_Memory`
is deliberately not a run-manifest field: the cap changes
speed, not results, so toggling it must not refuse a resume.
Tested 2026-12-18 (6 simulated genomes, seed 42): a capped run
interrupted mid-MAFFT resumed WITHOUT the flag completed
cleanly (exit 0, no mismatch refusal); a completed uncapped run
resumed WITH `--Max_Memory 200M` skipped every stage in under a
second; the two runs' `Final_Tree.nwk` are byte-identical.
Mechanism note: a stage-2 checkpoint continuation rebuilds its
command from the current invocation, so a continuation after
toggling the flag uses the new cap setting — results are
unaffected, as the identity check shows.

**`scripts/compare_runs.py`.** The six scaling-study checks as
a permanent repo tool, standard library only (argparse, os, re,
sys). Run on the collected mod50/leg50 and mod15c/leg15c
artefacts, its output matches the ad-hoc `scaling50_checks.py`
results of 2026-12-18 on every check at both sizes: stage 1 =
stage 2 (RF 0, ΔlogL −0.027 at 50 taxa, −0.002 at 15); stage 2
stopped at 101 iterations with zero UFBoot convergence notes;
IQ-TREE's own RAM 12,374 MB (stage 2, 50 taxa); supports 46/45/45
of 47 at 50 taxa and 12/12 at 15; legacy SH-like 47/47 and 12/12
from RAxML's own file; cross-engine RF 2 with the same differing
splits (the E. coli/Shigella-complex split at 50, the
Klebsiella-internal split at 15).

**Suites.** New tests: `tests/test_max_memory.py` (20 cases),
`tests/test_compare_runs.py` (2), `tests/test_ui.py` (+1) — 23
cases, reconciling exactly in every configuration against the
supports-fix baselines (the real-IQ-TREE cap test runs in the
micromamba env, skips in the repo `.venv`): venv headless
481/16, env headless 491/6, venv xvfb 484/13, env xvfb 494/3.
After patch 1 alone, env xvfb was 492/3. Claude's stated counts
(487 → 489 under xvfb with tools; 483 headless) come from his
environment and, as in rounds 2–3, differ from ours by a few
tests in both directions; every delta in our environment is
explained by the new files' case counts.

**Small-scale cap reproduction.** `Run_IQTree` on the 25-taxa ×
20,000-site testbed alignment (seed 42, VM env, 2 threads):
uncapped wall 1,354 s, IQ-TREE peak 239.9 MiB, logL
−221,014.9784; with `--Max_Memory 100M`, wall 1,954 s (1.44×),
peak 137.6 MiB (−43%), logL identical to four decimals and
`Final_Tree.nwk` byte-identical. The peak exceeds the nominal
100M cap — `-mem` budgets IQ-TREE's likelihood-vector store,
not total RSS — but the direction and mechanism of Claude's
simulated measurement (342 → 91 MB, 34 → 60 s, identical tree)
are reproduced; the magnitudes scale with cap tightness.

## Addendum 10 — Claude round 6, patches 0001–0002: `--Max_Memory` cap guidance and the fixed-tree memory-estimate rate (2026-12-19)

**Adopted:** Claude's round-6 commits 0001 and 0002, cut against
`19175ca` (the round-5 head) and applied with `git am`. Verified
in a throwaway copy before adoption; the adopted tree is
byte-identical to the verified state for every touched file.
Round 6's third commit (modern `--Fast_Phylogeny` runs as
`--No_UFBoot`) changes results and is **not** adopted here; it was
verified mechanically only and awaits BJ's sign-off.

**`--Max_Memory` cap guidance (0001, behaviour only).** Round 5's
measurements showed the peak runs above the cap (mod50nouf6g:
6,656 MiB under `-mem 6G`, ×1.083; VM testbed: 137.6 MiB under
100M), because `-mem` budgets IQ-TREE's likelihood-vector store,
not total RSS. `--help`, the GUI field note and the README now say
so: expect a peak about 8% above the cap, and set the cap to no
more than about 90% of the memory free for the run; a capped run's
log line adds the same warning. The new constant
`IQTREE_PEAK_OVER_CAP = 1.08` is used only in that printed text —
verified by inspection: the `-mem` value passed to IQ-TREE, the
estimate, and the warning's threshold (90% of available) and
suggested cap (75% of available) are all unchanged. +2 tests.

**Memory estimate on `--No_UFBoot` runs (0002, behaviour only).**
The 805 B rate prices in UFBoot's replicate storage, so on
mod50nouf it printed 13,135.6 MiB against a measured peak of
11,675.7 MiB (12.5% high). `Run_IQTree` now passes `No_UFBoot` to
`_Report_Memory_Estimate`, which uses a fixed-tree rate of
**716 B** (805 / 1.125) for those runs; the default stays 805 B.
Recomputed at adoption: 716 × 48 × 356,462 = 11,683.4 MiB vs the
11,675.7 MiB measured (0.07%); 805 B still gives 13,135.6 MiB vs
13,137.2 MiB measured for mod50. **The 716 B rate is calibrated
on that one run (mod50nouf) only** — the same single-run basis
Claude states in his brief; it should be re-checked against the
next `--No_UFBoot` run's printed estimate and measured peak. The
estimate's only consumers are the printed line and the advisory
warning, so nothing computed changes. +2 tests.

**Suites.** On the adopted tree: venv headless 485/16, env
headless 495/6, venv xvfb 488/13, env xvfb 498/3 — exactly +4
passed over the round-5 head (481/16, 491/6, 484/13, 494/3) in
every configuration, skips unchanged. The fully patched
throwaway (with the un-adopted 0003) scored exactly +7 more in
every configuration (492/16, 502/6, 495/13, 505/3), reconciling
0003's new test file against these numbers.

## Addendum 11 — Claude round 6, patch 0003: modern `--Fast_Phylogeny` runs as `--No_UFBoot` — RESULTS CHANGE, adopted on BJ's sign-off (2026-12-19)

**Adopted:** Claude's round-6 commit 0003, cut against `19175ca`
and applied with `git am`. This patch **changes results** and was
held out of the Addendum 10 adoption for that reason; BJ signed
off explicitly on 2026-12-19 ("Adopt 0003 and push everything").
It had been verified mechanically in a throwaway copy before the
sign-off; the adopted tree is byte-identical to the verified
state for every path the patch touches (9 paths, hash-checked).

**What changes.** Modern `--Fast_Phylogeny` no longer skips
IQ-TREE. Until now it reported the FastTree tree with FastTree's
SH-like supports; it now runs the two-stage machinery in its
fixed-tree form: `Core_Pipeline` rewrites the flags
(`No_UFBoot = True`, `Fast_Phylogeny = False`) before the refusal
checks and the manifest write, so the run does IQ-TREE stage 1
(`--fast`) and then stage 2 as `-te` on the label-stripped
stage-1 tree with `--alrt 1000` and no `-B` — exactly the
`--No_UFBoot` path (Addendum 7). The reported tree is therefore
the IQ-TREE stage-1 tree with SH-aLRT supports, not the FastTree
tree. As a consequence, `--No_UFBoot`, `--Max_Memory` and
`--Concordance` are now accepted alongside `--Fast_Phylogeny` on
the modern engine (they remain refused on legacy, by the existing
engine checks); the refusal messages now name only `--No_Tree`.
`Required_Tools` follows: a modern fast run requires IQ-TREE and
no longer requires FastTree, except that `--Concordance` still
needs FastTree for its gene trees. The GUI notes describe both
engines, and Skip UFBoot shows as on-with-Fast-phylogeny on
modern.

**Manifest migration effect.** A modern fast run now records
`fast_phylogeny` as `"iqtree-no-ufboot"` in the resume manifest
(the `no_ufboot` field still records the flag as passed). A
modern fast run interrupted *before* this change therefore
cannot be resumed after it: `--resume` refuses with "manifest
mismatch: fast_phylogeny" and the run must start fresh, rather
than being silently finished with a different tree method. Runs
interrupted after the change resume normally. Legacy (`true`)
and flag-off (`false`) manifest values are unchanged, so their
resumes are unaffected.

**Legacy is unchanged** — no hunk touches the legacy tree-stage
code, and its behaviour (FastTree tree, no RAxML) is unchanged in
code, in tool requirements and in observed output.

**Verification evidence.** Mechanical verification in the
throwaway covered: the flag rewrite's position ahead of every
refusal check; the full refusal matrix (modern fast accepts the
three IQ-TREE options, legacy fast still refuses them); the
`Required_Tools` matrix; a simulated pre-change manifest
(`fast_phylogeny: true`) in a completed modern-fast directory,
whose `--resume` was refused with the mismatch above (exit 1);
and the new tests failing on the unpatched tree. Real-tools
end-to-end on the 4-genome synthetic set (VM micromamba env;
MMseqs2 20.ae60e where Claude used 18-8cc5c — IQ-TREE is 2.3.6
in both and the difference affected none of these comparisons):
modern `--Fast_Phylogeny` with a nonexistent `--fasttree` path
completed, logging stage 1 `--fast` then stage 2 `-te ... --alrt
1000` with no `-B`, and `Final_Tree.nwk` carrying the SH-aLRT
value; modern fast + `--No_UFBoot --Max_Memory 200M
--Concordance` was accepted, printed the cap line, produced
concordance output, and gave the same `Final_Tree.nwk`; legacy
fast still built the FastTree tree with RAxML neither installed
nor required. The evidence behind the change itself is the
scaling work: the stage-1 tree equalled the full-search tree at
15, 25 and 50 taxa (RF 0 each time), and the fixed-tree stage is
the already-adopted `--No_UFBoot` machinery (mod50nouf: RF 0,
ΔlogL ≈ 0.000 against the default run). What has not been run
anywhere, by Claude or here, is a 25+-genome end-to-end
modern-fast run with real data under the new path. The brief
describes the new test file as 8 cases; as it stands,
`tests/test_fast_phylogeny_modern.py` contains **7 test items**
(5 test functions, one of them parametrized ×3) — the count is
recorded as it stands; the substance is fully covered. Four
existing assertions were updated, exactly the ones the brief
lists.

**Suites.** On the adopted tree (0001+0002+0003): venv headless
492/16, env headless 502/6, venv xvfb 495/13, env xvfb 505/3 —
exactly the fully-patched throwaway's numbers, and exactly +7
passed over the Addendum 10 tree in every configuration, skips
unchanged.
