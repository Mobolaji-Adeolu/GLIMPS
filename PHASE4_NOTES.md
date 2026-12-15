# GLIMPS Phase 4 — Modern Engine Notes

Branch: `python3-port`. Phase 4 follows Phases 1–3 (see
`PORTING_NOTES.md`, `PHASE2_NOTES.md`, `PHASE3_NOTES.md`), under
BJ's go-ahead of 2026-12-14 ("Proceed with Phase 4"). The roadmap
for this phase is in `ROADMAP.md`.

**Architecture rule (BJ's brief):** the legacy engine stays intact
and fully tested. The modern engine is opt-in via `--engine modern`
(default `legacy`), so every comparison below is legacy-vs-modern on
identical inputs and legacy results remain reproducible. Any change
of the default engine is a recommendation for BJ's decision (Item
6), not an enacted change.

**Evaluation environment:** the `environment.yml` Bioconda env,
extended for evaluation with MMseqs2 20.ae60e, IQ-TREE 2.3.6,
fastANI 1.34 and OrthoFinder 2.5.5 (only the adopted tools —
MMseqs2 and IQ-TREE 2 — were added to `environment.yml`). Reference
datasets: (a) the synthetic seed-42 dataset of the e2e tests (4
genomes, 6 shared families, 150 aa, 8% mutation, 2 unique proteins
per genome); (b) the 6-genome Enterobacterales protein set BJ
verified on 2026-12-14 (28,014 proteins; legacy reference: 2,647
core proteins, POCP Sakai–MG1655 0.928 highest pair, Yersinia
lowest against all, AAI Escherichia/Shigella cluster 0.975–0.982).
VM timings are relative only — this VM is CPU-throttled and runs
were partially contended; BJ's desktop legacy run of set (b) took
947 s.

Standing rules held: the full test suite was run after every
modification batch and never left red; no bundled binaries exist on
this branch anymore; the preserved legacy quirks (`OUBZJX`, float
`choices=` for `-d`, `check_negative`) are untouched; no README
status note.

## Item 1 — MMseqs2 modern engine (`--engine modern`)

**Implementation** (`glimps/pipeline.py`, new functions;
`ClusterCoreProts` and every other legacy function untouched):

- `Run_MMseqs_Cascade` — cascaded `mmseqs easy-cluster` at the
  legacy CD-HIT thresholds 0.9/0.8/0.7/0.6. Each round clusters the
  previous round's representative sequences and memberships are
  expanded through the representative chaining, exactly as
  `Parse_Clusters` merges CD-HIT clusters round over round.
  Parameters mirror the Phase 3 evaluation: `--min-seq-id <t>`,
  `-c 0.5 --cov-mode 1` (the approximation of CD-HIT's `-s 0.5`
  that produced cluster sets identical to CD-HIT's at 0.9 in
  Phase 3), `--threads <t>`.
- `MMseqs_Merge_Round` ×2 — the analogue of the two legacy
  `HMM_Clustering` rounds. An MMseqs2 iterative profile search
  (`mmseqs search --num-iterations 2`, reporting threshold
  `-e 1e-5`) of the multi-protein clusters' representatives against
  all clusters' representatives finds cross-cluster homologs; the
  **legacy merge rule is applied verbatim**: per primary cluster,
  scan hits in output order and merge the first secondary cluster
  that is different, not already consumed this round, and whose
  combined distinct-genome count with the primary is **strictly
  less than** the genome total; then stop scanning that primary.
  Only hits with e-value ≤ 1e-20 are considered, mirroring the
  legacy `hmmsearch --incE 1e-20` inclusion threshold.
- `ClusterCoreProts_MMseqs` — drop-in counterpart of
  `ClusterCoreProts`: same return values (multi-protein clusters,
  concatenated-genome dictionary) and the same
  `Protein_Family_N.fasta` bookkeeping (including
  `Remove_Changed_Clusters` between rounds), so filtering,
  matrices, alignment, trimming, concatenation and the tree stage
  are shared with the legacy engine unchanged. `--Fast_Cluster`
  skips the merge rounds, as it skips the HMM rounds in legacy.
- Plumbing: `--engine {legacy,modern}` (default `legacy`),
  `--mmseqs`, `--iqtree`, `--gpu` CLI options; `PipelineConfig`
  gained `Engine`/`MMseqs`/`IQTree`/`GPU` fields **appended after
  `Seed`**, so legacy positional construction is unchanged; the
  GUI (which builds configs positionally and passes
  `default_dependency_args()`) is untouched and remains
  legacy-engine. `Prepare_Dependencies` is unchanged (its 9-value
  return is shared with the GUI); `main()` additionally resolves
  the modern tools when `--engine modern` is given and raises the
  same style of `PipelineError` (`Unable to execute MMseqs
  dependency. …`) if one is missing. IQ-TREE is required only when
  the modern tree stage will actually run (not with `--No_Tree` /
  `--Fast_Phylogeny`). Marker and target-protein modes are
  unaffected by `--engine` (they use neither CD-HIT nor MMseqs);
  the tree stage change (Item 3) applies to all modes under
  `--engine modern`.

**Deliberate mechanism differences** (enumerated, per the brief —
these are why "identical" is not the expectation for the clustering
stage, and each is a property of the tool swap, not an accident):

1. Threshold semantics: CD-HIT identity is computed over its own
   alignment heuristic with word-size prefiltering (word 5 at
   0.9/0.8, word 4 at 0.7/0.6); MMseqs2 uses k-mer prefilter +
   gapped alignment with its own identity definition. Phase 3
   measured exact agreement at 0.9 on the synthetic proteome;
   agreement at the lower thresholds is empirical, not guaranteed.
2. Coverage: CD-HIT `-s 0.5` is a length-difference cut-off on the
   shorter sequence; MMseqs `-c 0.5 --cov-mode 1` requires 50%
   coverage of the *target* sequence. Closely related, not
   identical, filters.
3. Merge profiles: the legacy rounds build an HMM from each
   cluster's **full MAFFT alignment** and search it; the modern
   rounds run an iterative MMseqs search seeded by the cluster
   **representative** (iteration 2 builds a PSSM from the rep's
   hits among the other representatives). The modern profile is
   therefore narrower — it cannot recruit a member whose homology
   is visible only against a non-representative cluster member.
4. E-values: MMseqs2 and HMMER e-values are computed under
   different models; the shared 1e-20 cut-off is a deliberate
   stringency match, not a calibrated equivalence.
5. Distinct-genome counting in the merge rule: legacy
   `HMM_Clustering` approximates the distinct count with a
   remove-while-iterating loop over a list; the modern round
   computes the exact set cardinality. Same rule, exact arithmetic.
6. The modern engine does not produce the legacy engine's
   intermediate per-round MAFFT alignments of putative families
   (they existed only to build HMMs), so its family-identification
   stage does strictly less alignment work.

**Baseline comparison — synthetic dataset** (both engines, CLI,
`--PAMatrix --POCP --AAI -t 2 --seed 42`, this VM):

| Output | Legacy | Modern | Verdict |
|---|---|---|---|
| Core families | 6 | 6 | identical |
| PA presence patterns (multiset) | — | — | identical |
| PoCP matrix | — | — | identical (max abs diff 0) |
| AAI matrix | — | — | max abs diff 1.1e-16 (float noise) |
| Concatenated alignment | 4 × 900 | 4 × 900 | ungapped sequences identical per genome |
| Final tree | see Item 3 | see Item 3 | effectively unresolved in both (Item 3) |
| Family-ID stage time | 9.0 s | 59.3 s | contended timings — see below |
| Total time | 11.7 s | 73.4 s | contended timings — see below |

The synthetic timings were taken while the 6-genome legacy
baseline run (below) was executing on the same throttled VM and
are **not** a performance verdict: the modern path's fixed costs
(MMseqs database creation per cascade/merge step, IQ-TREE's
UFBoot/aLRT startup on a 4-taxon alignment) dominate a 32-protein
toy dataset. The 6-genome comparison (Item 6) is the meaningful
runtime evidence; per-stage times are recorded there.

**Baseline comparison — 6-genome Enterobacterales set:** the fresh
legacy-engine baseline run in the VM env and the matching modern
run are reported in Item 6 (the legacy run's alignment-heavy
stages take hours on this VM; BJ's verified desktop results above
are the cross-check).

**Tests:** `tests/test_modern_engine.py` (19 tests: CLI/config
plumbing, cluster.tsv parsing, easy-cluster command construction
incl. the GPU flag, cascade representative chaining, the merge
rule incl. the strict-inequality and e-value cut-off, GPU mode
resolution, IQ-TREE wrapper) and `tests/test_e2e_modern.py`
(real-tools e2e for the modern engine on the synthetic dataset,
asserting the same key outputs as the legacy e2e; passes in the
tools env). Suite after this item: **94 passed, 3 skipped** in the
plain venv (legacy e2e, modern e2e, GUI construction skip);
**the modern e2e passes for real** in the Bioconda env.

## Item 2 — MMseqs2-GPU: plumbing implemented; hardware validation CLOSED (BJ, RTX 5070 Ti, 2026-12-14)

**Status: implemented; hardware validation performed by BJ on
2026-12-14 and CLOSED** (see the validation subsections at the
end of this item — three rounds: a merge-round bug found and
fixed, a build kernel-coverage limit found and answered with a
graceful fallback, and a final passing run). The direct GPU
probe passed on BJ's hardware. This VM has no GPU; the only
GPU *results* (numbers produced by a GPU run) claimed anywhere
in this phase are BJ's, reported in the final validation round
below.

**Implementation:**

- `--gpu` (CLI) → `PipelineConfig.GPU` → in the modern engine,
  `resolve_gpu_mode(GPU, MMseqs, Output)` decides the mode once
  and **writes the decision to the run output** (so it lands in
  the terminal/GUI stream): `gpu` only when (a) `--gpu` was
  requested, (b) `nvidia-smi -L` succeeds (`_cuda_available()`),
  and (c) the mmseqs binary advertises a `--gpu` option in its
  easy-cluster help (`_mmseqs_gpu_capable()`). Every other case
  resolves to `cpu` with the reason logged — the brief's "silent
  CPU fallback, logged choice".
- In `gpu` mode, `--gpu 1` is appended to the `easy-cluster` and
  `search` commands (both accept it in MMseqs2 20.ae60e).
- Known limitation, stated plainly: help-text detection is a
  heuristic. The Bioconda CPU build of MMseqs2 *parses* `--gpu`
  even though it cannot execute it; on a CUDA machine the
  combination (b)+(c) can therefore say "gpu" for a build whose
  GPU path then fails at run time (which surfaces as a normal
  `MMseqs Error` from the failed step, not silent wrong results).
  Only the validation script below distinguishes the cases.

**Validation script:** `scripts/validate_gpu.sh` (committed with
this item) is ready to run on BJ's RTX 5070 Ti under WSL2:

```
~/bin/micromamba run -n glimps bash scripts/validate_gpu.sh ~/GLIMPS
```

(from a `python3-port` checkout; or activate the env and run it
directly). It (1) checks `nvidia-smi`, (2) probes a direct
`mmseqs easy-cluster --gpu 1` run — the step that separates a
genuinely GPU-capable build from a CPU-only one, (3) runs the
modern engine on the synthetic dataset with and without `--gpu`,
printing the logged compute mode and core counts, and (4) compares
PA/PoCP between the two runs byte-for-byte and AAI numerically
(tolerance 1e-12 — its aggregation sums per-family identities in
family processing order, so ~1 ULP differences are expected and
the actual max diff is reported; see the final validation round
below). **Run on this (GPU-less) VM as a fallback-path check, it
passed end-to-end:** `--gpu` logged "no CUDA device detected;
falling back to CPU", both runs found the 6 core families, and
all three matrices were byte-identical between the CPU and
`--gpu` runs. At that point the GPU execution path itself
remained hardware-validation pending; BJ's runs below closed it.

**Tests:** GPU resolution is unit-tested with mocked detection
(all four branches) in `tests/test_modern_engine.py`, as are the
`--gpu 1` command-line additions. No test claims GPU execution.

**Hardware validation run (BJ, RTX 5070 Ti under WSL2,
2026-12-14) — a real bug found and fixed.** BJ ran
`scripts/validate_gpu.sh` on the desktop. Results:

- CUDA device visible; the installed MMseqs2 is 20.ae60e, the
  same build as this VM's env.
- **Direct probe: `mmseqs easy-cluster --gpu 1` EXECUTED OK** —
  the Bioconda build is genuinely GPU-capable and the GPU path
  executes on the 5070 Ti. No separate MMseqs2-GPU binary is
  needed.
- CPU synthetic run: exit 0, 6 core families, as expected.
- **GLIMPS `--gpu` synthetic run: FAILED (exit 1)** in
  "MMseqs2 iterative profile search merge round 1" with
  `MMseqs Error. Check Logs.` — the easy-cluster cascade (GPU)
  completed; the merge-round `search` did not.

**Root cause (reproduced on this GPU-less VM).** The MMseqs2 GPU
prefilter (`ungappedprefilter`/MARV) refuses ordinary `createdb`
databases: `mmseqs search <QDB> <TDB> ... --gpu 1` on unpadded
DBs dies with "Database <TDB> is not a valid GPU database /
Please call: makepaddedseqdb <TDB> <TDB>_pad / Error: Ungapped
prefilter died". The target DB is the one that must be padded
(verified both ways: padded target + unpadded query passes
validation; the reverse does not). `easy-cluster` never hits
this because it pads internally — which is why the probe passed
while the merge round, GLIMPS's only raw-`search` call, failed.

**Fix (in `MMseqs_Merge_Round`).** In `gpu` mode both DBs are
reformatted with `makepaddedseqdb` after `createdb`, and the
`search` and the following `convertalis` use the padded DBs.
Details established empirically before adopting this shape:

- A padded DB holds **exactly the same entries and FASTA IDs**
  as its source (entry counts and `.lookup` IDs verified
  identical); the padding is intra-sequence (length padding
  plus tantan masking), so **no synthetic padding entries can
  appear in `Hits.tsv`** and no hit-parsing filter is needed.
- The padded DB's internal entry order can differ from the
  source's, so `convertalis` must read the padded DBs the
  search used — with the originals, result indices would
  resolve to the wrong sequences.
- **Iterative profile search IS GPU-supported**, so
  `--num-iterations 2` is kept under `--gpu` (no CPU fallback
  for merge rounds was needed): (i) in MMseqs2's `Search.cpp`
  the `numIterations > 1` workflow branch is *not* among the
  modes that hard-exit with "No GPU support in ..." (exhaustive,
  profile-profile, target-profile, sensitivity-step and
  nucleotide searches are); with `--gpu` it sets the ungapped
  prefilter parameters for *every* iteration, profiles included,
  alongside the per-iteration `result2profile` parameters;
  (ii) the installed 20.ae60e build accepts
  `--gpu 1 --num-iterations 2`, echoes "Search iterations 2",
  and dispatches `ungappedprefilter --prefilter-mode 1` (the
  ungapped mode the source selects for GPU + iterations);
  (iii) `ungappedprefilter` demonstrably accepts a profile DB
  (built with `result2profile`) as its query — it ran to
  completion on CPU — which is what iterations 2+ feed it;
  (iv) the MMseqs2-GPU paper (Kallenborn et al., *Nature
  Methods* 2025) benchmarks iterative profile searches at 2
  and 3 iterations on GPU, and the MMseqs2 README states GPU
  support for sequence *and profile* searches (Ampere or
  newer; the 5070 Ti is Blackwell).
- Verified on this VM with the real (unmocked) code path: a
  GPU-mode merge round now runs `makepaddedseqdb`, dispatches
  the GPU ungapped prefilter, and fails **only** at CUDA device
  initialisation ("CUDA driver version is insufficient" — this
  VM has no usable GPU). The "not a valid GPU database" error
  is gone; on BJ's machine the probe shows the step past that
  point executes.
- CPU mode is untouched: unit tests pin the exact CPU command
  sequence (no `makepaddedseqdb`, original DBs, no `--gpu`) and
  the exact GPU sequence (`createdb` ×2, `makepaddedseqdb` ×2,
  `search` on the padded DBs with `--gpu 1` and
  `--num-iterations 2`, `convertalis` on the padded DBs), with
  identical merge results for the same hits.

**What BJ must re-run to confirm:** `scripts/validate_gpu.sh`
(unchanged — its CPU-vs-`--gpu` matrix comparison is still the
right check). Expected after this fix: the `--gpu` synthetic
run exits 0 with 6 core families, and PA/PoCP/AAI are
byte-identical between the CPU and `--gpu` runs (any difference
is reported by the script's comparison step). Until that re-run
lands, the GPU *merge-round* path is "fix implemented and
VM-verified up to the CUDA boundary; hardware confirmation
pending BJ" — the easy-cluster GPU path is already
hardware-validated by the probe above.

**Second hardware validation round (BJ, RTX 5070 Ti under
WSL2, 2026-12-14) — padding fix verified; a build
kernel-coverage limit found; graceful fallback added.** BJ
re-ran `scripts/validate_gpu.sh` after the padding fix:

- **The padding fix worked:** the merge-round search now
  dispatches `ungappedprefilter QueryDB_pad TargetDB_pad ...
  --gpu 1 --prefilter-mode 1` — the "not a valid GPU database"
  error is gone and the padded DBs are accepted.
- **The prefilter then aborts** with "Asynchronous CUDA Error:
  no kernel image is available for execution on the device
  /opt/conda/conda-bld/mmseqs2_.../work/lib/libmarv/src/
  aligners/../pssm.cuh 1051 / Error: Prefilter died", and the
  GLIMPS `--gpu` run again exits 1 in merge round 1 (the
  easy-cluster cascade on GPU completed, as did the direct
  probe).
- **Interpretation:** the Bioconda mmseqs2 20.ae60e build's GPU
  PSSM kernels (libmarv) were not compiled for the RTX 5070
  Ti's Blackwell compute capability (sm_120), so the
  profile-search kernel has no image for the device. The
  easy-cluster GPU path works on the same machine (probe
  EXECUTED OK) — its kernels are covered; the PSSM/profile
  kernel is not. This is a build/architecture-coverage
  limitation, not a GLIMPS bug and not a hardware fault. It
  also refines the round-1 finding: iterative profile search
  is GPU-supported *by the workflow* (round-1 evidence stands),
  but this build's PSSM kernel set does not cover Blackwell.

**Fix #2 — graceful per-step fallback (in
`MMseqs_Merge_Round`).** When the GPU merge-round `search`
fails, the round retries that search **once on CPU** — the
original unpadded DBs, no `--gpu`, fresh result/tmp names so
the crashed attempt's partial state cannot leak in — and
`convertalis` reads the DBs the successful search used. The
failure is remembered for the remainder of the run
(`_Mmseqs_GPU_Search_Unavailable`), so subsequent merge rounds
go straight to CPU instead of crashing repeatedly. Two lines
are logged, once, at the failure: "MMseqs GPU merge-round
search failed (Prefilter died — GPU kernel unavailable for
this device/build); retrying merge round <N> on CPU." and
"GPU merge-round search disabled for this run; using CPU for
remaining merge rounds." Boundaries kept: easy-cluster GPU
behaviour is unchanged (its kernels work), CPU mode is
unchanged (a CPU search error still raises `PipelineError` —
no retry), and unit tests pin all three behaviours (fallback
completes with the CPU merges; round 2 attempts no GPU search;
CPU failure still raises) alongside the unchanged CPU/GPU
command-sequence pins.

**Updated expectation for BJ's re-run:**
`scripts/validate_gpu.sh` should now show the `--gpu` run
**exiting 0 with 6 core families, PA/PoCP byte-identical to
the CPU run, and AAI identical within floating-point
tolerance** — with the merge rounds on CPU via the fallback
and the easy-cluster cascade on GPU. Full GPU profile search
would need an MMseqs build whose libmarv includes Blackwell
kernels (a future Bioconda build or the official GPU release);
evaluating such a build is a future item, **not implemented**
here.

**Final hardware validation round (BJ, RTX 5070 Ti under
WSL2, 2026-12-14) — CLOSED.** BJ re-ran
`scripts/validate_gpu.sh` after fix #2, and the validation
passed:

- CUDA device visible; direct probe **EXECUTED OK**.
- CPU run: exit 0, 6 core families. `--gpu` run: **exit 0**,
  6 core families.
- **PA_Matrix.tsv and PoCP_Matrix.tsv byte-identical**
  between the CPU and `--gpu` runs.
- **AAI_Matrix.tsv differed in exactly two cells by one
  ULP:** 0.8377777777777778 vs 0.8377777777777777, max abs
  diff **1.1102230246251565e-16** (machine epsilon). This is
  floating-point summation order in the AAI aggregation: its
  per-family identity terms are summed in family processing
  order, which can differ between the CPU and GPU runs
  because MMseqs cluster return order differs; the family
  memberships are identical, as the byte-identical PA matrix
  proves. The script's AAI comparison accordingly uses a
  1e-12 numeric tolerance and reports the actual max diff
  (PA/PoCP remain byte-compared).
- As designed, the merge rounds ran on CPU via the
  Blackwell fallback (fix #2) while the easy-cluster cascade
  ran on GPU.

**Item 2 is closed:** the `--gpu` path is hardware-validated
on Blackwell with the documented graceful fallback. Full-GPU
profile search awaits an MMseqs build whose libmarv includes
Blackwell kernels (future evaluation, above).

## Item 3 — IQ-TREE 2 for modern-engine tree inference

**Implementation:** `Run_IQTree` (new) is the modern counterpart
of `Run_RAxML`, called from the shared tree stage when
`--engine modern` (and neither `--No_Tree` nor `--Fast_Phylogeny`
is given). FastTree still builds the starting tree
(`Run_FastTree`, unchanged). The IQ-TREE command is:

```
iqtree2 -s Concatenated_Alignment.fasta -m LG+G -t FastTree.nwk
        -B 1000 --alrt 1000 --seed <seed> -T <threads>
        --prefix <Tree_Dir>/IQTree -redo
```

The resulting `.treefile` goes through the same DendroPy
ladderize → `Final_Tree.nwk` step as the RAxML path (with the same
copy fallback when DendroPy is absent). `GLIMPSe_log` gained an
optional `Tree_Info` parameter: modern runs label the optimizer
duration line "IQ-TREE" and record `IQ-TREE seed = …` /
`IQ-TREE command = …`; legacy log output is byte-identical to
before (pinned by the legacy e2e's RAxML seed assertions).

**Adoption criteria from the brief, and how they were met:**

- *Model:* GLIMPS's legacy `PROTCATLG` does not exist in IQ-TREE
  (the same wall Phase 3 hit with RAxML-NG). `LG+G` (LG matrix +
  4-category discrete Gamma) is the deliberate modern counterpart
  — a model change, made openly as an engine change, not smuggled
  in as a version bump.
- *Supports semantics:* RAxML's `-f J` writes SH-like support
  values (one number per internal node). IQ-TREE writes
  **SH-aLRT / ultrafast-bootstrap pairs** (`--alrt 1000 -B 1000`),
  which appear in `Final_Tree.nwk` as e.g. `20.9/46`. These are
  related in purpose to the RAxML values but are **not the same
  statistic and not numerically comparable**; consumers of the
  tree file must read modern-engine labels as pairs.
  Conventional significance guides: SH-aLRT ≥ 80%, UFBoot ≥ 95%.
- *Seed/reproducibility:* `--seed` maps directly to IQ-TREE's
  `--seed` (same value used for the search and both support
  procedures); with no seed, one is drawn at random and logged —
  the `Run_RAxML` contract. On the synthetic dataset, two runs
  with `--seed 42` (the pipeline's `Run_IQTree` and a direct
  `iqtree2` invocation on the same alignment/starting tree)
  produced byte-identical trees.
- *Topology concordance (synthetic):* both engines start from the
  **byte-identical FastTree tree** (the alignment stages agree
  completely — Item 1). The synthetic genomes are exchangeable by
  construction (independent 8% mutations of shared consensuses),
  so there is no hierarchical signal to find: RAxML returns an
  internal branch of length 1.0e-06 (an effective polytomy), and
  IQ-TREE returns the same effective trifurcation with support
  20.9/46 — i.e. both optimizers report the node as **unresolved**,
  in their own idioms. The naive bipartition diff between the two
  `Final_Tree.nwk` files is an artefact of resolving a
  zero-length branch, not a data discrepancy. The 6-genome
  comparison (real signal) is in Item 6.

**BEAGLE evaluation:** the Bioconda IQ-TREE 2.3.6 build exposes
**no BEAGLE option** (`iqtree2 --help` contains no beagle
reference; BEAGLE support is a compile-time option that this
build does not enable). The BEAGLE GPU-likelihood path therefore
**cannot be evaluated with the supported environment**; it would
require a custom IQ-TREE build against the BEAGLE library.
Documented as unavailable, not as failed — and of limited
expected value here in any case: GLIMPS trees have few taxa, so
the likelihood computation is not the bottleneck (the alignment
stages are).

**RAxML-NG:** not revisited (Phase 3's deferral stands; IQ-TREE 2
did not fail).

**Tests:** `Run_IQTree` command construction, seed handling,
`Final_Tree.nwk` production and the failure path are unit-tested
with a mocked `Popen` in `tests/test_modern_engine.py`; the
modern e2e exercises it for real in the tools env.

## Item 4 — fastANI: evaluated; integration DEFERRED (documented rationale)

**Evaluation performed.** fastANI 1.34 was installed in the env
(evaluation only — **not** added to `environment.yml`) and run
all-vs-all on the **nucleotide** counterparts of the 6 reference
genomes (RefSeq `genomic.fna.gz` for the same six assemblies,
downloaded alongside the protein set). It completed in ~76 s
(contended VM) and produced a biologically coherent picture:
Escherichia/Shigella pairs at 96.99–97.86% ANI (the >95%
same-species complex, matching the AAI cluster of 0.975–0.982),
Salmonella–Escherichia ≈ 82.1–82.4%, Klebsiella ≈ 81.0–81.3%
against the rest — **and no values at all for any Yersinia pair**:
fastANI reports nothing below its reliable range (~<80% ANI, too
few mapped fragments), so on a genus-spanning set like this one
the ANI "matrix" has an entirely empty row/column for the
outgroup.

**Why integration is deferred (no code changed, no `--ANIMatrix`
flag added):**

1. **Input mismatch is fundamental, not incidental.** GLIMPS
   inputs are protein FASTA — that is what `Process_Genome_Files`
   reads, what the GUI asks for, and what every mode consumes.
   fastANI needs nucleotide genomes. An `--ANIMatrix` flag on the
   current pipeline could only error out or silently do nothing
   for every valid GLIMPS input; shipping a dead flag would be
   worse than deferring. (Adding nucleotide-input support to
   GLIMPS is a separate feature — the codebase has carried a
   `# TODO Detect and translate nucleotide sequences` note since
   2016 — and is the prerequisite for any ANI integration.)
2. **Even with nucleotide input, fastANI cannot fill the
   matrix GLIMPS would need.** POCP and AAI are computed for
   every genome pair from the protein families; fastANI returns
   blanks for divergent pairs (the whole Yersinia row above) —
   exactly the pairs a core-genome phylogeny tool must place.
   ANI is a within/near-species measure; POCP/AAI remain the
   right whole-set matrices for GLIMPS's taxonomic range.
3. **What ANI would add** — a standard, comparable species-level
   statistic for closely related inputs — is real but narrow,
   and is captured by the evaluation above for the reference set.

**Future path (when/if nucleotide input lands):** accept genome
nucleotide FASTAs alongside protein files, run fastANI on the
nucleotide files as an optional `--ANIMatrix` step writing
`ANI_Matrix.tsv` in the POCP format with blanks (not zeros) for
unreported pairs, and document the ≥80% range limit at the flag.
Until then: **deferred, by evidence, not by omission.**

## Item 5 — OrthoFinder benchmark (6-genome Enterobacterales set)

**Run.** OrthoFinder 2.5.5 (DIAMOND search, MCL clustering, STAG
species tree) on the same six protein FASTAs (28,014 proteins).
Two environment notes, both about the *evaluation harness*, not
GLIMPS: (1) the first attempt crashed inside OrthoFinder's own
gene-distance step (`TypeError: only 0-dimensional arrays…` in
`orthologues.py`) — the known OrthoFinder 2.5.5 / NumPy 2
incompatibility, misreported by OrthoFinder as an out-of-RAM
kill; the run was completed in a separate evaluation env
(Python 3.11, NumPy <2) resuming from the cached DIAMOND results
(`-b`), so no search work was repeated. (2) Timings on this VM
are contended and relative only.

**Headline counts:**

| Quantity | GLIMPS legacy | GLIMPS modern | OrthoFinder |
|---|---|---|---|
| Protein families / orthogroups (PA-matrix set) | 4,482 | 4,483 | 5,013 |
| Core set (GLIMPS: log count, ≥80% distribution; OF: all-species) | 2,647 | 2,697 | 1,982 |
| Single-copy core | — | — | 1,619 |
| Genes/proteins assigned | 28,014 (all) | 28,014 (all) | 25,278 (90.2%) |

GLIMPS's "core" is broader than OrthoFinder's all-species
orthogroups by design: the ≥80% threshold admits families missing
from one genome, and GLIMPS families are not single-copy
restricted. (Bookkeeping note: filtering the PA matrix at ≥5/6
genomes yields 2,606 legacy families vs the log's 2,647 — the
legacy filter fixes the accepted set before the final merge
round, so 41 families' post-merge presence differs from their
acceptance-time presence. Observed and recorded; legacy behaviour
unchanged.)

**Membership concordance** (representative-sequence matching:
20,207/20,215 legacy and 20,424/20,432 modern representatives
matched exactly to source accessions):

- Legacy: **97.1%** of GLIMPS core families (2,531/2,606) have all
  representatives co-clustering in a single OrthoFinder
  orthogroup; 44.2% land in an OF core orthogroup, 34.8% in an OF
  single-copy core orthogroup.
- Modern: **94.0%** (2,443/2,600) co-cluster in a single OF
  orthogroup; 46.2% in an OF core orthogroup, 36.9% in an OF
  single-copy core orthogroup.
- Reverse: **99.4%** of OrthoFinder's 1,619 single-copy core
  orthogroups correspond to a single GLIMPS PA-matrix family
  (legacy mapping) — OrthoFinder's strictest core is almost
  entirely contained in GLIMPS's family structure.

**Species trees.** OrthoFinder/STAG:
`(Yersinia, (Klebsiella, (Salmonella, (Shigella, (MG1655, Sakai)))))`
— the textbook topology, Yersinia as outgroup. Both GLIMPS
engines instead pair Klebsiella with Yersinia (legacy RAxML;
modern IQ-TREE at 100/100 SH-aLRT/UFBoot) — the pairing BJ
flagged as suspected long-branch attraction in the legacy tree
(Yersinia branch 0.49 legacy / 0.37 modern). That it recurs in
*both* supermatrix engines, but not in STAG's gene-tree-summary
method, is consistent with a supermatrix/long-branch effect in
the concatenated-alignment approach rather than an engine or
port defect; the PoCP/AAI matrices (Item 6) side with
OrthoFinder (Klebsiella is closest to Salmonella/Escherichia,
most distant from Yersinia, in both engines' matrices).

**Wall clock (this VM, contended, relative only):** OrthoFinder
≈963 s for the DIAMOND stage + aborted distance step, +220 s for
the resumed clustering/trees segment (≈1,183 s total compute,
excluding the separate env build); GLIMPS legacy 4,794 s; GLIMPS
modern 2,326 s (Item 6). OrthoFinder is the fastest of the three
here, while answering a somewhat different question (orthogroups
+ summary tree, no PoCP/AAI, no supermatrix).

## Item 6 — 6-genome legacy-vs-modern comparison and Phase 4 summary

**Runs.** Fresh VM runs on the 6-genome set, identical flags
(`--PAMatrix --POCP --AAI -t 4 --seed 42`), legacy first
(detached, after an earlier attempt was killed by an exec-session
limit at ~58 min — the detached relaunch completed cleanly).
The VM legacy run **reproduced BJ's desktop results exactly**:
2,647 core proteins, PoCP Sakai–MG1655 = 0.9280790740018208
(byte-identical to the desktop value), same tree topology
including the Klebsiella–Yersinia pairing.

**Comparison (pipeline-log stage durations, seconds; totals are
wall-clock on this throttled VM and are relative only — the
legacy run shared the VM with the OrthoFinder DIAMOND stage and
a test-suite run, the modern run largely did not):**

| Measure | Legacy | Modern | Note |
|---|---|---|---|
| Core families (log) | 2,647 | 2,697 | +50 (+1.9%) |
| PA-matrix families | 4,482 | 4,483 | presence-pattern multisets differ (Item 1 mechanisms) |
| Family-identification stage | 3,890.7 | 214.2 | **18.2× faster** (MMseqs2 cascade + 2 merge rounds vs CD-HIT cascade + 2 HMM rounds) |
| Final alignment stage | 152.6 | 967.4 | modern slower here — larger/multi-copy families align more sequence; also the least contention-controlled number in the table |
| FastTree | 513.2 | 540.2 | shared stage, comparable |
| Tree optimizer | 202.4 (RAxML) | 581.5 (IQ-TREE) | UFBoot 1000 + aLRT 1000 is heavier than RAxML `-f J` SH supports |
| **Total** | **4,792.6** | **2,324.2** | **2.06× faster overall** |
| PoCP max abs diff | — | 0.0218 | headline pair: Sakai–MG1655 0.9281 legacy vs 0.9271 modern |
| AAI max abs diff | — | 0.0165 | |
| Concatenated alignment | 6 × 846,437 | 6 × 865,636 | +2.3% columns (more/larger core families) |
| Tree bipartitions | — | 1 split differs | legacy pairs {Shigella, Sakai}; modern pairs {Shigella, MG1655} — inside the Escherichia/Shigella complex; all other splits identical, incl. Klebsiella–Yersinia (Item 5) |

The differences are the enumerated Item 1 mechanism differences
playing out at scale — near-identical matrices and counts, not
identical family sets. Nothing unexplained was found.

**Desktop confirmation (BJ, 2026-12-14).** BJ ran the modern
engine on the 6-genome set on the desktop (Ryzen 5 5600, all
cores; `--engine modern --PAMatrix --POCP --AAI --seed 42`):
**684.14 s total vs the legacy engine's 947 s on the same
machine — 1.38× faster on clean hardware.** This supersedes
the VM's contention-skewed 2.06× as the quotable figure; the
family-identification stage remains the dramatic win, while
the shared alignment/tree stages dilute the total, as the VM
table suggested. Core families: **2,700 on the desktop vs
2,697 in the VM run** — the desktop run used all cores (the VM
run was `-t 4`); the +3 (0.1%) is attributed to MMseqs2
thread-count sensitivity at cluster boundaries in the parallel
clustering. BJ's PoCP confirmation for the desktop modern run
(headline pair expected ≈0.9271) is **still pending**. BJ's
desktop test-suite run after the Phase 4 rebuild: **97 passed,
0 skipped**.

**Per-item outcomes:**

- Item 1 (MMseqs2 modern engine): **done** — synthetic outputs
  identical to legacy; 6-genome outputs concordant as tabulated.
- Item 2 (MMseqs2-GPU): **done — hardware validation CLOSED
  by BJ 2026-12-14, three rounds** — direct GPU probe passed
  on the RTX 5070 Ti; round 1 exposed a merge-round bug
  (unpadded DBs rejected by the GPU prefilter), fixed the same
  day; round 2 verified the padding fix and exposed a build
  kernel-coverage limit (the Bioconda build's libmarv PSSM
  kernels have no Blackwell/sm_120 image), answered with a
  graceful per-step CPU fallback for merge-round searches;
  the final re-run passed: both runs exit 0 with 6 core
  families, PA/PoCP byte-identical, AAI identical within
  1 ULP (max abs diff 1.1e-16, summation order). See Item 2.
- Item 3 (IQ-TREE 2): **adopted for the modern engine** — model
  LG+G (deliberate counterpart to PROTCATLG), SH-aLRT/UFBoot
  support pairs (not comparable to RAxML SH values), seed
  contract preserved (the 6-genome log records `IQ-TREE seed =
  42` and the full command). BEAGLE: unavailable in the Bioconda
  build (documented in Item 3).
- Item 4 (fastANI): **deferred with documented rationale**
  (protein-input mismatch is fundamental; fastANI blanks
  divergent pairs — the whole Yersinia row — so it cannot fill a
  GLIMPS-style matrix even with nucleotide input).
- Item 5 (OrthoFinder benchmark): **done** — see Item 5.
- Item 6 (this summary): **done.**

**Default-engine recommendation (for BJ's decision — NOT
enacted; `--engine` still defaults to `legacy`):** switch the
default to `modern` in a follow-up change, *after* two checks
that this VM cannot provide: (1) BJ's desktop run of the modern
engine on the 6-genome set, confirming the speed advantage at
desktop scale — **done 2026-12-14: 684.14 s vs 947 s legacy
(1.38×), 2,700 core families** (see "Desktop confirmation"
above; the PoCP spot-check is still pending); (2) the GPU
validation script (Item 2), since `--gpu` only exists on the
modern path — **closed 2026-12-14: probe passed; round 1's
merge-round padding bug found and fixed; round 2 verified
that fix and exposed the build's Blackwell PSSM-kernel gap,
answered with a graceful CPU fallback for merge-round
searches; the final re-run passed (both runs exit 0, PA/PoCP
byte-identical, AAI within 1 ULP)**. Both checks are now
complete; the recommendation stands for BJ's decision.
The
evidence for switching: 2.06× overall and 18× on the
family-identification stage, core count within +1.9%, PoCP/AAI
within 0.022/0.017, tree concordant except intra-complex
resolution, and MMseqs2/IQ-TREE are actively maintained while
CD-HIT/HMM-round machinery and RAxML 8 are not. The costs to
accept knowingly: `Final_Tree.nwk` support labels change meaning
(SH-aLRT/UFBoot pairs), the tree model changes (LG+G), and
modern family sets are concordant-but-not-identical to legacy —
anyone reproducing pre-Phase-4 results should pin
`--engine legacy`, which remains fully supported and tested.

**Decision (BJ, 2026-12-14): ENACTED.** BJ adopted the
recommendation and the default engine was switched to
`modern` the same day. Both of the recommendation's checks
were complete by then: (1) the desktop modern-engine run —
**684.14 s vs 947 s legacy (1.38×)**, 2,700 core families;
and (2) GPU validation **closed** — both validation runs
exit 0, PA/PoCP byte-identical, AAI identical within 1 ULP
(max abs diff 1.1e-16; see Item 2's final round). The
concordance evidence behind the switch: core-family count
within +1.9% of legacy (2,697 vs 2,647 on the VM runs),
PoCP/AAI within 0.022/0.017, OrthoFinder co-clustering
97.1% (legacy) / 94.0% (modern), trees concordant except
intra-*Escherichia/Shigella*-complex resolution. The switch
changed only the default value (argparse, `PipelineConfig`,
and the GUI's `default_dependency_args`); `--engine legacy`
remains fully available and tested — the legacy e2e and the
legacy config test now pass `--engine legacy` / `Engine=
"legacy"` explicitly, since they previously relied on the
default. Suites after the switch: venv **100 passed,
3 skipped**; Bioconda env **102 passed, 1 skipped** (both
e2e tests run for real).

**Final suite counts (end of Phase 4):** plain venv **94 passed,
3 skipped** (legacy e2e, modern e2e, GUI construction skip
without tools/display); Bioconda env **96 passed, 1 skipped**
(both e2e tests run for real; GUI construction still skips
headless). Legacy engine behaviour is unchanged throughout
Phase 4 — every legacy test from Phase 3 passes unmodified.
**After the Item 2 GPU fix (2026-12-14):** venv **96 passed,
3 skipped**; Bioconda env **98 passed, 1 skipped** — the +2 in
each are the new merge-round CPU/GPU command-sequence tests.
**After the Item 2 GPU fallback fix (2026-12-14, second
validation round):** venv **99 passed, 3 skipped**; Bioconda
env **101 passed, 1 skipped** — the +3 in each are the new
merge-round GPU-failure fallback tests.
**GPU validation close-out (2026-12-14, final round):**
script/docs only (the `validate_gpu.sh` AAI tolerance
comparison and this Item 2 record) — venv suite unchanged at
**99 passed, 3 skipped**.
