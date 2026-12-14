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

## Item 2 — MMseqs2-GPU: plumbing implemented, hardware validation pending BJ

**Status: implemented; NOT hardware-validated.** This VM has no
GPU, and no GPU result is claimed anywhere in this phase.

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
PA/PoCP/AAI between the two runs byte-for-byte. **Run on this
(GPU-less) VM as a fallback-path check, it passed end-to-end:**
`--gpu` logged "no CUDA device detected; falling back to CPU",
both runs found the 6 core families, and all three matrices were
byte-identical between the CPU and `--gpu` runs. The GPU
execution path itself remains **hardware validation pending BJ**.

**Tests:** GPU resolution is unit-tested with mocked detection
(all four branches) in `tests/test_modern_engine.py`, as are the
`--gpu 1` command-line additions. No test claims GPU execution.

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
