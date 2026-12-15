# Phase 6 Reassessment — assumptions, scaling, aggressive candidates

Written 2026-12-15 at BJ's direction ("thoroughly reassess all of
your work and assumptions"), after the FastTreeMP switch and the
MMseqs determinism fix landed (remote `91ef9f4` / `c1f2e25`, addendum
remote `b396029`). This document evaluates; it changes no pipeline
behaviour. Verdicts are retrospective where the changes are already
adopted.

Test data: the verified 6-genome RefSeq set (E. coli MG1655 + Sakai,
Salmonella LT2, Shigella flexneri 301, Yersinia pestis CO92,
Klebsiella pneumoniae HS11286) and nested 5/10/15-genome subsets of
the Phase 6 25-genome manifest. Reference phylogeny: the Phase 4
OrthoFinder species tree plus the published Enterobacterales
consensus (E. coli–Shigella complex, Salmonella sister to it,
Klebsiella and Yersinia successively deeper branches).

---

## 1. The topology question, settled properly

Phase 4 reported that both GLIMPS engines "pair Klebsiella–Yersinia"
while OrthoFinder recovered "the textbook topology". Recomputed
split-by-split (DendroPy, unrooted bipartitions), that framing is
**wrong**:

| tree | splits (of 3 possible) | RF vs OrthoFinder |
|---|---|---|
| OrthoFinder | {K,Y}, {K,Y,Salmonella}, {MG1655,Sakai} | — |
| legacy GLIMPS | {K,Y}, {K,Y,Salmonella}, {Sakai,Shigella} | 2 |
| modern GLIMPS (Phase 4, jittered) | {K,Y}, {K,Y,Salmonella}, {MG1655,Shigella} | 2 |
| modern GLIMPS (canonical, post-fix) | {K,Y}, {K,Y,Salmonella}, {Sakai,Shigella} | 2 |

- The {Klebsiella, Yersinia} split is present in **all four trees,
  including OrthoFinder's unrooted tree**. The Phase 4 contrast was
  an artefact of comparing a rooted rendering (OF) against unrooted
  ones (GLIMPS). There is no Klebsiella–Yersinia anomaly to explain,
  and the long-branch-attraction suspicion raised in Phase 4 was
  chasing a presentation artefact.
- Every method agrees on 2 of 3 splits. The only contested split is
  the internal arrangement of the E. coli/Shigella complex — and
  GLIMPS itself has produced all three possible resolutions across
  runs ({Sakai,Shigella} legacy + canonical modern, {MG1655,Shigella}
  in the jittered Phase 4 run and in IQ-TREE searches on the
  jittered supermatrix, {MG1655,Sakai} from OrthoFinder). At this
  taxon sampling the complex is effectively a polytomy: Shigella is
  phylogenetically inside E. coli, the internal branches are
  ~0.001–0.007 substitutions/site, and no pipeline variant tested
  (trimming stringency, aligner mode, starting tree) resolves it
  consistently. Any conclusion that depends on that split is not
  supported by this data, from any of these tools.

## 2. Assumption audit

| # | Assumption (where it came from) | Verdict | Evidence |
|---|---|---|---|
| 1 | Byte-equivalence to legacy/Phase 4 outputs is the correctness standard (Phases 1–4 gates) | **Wrong as the primary standard** | The "baseline" itself is not a fixed point: it depends on filesystem enumeration order (§4) and, pre-fix, on thread scheduling. A gate that certifies identity to an arbitrary sample from a distribution certifies nothing about correctness. It also froze 2016-era parameter choices in place (rows 2–5). Keep byte-identity as a *regression* check within a fixed environment; correctness must be anchored externally (topology vs published phylogeny, concordance vs independent tools, synthetic ground truth). |
| 2 | MMseqs thresholds should mimic CD-HIT's cascade (0.9/0.8/0.7/0.6 + merge rounds) | **Shaky** | Inherited, never chosen on merits. The cascade mimics CD-HIT's *greedy, order-dependent* clustering, including its failure modes. A single 0.6 step (§5) recovers a core within 0.4% of the cascade's at the clustering stage; what the cascade actually buys is distant-homolog recovery (~10% more shared families for the Yersinia pairs) — a real benefit, but one nobody priced until now. |
| 3 | MAFFT `--auto` is the right alignment strategy | **Holds, weakly examined** | `--auto` picks L-INS-i for small families and FFT-NS-2 for large ones — reasonable. But the choice was never validated for this data; §5 prices the pure FFT-NS-2 alternative. |
| 4 | FastTree is needed alongside IQ-TREE (starting tree + support tree) | **Wrong at small N, unproven at large N** | At 6 taxa IQ-TREE without a starting tree took 714.6 s vs 719.0 s with one and returned a topologically identical tree (§5). FastTree's remaining value is as a cheap sanity tree and as the legacy engine's RAxML stand-in — not as an IQ-TREE accelerator. At 15+ taxa the starting tree may matter more; untested. |
| 5 | trimAl `-automated1` is a safe default | **Shaky** | A heuristic chosen by the tool, never validated here. §5: stringency moves the supermatrix by −2%/+2%/+5% of sites and FastTree time by −22%/−10%/+3%, without moving any supported split. The setting is not load-bearing for topology, but it was luck, not knowledge. |
| 6 | The Klebsiella–Yersinia pairing is a GLIMPS error (Phase 4) | **Wrong** | §1: the split is in OrthoFinder's tree too; the claim was a rooting artefact. |
| 7 | Single-run VM timings (1.5 shared CPUs) support optimisation decisions | **Shaky** | Desktop repeats of identical runs spread 3% (totals) to 8% (MAFFT stage); the VM is noisier and ~3–8× slower per stage. Stage *rankings* survived (the big three stayed the big three), but Phase 6's fine-grained claims (e.g. "2×" micro-optimisations) are within shouting distance of the noise floor. |
| 8 | Thread-count jitter is benign (±0.2%) | **Wrong** | The jitter flipped even the headline topological split (Phase 4 modern tree vs canonical tree, §1) and moved the core count by ±0.5%. "Benign on average" hid "wrong on any given run". Now fixed; the fix's verification is in the PHASE6_NOTES addendum. |
| 9 | Input enumeration order is stable across machines (implicit everywhere) | **Wrong** | §4: `os.listdir` order permutes genome IDs, protein IDs and hence clustering outcomes between filesystems. Found only because desktop verification was run. |
| 10 | OrthoFinder is ground truth for validation | **Shaky** | OF is a corroborating method, not truth: its core definition differs (1,982 all-species orthogroups vs GLIMPS's 2,683 canonical core families) and its own tree disagrees with GLIMPS only on the polytomy-like split. Agreement on 2/3 splits + 94–97% family concordance is mutual corroboration, nothing stronger. |
| 11 | GPU MMseqs is equivalent and faster | **Holds with a caveat** | Outputs matched CPU to ≤1 ULP (AAI), but the GPU path silently needs CPU fallback for merge-round searches on Blackwell — "GPU-accelerated" is partial, and the fallback is load-bearing. |
| 12 | IQ-TREE results are thread-invariant given a fixed seed | **Mostly holds** | Topology and branch lengths were identical between `-T 1` and `-T 12`; one SH-aLRT value moved 99.7 vs 99.9 (parallel RELL reduction order). Benign, but it means "byte-identical final tree" is not an achievable acceptance test across thread counts — split/branch-length identity is. |

## 3. Scaling study (5/10/15 genomes, BJ-Desktop, `-t 12`, modern engine)

Nested subsets (first 5/10/15 of the Phase 6 manifest; protein totals
22,235 / 46,367 / 68,588). The 5-genome run was repeated: totals
400.1 vs 412.4 s (3.1% spread), core count identical (2,958) —
post-fix determinism holds at other dataset sizes too.

| stage (s) | 5 genomes | 10 genomes | 15 genomes |
|---|---|---|---|
| family ID (MMseqs cascade+merge+core) | 67.0 | 108.5 | 121.1 |
| MAFFT alignment | 181.2 | 286.1 | 304.6 |
| AAI | 1.0 | 1.4 | 2.0 |
| trim + filler + concat | 5.5 | 6.0 | 7.9 |
| FastTree (MP) | 151.5 | 469.2 | 948.1 |
| IQ-TREE | 34.5 | 902.5 | 2,478.7 |
| **total wall** | **406** | **1,718** | **3,798** |
| core families | 2,958 | 2,549 | 2,396 |
| peak RSS (children) | 2.2 GB | 3.1 GB | 4.1 GB |

Reading:

- **The tree stages take over.** At 5 genomes MAFFT+FastTree are 82%
  of the run; at 15 genomes IQ-TREE+FastTree are 90%. IQ-TREE grew
  ×26 from 5→10 taxa and ×2.7 from 10→15 (segment power-law
  exponents 4.7 then 2.5 — the 5-taxon point is anomalously cheap;
  the honest local slope is ~2.5). FastTree's exponent is a
  consistent ~1.7.
- **MAFFT and family ID flatten** — not because they scale well in
  general, but because these nested sets are all close
  Enterobacterales relatives: each added genome brings less new
  protein diversity (families 7,180→…→ core falls 2,958→2,396), so
  per-genome work declines. On a taxonomically broader dataset these
  stages will grow faster. Dataset composition, not just N, drives
  them.
- Memory is comfortable (≤4.1 GB at 15 genomes) but grows ~linearly.

### Extrapolation to 25/50/100 — and whether to believe it

Power-law fits on the desktop points extrapolate to (desktop
seconds): total ≈ 10,900 (25) / 44,800 (50) / 184,000 (100), with
IQ-TREE the dominant term throughout. **Validation says treat these
as lower bounds.** The honest test is same-machine: fitting the
original VM study's 6- and 25-genome points and predicting its
measured 50-genome values under-predicts every stage:

| stage | VM fit (6+25) prediction for 50 | VM actual 50 | error |
|---|---|---|---|
| family ID | 1,166 | 1,456 | −20% |
| MAFFT | 6,199 | 10,249 | −40% |
| AAI | 62 | 112 | −45% |
| trim/concat | 29 | 63 | −54% |

Exponents grow with N in every stage (e.g. AAI's segment exponent
rises from ~1.5 toward ~2 as the pairwise matrix fills), so any
small-N power law is structurally optimistic. Cross-checking the
desktop fit against the VM 25/50 actuals directly is not a valid
validation — the implied VM/desktop ratio varies 3–29× per stage
because both the machine *and* the dataset composition differ.
**Stages ranked by extrapolation reliability:** FastTree (consistent
segment exponents 1.6–1.7) > family ID > MAFFT > AAI > IQ-TREE
(5-taxon point unusable; even the 10→15 slope implies ~2.4 h at 25
genomes and ~14 h at 50 on the desktop, and Validation A says the
truth is likely worse). Tree stages have no measured 25/50 actuals
at all (the original study's runs were killed by VM restarts), so
their extrapolations are unvalidatable with existing data — stated
plainly, per the brief.

## 4. The intake-order boundary (found during desktop verification)

`Process_Genome_Files` assigns genome IDs in unsorted `os.listdir`
order. The VM's filesystem enumerates alphabetically; BJ-Desktop's
does not (Sakai first). The permuted ID space changes MMseqs input
order and lands on a different — internally fully reproducible —
outcome (desktop native order: 2,693 core families, PoCP headline
0.9268546186826037, vs canonical 2,683 / 0.9277546777546778). A
desktop run with the intake enumeration sorted (driver-level
experiment, no code change) reproduced the VM canonical outputs
byte-for-byte (PA, PoCP, concatenated alignment, both trees; AAI
differing only by the deliberate ≤1-ULP summation-order fix).
**Recommendation: sort the intake enumeration** (one line in
`Process_Genome_Files`). It changes genome-ID assignment only on
machines whose enumeration is not already sorted, and it converts
the determinism fix from per-machine to cross-machine
reproducibility. It was left unapplied: it touches the shared legacy
intake, so it is BJ's call.

## 5. Aggressive candidates (evaluated, not adopted)

All topology statements are split comparisons against the §1
reference; every candidate tree shares the two uncontested splits
({K,Y} and {K,Y,Salmonella}) unless noted. In fact the result is
stronger: **every candidate tree computed for this reassessment —
all four trimming variants, FFT-NS-2 alignments, IQ-TREE with and
without a starting tree, and the ModelFinder-model tree — has
RF = 2 against OrthoFinder**, i.e. each differs from the reference
only in the unresolved E. coli/Shigella split. Times are VM seconds
(1.5 shared CPUs) unless marked desktop.

| candidate | speed effect | topological / scientific cost | verdict |
|---|---|---|---|
| FastTreeMP switch (adopted) | stage −18% at 6 taxa (VM, 4 thr); at desktop scale the stage still grows ×3.1/×2.0 per step — MP removes the serial bottleneck, the `-slow` settings are the remaining cost | none — byte-identical trees both engines, both machines | **Correct call.** The Phase 6 "first wall" was the binary, not the algorithm. |
| Determinism fix (adopted) | +0.09 s/run overhead (~0.004%) | none — canonical outcome sits inside the old jitter distribution's neighbourhood; AAI moved ≤1 ULP | **Correct call, and under-scoped**: it should be completed by the §4 intake sort. |
| Drop the FastTree stage (modern engine; IQ-TREE without `-t`) | saves the whole FastTree stage (155 s desktop at 5 genomes → 948 s at 15) | IQ-TREE no-start vs with-start at 6 taxa: 714.6 vs 719.0 s (no penalty), topologically identical trees | **Adopt-worthy for the modern engine.** The starting tree buys nothing measurable at 6 taxa and the stage costs grow superlinearly. Caveat: untested at ≥15 taxa, where a starting tree may help IQ-TREE's search; and the legacy engine still needs its FastTree (it is the RAxML stand-in there). Price of being wrong is bounded by re-adding one flag. |
| MMseqs single-step 0.6 instead of cascade+merge | clustering step 40.2 s vs the cascade+merge portion of the VM profile (~5× faster at that step) | core clusters 1,661 vs 1,668 (−0.4%) at the PA stage, but pairwise shared families fall up to ~10% on Yersinia pairs (1,896 vs 2,092) — the cascade's graded thresholds recover distant homologs the single step misses | **Reject for phylogeny, acceptable for quick PA/PoCP surveys.** The saving is small in total-runtime terms (family ID is 3–9% of modern runs) and the cost lands exactly on the deep-branch signal the tree needs. |
| MAFFT FFT-NS-2 for all families (drop `--auto`/L-INS-i) | no measurable gain: serial per-family cost ≈1.45 s/family, the same as `--auto`'s CPU cost per family in the Phase 6 profile (≈3,900 CPU-s / 2,697 families) — at this family-size distribution `--auto` already picks fast modes for most families (absolute times VM-contended; treat as a null result, not a precise tie) | none: trimmed supermatrix 864,029 vs 863,223 sites (+0.09%); FastTree splits identical to baseline (RF 2 vs OF, as everything) | **Reject**: no speed to buy, and L-INS-i on the small families is the more accurate choice where it applies. `--auto` holds (audit row 3 upgraded from "weakly examined" to "examined, holds"). |
| trimAl `-gt 0.9` (stricter) | FastTree stage −22% (350.6 vs 448.9 s); supermatrix −2.0% sites | no supported split changes (E/S complex resolves {Shigella,MG1655}, as baseline) | **Reasonable if trimming is kept at all** — but see next row. |
| trimAl `-gt 0.5` (looser) | FastTree −10% (405.0 s); sites +2.1% | no split changes | dominated by `-gt 0.9` on speed, by `-automated1` on familiarity; no reason to pick it. |
| No trimming | FastTree +2.5% (459.9 s); sites +4.7% | no split changes | **Adopt-worthy simplification**: trimming buys no topology and costs a pipeline stage; untrimmed alignments keep all data for AAI. The one family that `-gt 0.9` deletes outright (Protein_Family_4175) is a reminder that aggressive trimming can remove data silently. |
| IQ-TREE model: LG+G fixed vs ModelFinder | ModelFinder scan (224 models, 863,223 sites): **LG+F+I+G4 wins by BIC**; the pipeline's LG+G family is far behind (LG+G4 BIC 8,622,373 vs winner 8,593,436; ΔBIC ≈ 28,900, driven mostly by +F empirical frequencies) | the LG+F+I+G4 tree's splits are identical to the LG+G trees' on the same supermatrix (RF 2 vs OF; E/S split {MG1655,Shigella} under both) | **Adopt-worthy on fit, cosmetic on topology**: switch the modern engine to LG+F+I+G4 (or run ModelFinder per dataset at 50-genome scale and up — the scan cost 47 min wall on the VM at 6 taxa and grows with sites×taxa). Branch lengths and likelihoods are materially better; no supported split changes. |
| Alignment-free AAI (e.g. skani/fastANI-style) | AAI stage is 1–2 s desktop at ≤15 genomes — nothing to save | would change AAI's definition (it is currently alignment-based by design) | **Reject**: optimising a stage that costs <0.1% of runtime. Revisit only if AAI's pairwise cost (exponent ~2 in N) matters at 100+ genomes, where the current stage extrapolates to only ~6 s desktop anyway. |

## 6. Revised recommendations

1. **Replace the correctness standard.** Retire byte-equivalence to
   legacy/Phase 4 outputs as the gate for future engine work. Adopt:
   (a) split-level agreement with the published/reference topology
   (RF ≤ 2 on the test set, with the E/S complex declared
   unresolved), (b) numerical agreement within stated tolerances for
   PA/PoCP/AAI, (c) byte-identity only as an environment-fixed
   regression check. Every Phase 1–4 "equivalence" claim should be
   read with §2 row 1 in mind.
2. **Complete the determinism fix with the §4 intake sort** (one
   line, BJ's approval needed — shared legacy path).
3. **Drop the FastTree stage from the modern engine** (keep it in
   legacy), contingent on one ≥15-taxon confirmation run that
   IQ-TREE's time/topology do not degrade without the starting tree.
4. **Drop trimAl** (or keep `-automated1` if a downstream consumer
   needs trimmed alignments — none does today).
5. **Keep the MMseqs cascade.** Its cost is small and its
   distant-homolog recovery is real (§5). Revisit only with a
   broader-taxon benchmark.
6. **Treat IQ-TREE as the scaling problem**, not MMseqs/MAFFT: at
   ≥25 genomes the run is an IQ-TREE run with a pipeline attached.
   Any serious 50–100-genome work should first price reduced
   bootstrap counts, `-bnni`, or a FastTree-only tree for
   exploratory analyses — with the §3 caveat that all such
   extrapolations are lower bounds.
7. **FastTreeMP and the determinism fix were the right calls** —
   cheap, safe, and (with recommendation 2) they convert GLIMPS
   from "reproducible by luck" to reproducible by construction.
8. **Switch the modern engine's IQ-TREE model to LG+F+I+G4** (the
   ModelFinder winner on the test supermatrix) or invoke
   ModelFinder per run at larger scales. The gain is fit quality
   (ΔBIC ≈ 28,900), not topology.
