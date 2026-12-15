# GLIMPS v1.0.0 — DRAFT release notes (not yet published)

**Tag:** `v1.0.0` · **Branch:** `python3-port` · **Status:**
prepared 2026-12-14; publishing is BJ's action (the publish
also triggers the Zenodo DOI once the repo is enabled there —
see `PHASE5_NOTES.md`, Item 3).

---

## GLIMPS 1.0.0

The first release of GLIMPS since v0.8 (2016): a full Python 3
revival of the core-genome phylogenomics pipeline, with a new
modern engine and the original engine preserved.

### Highlights

- **Modern engine (new default).** Core-genome identification
  by MMseqs2 cascaded clustering + iterative profile-search
  merging; tree inference by IQ-TREE 2 (LG+G, SH-aLRT/UFBoot).
  On a 6-genome Enterobacterales reference set it recovers a
  core within +1.9% of the legacy engine (PoCP/AAI within
  0.022/0.017) and runs 1.38× faster end-to-end on a desktop
  (684 s vs 947 s; family identification ~18× faster).
- **Legacy engine preserved.** `--engine legacy` runs the
  validated 2016 algorithm (CD-HIT cascade + HMM refinement +
  RAxML 8) exactly as ported — use it to reproduce pre-1.0
  results.
- **GPU option.** `--gpu` accelerates the modern engine's
  MMseqs2 steps where a CUDA device and a GPU-capable build
  are present, with a logged CPU fallback. Hardware-validated
  on an RTX 5070 Ti (PA/PoCP byte-identical to CPU; AAI within
  1 ULP).
- **Python 3 throughout,** a real test suite (100+ tests) and
  CI; failures exit non-zero; `--seed` makes runs reproducible
  and is recorded in the Pipeline Log.
- **No bundled binaries.** Tools install from Bioconda via the
  included `environment.yml` (CD-HIT, HMMER, MAFFT, trimAl,
  FastTree, RAxML, MMseqs2, IQ-TREE 2, DendroPy).
- MAFFT replaces Clustal Omega as the aligner (outputs
  verified byte-identical on the reference comparisons).

### Compatibility notes

- `Final_Tree.nwk` from the modern engine carries SH-aLRT /
  ultrafast-bootstrap support pairs and an LG+G model — not
  comparable to legacy RAxML SH values.
- Modern-engine family sets are concordant with, not identical
  to, legacy sets; pin `--engine legacy` for exact
  reproduction of earlier work.
- The 2016 bundled `Dependencies/` binaries are gone from
  this branch (they remain in git history and on `master`).

### Citation

Adeolu, M. (2016). *The Application of Molecular Signatures
and Phylogenomic Techniques to The Classification and
Identification of Prokaryotic Organisms* (Doctoral
dissertation). https://macsphere.mcmaster.ca/items/cf688d71-fb22-48e3-b530-5af116e77880
(Chapter 6 describes GLIMPS.) A Zenodo DOI for this release
will be minted on publication once the repository is enabled
on Zenodo.
