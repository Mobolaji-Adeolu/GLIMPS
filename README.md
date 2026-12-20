# GLIMPS — Gupta Lab Integrated Microbial Phylogeny and Supermatrix Pipeline

*A user-friendly pipeline for the production of core genome and concatenated protein based phylogenetic trees and protein based comparative genomic analyses*

---

## Contents

- [What GLIMPS does](#what-glimps-does)
- [Background](#background)
- [How it works](#how-it-works)
- [System requirements](#system-requirements)
- [Installation](#installation)
- [Input files](#input-files)
- [Quick start](#quick-start)
- [Command line reference](#command-line-reference)
- [The three modes of analysis](#the-three-modes-of-analysis)
- [Graphical interface](#graphical-interface)
- [Output files](#output-files)
- [Examples](#examples)
- [Troubleshooting](#troubleshooting)
- [Performance notes](#performance-notes)
- [Development](#development)
- [Version history](#version-history)
- [Credits](#credits)
- [Citation](#citation)
- [Licence](#licence)

---

## What GLIMPS does

Given a folder of protein sequence files — one per genome — GLIMPS will:

1. Identify protein families shared across your genomes, either
    - automatically, as a **core genome**,
    - from a **target protein** FASTA file you supply, or
    - from a predefined **PhyEco marker protein** set.
2. Align each protein family; the legacy engine then trims or weights the alignments, the modern engine concatenates them untrimmed.
3. Concatenate the alignments into a single **supermatrix**.
4. Build a **phylogenetic tree** from that supermatrix.
5. Optionally produce comparative genomic matrices:
    - **Presence/Absence (PA) matrix**
    - **POCP matrix** — percentage of conserved proteins between each pair of genomes, by the published method (Qin et al. 2014)
    - **AAI matrix** — average amino acid identity between each pair of genomes

## Background

GLIMPS is described in Chapter 6 of the author's PhD thesis (see [Citation](#citation)). It was built to make phylogenomic tree construction accessible to researchers outside bioinformatics: existing pipelines at the time were primarily command line tools, were often designed for eukaryotic transcriptome data, and made limited use of heuristic or computational acceleration. GLIMPS instead combines fast, well-established tools with heuristic steps and multicore processing, and wraps them in a graphical interface, so that robust *de novo* phylogenomic trees can be produced without extensive computational skills.

Early versions of the pipeline were already used to produce phylogenomic trees in a number of published evolutionary microbiology and systematics studies (Campbell et al., 2015; Gupta et al., 2015; Naushad et al., 2015; Gupta et al., 2016; Zhang et al., 2016), and to generate the protein based phylogenetic trees and percentage of conserved proteins matrix in the manuscript presented as Chapter 7 of the thesis.

## How it works

| Stage | What happens | Tool used |
| --- | --- | --- |
| 1. Pre-processing | Input files are copied into the output tree, genome and protein IDs are assigned (see [Input files](#input-files)), and all proteins are concatenated into one file | GLIMPS |
| 2a. Core identification (automatic mode) | Proteins are clustered iteratively with CD-HIT at 90%, 80%, 70% and 60% identity, then refined in two rounds of profile-HMM building and searching | CD-HIT, HMMER (`hmmbuild`, `hmmsearch`) |
| 2b. Target mode | Your target proteins are searched against all input proteins iteratively | HMMER (`jackhmmer`) |
| 2c. Marker mode | Predefined PhyEco marker HMM profiles are searched against all input proteins | HMMER (`hmmsearch`) |
| 3. Filtering | Families are filtered by distribution across genomes, and optionally to single-copy homologs only; paralogous copies beyond the first per genome are removed | GLIMPS |
| 4. Alignment | Each retained family is aligned | MAFFT |
| 5. Alignment filtering | Legacy engine: alignments are trimmed, or weighted, optionally keeping only polymorphic (variable) amino acid positions. Modern engine: this stage is skipped — the raw alignments are concatenated (the trimAl stage was dropped in the Phase 6 follow-ups; see `PHASE6_NOTES.md`) | trimAl (legacy only) |
| 6. Concatenation | Trimmed/weighted (legacy) or raw (modern) alignments are concatenated; genomes missing from a family are padded with gaps (`-`) | GLIMPS |
| 7. Phylogeny | Legacy engine: an initial maximum-likelihood tree is built, then optimised. Modern engine: a two-stage IQ-TREE 2 search (fast search, then a seeded support search — see the modern-engine note below) | FastTree, then RAxML (legacy); IQ-TREE 2 (modern) |
| 8. Matrices | PA, POCP and AAI matrices are calculated, if requested | GLIMPS |

Skipping stages: `--Fast_Cluster` skips stage 2a's HMM refinement, `--Fast_Phylogeny` skips the RAxML step in stage 7 with the legacy engine and runs the modern engine's tree stage as `--No_UFBoot`, and `--No_Tree` skips stage 7 entirely.

## System requirements

- **Operating system:** Linux, macOS, or Windows
- **Python:** 3.10 or newer. The GUI additionally requires Tkinter:
    - Linux: `sudo apt-get install python3-tk`
    - macOS and Windows: Tkinter is included with the standard Python 3 installer from python.org (check your distribution's packaging on Linux)
- **External tools:** CD-HIT, HMMER, MAFFT, FastTree, RAxML and trimAl must be installed separately — they are **not bundled** with this branch (the 2016 bundled binaries were removed in Phase 3; older releases and the `master` branch still carry them). The Phase 4 modern engine (the default) additionally requires MMseqs2 and IQ-TREE 2; the legacy engine (`--engine legacy`, for reproducing pre-Phase-4 results) uses CD-HIT, HMMER and RAxML instead. The supported way to install them is the Conda/Bioconda environment in `environment.yml` (see Installation). The `--cdhit`, `--jackhmmer`, `--hmmbuild`, `--hmmsearch`, `--mafft`, `--trimal`, `--fasttree` and `--raxml` (`--clustalo` is accepted as a deprecated alias for `--mafft`) options point GLIMPS at specific builds: a path that exists and is executable is honoured (see [Command line reference](#command-line-reference)); if a tool cannot be found, the run stops with an `Unable to execute <tool> dependency` error. The same applies to paths entered in the GUI's Settings.
- **Optional:** [DendroPy](https://www.dendropy.org/). If it is installed, GLIMPS uses it to ladderize the final tree; if it is not, the tree is copied to the output unchanged.
- **Hardware:** GLIMPS is multithreaded. By default it uses every CPU core it can detect. Runtime and memory use grow rapidly with the number and size of input genomes — see [Performance notes](#performance-notes).

## Installation

1. Clone this repository and check out this branch, or download its source archive from GitHub:

```bash
   git clone https://github.com/Mobolaji-Adeolu/GLIMPS.git
```

2. Install the external tools (CD-HIT, HMMER, MAFFT, FastTree, RAxML, trimAl) and a Python ≥3.10 with DendroPy using the included Bioconda environment:

```bash
   micromamba env create -f environment.yml
   micromamba activate glimps
```

   (`conda`/`mamba` work in place of `micromamba`.) Installing the same tools system-wide instead also works, as long as they are on your `PATH` or you pass their locations with the `--cdhit`/`--hmmsearch`/... options.

3. Check that the pipeline starts:

```bash
   python3 GLIMPS_Pipeline.py -h
```

   This should print the full list of command line options.

This branch includes a `pyproject.toml` (the pipeline can be installed with `pip install .`, which provides a `glimps` command) and an `environment.yml` for installing the external tools with Conda/Bioconda. GLIMPS can also still be run directly from the source folder; in that case it locates its PhyEco marker files relative to that folder, so keep the source layout intact (the `glimps` package and the `PhyEco Marker Protein Families` folder side by side).

**Distribution status (Phase 5, 2026-12-14):** a Bioconda recipe, container definitions (Docker/Apptainer) and a Snakemake wrapper are prepared in this repository under `packaging/` and `workflow/` — see `PHASE5_NOTES.md`. The Bioconda package and the GHCR container image are **not yet published** (the source-checkout install above is the supported route until they are); a Zenodo DOI will be minted with the v1.0.0 release.

## Input files

- Create a folder and place **one protein FASTA file per genome** in it.
- Accepted file extensions: `.fasta`, `.fsa`, `.faa`, `.fas` (case-insensitive). Files with any other extension are reported as unsupported and excluded from the analysis.
- **Inputs must be protein (amino acid) sequences.** GLIMPS does not detect or translate nucleotide sequences.
- Original FASTA headers are **not** retained. GLIMPS assigns each protein a 10-digit internal ID made up of a 4-digit genome number and a 6-digit protein number (for example `>0001000023`), and records which genome each number belongs to in `Logs/Genome_ID.tsv` in the output. At the end of a run, the sequence headers *inside* the files in `Data/Proteins` and `Data/Protein Alignments` are rewritten from these IDs back to genome names — the filenames themselves do not change. (The concatenated alignment and tree are written with genome names directly.)
- Sequence lines are re-wrapped to 60 characters and converted to upper case, with one legacy quirk: the code checks for the ambiguous/non-standard residue letters `O U B Z J X` *before* upper-casing, so only **upper-case** occurrences match, and those residues are **dropped** from the sequence (they are not written as `-`). **Lower-case** `o u b z j x` in the input are upper-cased and kept as ordinary residues.
- Spaces and the characters `' : / , ( )` in genome file names are replaced or removed, so avoid relying on them to distinguish genomes.
- Practical limits implied by the ID scheme: at most 9,999 genomes, and at most 999,999 proteins per genome. These limits are **not enforced** anywhere in the code — beyond them, IDs simply overflow the fixed width and other parts of the pipeline that slice IDs by position will silently misbehave.

## Quick start

Command line, automatic core genome analysis, using the default `Input` and `Output` folders next to the script:

```bash
mkdir Input
# copy one protein FASTA file per genome into Input/
python3 GLIMPS_Pipeline.py
```

With explicit folders and the most common options:

```bash
python3 GLIMPS_Pipeline.py \
  -i /path/to/genomes \
  -o /path/to/results \
  -d 0.8 \
  --PAMatrix --AAI
```

Or use the graphical interface:

```bash
python3 GLIMPS_UI.py
```

> ⚠️ **GLIMPS overwrites its output directory.** At the start of every run it deletes and recreates the `Data`, `Logs` and `GLIMPSe Output` folders inside the output directory you select. Do not point it at a folder containing anything you want to keep, and copy results you want to preserve elsewhere before re-running.

## Command line reference

Run `python3 GLIMPS_Pipeline.py -h` for the authoritative list. Summary:

| Option | Default | Description |
| --- | --- | --- |
| `-i`, `--Input_Directory` | `./Input` | Directory containing the input genome files |
| `-o`, `--Output_Directory` | `./Output` | Directory in which output files are placed (see warning above) |
| `-d`, `--Protein_Distribution` | `0.8` | Minimum proportion of input genomes in which a protein family must be present to be retained (0.00–1.00, in 0.01 steps). See the implementation note below — in target and marker modes this threshold is applied to protein counts, not distinct genomes |
| `-t`, `--Threads` | `0` (= all detected cores) | Number of threads to use. Must not be negative |
| `-p`, `--Target_Proteins` | — | File containing target proteins for family identification. Mutually exclusive with `-m` |
| `-m`, `--Marker_Proteins` | — | Predefined PhyEco marker set to use. Mutually exclusive with `-p`. One of: `actinobacteria`, `alphaproteobacteria`, `archaea`, `bacteria_and_archaea`, `bacteria`, `bacteroidetes`, `betaproteobacteria`, `chlamydiae`, `chloroflexi`, `cyanobacteria`, `deinococcus-thermus`, `deltaproteobacteria`, `epsilonproteobacteria`, `firmicutes`, `gammaproteobacteria`, `spirochaetes`, `thermotogae` |
| `-f`, `--Alignment_Filtering` | `Trim` | How alignments are filtered before concatenation: `Trim` or `Weight` |
| `--Single_Copy` | off | Use only single-copy homologs (automatic core mode only) |
| `--PAMatrix` | off | Produce a presence/absence matrix |
| `--POCP` | off | Produce a percentage of conserved proteins matrix (automatic core mode only; published protein-level method, Qin et al. 2014 — see the note below) |
| `--AAI` | off | Produce an average amino acid identity matrix |
| `--Fast_Cluster` | off | Skip the HMM-based iterative clustering steps after CD-HIT during core genome identification |
| `--Fast_Phylogeny` | off | Legacy engine: skip the RAxML step after FastTree (FastTree tree, SH-like supports). Modern engine: the same as `--No_UFBoot` (IQ-TREE fast search, then SH-aLRT on that tree held fixed). Before 2026-12-19 the modern engine also gave a FastTree-only tree here |
| `--No_Tree` | off | Skip all phylogenetic tree building |
| `--Polymorphic` | off | Trim invariant (non-polymorphic) sites from multiple sequence alignments before phylogeny. Legacy engine only: applied when `--Alignment_Filtering` is `Trim`; silently ignored in `Weight` mode, and the modern engine does not apply it at all (its trimAl stage is dropped) |
| `--cdhit` | `cd-hit` | Path to the CD-HIT executable |
| `--jackhmmer` | `jackhmmer` | Path to the jackhmmer executable |
| `--hmmbuild` | `hmmbuild` | Path to the hmmbuild executable |
| `--hmmsearch` | `hmmsearch` | Path to the hmmsearch executable |
| `--mafft` | `mafft` | Path to the MAFFT executable (`--clustalo` accepted as a deprecated alias) |
| `--trimal` | `trimal` | Path to the trimAl executable |
| `--fasttree` | `FastTreeMP` | Path to the FastTree executable (OpenMP build by default since Phase 6; thread count via `OMP_NUM_THREADS`) |
| `--raxml` | `raxmlHPC-PTHREADS` | Path to the RAxML executable (the Bioconda name; the PTHREADS build is required because GLIMPS passes `-T <threads>`) |
| `--seed` | random | Integer seed for the RAxML tree searches. The seed(s) used are always recorded in `Logs/Pipeline Log.txt`; supply `--seed` to make the RAxML step reproducible |
| `--engine` | `modern` | Core-genome engine (Phase 4): `modern` uses MMseqs2 cascaded clustering and iterative-search merging for core-genome identification and IQ-TREE 2 for tree inference (see the note below); `legacy` is the validated CD-HIT + HMM + RAxML pipeline, kept for reproducing pre-Phase-4 results. Marker and target-protein modes are unaffected |
| `--mmseqs` | `mmseqs` | Path to the MMseqs2 executable (modern engine only) |
| `--iqtree` | `iqtree2` | Path to the IQ-TREE 2 executable (modern engine only) |
| `--gpu` | off | Request GPU (CUDA) acceleration for the modern engine's MMseqs2 steps. Silently falls back to CPU when no CUDA device or no GPU-capable MMseqs build is available; the mode actually used is printed at run time and recorded in the output |
| `--Concordance` | off | Modern engine only: additionally compute gene (gCF) and site (sCF) concordance factors for the final tree (see the note below). Refused with an error by the legacy engine and with `--No_Tree` |
| `--resume` | off | Resume an interrupted run in the same output directory, skipping stages that completed (see the note below). Without it, a run always starts fresh and recreates its output folders |

Notes:

- **Custom tool paths:** a tool path (from the command line or the GUI's Tools page) is accepted if it exists and is executable — GLIMPS checks this *without running the tool* (bare names are looked up on your `PATH`). If the path is missing or not executable, the run stops with an `Unable to execute <tool> dependency` error — there is no bundled fallback on this branch. (Historical notes: earlier versions probed tools by executing them with no arguments and treated a non-zero exit as "not found", which silently discarded most valid system tools, since they exit non-zero with no arguments; that behaviour was removed in Phase 2. Releases up to v0.8 also bundled per-OS binaries and fell back to them; the bundled copies were removed in Phase 3.)
- **How&#32;`-d`&#32;is actually applied:** in automatic core mode, families have already been de-duplicated to at most one protein per genome before the threshold is applied, so `-d` behaves as documented. In target and marker modes, the code compares the *number of proteins* in a family against `number of genomes × d` — a family with several copies in only a few genomes can therefore pass the threshold. Treat `-d` in those modes as a protein-count threshold, not a genome-distribution guarantee.
- Neither `-p` nor `-m` given means automatic core genome identification.
- The RAxML optimisation uses the `PROTCATLG` model, seeded from the FastTree tree, followed by an SH-like support calculation. RAxML 8.2.12 rejects the U, O and J residues the supermatrix may contain, so both RAxML searches read a copy of it (`Data/Phylogenetic Trees/Concatenated_Alignment_RAxML.fasta`) with those residues mapped to X; the canonical `Concatenated_Alignment.fasta` keeps the true residues, and FastTree reads the canonical file. By default the two RAxML searches use independent random seeds chosen at run time; the seeds and the full RAxML command lines are recorded in `Logs/Pipeline Log.txt` (and `Logs/RAxML.txt`). Pass `--seed N` to use a fixed seed for both searches and make the RAxML step reproducible.
- **Modern engine (`--engine modern`, Phase 4):** core-genome identification uses MMseqs2 — a cascaded `easy-cluster` at the legacy 0.9/0.8/0.7/0.6 thresholds followed by two iterative-profile-search merge rounds applying the merge rule shared with the legacy engine (a secondary cluster is absorbed when the two clusters' combined distinct-genome count is below the genome total, or exactly the total with disjoint genome sets — a clean completion) — and the tree stage is a two-stage IQ-TREE 2 search (Phase 6 follow-ups, 2026-12-16): stage 1 is a fast search (`--fast`, model `LG+F+G4`, no starting tree, and no support values — they would be stripped anyway); stage 2 is a support search seeded from the stage 1 tree — with its support labels stripped, since a labelled seed tree corrupts the output labels — using IQ-TREE's default stopping and the stage 1 fitted gamma alpha held fixed (`LG+F+G4{alpha}`), with `-B 1000 --alrt 1000`. Branch supports are therefore SH-aLRT / ultrafast-bootstrap pairs, *not* RAxML SH values, so `Final_Tree.nwk` node labels differ in kind from legacy runs. The modern engine no longer builds a FastTree starting tree (FastTree remains in the legacy engine, including legacy `--Fast_Phylogeny` runs, and builds the `--Concordance` gene trees): the Phase 6 scaling study found the FastTree topology itself cost likelihood, and the two-stage configuration was validated against full IQ-TREE searches — identical tree and likelihood at 25 taxa, and supports indistinguishable from full-search seed-to-seed noise on subsampled testbeds; the earlier `LG+F+I+G4` model was superseded by the same study (the `+I` component cost roughly half the single-search runtime with no likelihood or topology change). The modern engine does not trim alignments: in `Trim` filtering mode it concatenates the raw MAFFT alignments (the trimAl stage was dropped in the Phase 6 follow-ups; the legacy engine still trims). `--seed` maps to IQ-TREE's `--seed` for both stages and is recorded in the Pipeline Log the same way. The modern engine is the default (BJ's decision, 2026-12-14); the legacy engine remains fully supported via `--engine legacy`; the comparison evidence is in `PHASE4_NOTES.md`.
- **`--Max_Memory` (modern engine, 2026-12-18):** caps IQ-TREE's memory (passed as `-mem`, for example `--Max_Memory 12G`). IQ-TREE then stores fewer likelihood vectors and recomputes the rest: on a simulated 48-genome test it used 73% less memory and took 1.8× as long, with an identical tree and likelihood. After IQ-TREE stage 1 the pipeline prints a memory estimate (calibrated on the 50-genome runs: about 805 bytes × (genomes − 2) × distinct patterns, or 716 bytes with `--No_UFBoot`, whose fixed-tree stage 2 holds no UFBoot data) and warns, with a suggested cap, when that exceeds the memory available. **Choosing a cap:** `-mem` budgets IQ-TREE's likelihood vectors, not its total memory, so the peak runs about 8% above the cap (50 genomes, `--No_UFBoot`: 6,656 MiB under `--Max_Memory 6G`, with an identical tree). Set the cap to no more than about 90% of the memory free for the run; the suggestion printed with the warning uses 75%, which leaves more room. On WSL, the memory available is WSL's own limit, which is half of the PC's RAM by default and can be raised in `.wslconfig`.
- **`--No_UFBoot` (modern engine, review round 3, 2026-12-17):** (since 2026-12-19 `--Fast_Phylogeny` turns it on with the modern engine) skips UFBoot and the second IQ-TREE search: SH-aLRT is computed on the stage 1 (`--fast`) tree held fixed (`-te`), so the final tree is the stage 1 tree. Intended for large trees. Dropping `-B` alone would save almost nothing (0–5% on simulated 24–48-taxon sets), because the second search itself is the cost. In 7 of 7 simulated sets the stage 1 tree matched the full-search tree (log-likelihood within 0.001), and SH-aLRT on it took 1–2 s instead of 70–240 s for the second search. That match is not yet confirmed on large real datasets, so check one representative large run against the default mode before relying on it. UFBoot values also tend towards 100% on long supermatrices even where genes disagree. `Final_Tree.nwk` labels are then single SH-aLRT values, and with `--Concordance` the `Concordance.cf.tree` labels read SH-aLRT/gCF/sCF. Changing the flag on `--resume` is refused like any other setting. Note this departs from the project rule that IQ-TREE runs report both SH-aLRT and UFBoot, so use it deliberately.
- **Paralogs (review round 3, 2026-12-17):** in default core mode, a genome with several copies in a family contributes the copy most similar (3-mer Jaccard) to the other genomes' members, not the first-listed copy. `--Single_Copy` still drops such families entirely. Known failure mode: in a family mixing paralogous subfamilies, different genomes' picks can come from different subfamilies (a chimera family); on the canonical 6-genome set the new rule improved within-family coherence in 209 of the 285 families whose kept copy changed, and worsened it in 21.
- **PoCP method (Qin et al. 2014; Phase 7, corrected 2026-12-17):** a protein of genome A counts as conserved in genome B when it has a match in B with e-value < 1e-5, identity > 40% and an alignment covering > 50% of the A protein, found by an all-against-all MMseqs2 search (in place of Qin's BLASTP). POCP(A,B) = (C_A + C_B) / (T_A + T_B), where T is the **total** number of proteins in each input proteome. Conservation is decided from that search alone, not from GLIMPS's protein families, so a pair's value does not depend on which other genomes are in the run. `--POCP` therefore needs MMseqs2 in either engine. Each query keeps up to max(300, 4 × genome count) hits; in very large paralog families a match beyond that cap can be missed, as with BLAST's own target limit. **POCP values from this version are not comparable with earlier outputs.** With `--gpu` (modern engine), the PoCP search runs on MMseqs2-GPU when available and falls back to the CPU otherwise; the GPU's prefilter is at least as sensitive, so a GPU run can find slightly more qualifying matches.
- **Dependency checks (Phase 7):** GLIMPS requires only the tools the selected engine and mode will actually execute. A modern-engine core run needs MMseqs2, MAFFT and IQ-TREE 2 (trimAl only when `Weight` filtering is selected; FastTree only for `--Concordance`); target mode needs JACKHMMER and marker mode HMMSEARCH; the legacy engine needs CD-HIT, the HMMER tools its mode uses, MAFFT, trimAl per filtering mode, FastTree and RAxML (FastTree alone with `--Fast_Phylogeny`). A modern run therefore no longer fails because CD-HIT or HMMER is missing.
- **Resume (`--resume`, Phase 7):** every run writes `Run_Manifest.json` (engine, mode, parameters, seed, and a SHA-256 checksum of each input file) into the output directory and records each major stage's completion in `Logs/Stage_Markers/`. Re-running with `--resume` in the same output directory skips stages whose marker and artefacts are intact and continues from the first incomplete stage. The IQ-TREE tree stage resumes at finer grain: a finished stage 1 search is reused, and an interrupted stage 2 support run continues from IQ-TREE's own checkpoint (`IQTree.ckp.gz`, saved every minute) rather than restarting. `--Concordance` is a separate stage, so its failure never discards a finished tree. When a stage has to rerun, every later stage reruns too. The manifest also records each tool binary's path, size and date; a change is reported on resume but does not block it. If the manifest does not match the requested configuration — different engine, parameters, seed or inputs — the run stops with an error rather than mixing two runs; a directory holding run data but no manifest is likewise refused. Without `--resume`, behaviour is unchanged: the output directory is recreated from scratch.
- **Concordance factors (`--Concordance`, Phase 7):** modern engine only. GLIMPS builds one FastTreeMP gene tree per accepted family present in at least 4 genomes, then scores the final tree with IQ-TREE 2: gene concordance (`--gcf`) against those gene trees, and likelihood-based site concordance (`--scfl 100`) against the supermatrix under the tree stage's model (two separate IQ-TREE calls, because IQ-TREE 2.3.6 does not accept `--scfl` with `--gcf`). The results land in `Data/Phylogenetic Trees/` as `Concordance.cf.tree`, whose internal labels have **four fields: SH-aLRT/UFBoot/gCF/sCF** (scripts that read two-field labels must be adapted) and `Concordance.cf.branch`, with per-branch tables in `Concordance.cf.stat` (gCF) and `Concordance_sCF.cf.stat` (sCF) and the per-family trees in `Concordance_Gene_Trees/`; `Final_Tree.nwk` and its UFBoot/SH-aLRT labels are unchanged. Gene trees whose FastTreeMP root is bifurcating are written into the pooled `Concordance_Gene_Trees.nwk` unrooted (the two root edges merge into one of summed length), because IQ-TREE reads a bifurcating root as a rooted tree and its `--gcf` rejects it.
- **Exit status:** the command-line pipeline exits `0` on success and `1` on failure, printing the same error message as before to stderr — so scripts and CI can rely on the exit code. (Earlier versions exited `0` even when a run failed.)

## The three modes of analysis

### 1. Automatic core genome (default)

GLIMPS clusters all proteins from all genomes itself (CD-HIT, then HMM refinement — or, with `--engine modern`, MMseqs2 clustering and iterative-search merging). This is the only mode in which `--Single_Copy`, `--POCP` and `--Fast_Cluster` apply. It is also expected to be the slowest mode, as it does the most work — no benchmarks are included in this repository to confirm relative timings.

### 2. Target proteins (`-p your_targets.fasta`)

You supply a FASTA file of proteins of interest. GLIMPS searches for members of each of those families in the input genomes with jackhmmer, then carries the families it finds through alignment, concatenation and phylogeny as above. A family with fewer than 2 identified copies is reported and dropped.

### 3. PhyEco marker proteins (`-m bacteria`)

GLIMPS searches the input genomes with a predefined set of PhyEco marker HMM profiles for the group you choose. On first use, the marker profiles are extracted from `PhyEco Marker Protein Families/PhyEco Marker Protein Families.tar.bz2` automatically. A family with fewer than 2 identified copies is reported and dropped.

In all three modes, `-d` then decides which of the identified families go forward (subject to the protein-count caveat for target and marker modes in the notes under [Command line reference](#command-line-reference)), and GLIMPS reports how many families met all the selected criteria. If none do, the run stops — lower `-d` and try again.

## Graphical interface

Start it with:

```bash
glimps-gui            # after `pip install .`
python3 GLIMPS_UI.py  # from a checkout
```

The window (rewritten 2026-12-17) has five settings pages in a sidebar — **Run setup**, **Outputs**, **Tree & supports**, **Performance** and **Tools** — and a **Run** page.

- **Every command-line option is available**, including the engine, `--resume`, `--Concordance`, `--No_UFBoot`, `--gpu`, `--seed`, `Weight` filtering and the MMseqs2/IQ-TREE paths. The form is built from the command-line parser itself, and a test fails if an option is ever missing from the GUI.
- **Options that don't apply are greyed out with the reason** (for example "Modern engine only" for concordance factors under the legacy engine), and they are not passed to the pipeline.
- **The Tools page shows which programs your settings need** and whether each was found (Found / Missing / Not needed). A run with a missing tool is stopped before it starts.
- **The command line is shown at the bottom** and can be copied, so any GUI run can be repeated or scripted from a terminal.
- **The Run page** shows the stages (preparation, protein families, alignment, supermatrix, tree and, if selected, concordance), the elapsed time and the live log, with errors in red. **Cancel run** stops the pipeline and every program it started; turn on **Resume** to continue later. **Open results folder** opens `GLIMPSe Output` when the run finishes.
- **Settings are remembered** between sessions (`~/.config/glimps/gui_settings.json` on Linux, `~/Library/Application Support/GLIMPS/` on macOS, `%APPDATA%\GLIMPS\` on Windows).

The GUI runs the same command-line pipeline in a separate process, so results, logs and error messages are identical to a terminal run.

## Output files

Everything is written inside the output directory you selected:

```
Output/
├── Run_Manifest.json        Run configuration + input checksums (written by every run; used by --resume)
├── GLIMPSe Output/          ← the results you will usually want
│   ├── Final_Tree.nwk               Final phylogenetic tree (Newick), if a tree was built
│   ├── Concatenated_Alignment.fasta The supermatrix the tree was built from
│   ├── PA_Matrix.tsv                If --PAMatrix was requested
│   ├── PoCP_Matrix.tsv              If --POCP was requested
│   └── AAI_Matrix.tsv               If --AAI was requested
├── Data/
│   ├── Genomes/             Pre-processed genome files, plus the concatenated file and cluster files
│   ├── Proteins/            One FASTA file per identified protein family
│   ├── Protein Alignments/  Per-family alignments, plus Trimmed_/Weighted_ versions (legacy filtering; modern runs keep only the raw alignments)
│   ├── Concatenated Alignments/     Concatenated_Alignment.fasta (working copy)
│   └── Phylogenetic Trees/  FastTree.nwk and RAxML working/output files (legacy); the two-stage IQTree_stage1/IQTree outputs (modern); Concordance.cf.tree / Concordance.cf.branch and Concordance_Gene_Trees/ when --Concordance is used (modern)
└── Logs/
    ├── Pipeline Log.txt     Families used, alignment length, and the duration of each stage
    ├── Stage_Markers/       Per-stage completion markers written for --resume
    ├── MMseqs_Merges.tsv    Modern engine: every family merge, its rule, identity and coverage (for auditing merges)
    ├── Genome_ID.tsv        Maps each 4-digit genome ID to the original genome name
    ├── CDHIT.txt, HMMBuild.txt, HMMSearch.txt, JACKHMMER.txt,
    │   MAFFT.txt, FastTree.txt, RAxML.txt
    │                        Captured output of each external tool — check these first if a stage fails.
    │                        (trimAl produces no log file; its errors are reported to the
    │                        pipeline's own output instead. On a successful run a log contains
    │                        the tool's output only; the exact command GLIMPS ran is added
    │                        to the log only when that tool fails.)
    └── Amino Acid Identities.tsv    Per-family amino acid identities, if --AAI was requested
```

All matrices are tab-separated. In the **PA matrix** the rows are protein families and the columns are genomes: `1` means the family is present in that genome and `0` means it is absent. Families are ordered by how widely distributed they are, and only families present in **more than one** genome are written to the file — the row count is therefore not the total number of families identified. In the **POCP and AAI matrices** both rows and columns are genomes. Despite their names, POCP and AAI values are stored as **fractions between 0 and 1**, not as percentages or 0–100 scores — multiply by 100 if you need a percentage. The POCP value for a pair of genomes is the published protein-level measure (Qin et al. 2014): the number of proteins of each genome whose family also contains a protein of the other genome, summed over both genomes, divided by the two genomes' total protein counts — including proteins assigned to no family.

## Examples

**Core genome tree only, as fast as possible:**

```bash
python3 GLIMPS_Pipeline.py -i genomes -o results --Fast_Cluster --Fast_Phylogeny
```

**Bacterial marker-gene phylogeny, with a presence/absence matrix:**

```bash
python3 GLIMPS_Pipeline.py -i genomes -o results -m bacteria --PAMatrix
```

**Families for a specific set of proteins, present in at least half the genomes:**

```bash
python3 GLIMPS_Pipeline.py -i genomes -o results -p targets.fasta -d 0.5
```

**Full comparative output — PA, POCP and AAI matrices, single-copy core only, no tree:**

```bash
python3 GLIMPS_Pipeline.py -i genomes -o results \
  --Single_Copy --PAMatrix --POCP --AAI --No_Tree
```

**Run on a fixed number of threads:**

```bash
python3 GLIMPS_Pipeline.py -i genomes -o results -t 8
```

The external tools must be installed before running (the `environment.yml` Bioconda environment is the supported route). To point GLIMPS at specific builds, enter their paths on the GUI's Tools page or use the equivalent command line options — both are checked the same way (existence + executable, without running the tool; see [Command line reference](#command-line-reference)).

## Troubleshooting

| Symptom | Likely cause and fix |
| --- | --- |
| `Required python module, Tkinter, is unavailable` when starting the GUI | Install Tkinter (Linux: `sudo apt-get install python3-tk`). The command line pipeline does not need it. |
| Nothing happens / syntax errors immediately under `python3` | Check `python3 --version`. This branch needs Python **3.10 or newer**. |
| `Unable to execute <tool> dependency. Check binaries and permissions.` | That tool was not found on your `PATH` (or the path given for it does not exist or is not executable). Install the tools with the `environment.yml` Bioconda environment and activate it, or pass the tool's location with the matching `--<tool>` option / GUI Settings field. |
| `<file> is of an unsupported file type and will not be included` | Rename the file to end in `.fasta`, `.fsa`, `.faa` or `.fas`. |
| `No identified proteins meet protein distribution threshold` | No family is present in enough genomes at the current `-d`. Lower `-d`, check that the input files really are protein sequences from related genomes, and (in target/marker mode) that the targets match the genomes. |
| `Less than 2 copies of <family> were identified… will not be included` | In target/marker mode, that family was found in fewer than 2 genomes and cannot be aligned; it is dropped and the run continues. |
| `Homologs for <genome> were not identified for any protein… will be excluded` | That genome shares no retained family with the others — usually a wrong, corrupt or unrelated input file. It is excluded from the concatenation/tree. |
| A stage fails and the run stops (e.g. `CD-HIT Error. Check Logs.`) | Open the matching file in `Logs/` — on a failure it contains the tool's own output plus the exact command GLIMPS ran (successful runs log output only, and trimAl has no log file). Re-running that command by hand is the fastest way to see the real error. |
| A previous run's results have disappeared | Expected: GLIMPS deletes and recreates its output folders at the start of every run (see the warning under [Quick start](#quick-start)). |
| The marker mode stops with `Cannot locate selected PhyEco marker set HMM profiles` / `Unable to detect or extract all PhyEco Markers` | The `PhyEco Marker Protein Families` archive is missing or the folder is not writable. Restore it from the release and make sure GLIMPS can write next to it. |
| The tree differs slightly between runs | The RAxML step uses random seeds by default; the seeds used are recorded in `Logs/Pipeline Log.txt`, and `--seed N` makes the RAxML step reproducible (see [Command line reference](#command-line-reference)). With the legacy engine, using the FastTree-only tree (`--Fast_Phylogeny`) avoids that particular source of variation, although this code makes no guarantee about the determinism of the external tools themselves. |

## Performance notes

- The automatic core mode holds the concatenated proteome and cluster lists in memory and makes several passes over them; memory use is the usual limiting factor on large genome sets.
- `--Fast_Cluster` removes the two HMM refinement rounds and is expected to be a substantial speed-up for the core mode, at the cost of coarser families. No benchmarks are included in this repository, so relative timings are not quantified here.
- AAI calculation is pairwise across all families and genomes and was parallelised in v0.8, but it is still expensive on large inputs; request `--AAI` only when you need the matrix.
- An interrupted run can be resumed with `--resume` (see the command-line notes): stages that completed are skipped via the run manifest and stage markers, and the run continues from the first incomplete stage. Without `--resume` a run always starts fresh and its output folders are recreated.

## Development

The Python 3 port carries a pytest suite in `tests/` (unit and characterisation tests, plus an end-to-end test that runs the real tools when they are available and skips itself when they are not). Run it with:

```
python3 -m pytest tests/ -q
```

GitHub Actions runs the suite on Python 3.10, 3.11 and 3.12 for every push and pull request. Porting history and design notes are in `PORTING_NOTES.md`, `PHASE2_NOTES.md` and `PHASE3_NOTES.md`; the forward roadmap is in `ROADMAP.md`.

Code layout (Phase 3): the implementation lives in the `glimps` package — `glimps/pipeline.py` (the pipeline), `glimps/gui_model.py` (the GUI's option layout, rules, validation and runner; no display needed) and `glimps/ui.py` (the Tk window). The top-level `GLIMPS_Pipeline.py` and `GLIMPS_UI.py` files are thin compatibility shims, so every command shown in this README works exactly as before.

## Version history

#### Version 0.8

- Parallelized AAI calculation
- Numerous bugfixes

#### Version 0.5

- Initial public test release

## Credits

Mobolaji Adeolu, Department of Biochemistry and Biomedical Sciences, McMaster University — Gupta Lab.

GLIMPS builds on CD-HIT, HMMER, MAFFT, FastTree, RAxML and trimAl; please also cite the tools you use when you publish results produced with GLIMPS.

## Citation

If you use GLIMPS in published work, please cite this repository and the thesis:

> Adeolu, M. *GLIMPS: Gupta Lab Integrated Microbial Phylogeny and Supermatrix Pipeline*, version 0.8 (2016); Python 3 port, 2026. https://github.com/Mobolaji-Adeolu/GLIMPS
> >
> Adeolu, M. (2016). *The Application of Molecular Signatures and Phylogenomic Techniques to The Classification and Identification of Prokaryotic Organisms* (Doctoral dissertation). Available at: https://macsphere.mcmaster.ca/items/cf688d71-fb22-48e3-b530-5af116e77880 — see Chapter 6: "GLIMPS: A User-Friendly Pipeline for the production of Core Genome and Concatenated Protein based Phylogenetic Trees and Protein based Comparative Genomic Analyses."

## Licence

**GNU General Public License v3** — Copyright (c) 2016 Mobolaji Adeolu. See the `LICENSE` file in this repository for the full text.