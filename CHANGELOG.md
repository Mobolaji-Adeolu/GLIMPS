# Changelog

This file explains how GLIMPS has changed and why, in plain language. It replaces the separate design notes the project used to keep (`PORTING_NOTES.md`, `PHASE2_NOTES.md` to `PHASE6_NOTES.md`, `PHASE6_REASSESSMENT.md`, `ROADMAP.md` and the draft v1.0.0 release notes). Those files are still in the repository's history if you ever need the full detail: check out commit `7a76199` or earlier.

**A few terms used below**

- **Proteome**: all the proteins of one genome, in one FASTA file. GLIMPS takes one per genome.
- **Protein family**: the same protein (more precisely, closely related versions of it) found across several genomes.
- **Core genome**: the families present in most of your genomes. GLIMPS builds its tree from these.
- **Alignment and supermatrix**: each family's proteins are lined up position by position (an alignment). The alignments are then joined end to end into one long table, the supermatrix, which the tree is built from.
- **Support value**: a number on each branch of the tree saying how strongly the data back that branch. Higher means more confident.
- **Results-changing**: a change that can give you a different tree or different numbers from the same input. These are marked **[changes results]**. Everything else changes speed, messages or convenience only.

---

## GLIMPS v1 and GLIMPS v2 at a glance

GLIMPS contains two complete pipelines. You choose one with `--engine v2` (the default) or `--engine v1`. Until December 2026 they were called the *modern* and *legacy* engines, and those names still work.

| | GLIMPS v1 (the original, 2016) | GLIMPS v2 (default) |
|---|---|---|
| Finding core families | CD-HIT clustering at 90%, 80%, 70% and 60% identity, then two rounds of HMMER profile searches | MMseqs2 clustering at the same four thresholds, then two rounds of MMseqs2 profile searches. About 11-15 times faster on the same data |
| Aligning families | MAFFT | MAFFT |
| Cleaning alignments | trimAl removes poorly aligned columns (or weights them) | No trimming by default. Testing showed trimming changed no well-supported branch and cost a whole stage |
| Building the tree | FastTree builds a tree, then RAxML 8 polishes it | IQ-TREE 2: a fast search, then a thorough search that also computes the support values |
| Support values on the tree | One value per branch (SH-like, from RAxML) | Two values per branch: SH-aLRT and ultrafast bootstrap (UFBoot) |
| Large-dataset options | `--Fast_Phylogeny` for a faster tree stage, `--resume` for interrupted runs | `--Fast_Phylogeny` for a much faster tree stage, `--Max_Memory` to cap memory, checkpoint resume inside the tree stage |
| Extra analyses | none | `--Concordance` (how many genes and sites agree with each branch) |
| Best for | Reproducing results made with the original GLIMPS | New analyses |

Both versions share the same input handling, the three modes (core genome, target proteins, marker proteins), the matrices (presence/absence, PoCP, AAI) and the output layout.

**How they compare on real data** (50 Enterobacterales genomes on a 12-thread desktop, December 2026):

| | GLIMPS v1 | GLIMPS v2, default | GLIMPS v2, `--Fast_Phylogeny` |
|---|---|---|---|
| Total time | 4 h 8 min | 5 h 55 min | 47 min |
| Finding families | 87 min | 6 min | 7 min |
| Tree stage | 2 h 21 min | 5 h 25 min | 12 min |
| Peak memory | 9.4 GiB | 13.9 GiB | 12.4 GiB |

The GLIMPS v2 runs gave the same tree. The GLIMPS v1 tree differed from them at one hard-to-resolve branch inside the *E. coli*/*Shigella* group. At 15 genomes the two versions took about the same time (50 minutes each). GLIMPS v2's default tree stage is slower than v1's because its second IQ-TREE search is thorough. On this dataset that search found the same tree as the fast first search, which is why `--Fast_Phylogeny` (skip the second search) gives the same tree in a fraction of the time.

---

## Unreleased

- **Checked against published results (30 December 2026).** 100 bacteria, half gram-positive and half gram-negative, from 14 phyla. No code changed; this shows how far to trust each output.
  - *PoCP:* within 0.5 points of a [2025 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12622232/) on all 78 pairs compared. The comparison uses the study's POCPu values, which count each protein once, as GLIMPS does.
  - *AAI:* 1.9 points from the EzAAI program on average over 114 pairs, and at most 7.4, between genomes of different phyla.
  - *Tree (`--Fast_Phylogeny`):* 80 of 97 branches match the tree in GTDB release 214. Every phylum, class, family and genus with two or more genomes grouped correctly, but 2 of 21 orders did not. Most of the branches that differ had high support, so high support alone does not settle deep relationships.
  - *Repeatability:* a cloud machine and a desktop gave identical tables and the same tree. Support values differed by at most 0.9 points.
- **Fixed: `--resume` could reuse bad alignments from an interrupted run. [changes results]**, but only for runs that were interrupted and resumed. A run that was never interrupted gives the same results as before.
  - *GLIMPS v1, stopped while finding families:* the resumed run kept alignments from the earlier attempt, although v1 renumbers families as it goes. It could finish normally with families missing. In a test on 669 proteins from five real genomes it found 142 families instead of 275. These files are now cleared.
  - *Both versions, stopped while aligning families with `--AAI`:* an alignment cut off halfway was kept, which gave wrong AAI values or a crash later on. Each alignment is now compared with its family's proteins on resume, and incomplete ones are made again.
  - If you have resumed a run after an interruption at either point, run it again from the start to be sure of its results.
- **New: genome comparison report, `--Genome_Report` (29 December 2026).** An optional web page and data files, built from the protein families a core-genome run already finds. It summarises the pan-genome (core, accessory and unique families, and whether it is still growing) and flags genomes that look incomplete or contaminated. Adding `--Marker_Check` also flags genomes that look like a mixture of two, by counting GTDB's single-copy marker genes; only this check needs HMMER's `hmmsearch`. The data files list every family, its copies in each genome and its original protein names, for further analysis. With `--AAI` or `--POCP` it also shows those tables as heatmaps in tree order and lists the genome pairs near the usual species and genus cut-offs. Off by default. No other result changes, with or without it.

---

## 2.0.0 (23 December 2026)

The first release since 0.8. The version number 2.0.0 was chosen so that it is not confused with "GLIMPS v1": this release contains both GLIMPS v1 and GLIMPS v2. Everything below, down to 0.8, is part of it.

### Naming (20 December 2026)

- The legacy engine is now **GLIMPS v1** and the modern engine **GLIMPS v2**, everywhere you see them: `--help`, messages, the graphical interface (GUI), the README and the helper scripts.
- `--engine` takes `v1` or `v2`. The old `legacy` and `modern` still work, so existing commands, settings files and Snakemake configs keep working, and so does resuming a run started before the rename. Runs now print "Pipeline version: GLIMPS v1" or "GLIMPS v2" at the start.
- No results change.

### Graphical interface

- **Rewritten (17 December 2026).** A sidebar with pages (Run setup, Outputs, Tree & supports, Performance, Tools, Run), live checks of which external programs are installed, the exact command line shown at the bottom (so any run can be repeated in a terminal), a stage tracker, a live log, a Cancel button and remembered settings. It runs the same command-line pipeline in the background, so results are identical to a terminal run. Every command-line option is in the GUI, and a test fails if one is ever left out.
- **Reviewed (20 December 2026).** The window now scales properly on high-resolution screens. Before, the text grew but the layout did not, so labels were cut off at 150-200% display scaling. Options that don't apply are greyed out with a readable reason. The sidebar shows which version is selected.

### Large datasets (GLIMPS v2)

- **The two quick tree options became one (20 December 2026).** GLIMPS v2 had two quick options that produced the same tree: `--No_UFBoot` (the quick search, then SH-aLRT support worked out on that tree) and, briefly, a `--Fast_Phylogeny` that ran a single quick search on its own. Measurements showed the searching second step never changed the tree the quick search found, so there is now a single quick option: `--Fast_Phylogeny`, which works the first way — a quick search, then SH-aLRT support scored on that tree, with no UFBoot and no thorough second search. On 50 genomes it gave the same tree as the default in 47 minutes instead of 5 h 55 min; you lose the UFBoot values, so it is an opt-in choice. The name now matches GLIMPS v1, where `--Fast_Phylogeny` is also the quick option and still means "FastTree only, skip RAxML". `--No_UFBoot` also works again as another name for the same option (23 December 2026); because the method itself did not change, a run interrupted under either name can be resumed under the other. Resuming a GLIMPS v2 fast run started under an earlier meaning of the flag (the FastTree-only era, or the brief single-search variant) is refused, so one run never mixes two tree methods. The default is unchanged.
- **`--Max_Memory` (18 December 2026).** Caps IQ-TREE's memory (for example `--Max_Memory 12G`). IQ-TREE then recalculates instead of storing, so it runs slower (6% longer on the 50-genome test, up to 1.8 times as long on small tests) but gives the identical tree. After IQ-TREE's first stage, GLIMPS prints how much memory the rest of the tree stage is expected to need, and warns if that is more than the computer has free. Memory use peaks about 8% above the cap, so set the cap to no more than about 90% of free memory. Since 19 December the estimate accounts for fast runs needing about 11% less memory.
- **Resume keeps IQ-TREE's work (17 December 2026).** An interrupted tree stage used to start again from scratch, losing hours. Now a finished first stage is reused, and an interrupted second stage continues from IQ-TREE's own checkpoint.

### Changes to results

These were each tested before adoption and change what GLIMPS reports. Results made before them are not directly comparable.

- **[changes results] Marker proteins use their own score cutoffs (23 December 2026).** Marker mode used to judge every marker by one strict E-value cutoff. Each GTDB marker profile carries its own published score cutoff, and GLIMPS now applies them the way GTDB-Tk does: TIGRFAM markers at their noise cutoff and Pfam markers at their gathering cutoff. This can both recover genuine markers the old rule missed and reject distant relatives it accepted. On the six-genome bacterial test set, `bac120` goes from 119 families to all 120 (the secE marker is recovered); on the four-archaeon test set, `ar53` goes from 53 families (the count after the exact-name fix below) to 52, with 51 passing the distribution check either way; and `ar53` run on bacteria drops from 19 families to 7, because distant bacterial relatives no longer count as archaeal markers. The core-genome and target-protein modes are unchanged, and resuming a marker run started under the old cutoff is refused, so one run never mixes two cutoff schemes.
- **[changes results] Archaeal marker names are matched exactly (23 December 2026).** In the ar53 marker set, one marker's name (Ribosomal_L1) is the beginning of another's (Ribosomal_L10), and GLIMPS matched names loosely enough that the first marker's proteins were filed under the second. The Ribosomal_L1 family therefore never appeared in ar53 results, and a genome missing Ribosomal_L10 could be reported as having it, with the wrong protein in its place. Names are now matched exactly: ar53 runs gain the Ribosomal_L1 family (the four-archaeon test set goes from 52 families to 53), and Ribosomal_L10 contains only true copies. The bacterial set (bac120) has no such name pair and is unchanged, as are the core-genome and target-protein modes.
- **[changes results] Marker proteins now come from GTDB (20 December 2026).** Marker mode (`-m`) used to offer 17 sets from the PhyEco collection, which has not been updated since 2013. It now offers the two marker sets of the Genome Taxonomy Database (GTDB) — the standard sets the field uses, kept current with each GTDB release: `bac120` (120 marker proteins for bacteria) and `ar53` (53 for archaea). Marker-mode results change completely: a tree made with the old sets cannot be compared with one made with these. The default core-genome mode and target mode are unaffected, and resuming a marker run started with an old set is refused, so one run never mixes two marker libraries. The profiles are GTDB release R232, taken from the GTDB-Tk reference data; the marker proteins themselves are Pfam and TIGRFAMs models that GTDB selected. GTDB data are shared under the Creative Commons Attribution-ShareAlike 4.0 licence (CC BY-SA 4.0) — see `GTDB Marker Protein Families/LICENCE_AND_ATTRIBUTION.md` for the full note and citations. One honest limit found in testing: some archaeal markers are proteins that archaea and bacteria share (ribosomal proteins and the like). With the per-model score cutoffs described above, running `ar53` on bacteria finds 7 of the 53 markers, all of them shared machinery of that kind; the rest are archaea-only in practice.
- **[changes results] GLIMPS v1 trees keep their support values (18 December 2026).** The support numbers were always computed, but when the optional DendroPy package was installed they could be lost when the final tree was re-formatted. They are now kept.
- **[changes results] PoCP follows the published method (16-17 December 2026).** PoCP (percentage of conserved proteins) is now calculated as Qin et al. (2014) define it. A protein counts as conserved if it has a match in the other genome with e-value below 1e-5, more than 40% identity and more than 50% of its length aligned. The match is found by an MMseqs2 all-against-all search, and the count is divided by each genome's *total* number of proteins. Before, conservation was judged by GLIMPS's own families and divided by family-based totals, which missed distant matches and inflated the values (one test pair went from 0.93 to 0.81). A pair's value no longer depends on which other genomes are in the run. `--POCP` now needs MMseqs2 in both versions.
- **[changes results] Better choice among duplicate genes (17 December 2026).** When a genome has more than one copy of a protein in a family, GLIMPS now keeps the copy most similar to the other genomes' versions, instead of whichever was listed first. One known limit: in families that mix two related sub-families, different genomes can end up contributing copies from different sub-families.
- **[changes results] Concordance uses the likelihood-based site measure (17 December 2026).** IQ-TREE itself warns against the older parsimony version.
- **[changes results] Concordance counts every family tree (17 December 2026).** The `--Concordance` agreement check could fail, or leave some family trees out of the count, because some trees had a formatting quirk at their root. It now uses every family tree — all 2,679 of them on the standard test set.
- **[changes results] Unusual amino-acid letters are kept (16 December 2026).** The letters O, U, B, Z, J and X are valid protein codes (for example U is selenocysteine), but input processing used to delete them. They are now kept. RAxML cannot read U, O or J, so GLIMPS v1 gives RAxML a copy of the supermatrix with those three changed to X. All other files keep the true letters.
- **[changes results] Family-merging rule (16 December 2026).** Two clusters can now be merged when together they cover every genome exactly once. The old rule refused this, which left some genomes missing from families that were still counted as core.
- **[changes results] AAI (16 December 2026).** Average amino-acid identity no longer lets a comparison between two copies inside the same genome overwrite the comparison between genomes.
- **[changes results] Presence/absence matrix labels (16 December 2026).** Row `Protein_Family_N` now always matches file `Protein_Family_N.fasta`. A filtering step used to shift the labels by one.
- **[changes results] GLIMPS v1 no longer drops the last CD-HIT cluster (16 December 2026).** A bug carried over from 2016 discarded the final cluster in every CD-HIT output file.
- **[changes results] GLIMPS v2 tree method (15-16 December 2026).** The FastTree starting tree was dropped (its shape was costing likelihood), the model is LG+F+G4 (the "+I" part was dropped after tests showed it did not change the tree), and the search runs in the two stages described above. Checked against full searches: same tree, and support values within normal run-to-run variation.
- **[changes results] Borderline families at the `-d` cutoff (16 December 2026).** A rounding edge case at the exact `--Proportion` threshold could count a family inconsistently. It is now counted the same way every time.
- **[changes results] Same input, same answer (15 December 2026).** A run's results could depend on the order the genome files happened to be read in, and on the order the family search processed them, so repeat runs did not always agree. Both are fixed: the same input now gives the same results on every run and every machine.
- **[changes results] GLIMPS v2 no longer trims alignments (15 December 2026).** v2 keeps each family's full alignment instead of cutting poorly aligned columns first. GLIMPS v1 still trims.

### Other fixes (no change to results)

- **Default folders are now in the working directory (23 December 2026).** If you run GLIMPS without `-i` and `-o`, it used to look for `Input` and write `Output` next to the GLIMPS program itself — for an installed copy, that meant inside the install folder, which may not even be writable. It now uses `Input` and `Output` in the folder you run it from, as the README's option table always said. If your scripts relied on the old location, pass `-i` and `-o` explicitly. Results from the same inputs are unchanged.
- **`--version`, and warnings for ignored options (23 December 2026).** `glimps --version` prints the release version; it is also shown in the window's sidebar and recorded in Snakemake run manifests. Options that do not apply to the chosen mode or version — for example `--POCP` in marker mode, or `--gpu` with GLIMPS v1 — now print a warning instead of being silently ignored. No results change.
- **The reported version is always the copy you ran (24 December 2026).** If you ran a downloaded copy of GLIMPS on a computer where another GLIMPS version was also installed, `--version`, the window and the Snakemake run manifest showed the installed copy's version. They now show the version of the copy that runs. No results change.
- **Licence details include the GTDB markers (23 December 2026).** The package metadata (`pyproject.toml`, the Bioconda recipe, the Zenodo record) and the README now say that the GLIMPS code is GPL-3.0-or-later (version 3 or any later version) and that the bundled GTDB marker profiles are CC BY-SA 4.0, and both licence files are installed with the package. The Bioconda recipe's test step also now works and checks that the marker profiles are installed.
- **`--No_UFBoot` works again, as another name for `--Fast_Phylogeny` (23 December 2026).** The quick tree option used to be called `--No_UFBoot`; when the two quick options became one (20 December, above) that name was retired, so old commands using it stopped with an error. It is now accepted again and means exactly the same as `--Fast_Phylogeny`, in both GLIMPS v1 and v2 — same tree, same support values, and a run started under one name can be resumed under the other. No results change.
- **Marker mode works in installed copies (23 December 2026).** If you installed GLIMPS with pip (or use the container), choosing a marker set (`-m bac120` or `-m ar53`) stopped straight away, saying it could not find the marker profiles. The profiles were not included in the installed package, and GLIMPS was looking for them in the wrong place. They are now packaged with GLIMPS and found wherever you run it from. Running from a downloaded copy of the code worked before and still does. No results change.
- **GLIMPS v1 accepts a relative output folder (23 December 2026).** With GLIMPS v1, an output folder given as a plain name (`-o my_results`, as in the README example) stopped at the tree step with "RAxML Error". RAxML mishandles relative folder names, so GLIMPS now passes it the full path. The tree is identical to the one an absolute path gives. No results change.
- **`--resume` (16 December 2026).** An interrupted run can continue where it stopped. Each run records its settings and a checksum of every input file, and refuses to resume if anything differs, so two different runs are never mixed.
- **Only the programs a run needs are required (16 December 2026).** A GLIMPS v2 run no longer fails because CD-HIT, which it never uses, is missing.
- **Failures are no longer hidden (16-17 December 2026).** A failed MAFFT alignment, or an IQ-TREE, FastTree or RAxML run that crashed, now stops the run with an error. Before, a family could silently vanish or a half-finished tree could be reported as final.
- **`-d` accepts every value from 0 to 1 (17 December 2026).** Ten values such as 0.7 and 0.95 were rejected because of a rounding quirk.
- **`--gpu` also speeds up the PoCP search** (GLIMPS v2), falling back to the CPU if needed.
- **MMseqs2 is pinned to release 20** in `environment.yml`, so installs made at different times give the same results.
- **`scripts/compare_runs.py`** compares finished runs: whether the two IQ-TREE stages found the same tree, how the second stage stopped, support counts, and how GLIMPS v1 and v2 trees differ.

### Options tested and not adopted

- **Shortening IQ-TREE's second search (`-nstop`)**: saved 1-2% at 50 genomes and changed nothing, because the search keeps finding small improvements.
- **EBG**, a machine-learning estimate of classic bootstrap support (RAxML-NG): accurate on average, but off by about 11 points on the branches where support actually matters. UFBoot and SH-aLRT tracked the classic bootstrap more closely there.
- **RAxML with the Gamma model in GLIMPS v1**: about three to five times slower than the setting v1 uses now, and it gave the same tree.
- **PMSF models** and **fastANI**: not adopted.

### Python 3 revival (14 December 2026)

This work was first prepared as version 1.0.0, which was never released. The 2016 pipeline was brought back to life in four steps, each checked against the original's output.

- **Port to Python 3.** A faithful translation, checked against a run of the 2016 version: identical matrices and the same tree. Added an automated test suite, run on every change.
- **Hardening.** `--seed` for reproducible trees, with the seeds and exact commands recorded in the log. Failures now return an error code, so scripts can detect them. A crash on real data was fixed.
- **Structure.** The code became a Python package. The 2016 bundled program binaries were removed; programs now come from the Conda/Bioconda environment in `environment.yml`. MAFFT replaced Clustal Omega as the aligner (same results on the test set).
- **GLIMPS v2 added and made the default.** MMseqs2 and IQ-TREE 2 in place of CD-HIT/HMMER and RAxML. On 6 test genomes its core families matched GLIMPS v1's within 2%, and it found families roughly 11 to 15 times faster. On the project's standard 6-genome test set, GLIMPS v2 finds 2,679 core families. MMseqs2 can optionally use a GPU, but on newer NVIDIA cards (tested on an RTX 5070 Ti) the current build cannot use the GPU and falls back to the CPU automatically.
- **Packaging:** a Snakemake workflow for batch runs (in `workflow/`), and a Bioconda recipe plus Docker and Apptainer container definitions (in `packaging/`; the Bioconda package will be submitted following this release).

## 0.8 (2016): original release

Gupta Lab, McMaster University. Core-genome identification with CD-HIT and HMMER, Clustal Omega alignment, FastTree and RAxML trees, presence/absence, PoCP and AAI matrices, PhyEco marker and target-protein modes, and a graphical interface. Described in: Adeolu, M. (2016). *The Application of Molecular Signatures and Phylogenomic Techniques to The Classification and Identification of Prokaryotic Organisms* (Doctoral dissertation). MacSphere: https://macsphere.mcmaster.ca/items/cf688d71-fb22-48e3-b530-5af116e77880 (Chapter 6 covers GLIMPS).
