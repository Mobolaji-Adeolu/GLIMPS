# Changelog

What changed in each GLIMPS release. See [README.md](README.md) for how to use GLIMPS, and for how GLIMPS v1 and GLIMPS v2 differ.

**[changes results]** marks a change that can give you a different tree or different numbers from the same input. Everything else affects speed, messages or convenience only.

---

## Unreleased (changes since 2.1.1)

### Fixed

- **`--resume` no longer stops with an MMseqs error.** This happened when a core-genome run of GLIMPS v2 was interrupted late in family finding. It affects 2.0.0 to 2.1.1. A run that stopped this way can now be resumed. Results are not affected.

---

## 2.1.1 (2 January 2027)

Moves GLIMPS v2 to IQ-TREE 3, which corrects the site values (sCF) from `--Concordance`. **If you used sCF values from an earlier GLIMPS v2 run, work them out again.** You don't need to repeat the run: the entry below gives the command.

### Changed

- **GLIMPS v2 now uses IQ-TREE 3 (3.1.4) instead of IQ-TREE 2 (2.3.6). [changes results]** Only the sCF values from `--Concordance` change. Trees, branch lengths, SH-aLRT, UFBoot and gCF were identical in our comparison runs.
  - IQ-TREE 2.3.6 has an error that made it skip about half or more of the usable sites when it worked out sCF. On 100 real genomes the average sCF was 51 instead of 61, and single branches were up to 42 points too low.
  - To correct the sCF of a finished run, run this in its output folder. The new values are in `sCF.cf.stat`. (`--resume` would keep the old ones.)

    ```bash
    iqtree3 -te "Data/Phylogenetic Trees/IQTree.treefile" -s "GLIMPSe Output/Concatenated_Alignment.fasta" -m LG+F+G4 --scfl 100 --prefix sCF
    ```

  - **You need to install IQ-TREE 3.** Its program is called `iqtree3`, not `iqtree2`. If you installed GLIMPS from source, create the Conda environment again from `environment.yml`.
  - Take `--iqtree iqtree2` out of saved commands. IQ-TREE 2 still runs if you name it, but its sCF values are wrong.

### Known issue

- **`--resume` can stop with an MMseqs error.** This happens when a core-genome run of GLIMPS v2 was interrupted late in family finding. It affects 2.0.0 and 2.1.0 too. Delete the folder `Data/Genomes/MMseqs_Work` in the output folder, then resume again. Results are not affected.

---

## 2.1.0 (31 December 2026)

Adds a genome comparison report and fixes several errors in 2.0.0. **Repeat a 2.0.0 run if it:**

- used target mode (`-p`)
- was interrupted while finding or aligning families, and then resumed
- used `--Alignment_Filtering Weight` when a genome lacked one of the families
- used `--gpu`

The entries below explain what went wrong in each case. Other GLIMPS v2 runs give the same results in 2.1.0, unless an HMMER or trimAl step failed unnoticed.

### Added

- **Genome comparison report (`--Genome_Report`).** A web page and data files built from the protein families of a core-genome run. It summarises the pan-genome, flags genomes that look incomplete or contaminated, and lists every family and its members. With `--AAI` or `--POCP` it also shows those tables as heatmaps in tree order and lists the genome pairs near the usual species and genus cut-offs. No other output changes.
- **Marker-gene check (`--Marker_Check`).** Used with `--Genome_Report`, it also flags genomes that look like a mixture of two, by counting single-copy marker genes. It needs HMMER's `hmmsearch`.

### Fixed

- **Target mode (`-p`) now keeps every target. [changes results]** Each target is matched to its own results, whatever its FASTA header looks like.
  - Before, targets with similar headers (`gene1` and `gene10`, accession numbers alone, or two proteins with the same description) were joined into one family without a warning. In a test, 4 of 20 usable families were left. A joined family could also mix unrelated proteins.
  - UniProt headers, and most headers with a description, stopped the run with an error.
  - A target file that can't be found now stops the run. Before, GLIMPS quietly ran core-genome mode instead.
  - `--resume` now refuses if the target file has changed.
- **`--Alignment_Filtering Weight` works when a genome lacks a family. [changes results]** Before, that genome's gaps were added to another genome's sequence, so the concatenated alignment was wrong and the tree step failed. Runs where every genome had every family are unchanged.
- **`--resume` could reuse bad alignments. [changes results]** This affects only runs made with 2.0.0 that were interrupted and then resumed.
  - GLIMPS v1, interrupted while finding families: the resumed run could finish normally with families missing (142 instead of 275 in a test).
  - Both versions, interrupted while aligning families with `--AAI`: an alignment cut off halfway was kept, which gave wrong AAI values or a crash.
  - If you resumed a run after stopping at either point, run it again from the start.
- **Repeat runs of GLIMPS v1 now give the same families. [changes results]** CD-HIT could group a few proteins differently each time it ran. In a test, 1 of 291 core families was affected. CD-HIT now uses one thread, which is slower: up to 19 minutes instead of 6 on 100 genomes.
- **A failed HMMER or trimAl step now stops the run.** Before, the run could finish normally with a family split or missing. Runs without failures are unchanged.

### Removed

- **`--gpu`, and "Use the GPU for MMseqs2" in the window. [changes results]** It made GLIMPS v2 slower, and its results differed slightly from a normal run's. This affects only runs that used it: take `--gpu` out of saved commands, because GLIMPS now stops with an error if it's there.
  - In our tests on real genomes with an RTX 5070 Ti and 6 CPU threads, the steps it changes (family merging and PoCP) took 2 times as long on 25 genomes and 2.7 times as long on 99.
  - PoCP from 2.0.0 runs with `--gpu` was up to 3.6 points too low on simulated genomes and up to 1.5 points too high on real ones. To correct it, run again without `--gpu`.
  - A 2.0.0 run that used `--gpu` and was interrupted can't be resumed. Start it again.

---

## 2.0.0 (24 December 2026)

The first release since 0.8 (2016). It contains two pipelines: **GLIMPS v2**, which is new and the default, and **GLIMPS v1**, the original pipeline brought up to date (`--engine v1`).

### New: GLIMPS v2

- **Faster family finding.** MMseqs2 replaces CD-HIT and HMMER, and is about 11 to 15 times faster.
- **New tree method.** IQ-TREE 2 replaces FastTree and RAxML, with the LG+F+G4 model. Each branch gets two support values, SH-aLRT and ultrafast bootstrap. Alignments are not trimmed by default.
- **Options for large datasets.** `--Fast_Phylogeny` gives a much faster tree without the bootstrap values, `--Max_Memory` limits memory use, and `--gpu` uses an NVIDIA graphics card for MMseqs2.
- **`--Concordance`** measures how many genes and sites agree with each branch.

### Changed in GLIMPS v1

GLIMPS v1 keeps the original method, but it does not repeat 0.8's numbers exactly. In tests on nine Bacillota and eight Pseudomonadota genomes, both gave the same trees, but the numbers below changed.

- **More complete protein families. [changes results]** Two groups of proteins are now joined when together they cover every genome exactly once. 0.8 refused to, which split many families that belong together. Core families went from 221 to 291 in the first group and from 155 to 308 in the second.
- **PoCP follows the published method. [changes results]** It now uses the definition of Qin et al. (2014), measured with MMseqs2. 0.8 worked it out from its own families, and its values were about 20 points higher on average in both groups. Don't compare PoCP from 0.8 with newer values or with published cut-offs.
- **Marker proteins come from GTDB. [changes results]** The sets `bac120` (bacteria) and `ar53` (archaea) replace the 17 PhyEco sets from 2013. Trees made with the old sets can't be compared directly with new ones.
- **MAFFT replaces Clustal Omega. [changes results]** MAFFT aligned more accurately in tests with known answers, most clearly for distant relatives. On real genomes the effect was small: the same trees, and AAI within 1 point.
- **Better choice among gene copies. [changes results]** When a genome has several copies of a protein, GLIMPS keeps the copy most like the other genomes' versions, not the first one listed.
- **AAI compares different genomes only. [changes results]** 0.8 could use a comparison between two copies in the same genome by mistake.
- **Uncommon amino-acid letters are kept. [changes results]** 0.8 deleted O, U, B, Z, J and X.
- **Family files and tables now match. [changes results]** Row `Protein_Family_N` of the presence/absence table is always the family in `Protein_Family_N.fasta`.
- **The tree keeps its support values. [changes results]** 0.8 lost them when DendroPy was installed.
- **File order no longer matters. [changes results]** 0.8 numbered genomes in whatever order the computer listed the files. GLIMPS now sorts them by name.
- **Rare cases fixed. [changes results]** The last group in each CD-HIT file is no longer dropped, and families exactly at the `-d` cut-off are always counted.

### New in both versions

- **`--resume`** continues an interrupted run. It refuses if the settings or input files have changed.
- **`--seed`** makes tree searches repeatable. Seeds and the exact tree commands are recorded in the log.
- **New graphical window.** It shows the matching command line, checks which programs are installed, and shows live progress with a Cancel button.
- **New ways to install:** pip, a container image and a Bioconda recipe, plus a Snakemake workflow for batch runs.

### Other changes since 0.8

- GLIMPS now needs Python 3.10 or newer. Version 0.8 used Python 2.
- The external programs are no longer included in the download. Install them with the Conda environment file, `environment.yml`. GLIMPS asks only for the programs your settings use.
- Without `-i` and `-o`, GLIMPS uses `Input` and `Output` in the folder you run it from, not in the folder where GLIMPS is installed.
- A failed alignment or tree step now stops the run with an error and a non-zero exit status. In 0.8 a family whose alignment failed could be left out without stopping the run.
- `-d` accepts every value from 0 to 1. Some values, such as 0.7, used to be rejected.
- GLIMPS v1 accepts a relative output folder, such as `-o my_results`. This used to stop at the tree step.
- The code is licensed under GPL version 3 or later. The bundled GTDB marker profiles are CC BY-SA 4.0.

---

## 0.8 (2016)

The original release, from the Gupta Lab at McMaster University. Described in Chapter 6 of: Adeolu, M. (2016). *The Application of Molecular Signatures and Phylogenomic Techniques to The Classification and Identification of Prokaryotic Organisms* (Doctoral dissertation). MacSphere: https://macsphere.mcmaster.ca/items/cf688d71-fb22-48e3-b530-5af116e77880
