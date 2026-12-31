# GLIMPS: Gupta Lab Integrated Microbial Phylogeny and Supermatrix Pipeline

GLIMPS builds an evolutionary tree (a phylogeny) of bacteria or archaea from their proteins. You give it one protein file per genome. It finds the proteins those genomes have in common, lines them up, joins them into one large data table and builds a tree from it. It can also produce tables that compare every pair of genomes. You can use it from a graphical window or from the command line.

GLIMPS was written in 2016 in the Gupta Lab at McMaster University and brought up to date in 2026. For what changed and why, see [CHANGELOG.md](CHANGELOG.md).

---

## Contents

- [Words used in this guide](#words-used-in-this-guide)
- [GLIMPS v1 and GLIMPS v2: which should I use?](#glimps-v1-and-glimps-v2-which-should-i-use)
- [What happens during a run](#what-happens-during-a-run)
- [Installing GLIMPS](#installing-glimps)
- [Preparing your input](#preparing-your-input)
- [Running GLIMPS](#running-glimps)
- [The graphical interface](#the-graphical-interface)
- [The three ways of choosing proteins](#the-three-ways-of-choosing-proteins)
- [What you get back](#what-you-get-back)
- [Large datasets: time and memory](#large-datasets-time-and-memory)
- [All command-line options](#all-command-line-options)
- [Troubleshooting](#troubleshooting)
- [For developers](#for-developers)
- [Credits, citation and licence](#credits-citation-and-licence)

---

## Words used in this guide

- **Genome / proteome:** a proteome is the full list of proteins of one genome. GLIMPS takes one proteome per genome, as a FASTA file.
- **Protein family:** the same protein found in several genomes, as slightly different versions.
- **Core genome:** the protein families found in most of your genomes. The tree is built from these.
- **Alignment:** a family's proteins lined up position by position, so that matching amino acids sit in the same column.
- **Supermatrix:** all the family alignments joined end to end into one long table, with one row per genome.
- **Tree / phylogeny:** a branching diagram of how the genomes are related, written as a Newick file (`.nwk`) that tree viewers such as iTOL, FigTree or Dendroscope can open.
- **Support value:** a number on each branch saying how strongly the data back that grouping. Higher means more confident.
- **Thread:** one CPU core's worth of work. More threads means faster runs on a multi-core computer.

---

## GLIMPS v1 and GLIMPS v2: which should I use?

GLIMPS contains two complete pipelines. They take the same input, offer the same ways of choosing proteins and produce the same kinds of output. They differ in the programs they use to find protein families and to build the tree.

**Use GLIMPS v2 (the default) for new work.** Use GLIMPS v1 when you want the original method, for example to extend an earlier study.

**GLIMPS v1 does not repeat the numbers of version 0.8 exactly.** It follows the same steps, but with corrections and with MAFFT in place of Clustal Omega. In tests on two bacterial groups, both versions gave the same tree, but v1 found many more core families (291 against 221, and 308 against 155), and its PoCP values were about 20 points lower on average, because they now follow the published definition. To add genomes to a study made with 0.8, run all of its genomes again. [CHANGELOG.md](CHANGELOG.md) lists every difference.

| | GLIMPS v1 (`--engine v1`) | GLIMPS v2 (`--engine v2`, default) |
|---|---|---|
| Origin | The original 2016 pipeline | Added in 2026 |
| Finding protein families | CD-HIT groups similar proteins at 90%, 80%, 70% and 60% identity, then HMMER refines the groups in two rounds | MMseqs2 does the same grouping at the same thresholds, then refines in two rounds. About 11-15 times faster |
| Lining up proteins | MAFFT | MAFFT |
| Cleaning up alignments | trimAl removes badly aligned columns (`Trim`) or down-weights them (`Weight`) | Alignments are used as they are in `Trim` mode, because testing found trimming changed no well-supported branch. `Weight` mode still uses trimAl |
| Building the tree | FastTree makes a first tree, then RAxML 8 improves it | IQ-TREE 2 makes a quick first tree, then a thorough second search improves it and measures support |
| Support values | One per branch (SH-like) | Two per branch, SH-aLRT and ultrafast bootstrap (UFBoot), written as `SH-aLRT/UFBoot` |
| Fast option | `--Fast_Phylogeny`: FastTree tree only, no RAxML | `--Fast_Phylogeny`: a quick IQ-TREE search, then SH-aLRT support scored on that tree (no UFBoot) |
| Extra features | none | `--Max_Memory` (memory cap), `--Concordance` (how many genes and sites agree with each branch), `--gpu` (graphics-card acceleration for MMseqs2), resume from inside the tree stage |
| Programs needed | CD-HIT, HMMER, MAFFT, trimAl, FastTree, RAxML | MMseqs2, MAFFT, IQ-TREE 2 (plus trimAl for `Weight`, FastTree for `--Concordance`) |

In both versions, marker mode also needs HMMER's `hmmsearch` and target mode its `jackhmmer`, and `--POCP` needs MMseqs2. `--Marker_Check` needs `hmmsearch`. GLIMPS checks for exactly the programs your settings use before it starts.

**How long does it take?** On 50 Enterobacterales genomes on a 12-thread desktop:

| | GLIMPS v1 | GLIMPS v2 | GLIMPS v2 with `--Fast_Phylogeny` |
|---|---|---|---|
| Whole run | 4 h 8 min | 5 h 55 min | 47 min |
| Finding families | 87 min | 6 min | 7 min |
| Building the tree | 2 h 21 min | 5 h 25 min | 12 min |
| Most memory used | 9.4 GiB | 13.9 GiB | 12.4 GiB |

All three gave nearly the same tree. The two GLIMPS v2 runs agreed exactly, and GLIMPS v1 differed at one hard-to-resolve branch inside the *E. coli*/*Shigella* group. GLIMPS v2's default is slow on large sets because its second, thorough IQ-TREE search is what produces the UFBoot values. If you can do without UFBoot, `--Fast_Phylogeny` is much faster. At 15 genomes the two versions took about the same time (around 50 minutes each).

A larger example: 100 very different bacteria (14 phyla, 389,043 proteins) with `--Fast_Phylogeny`, `--Concordance` and every table took 2 h 24 min on 4 threads, and about 1 h 50 min on 6 threads of a desktop, using up to 4.4 GiB of memory. On the desktop, finding families took 18 minutes, PoCP 25 minutes, and aligning every family for AAI about an hour. The tree took one minute, because such different genomes share few families.

---

## What happens during a run

| Step | What happens | GLIMPS v1 | GLIMPS v2 |
|---|---|---|---|
| 1. Preparation | Input files are copied, every genome and protein gets a short ID, and all proteins are pooled | GLIMPS | GLIMPS |
| 2. Finding families | Similar proteins across genomes are grouped into families (or, in the other two modes, matched to proteins or markers you chose) | CD-HIT + HMMER | MMseqs2 |
| 3. Filtering | Only families present in enough genomes are kept (`-d`). Where a genome has several copies, the copy most like the other genomes' versions is used | GLIMPS | GLIMPS |
| 4. Alignment | Each family is aligned | MAFFT | MAFFT |
| 5. Clean-up | Badly aligned columns are trimmed or weighted | trimAl | skipped in `Trim` mode |
| 6. Supermatrix | Alignments are joined. A genome missing from a family gets gaps (`-`) there | GLIMPS | GLIMPS |
| 7. Tree | The tree is built from the supermatrix | FastTree, then RAxML | IQ-TREE 2, two stages |
| 8. Tables | Optional comparison tables (presence/absence, PoCP, AAI) and genome comparison report | GLIMPS (MMseqs2 for PoCP) | GLIMPS (MMseqs2 for PoCP) |

You can skip parts: `--Fast_Cluster` skips the refinement rounds in step 2, `--Fast_Phylogeny` makes step 7 much faster, and `--No_Tree` skips step 7 entirely.

---

## Installing GLIMPS

**Easiest: install from Bioconda.** On Linux or macOS (or under WSL on Windows), this installs GLIMPS together with the external programs it needs:

```bash
conda install -c bioconda -c conda-forge glimps
glimps --version
```

`mamba` works in place of `conda` if you prefer it.

Bioconda and the container below provide the 2.0.0 release. `--Genome_Report`, `--Marker_Check` and the `--resume` fixes were added after it, so until the next release, install from source if you need them.

**Or install from source.** You need:

- **Linux, macOS or Windows.** On Windows, the external programs are easiest to install under WSL (Windows Subsystem for Linux).
- **Python 3.10 or newer.** The graphical window also needs Tkinter, which comes with Python from python.org. On Ubuntu/Debian Linux install it with `sudo apt-get install python3-tk`.
- **The external programs** listed in the table above. They are not included in GLIMPS. The easy way to get all of them is the Conda environment file that comes with GLIMPS. It pins MMseqs2 and IQ-TREE 2, the two programs whose exact version most affects GLIMPS v2's results.
- **Optional:** DendroPy. If it is installed, GLIMPS tidies the final tree's layout (ladderizes it). Otherwise the tree is written as the tree program produced it.

**Steps:**

1. Download GLIMPS:

   ```bash
   git clone https://github.com/Mobolaji-Adeolu/GLIMPS.git
   cd GLIMPS
   ```

2. Install the external programs and Python packages into their own environment (`conda` or `mamba` work in place of `micromamba`):

   ```bash
   micromamba env create -f environment.yml
   micromamba activate glimps
   ```

   Run `micromamba activate glimps` each time you open a new terminal.

3. Check that GLIMPS starts:

   ```bash
   python3 GLIMPS_Pipeline.py -h
   ```

   This prints the list of options. You can also run `pip install .` inside the folder, which adds the commands `glimps` and `glimps-gui`.

If you prefer to install the programs another way, that works too, as long as they are on your `PATH` or you tell GLIMPS where they are (with the `--mafft`, `--iqtree` and similar options, or on the Tools page of the window).

**Or use the container.** A ready-made Docker image with GLIMPS and all the external programs is published for each release, so nothing else needs installing:

```bash
docker pull ghcr.io/mobolaji-adeolu/glimps:2.0.0
docker run --rm ghcr.io/mobolaji-adeolu/glimps:2.0.0 --version
```

To run it on your own genomes, share your working folder with the container. From the folder that holds your `Input` folder:

```bash
docker run --rm -v "$PWD:/work" -w /work ghcr.io/mobolaji-adeolu/glimps:2.0.0 -i Input -o Output
```

Any GLIMPS options can follow the image name (for example `-m bac120`). The graphical window is not available in the container.

For batch runs there is a Snakemake workflow in `workflow/`. The `packaging/` folder holds the Bioconda recipe for the package available from Bioconda and the Docker/Apptainer container definitions, if you prefer to build the image yourself.

---

## Preparing your input

- Make a folder with **one protein FASTA file per genome**. The file name becomes the genome's name in the tree, so name files the way you want them labelled.
- **Use at least 4 genomes if you want a tree.** With fewer, the tree step stops with an error (GLIMPS v2 with `--Fast_Phylogeny` also works with 3).
- File names must end in `.fasta`, `.faa`, `.fas` or `.fsa`. Other files are skipped with a message.
- **The sequences must be proteins (amino acids), not DNA.** GLIMPS does not translate DNA. Annotation tools such as Prokka or Bakta produce suitable `.faa` files.
- Spaces and the characters `' : / , ( )` in file names are replaced or removed, so don't rely on them to tell genomes apart. Two files must not end up with the same name (for example `strain1.faa` and `strain1.fasta`), or the tree step stops with an error.
- While it works, GLIMPS replaces the protein names inside your files with its own numbered IDs, and keeps a key in `Logs/Genome_ID.tsv`. The final tree and supermatrix use your genome names.
- All letters are kept, including the less common amino-acid codes B, J, O, U, X and Z.
- Up to 9,999 genomes and 999,999 proteins per genome. These limits are not checked, so stay within them.

---

## Running GLIMPS

**From the graphical window:**

```bash
python3 GLIMPS_UI.py        # or glimps-gui after pip install .
```

**From the command line**, the simplest run reads a folder called `Input` in the current working directory and writes to `Output` there:

```bash
python3 GLIMPS_Pipeline.py
```

A more typical run names the folders and asks for a presence/absence table and an AAI table:

```bash
python3 GLIMPS_Pipeline.py -i my_genomes -o my_results --PAMatrix --AAI
```

> **Warning: GLIMPS clears its output folder.** A new run deletes and recreates the `Data`, `Logs` and `GLIMPSe Output` folders in the output directory. Use a new output folder for each analysis, and copy results you want to keep before re-running. The exception is `--resume`, which continues an interrupted run in the same folder instead of clearing it.

**More examples:**

```bash
# GLIMPS v1, the original method
python3 GLIMPS_Pipeline.py -i my_genomes -o my_results --engine v1

# Fastest possible core-genome tree
python3 GLIMPS_Pipeline.py -i my_genomes -o my_results --Fast_Cluster --Fast_Phylogeny

# Tree from bacterial marker proteins, plus a presence/absence table
python3 GLIMPS_Pipeline.py -i my_genomes -o my_results -m bac120 --PAMatrix

# Families of your own proteins of interest, present in at least half the genomes
python3 GLIMPS_Pipeline.py -i my_genomes -o my_results -p my_proteins.fasta -d 0.5

# Comparison tables only, no tree
python3 GLIMPS_Pipeline.py -i my_genomes -o my_results --Single_Copy --PAMatrix --POCP --AAI --No_Tree

# Genome comparison report alongside the tree
python3 GLIMPS_Pipeline.py -i my_genomes -o my_results --Genome_Report --POCP --AAI

# Reproducible tree (the same seed repeats the same search), 8 threads
python3 GLIMPS_Pipeline.py -i my_genomes -o my_results --seed 12345 -t 8

# Continue a run that was interrupted (the same command, plus --resume)
python3 GLIMPS_Pipeline.py -i my_genomes -o my_results --resume
```

---

## The graphical interface

The window has a sidebar with five settings pages and a Run page:

- **Run setup:** input and output folders, GLIMPS version (v2 or v1), how proteins are chosen, the `-d` threshold and resume.
- **Outputs:** which comparison tables to make, and the genome comparison report.
- **Tree & supports:** whether to build a tree, the fast options, UFBoot, concordance, alignment clean-up and the random seed.
- **Performance:** threads, IQ-TREE memory cap and GPU.
- **Tools:** which external programs your settings need, and whether each was found. You can point to a program's location here.
- **Run:** progress through the stages, elapsed time, the live log (errors in red), a Cancel button, and a button to open the results folder when the run finishes.

Options that don't apply to your current settings are greyed out with the reason (for example "GLIMPS v2 only"). The equivalent command line is shown at the bottom of the window, so you can copy it to repeat the run in a terminal. Settings are remembered between sessions. The window runs the same pipeline as the command line, so results are identical. It scales to high-resolution screens. If it looks too small or too large, set the environment variable `GLIMPS_UI_SCALE` (for example `GLIMPS_UI_SCALE=1.5`).

---

## The three ways of choosing proteins

1. **Automatic core genome (default).** GLIMPS finds the shared protein families itself. This is the slowest mode, and the only one where `--Single_Copy`, `--POCP`, `--Genome_Report` and `--Fast_Cluster` apply.
2. **Your own target proteins (`-p file.fasta`).** You supply example proteins. GLIMPS searches each genome for relatives of each one (with HMMER's jackhmmer) and builds the tree from those families. Each target becomes its own family, named after its FASTA header.
3. **GTDB marker proteins (`-m set`).** GLIMPS uses one of the two marker sets of the Genome Taxonomy Database (GTDB), the standard, regularly updated sets used to classify bacteria and archaea: `bac120` (120 marker proteins for bacteria) or `ar53` (53 marker proteins for archaea). The profiles ship with GLIMPS (GTDB release R232; see `GTDB Marker Protein Families/LICENCE_AND_ATTRIBUTION.md` for where they come from and their licence). Each marker is judged by its own published score cutoff, applied the way GTDB-Tk applies them, so genuine markers are kept and distant relatives that merely resemble a marker are rejected. Pick the set that matches your organisms: the archaeal set also finds the markers that archaea and bacteria share, but most of its markers only occur in archaea.

In all three modes, `-d` (default 0.8) sets how widespread a family must be to be used: 0.8 means present in at least 80% of genomes. If no family passes, the run stops; lower `-d` and try again. Extra copies in one genome don't count: each genome counts once per family.

**Very different genomes** (such as several phyla) share few families. In a test on 100 bacteria from 14 phyla, only 33 families were in at least 80% of the genomes, and only 9 were in all of them. Marker mode (`-m bac120`) gives the tree more proteins and is quick (20 minutes for that set, without the comparison tables), but it didn't bring the tree closer to GTDB's published one: with either mode, 80 of the 97 branches matched. Treat the deepest branches with caution, even when their support is high.

---

## What you get back

```
my_results/
├── GLIMPSe Output/                  ← the main results
│   ├── Final_Tree.nwk               the tree
│   ├── Concatenated_Alignment.fasta the supermatrix it was built from
│   ├── PA_Matrix.tsv                presence/absence table (--PAMatrix)
│   ├── PoCP_Matrix.tsv              PoCP table (--POCP)
│   ├── AAI_Matrix.tsv               AAI table (--AAI)
│   ├── Genome_Report.html           genome comparison report (--Genome_Report)
│   └── Families.tsv, ...            the report's data files, listed below (--Genome_Report)
├── Data/                            working files: each family's proteins and alignment, tree-program files
├── Logs/                            Pipeline Log.txt (summary and timings), each program's own output,
│                                    Genome_ID.tsv (genome number key), MMseqs_Merges.tsv (v2 family merges)
└── Run_Manifest.json                the run's settings and input checksums, used by --resume
```

**Reading the tables** (all tab-separated; they open in a spreadsheet):

- **Presence/absence (`PA_Matrix.tsv`):** one row per protein family, one column per genome; `1` means present and `0` absent. Only families found in more than one genome are listed.
- **PoCP (`PoCP_Matrix.tsv`):** percentage of conserved proteins between each pair of genomes, by the method of Qin et al. (2014). Often used to help decide genus boundaries.
- **AAI (`AAI_Matrix.tsv`):** average amino-acid identity between each pair of genomes, over their shared families.

PoCP and AAI are written as **fractions between 0 and 1**. Multiply by 100 for a percentage.

**How accurate are they?** On 100 bacteria from 14 phyla, PoCP was within 0.5 points of [published values](https://pmc.ncbi.nlm.nih.gov/articles/PMC12622232/) for all 78 pairs compared (against the study's POCPu, which counts each protein once, as GLIMPS does). AAI differed from the EzAAI program by 1.9 points on average, and by up to 7.4 points between phyla.

**Reading the genome comparison report (`--Genome_Report`):** open `Genome_Report.html` in a web browser. The first two parts are ready as soon as the families are found, before the tree is built, so you can check your genomes early. It covers:

- **Pan-genome:** how many families are in every genome (core), in some (accessory) or in only one (unique), and whether new genomes would still add new families.
- **Genome quality:** each genome is checked against families that at least 90% of the *other* genomes have. A genome missing more than 10% of them is flagged, as it may be incomplete. So is one with extra copies of more than 5% of the families that are normally single-copy, as it may be contaminated or have broken genes. A distant or reduced genome can be flagged too. This part needs at least 4 genomes, and at least 100 families that nearly all of them share, so very diverse sets (such as several phyla) are shown as not assessed.
- **Marker genes (add `--Marker_Check`):** GLIMPS also counts GTDB's single-copy marker genes in each genome (120 for bacteria, 53 for archaea). A genome with extra copies of more than 15% of those it has is flagged as possibly mixed, even when the extra genes come from an unrelated organism. That is roughly a fifth of another genome or more; smaller amounts of contamination stay below the limit, because some clean genomes have extra copies of up to 12%. This works for any number of genomes, related or not. As with the other flags, it is a reason to look, not a verdict.
- **Genus and species summary:** needs `--AAI`, `--POCP` or both, and is added when the tree is finished. It shows each table as a heatmap in the order of the tree, and lists the genome pairs near the usual cut-offs: AAI of 95% for the same species (Konstantinidis et al., 2017) and PoCP of 50% for the same genus (Qin et al., 2014). "Near" means within 2 points for AAI and 5 points for PoCP. These are guides, not verdicts: cut-offs differ between groups, and in some groups genomes from different genera also pass 50% PoCP. GLIMPS's AAI can differ by a few points from AAI made with BLAST, which the published cut-offs are based on, so it is not compared with a genus cut-off.

`GLIMPSe Output` also has the data for further analysis in R, Python or a spreadsheet. All files are tab-separated with one header row, and family names match across them (and match `PA_Matrix.tsv`). The page links to them, and to every other table the run made, such as AAI and PoCP. A protein that belongs to no family is listed as its own family, named `Unclustered_` plus its GLIMPS ID.

| File | Contents |
|---|---|
| `Pan_Genome_Summary.tsv` | The pan-genome numbers, one per row. `growth_alpha` is the fitted growth trend: 1 or less suggests a pan-genome that keeps growing. `NA` if it can't be judged |
| `Pan_Genome_Curve.tsv` | Average number of families in total, and in every genome, for each number of genomes |
| `Genome_Quality.tsv` | One row per genome: counts, percentages and a yes/no column for each flag. With `--Marker_Check`, also the marker genes found and in extra copies |
| `Families.tsv` | One row per family: category, number of genomes and proteins, and an example protein |
| `Family_Copy_Numbers.tsv` | Number of copies of every family (rows) in every genome (columns). Unlike `PA_Matrix.tsv`, it includes families found in one genome |
| `Genome_Pairs.tsv` | With `--AAI` or `--POCP`: one row per pair of genomes, with each value in percent, whether it reaches the cut-off and whether it is near it |
| `Family_Members.tsv` | One row per protein: family, genome, and the protein's original name and description |

**Reading the tree's support values:** GLIMPS v2 labels each branch `SH-aLRT/UFBoot`, for example `98.5/100`. A common rule of thumb treats a branch as well supported when SH-aLRT is at least 80 and UFBoot at least 95. With `--Fast_Phylogeny` there is only the SH-aLRT value. With `--Alignment_Filtering Weight`, support values read too high, because each position is counted up to 10 times: in a test on data with no real branches, half passed SH-aLRT 80, against 9% with `Trim`. GLIMPS v1 gives one SH-like value per branch. With `--Concordance`, an extra tree, `Data/Phylogenetic Trees/Concordance.cf.tree`, has labels `SH-aLRT/UFBoot/gCF/sCF`, where gCF and sCF are the percentages of genes and of alignment sites that agree with the branch.

---

## Large datasets: time and memory

The tree stage is usually the longest step, and with GLIMPS v2's default settings it grows steeply with the number of genomes. Options that help:

- **`--Fast_Phylogeny`:** the biggest time saver (see the [timings above](#glimps-v1-and-glimps-v2-which-should-i-use)). Before relying on it for a large new dataset, check one representative run against the default.
- **`--Max_Memory`** (GLIMPS v2): limits IQ-TREE's memory, for example `--Max_Memory 12G`. IQ-TREE then recalculates instead of storing, so it is slower but gives the identical tree. Actual use peaks about 8% above the limit, so **set it to no more than about 90% of the memory that is free**. After its first stage GLIMPS prints how much memory the rest is expected to need, and warns with a suggested limit if that is more than is available. On WSL, the memory available is WSL's own limit (half the PC's memory by default, changeable in `.wslconfig`).
- **`--resume`:** if a long run stops (a power cut, a closed laptop), run the same command again with `--resume`. Finished stages are skipped, and an interrupted IQ-TREE search continues from its last checkpoint. Alignments that were cut off are detected and made again. If you resumed a run with release 2.0.0, see the known problem in [CHANGELOG.md](CHANGELOG.md). GLIMPS refuses to resume if the settings or input files have changed, so two different analyses are never mixed.
- **Disk space:** the finished 100-genome run above took 5.4 GB, most of it PoCP search files in `Data/Genomes`. On WSL, allow at least 20 GB free on the Windows drive for a run that size, because WSL's disk file and the Windows page file grow as well.
- **`--Fast_Cluster`:** skips the two refinement rounds when finding families. Faster, but families may be split or merged less accurately.
- **`-t`:** sets the number of threads. By default GLIMPS uses every core it can find.
- **`--AAI`** compares every pair of genomes across every family and can take a long time on large sets. Ask for it only if you need it.

---

## All command-line options

Run `python3 GLIMPS_Pipeline.py -h` for the full, current list.

| Option | Default | What it does |
|---|---|---|
| `-i`, `--Input_Directory` | `./Input` | Folder of input protein files |
| `-o`, `--Output_Directory` | `./Output` | Folder for results (cleared at the start of a new run) |
| `--engine` | `v2` | Pipeline version: `v2` or `v1` |
| `-d`, `--Protein_Distribution` | `0.8` | Fraction of genomes a family must be in to be used (0 to 1) |
| `-p`, `--Target_Proteins` | | FASTA file of your own target proteins (target mode) |
| `-m`, `--Marker_Proteins` | | GTDB marker set to use (marker mode): `bac120` for bacteria, `ar53` for archaea |
| `--Single_Copy` | off | Use only families with exactly one copy per genome (core mode) |
| `-f`, `--Alignment_Filtering` | `Trim` | `Trim` or `Weight` (see the version table above) |
| `--Polymorphic` | off | GLIMPS v1, `Trim` mode only: keep only alignment positions that vary between genomes |
| `--Fast_Cluster` | off | Skip the family-refinement rounds (core mode: the HMMER rounds in v1, the MMseqs2 merge rounds in v2) |
| `--Fast_Phylogeny` | off | v1: FastTree only, no RAxML. v2: quick IQ-TREE search, then SH-aLRT support scored on that tree; no UFBoot |
| `--No_Tree` | off | Don't build a tree |
| `--Concordance` | off | v2: also measure how many genes (gCF) and sites (sCF) support each branch |
| `--Max_Memory` | none | v2: memory limit for IQ-TREE, for example `12G` or `8000M` |
| `--seed` | random | Random seed for the tree search, for reproducible trees. Always recorded in the log |
| `--PAMatrix` | off | Make the presence/absence table |
| `--POCP` | off | Make the PoCP table (core mode; needs MMseqs2 in both versions) |
| `--AAI` | off | Make the AAI table |
| `--Genome_Report` | off | Make the genome comparison report: pan-genome summary, genome quality flags and data files, plus a genus and species summary with `--AAI` or `--POCP` (core mode) |
| `--Marker_Check` | off | With `--Genome_Report`: also flag genomes that look like a mixture of two, by counting single-copy marker genes (needs `hmmsearch`) |
| `-t`, `--Threads` | all cores | Number of threads |
| `--gpu` | off | v2: use an NVIDIA graphics card for MMseqs2 if one is available, otherwise the CPU |
| `--resume` | off | Continue an interrupted run in the same output folder |
| `--version` | | Print the GLIMPS version and exit |
| `--mmseqs`, `--mafft`, `--iqtree`, `--trimal`, `--fasttree`, `--raxml`, `--cdhit`, `--hmmbuild`, `--hmmsearch`, `--jackhmmer` | program name | Location of each external program, if it isn't on your `PATH` |

GLIMPS only asks for the programs your chosen settings actually use, and checks for them before it starts. The command exits with status 0 on success and 1 on failure, so it can be used in scripts.

---

## Troubleshooting

| What you see | What to do |
|---|---|
| The GLIMPS GUI needs tkinter. Install Python with Tk support (conda: `tk`). | Install Tkinter (Ubuntu/Debian: `sudo apt-get install python3-tk`). The command line works without it. |
| `Unable to execute <program> dependency` | That program isn't installed or can't be found. Activate the `glimps` environment, or give its location with the matching option or on the window's Tools page. |
| `<file> is of an unsupported file type` | Rename the file to end in `.fasta`, `.faa`, `.fas` or `.fsa`. |
| `No identified proteins meet protein distribution threshold` | No family is common enough. Lower `-d`, and check that the inputs are protein files from related organisms. |
| `Homologs for <genome> were not identified…` | That genome shares nothing with the rest, usually because the input file is wrong, damaged or unrelated. It is left out of the tree. |
| A step fails (for example `MAFFT Error. Check Logs.`) | Open the matching file in `Logs/`. On failure it includes the program's own error and the exact command GLIMPS ran. |
| IQ-TREE runs out of memory | Use `--Max_Memory` (see [Large datasets](#large-datasets-time-and-memory)) or `--Fast_Phylogeny`, then rerun with `--resume`. |
| The disk fills up during a run | Free some space, then run the same command with `--resume` (see [Large datasets](#large-datasets-time-and-memory)). |
| `IQ-TREE Error` or `RAxML Error` on a very small set | Check that you have at least 4 genomes and that no two files have the same name. |
| `--resume` refuses to continue | The settings, version or input files differ from the original run. Use the original command, or start a new output folder. |
| Earlier results disappeared | A new run clears its output folder. Use a different folder for each analysis. |
| The tree changes slightly between runs | Tree searches use a random seed. Use `--seed` to repeat a search exactly; every run's seed is in `Logs/Pipeline Log.txt`. |

---

## For developers

The code is in the `glimps` package: `glimps/pipeline.py` (the pipeline), `glimps/genome_report.py` (the genome comparison report), `glimps/gui_model.py` (the window's options, rules and run control, testable without a display) and `glimps/ui.py` (the Tk window). `GLIMPS_Pipeline.py` and `GLIMPS_UI.py` are small launchers. Other folders: `tests/` (pytest suite), `scripts/` (`compare_runs.py` to compare finished runs, and `validate_gpu.sh`), `workflow/` (Snakemake), `packaging/` (Bioconda recipe and containers) and `GTDB Marker Protein Families/` (the GTDB marker profiles, their marker lists and their licence note).

Run the tests with:

```bash
python3 -m pytest tests/ -q
```

The end-to-end tests run the real programs when they are installed and skip themselves otherwise. GitHub Actions runs the suite on Python 3.10-3.12 for every push and pull request.

---

## Credits, citation and licence

**Author:** Mobolaji Adeolu, Department of Biochemistry and Biomedical Sciences, McMaster University (Gupta Lab).

**Citing GLIMPS:** please cite this repository and the thesis chapter that describes it, and also the programs GLIMPS ran for you (MMseqs2, MAFFT and IQ-TREE 2 for GLIMPS v2; CD-HIT, HMMER, MAFFT, trimAl, FastTree and RAxML for GLIMPS v1).

> Adeolu, M. *GLIMPS: Gupta Lab Integrated Microbial Phylogeny and Supermatrix Pipeline*, version 2.0.0 (2026; originally version 0.8, 2016). https://github.com/Mobolaji-Adeolu/GLIMPS
>
> Adeolu, M. (2016). *The Application of Molecular Signatures and Phylogenomic Techniques to The Classification and Identification of Prokaryotic Organisms* (Doctoral dissertation). MacSphere: https://macsphere.mcmaster.ca/items/cf688d71-fb22-48e3-b530-5af116e77880 (Chapter 6 covers GLIMPS).

Early versions of GLIMPS were used in several published studies (Campbell et al., 2015; Gupta et al., 2015; Naushad et al., 2015; Gupta et al., 2016; Zhang et al., 2016).

**Licence:** the GLIMPS code is under the GNU General Public License version 3 or any later version, Copyright (c) 2016 Mobolaji Adeolu (see `LICENSE`). The GTDB marker profiles shipped in `GTDB Marker Protein Families/` are GTDB data under the Creative Commons Attribution-ShareAlike 4.0 licence (CC BY-SA 4.0); see `LICENCE_AND_ATTRIBUTION.md` in that folder for attribution and citations.
