#!/usr/bin/env python3

"""Gupta Lab Integrated Microbial Phylogenetic and Supermatrix Pipeline
Written by Mobolaji Adeolu (Adeolum@McMaster.ca)
Department of Biochemistry and Biomedical Sciences
McMaster University.
Copyright 2016.

Phase 3: this module is the pipeline implementation inside the
``glimps`` package. The top-level ``GLIMPS_Pipeline.py`` is a thin
compatibility shim that aliases its module name to this one, so
``python GLIMPS_Pipeline.py ...`` and ``import GLIMPS_Pipeline``
behave exactly as before.
"""

import argparse
import dataclasses
import glob
import hashlib
import json
import multiprocessing
import multiprocessing.pool
import os
import random
import re
import shutil
import subprocess
import sys
import time

from glimps import genome_report


# Phase 3: set to True by main() (the CLI entry point) so GLIMPS_Writer
# writes to the terminal; left False when the pipeline is driven from
# the GUI, so output goes to the GUI messenger queues instead. Legacy
# GLIMPS keyed this off __name__ == '__main__', which cannot work now
# that the implementation lives in a package (the module's __name__ is
# 'glimps.pipeline', never '__main__'); the flag preserves the exact
# legacy routing on every entry path.
_RUNNING_AS_CLI = False


class GLIMPS_Writer:
    """Class to pipe stdout and sterr to parent process in asyncrounous threads"""
    def __init__(self, stdout_messenger, stderr_messenger):
        self.stdout_messenger = stdout_messenger
        self.stderr_messenger = stderr_messenger

    def write(self, s):
        if _RUNNING_AS_CLI:
            sys.stdout.write(s)
        else:
            self.stdout_messenger.put(s)

    def error(self, s):
        if _RUNNING_AS_CLI:
            sys.stderr.write(s)
        else:
            self.stderr_messenger.put(s)


class PipelineError(Exception):
    """Fatal pipeline error (Phase 2).

    Raised by helper functions in place of the legacy sys.exit() calls.
    The exception carries the exact message legacy code passed to
    Output.error(); entry points (the CLI main(), the GUI) are
    responsible for presenting the message. The CLI prints it to stderr
    and exits with status 1: legacy sys.exit() with no argument exited
    with status 0, so failed runs looked successful to scripts.
    """


def check_negative(value):
    """Checks for a negative interger value in command line argument"""
    int_value = int(value)
    if int_value < 0:
        raise argparse.ArgumentTypeError("%s is an invalid value. Use a positive interger." % value)
    return int_value


def check_proportion(value):
    """Protein distribution: any number from 0 to 1.

    2026-12-17 fix: the option used choices=[x * 0.01 for x in
    range(0, 101)], and floating-point products do not equal the parsed
    text for 10 of the 101 values (0.35, 0.41, 0.47, 0.57, 0.69, 0.70,
    0.82, 0.83, 0.94, 0.95), so `-d 0.7` and `-d 0.95` were rejected."""
    try:
        proportion = float(value)
    except ValueError:
        raise argparse.ArgumentTypeError("%s is not a number between 0 and 1." % value)
    if not 0.0 <= proportion <= 1.0:
        raise argparse.ArgumentTypeError("%s is outside 0-1. Use a proportion, e.g. 0.8 for 80%%." % value)
    return proportion


def check_memory_limit(value):
    """--Max_Memory: a number with an M or G suffix (IQ-TREE's -mem form)."""
    text = str(value).strip()
    if not text:
        return ""  # no cap (argparse also passes the default through here)
    if not re.fullmatch(r"[0-9]+(\.[0-9]+)?[MmGg]", text):
        raise argparse.ArgumentTypeError("%s is not a memory size like 12G or 900M." % value)
    return text[:-1] + text[-1].upper()


# GLIMPS v1 / GLIMPS v2 naming (BJ, 2026-12-20). The internal engine
# values stay "legacy" / "modern" so run manifests, Snakemake configs and
# saved GUI settings keep working; v1 / v2 are the names users see.
ENGINE_ALIASES = {"v1": "legacy", "legacy": "legacy", "v2": "modern", "modern": "modern"}
ENGINE_NAMES = {"legacy": "GLIMPS v1", "modern": "GLIMPS v2"}


def check_engine(value):
    """--engine: v1 or v2, or the older names legacy and modern."""
    engine = ENGINE_ALIASES.get(str(value).strip().lower())
    if engine is None:
        raise argparse.ArgumentTypeError("%s is not an engine; use v2 (default) or v1." % value)
    return engine


def check_arguments():
    """Reads command line arguments and generates help text"""
    return build_parser().parse_args()


def build_parser():
    """The command-line parser. Separated from parsing (2026-12-17) so
    the GUI builds its form from these same definitions: every option,
    default, choice list and help text has one source."""
    arguments = argparse.ArgumentParser(
        description="Gupta Lab Integrated Microbial Phylogeny and Supermatrix Pipeline",
        epilog="Written by Mobolaji Adeolu (Adeolum@McMaster.ca), Department of Biochemistry and Biomedical Sciences, McMaster University. Copyright 2016.")
    Gene_Select = arguments.add_mutually_exclusive_group()
    # Default folders are in the current working directory
    # (2026-12-23, BJ's decision): beside sys.argv[0] meant an
    # installed `glimps` looked in its own bin/ folder, which may
    # not be writable. The README's option table always said
    # ./Input and ./Output; now the code agrees.
    arguments.add_argument(
        "-i", "--Input_Directory",
        action="store",
        type=str,
        default=os.path.join(".", "Input"),
        required=False,
        metavar="Input Directory",
        help="The directory in which input genome files are located "
             "(default: ./Input, in the current working directory)",
    )
    arguments.add_argument(
        "-o", "--Output_Directory",
        action="store",
        type=str,
        default=os.path.join(".", "Output"),
        required=False,
        metavar="Output Directory",
        help="The directory in which Output files are to be placed "
             "(default: ./Output, in the current working directory)",
    )
    arguments.add_argument(
        "-d", "--Protein_Distribution",
        action="store",
        type=check_proportion,
        default=0.8,
        required=False,
        metavar="Protein Distribution",
        help="The minimum proportion of the input genomes in which a protein family must be present",
    )
    arguments.add_argument(
        "-t", "--Threads",
        action="store",
        type=check_negative,
        default=0,
        metavar="Number of Threads",
        help="The number of threads to use (0, the default, uses every available CPU)",
    )
    Gene_Select.add_argument(
        "-p", "--Target_Proteins",
        action="store",
        type=str,
        default="",
        required=False,
        metavar="Target Proteins",
        help="The location of a file containing the protein targets for protein family identification (optional)",
    )
    Gene_Select.add_argument(
        "-m", "--Marker_Proteins",
        action="store",
        type=str,
        default="",
        required=False,
        choices=["bac120", "ar53"],
        metavar="GTDB Marker Protein Family",
        help="The predefined GTDB marker protein family set to be used for analysis: "
             "bac120 (Bacteria) or ar53 (Archaea) (optional)",
    )
    arguments.add_argument(
        "--Single_Copy",
        action="store_true",
        default=False,
        required=False,
        help="Determines whether the pipeline utilizes only single copy homologs",
    )
    arguments.add_argument(
        "--PAMatrix",
        action="store_true",
        default=False,
        required=False,
        help="Determines whether the pipeline produces a PA Matrix",
    )
    arguments.add_argument(
        "--POCP",
        action="store_true",
        default=False,
        required=False,
        help="Determines whether the pipeline produces a POCP Matrix",
    )
    arguments.add_argument(
        "--AAI",
        action="store_true",
        default=False,
        required=False,
        help="Determines whether the pipeline produces an AAI Matrix",
    )
    arguments.add_argument(
        "--Genome_Report",
        action="store_true",
        default=False,
        required=False,
        help="Core-genome mode: writes a genome comparison report (a web page and data files) with "
             "a pan-genome summary and genome quality flags. With --AAI and --POCP it also compares "
             "the genomes with the usual species and genus cut-offs. Does not change any other result",
    )
    arguments.add_argument(
        "--Marker_Check",
        action="store_true",
        default=False,
        required=False,
        help="With --Genome_Report: also counts GTDB's single-copy marker genes in every genome and flags "
             "genomes that look like a mixture of two. Needs hmmsearch. Does not change any other result",
    )
    arguments.add_argument(
        "--Fast_Cluster",
        action="store_true",
        default=False,
        required=False,
        help="Skips the refinement rounds after the initial clustering during core genome identification (GLIMPS v1: the HMM-based rounds after CD-HIT; GLIMPS v2: the MMseqs2 profile-search merge rounds). Faster, with coarser families",
    )
    arguments.add_argument(
        "--Fast_Phylogeny", "--No_UFBoot",
        action="store_true",
        default=False,
        required=False,
        help="Fast tree (--No_UFBoot is an alias, kept from the retired "
             "SH-aLRT-only flag of 17-20 December 2026; both names select "
             "exactly the same run. The --No_UFBoot name only describes "
             "the GLIMPS v2 behaviour — GLIMPS v1 never reports UFBoot, "
             "and there both names mean the FastTree-only tree). "
             "GLIMPS v1: skips the RAxML step after "
             "FastTree (FastTree tree, SH-like supports). GLIMPS v2: the "
             "fast IQ-TREE search (--fast), then SH-aLRT supports scored on "
             "that tree — no UFBoot and no thorough second search",
    )
    arguments.add_argument(
        "--No_Tree",
        action="store_true",
        default=False,
        required=False,
        help="Skips all phylogenetic tree building steps",
    )
    arguments.add_argument(
        "--Polymorphic",
        action="store_true",
        default=False,
        required=False,
        help="Trims invariant sites from multiple sequence alignments",
    )
    arguments.add_argument(
        "-f", "--Alignment_Filtering",
        action="store",
        type=str,
        default="Trim",
        required=False,
        choices=["Trim", "Weight"],
        metavar="Alignment Filtering",
        help="The method by which the alignments will be filtered",
    )
    arguments.add_argument(
        "--cdhit",
        action="store",
        type=str,
        default="cd-hit",
        required=False,
        help="Path to the cd-hit executable",
    )
    arguments.add_argument(
        "--jackhmmer",
        action="store",
        type=str,
        default="jackhmmer",
        required=False,
        help="Path to the jackhmmer executable",
    )
    arguments.add_argument(
        "--hmmbuild",
        action="store",
        type=str,
        default="hmmbuild",
        required=False,
        help="Path to the hmmbuild executable",
    )
    arguments.add_argument(
        "--hmmsearch",
        action="store",
        type=str,
        default="hmmsearch",
        required=False,
        help="Path to the hmmsearch executable",
    )
    arguments.add_argument(
        "--mafft",
        "--clustalo",
        action="store",
        type=str,
        default="mafft",
        required=False,
        help="Path to the MAFFT executable (--clustalo is accepted as a deprecated alias from before the Phase 3 aligner switch)",
    )
    arguments.add_argument(
        "--trimal",
        action="store",
        type=str,
        default="trimal",
        required=False,
        help="Path to the trimal executable",
    )
    arguments.add_argument(
        "--fasttree",
        action="store",
        type=str,
        default="FastTreeMP",
        required=False,
        help="Path to the fasttree executable (default: FastTreeMP, the OpenMP build — "
             "Phase 6 found its tree byte-identical to the serial build's at 6 genomes; "
             "the run's thread count is passed via OMP_NUM_THREADS)",
    )
    arguments.add_argument(
        "--raxml",
        action="store",
        type=str,
        default="raxmlHPC-PTHREADS",
        required=False,
        help="Path to the raxml executable",
    )
    arguments.add_argument(
        "--seed",
        action="store",
        type=int,
        default=None,
        required=False,
        metavar="Seed",
        help="Random seed for the tree search (RAxML in GLIMPS v1, IQ-TREE in GLIMPS v2), "
             "for reproducible trees. If not supplied, a seed is generated as in the "
             "original GLIMPS; either way the seed(s) used are recorded in the Pipeline Log",
    )
    arguments.add_argument(
        "--engine",
        action="store",
        type=check_engine,
        default="modern",
        required=False,
        metavar="{v2,v1}",
        help="Pipeline version. 'v2' (GLIMPS v2, the default) uses MMseqs2 cascaded "
             "clustering and iterative-search merging for core-genome identification and "
             "IQ-TREE 2 for tree inference; 'v1' (GLIMPS v1) is the validated CD-HIT cascade "
             "+ HMM refinement + RAxML pipeline, kept for reproducing earlier results. "
             "'modern' and 'legacy' are accepted as the older names for v2 and v1. "
             "Marker and target-protein modes are unaffected",
    )
    arguments.add_argument(
        "--mmseqs",
        action="store",
        type=str,
        default="mmseqs",
        required=False,
        help="Path to the mmseqs executable (GLIMPS v2 only)",
    )
    arguments.add_argument(
        "--iqtree",
        action="store",
        type=str,
        default="iqtree2",
        required=False,
        help="Path to the IQ-TREE 2 executable (GLIMPS v2 only)",
    )
    arguments.add_argument(
        "--gpu",
        action="store_true",
        default=False,
        required=False,
        help="Request GPU (CUDA) acceleration for the MMseqs2 steps of GLIMPS v2. "
             "Silently falls back to CPU when no CUDA device or no GPU-capable MMseqs build "
             "is available; the mode actually used is recorded in the run output",
    )
    arguments.add_argument(
        "--Concordance",
        action="store_true",
        default=False,
        required=False,
        help="GLIMPS v2 only (Phase 7): additionally compute gene and site "
             "concordance factors (gCF/sCF) for the final tree — per-family gene "
             "trees are built with FastTreeMP from the accepted families present "
             "in at least 4 genomes, then IQ-TREE 2 scores them against the "
             "final tree and supermatrix (likelihood sCF, --scfl). Outputs (Concordance.cf.tree, "
             "labelled SH-aLRT/UFBoot/gCF/sCF / "
             "Concordance.cf.branch) are written alongside the tree; "
             "Final_Tree.nwk is unchanged. Default off",
    )
    arguments.add_argument(
        "--Max_Memory",
        type=check_memory_limit,
        default="",
        required=False,
        metavar="RAM",
        help="GLIMPS v2 only: cap IQ-TREE's memory, e.g. 12G or 900M (passed to IQ-TREE as -mem). "
             "IQ-TREE then stores fewer likelihood vectors and recomputes the rest: slower, same tree "
             "(measured 2026-12-18: 73%% less memory, 1.8x the time, identical tree and likelihood). "
             "Use it when the run's memory estimate (printed after IQ-TREE stage 1) exceeds the "
             "machine's RAM. Choosing a value: -mem budgets IQ-TREE's likelihood vectors, not its total "
             "memory, so the measured peak runs about 8%% above the cap (50 genomes: 6,656 MiB under 6G). "
             "Set it to no more than about 90%% of the memory free for the run (on WSL, of WSL's limit); "
             "the suggestion printed with the memory warning uses 75%%. Default: no cap",
    )
    arguments.add_argument(
        "--resume",
        action="store_true",
        default=False,
        required=False,
        help="Resume an interrupted run in the output directory (Phase 7): "
             "stages whose completion markers and artefacts are intact are "
             "skipped, using the run manifest written by the earlier attempt. "
             "The manifest must match this invocation's configuration and "
             "inputs or the run stops. Without --resume the output directory "
             "is wiped and the run starts fresh, as before",
    )
    from glimps import __version__ as _glimps_version
    arguments.add_argument(
        "--version",
        action="version",
        version="GLIMPS %s" % _glimps_version,
        help="Print the GLIMPS release version and exit",
    )
    return arguments


def make_dir(dir_name, Output):
    """Make/overwrite folders"""
    if not os.path.exists(dir_name):
        os.mkdir(dir_name)
    else:
        shutil.rmtree(dir_name)
        count = 0
        while os.path.exists(dir_name) and count < 15:
            count += 1
            time.sleep(1)
        else:
            try:
                os.mkdir(dir_name)
            except OSError:
                raise PipelineError("\nUnable to access directory: " + dir_name)


#: Folder name of the GTDB marker profiles in a source checkout (next
#: to the glimps package) and, as GTDB_MARKER_PACKAGE, inside an
#: installed glimps package (pyproject.toml maps the checkout folder
#: onto glimps/gtdb_markers as package data).
GTDB_MARKER_FOLDER = "GTDB Marker Protein Families"
GTDB_MARKER_PACKAGE = "gtdb_markers"

#: Marker-mode score-threshold scheme recorded in run manifests.
#: GTDB-Tk applies the two profile sources differently: TIGRFAM
#: models at their NC (noise) cutoffs and Pfam models at their GA
#: (gathering) cutoffs. A blanket --cut_ga would not be equivalent:
#: in the shipped TIGRFAM profiles GA equals TC (the trusted cutoff),
#: so it would impose a much stricter threshold than GTDB-Tk uses.
MARKER_THRESHOLD_SCHEME = "gtdb-tk-tigr-nc-pfam-ga"


def Locate_Marker_Dir():
    """The GTDB marker folder. An installed copy (pip, Bioconda, the
    container) carries it inside the package; a source checkout keeps
    it next to the package. The folder beside the running script
    (sys.argv[0]), the only place looked before 2026-12-23, is kept
    as the last resort, so a checkout run through GLIMPS_Pipeline.py
    from elsewhere still works. Returns the first that exists, else
    the installed-copy path (Marker_Set_Available then reports the
    set as missing)."""
    Package_Dir = os.path.dirname(os.path.abspath(__file__))
    Candidates = [os.path.join(Package_Dir, GTDB_MARKER_PACKAGE),
                  os.path.join(os.path.dirname(Package_Dir), GTDB_MARKER_FOLDER),
                  os.path.join(os.path.dirname(os.path.abspath(sys.argv[0])), GTDB_MARKER_FOLDER)]
    for Candidate in Candidates:
        if os.path.isdir(Candidate):
            return Candidate
    return Candidates[0]


def Build_Output_Dirs(Output_Directory, stdout_messenger, stderr_messenger, Resume=False):
    """Builds output directory structure

    Resume (Phase 7): with Resume=True an existing output directory
    is KEPT — every directory is created where missing but nothing
    is wiped, so Core_Pipeline's stage markers and artefacts from
    the interrupted attempt survive for the resume. Without it the
    historical behaviour stands: make_dir wipes any previous run.
    """
    Output = GLIMPS_Writer(stdout_messenger, stderr_messenger)
    Genome_Dir = os.path.join(Output_Directory, "Data", "Genomes")
    Protein_Dir = os.path.join(Output_Directory, "Data", "Proteins")
    Alignment_Dir = os.path.join(Output_Directory, "Data", "Protein Alignments")
    Concatenated_Dir = os.path.join(Output_Directory, "Data", "Concatenated Alignments")
    Tree_Dir = os.path.join(Output_Directory, "Data", "Phylogenetic Trees")
    Log_Dir = os.path.join(Output_Directory, "Logs")
    GLIMPSe_Output_Dir = os.path.join(Output_Directory, "GLIMPSe Output")
    Dependency_Dir = os.path.join(os.path.dirname(sys.argv[0]), "Dependencies")
    Marker_Dir = Locate_Marker_Dir()
    if not os.path.exists(Output_Directory):
        os.mkdir(Output_Directory)
    if Resume:
        for Directory in (os.path.join(Output_Directory, "Data"), Genome_Dir, Protein_Dir,
                          Alignment_Dir, Concatenated_Dir, Tree_Dir, Log_Dir, GLIMPSe_Output_Dir):
            if not os.path.exists(Directory):
                os.mkdir(Directory)
    else:
        make_dir(os.path.join(Output_Directory, "Data"), Output)
        make_dir(Genome_Dir, Output)
        make_dir(Protein_Dir, Output)
        make_dir(Alignment_Dir, Output)
        make_dir(Concatenated_Dir, Output)
        make_dir(Tree_Dir, Output)
        make_dir(Log_Dir, Output)
        make_dir(GLIMPSe_Output_Dir, Output)
    return Genome_Dir, Protein_Dir, Alignment_Dir, Concatenated_Dir, Tree_Dir, Log_Dir, GLIMPSe_Output_Dir, Dependency_Dir, Marker_Dir


# ---------------------------------------------------------------------------
# Phase 7 — run manifest and stage markers for --resume.
#
# Every run writes Run_Manifest.json into the output directory root:
# the configuration that defines the run (engine, mode, thresholds,
# flags, seed) and a SHA-256 checksum of every accepted input genome
# file. Each major stage, on completion, writes a small JSON record
# into Logs/Stage_Markers/ carrying the in-memory results later
# stages need (accepted family list, stage timings, tree info).
#
# A --resume run loads the stored manifest before doing any work: if
# it differs from the requested configuration the run stops with a
# PipelineError — a directory is never silently reused for a
# different run. Stages whose marker exists AND whose artefacts are
# still on disk are skipped; the first stage failing either check is
# re-executed (with its append-mode / no-overwrite artefacts cleaned
# first), and execution continues from there. Without --resume none
# of this is consulted: Build_Output_Dirs has already wiped the
# directory and every stage runs, exactly as before — the manifest
# and markers are simply written again for a possible future resume.
# ---------------------------------------------------------------------------

_RESUME_MANIFEST_NAME = "Run_Manifest.json"


def _Input_Checksums(Input_Directory):
    """SHA-256 of every accepted input genome file, keyed by name."""
    Checksums = {}
    if not Input_Directory or not os.path.isdir(Input_Directory):
        return Checksums
    for File_Name in sorted(os.listdir(Input_Directory)):
        if os.path.splitext(File_Name)[1].lower() in (".fasta", ".fsa", ".faa", ".fas"):
            File_Path = os.path.join(Input_Directory, File_Name)
            if os.path.isfile(File_Path):
                Digest = hashlib.sha256()
                with open(File_Path, "rb") as Genome_File:
                    for Chunk in iter(lambda: Genome_File.read(1 << 20), b""):
                        Digest.update(Chunk)
                Checksums[File_Name] = Digest.hexdigest()
    return Checksums


def _File_Checksum(Path):
    """SHA-256 of a file, or "" when there is none."""
    if not Path or not os.path.isfile(Path):
        return ""
    with open(Path, "rb") as Handle:
        return hashlib.sha256(Handle.read()).hexdigest()


def Check_Target_File(Target_Proteins):
    """Stops the run when -p names a file that is missing or holds no
    FASTA protein. A missing file used to fall through to core-genome
    mode without a word."""
    if not Target_Proteins:
        return
    if not os.path.isfile(Target_Proteins):
        raise PipelineError("\nCannot find the target protein file: " + Target_Proteins + "\n")
    if not Read_Target_Queries(Target_Proteins):
        raise PipelineError("\nThe target protein file holds no FASTA proteins: " + Target_Proteins + "\n")


def _Manifest_Fast_Phylogeny(config):
    """--Fast_Phylogeny's manifest value. On the modern engine the flag
    selects its own tree method (the two-stage SH-aLRT-only run), so a
    modern fast run records a distinct value, "iqtree-no-ufboot": the
    method identifier the SH-aLRT-only flag recorded, kept because the
    method is unchanged (BJ's merge, 2026-12-20). --No_UFBoot is now
    an alias of --Fast_Phylogeny (2026-12-23), so runs interrupted
    under either name — and under the round-6 rewrite that recorded
    the same value — resume under either name. A run
    interrupted under the flag's other meanings (True for the
    FastTree era, "iqtree-stage1" for the single-search variant of
    2026-12-20) is refused on resume rather than finished with a
    different tree method. Legacy and flag-off runs record the old
    values, so their resumes are unaffected."""
    if config.Fast_Phylogeny and config.Engine == "modern":
        return "iqtree-no-ufboot"
    return config.Fast_Phylogeny


def _Run_Manifest(config):
    """The manifest dict for a PipelineConfig: every field that
    defines the run's results (threads are recorded nowhere — they
    do not affect outputs — and tool paths are irrelevant here)."""
    return {
        "format": 1,
        "engine": config.Engine,
        "target_proteins": config.Target_Proteins,
        "target_checksum": _File_Checksum(config.Target_Proteins),
        "marker_proteins": config.Marker_Proteins,
        "marker_thresholds": (MARKER_THRESHOLD_SCHEME
                              if config.Marker_Proteins else ""),
        "protein_distribution": config.Protein_Distribution,
        "alignment_filtering": config.Alignment_Filtering,
        "single_copy": config.Single_Copy,
        "pamatrix": config.PAMatrix,
        "pocp": config.POCP,
        "aai": config.AAI,
        "fast_cluster": config.Fast_Cluster,
        "fast_phylogeny": _Manifest_Fast_Phylogeny(config),
        "no_tree": config.No_Tree,
        "polymorphic": config.Polymorphic,
        "concordance": config.Concordance,
        "genome_report": config.Genome_Report,
        "marker_check": config.Marker_Check,
        "gpu": config.GPU,
        "seed": config.Seed,
        "inputs": _Input_Checksums(config.Input_Directory),
        "tools": _Tool_Fingerprints(config),
    }


def _Tool_Fingerprints(config):
    """Identity of each external tool the run may call: resolved path,
    file size and modification time. Recorded in the manifest so a
    resume after a tool upgrade (same name, new binary) is reported.
    Tools are fingerprinted from the file, never executed, keeping the
    Phase 2 rule that GLIMPS does not run binaries to probe them."""
    Fingerprints = {}
    for Name in ("CDHIT", "JACKHMMER", "HMMBUILD", "HMMSEARCH", "MAFFT", "TrimAl",
                 "FastTree", "RAxML", "MMseqs", "IQTree"):
        Value = getattr(config, Name, "") or ""
        if not Value:
            continue
        Resolved = shutil.which(Value) or Value
        try:
            Stat = os.stat(Resolved)
            Fingerprints[Name] = [os.path.realpath(Resolved), Stat.st_size, int(Stat.st_mtime)]
        except OSError:
            Fingerprints[Name] = [Resolved, None, None]
    return Fingerprints


# Manifest fields that are reported on resume but do not block it.
_MANIFEST_ADVISORY_KEYS = ("tools",)

# Fields added after manifests were first written: a manifest from an
# older version lacks them and is read with these defaults, so a resume
# across the upgrade is not refused for a field that was never set.
# marker_thresholds defaults to "" (no marker scheme): an old de novo
# or target-protein manifest therefore still matches, while an old
# marker manifest (written under the blanket --incE threshold, before
# the field existed) mismatches the current scheme and refuses resume.
# genome_report and marker_check default to off, which is what every
# older run was.
_MANIFEST_DEFAULTS = {"target_checksum": "", "marker_thresholds": "", "genome_report": False, "marker_check": False}


def _Manifest_Mismatches(Stored, Current):
    """Names of the manifest fields on which Stored and Current
    disagree (the input checksums are compared as a whole). Advisory
    fields (tool fingerprints) are excluded: see _Tool_Changes."""
    if Stored.get("no_ufboot") and not Stored.get("fast_phylogeny"):
        # A run interrupted under the SH-aLRT-only flag in its
        # separate-flag era (2026-12-17 to 2026-12-20) recorded that
        # flag, not a fast-method marker. Its method is the fast mode
        # (--Fast_Phylogeny, alias --No_UFBoot), which records
        # "iqtree-no-ufboot": compare the stored run as that method,
        # so it resumes under either name — and is still refused for
        # any other mode.
        Stored = dict(Stored, fast_phylogeny="iqtree-no-ufboot")
    Mismatches = []
    for Key, Value in Current.items():
        if Key in _MANIFEST_ADVISORY_KEYS:
            continue
        if Key == "inputs":
            if Stored.get("inputs", {}) != Value:
                Mismatches.append("inputs (genome files changed)")
        elif Stored.get(Key, _MANIFEST_DEFAULTS.get(Key)) != Value:
            Mismatches.append(Key)
    return Mismatches


def _Tool_Changes(Stored, Current):
    """Tools whose binary differs from the one the interrupted attempt
    recorded. A changed tool does not block --resume (a moved conda
    environment is common and harmless), but it is reported, because
    completed stages and resumed stages would then come from different
    tool versions."""
    Stored_Tools = Stored.get("tools", {}) or {}
    Current_Tools = Current.get("tools", {}) or {}
    return sorted(Name for Name in Current_Tools
                  if Name in Stored_Tools and Stored_Tools[Name] != Current_Tools[Name])


class _StageTracker:
    """Stage-completion records under Logs/Stage_Markers/.

    Stages are ordered. When a stage is (re-)executed, its own marker
    and every LATER stage's marker are removed first (Invalidate_From):
    a later stage's artefacts were built from the earlier stage's old
    output and must not be reused against its new output."""

    ORDER = ("input_processing", "family_identification", "alignment",
             "filtering_concatenation", "iqtree_stage1", "iqtree_stage2",
             "tree", "concordance")

    def __init__(self, Log_Dir):
        self.Marker_Dir = os.path.join(Log_Dir, "Stage_Markers")

    def Invalidate_From(self, Stage):
        """Removes the markers of Stage and of every stage after it."""
        for Later in self.ORDER[self.ORDER.index(Stage):]:
            Path = self._Path(Later)
            if os.path.exists(Path):
                os.remove(Path)

    def _Path(self, Stage):
        return os.path.join(self.Marker_Dir, Stage + ".json")

    def Read(self, Stage):
        """The recorded state dict for a completed stage, or None
        when no (readable) marker exists. Artefact validity is the
        caller's check — it differs per stage."""
        Path = self._Path(Stage)
        if not os.path.exists(Path):
            return None
        try:
            with open(Path, "r") as Marker_File:
                Record = json.load(Marker_File)
        except (OSError, ValueError):
            return None
        State = Record.get("state")
        return State if isinstance(State, dict) else None

    def Mark(self, Stage, State):
        if not os.path.exists(self.Marker_Dir):
            os.makedirs(self.Marker_Dir)
        with open(self._Path(Stage), "w") as Marker_File:
            json.dump({"stage": Stage, "state": State}, Marker_File, indent=2, sort_keys=True)


def _Load_Genome_Dictionary(Log_Dir):
    """Rebuilds the genome dictionary from Logs/Genome_ID.tsv (the
    artefact Process_Genome_Files leaves), for a resumed run that
    skips input processing."""
    Genome_Dictionary = {}
    with open(os.path.join(Log_Dir, "Genome_ID.tsv"), "r") as GenDict:
        next(GenDict)  # header
        for line in GenDict:
            Parts = line.rstrip("\n").split("\t")
            if len(Parts) == 2:
                Genome_Dictionary[Parts[0]] = Parts[1]
    return Genome_Dictionary


def _tool_available(candidate):
    """Decides whether a tool candidate is usable WITHOUT executing it.

    Phase 2 fix: legacy GLIMPS probed each candidate by running it with
    no arguments and treated a non-zero exit as "not found". Most real
    tools exit non-zero with no arguments (measured in Phase 1: cd-hit,
    jackhmmer, hmmbuild, hmmsearch and clustalo exit 1, raxmlHPC 255),
    so valid system tools were silently replaced by the bundled 2016
    binaries. A candidate is now accepted if it exists and is
    executable: paths (anything containing a path separator) are checked
    directly; bare names are resolved through PATH with shutil.which.
    """
    if not candidate:
        return False
    if os.path.sep in candidate or (os.path.altsep and os.path.altsep in candidate):
        return os.path.isfile(candidate) and os.access(candidate, os.X_OK)
    return shutil.which(candidate) is not None


def default_dependency_args():
    """Tool-path/threads namespace with the CLI defaults.

    For callers that do not parse a command line (the GUI) to pass to
    Prepare_Dependencies, which no longer reads sys.argv itself
    (Phase 2). The mode fields describe the GUI's default run
    configuration (modern engine, core-genome mode, Trim filtering),
    which is what Prepare_Dependencies' Phase 7 engine/mode-aware
    demand is computed from.
    """
    return argparse.Namespace(cdhit="cd-hit", jackhmmer="jackhmmer", hmmbuild="hmmbuild",
                              hmmsearch="hmmsearch", mafft="mafft", trimal="trimal",
                              fasttree="FastTreeMP", raxml="raxmlHPC-PTHREADS", Threads=0,
                              engine="modern", mmseqs="mmseqs", iqtree="iqtree2", gpu=False,
                              Alignment_Filtering="Trim", Target_Proteins="", Marker_Proteins="",
                              Fast_Cluster=False, Fast_Phylogeny=False, No_Tree=False)


def Required_Tools(deps):
    """The external tools the configuration described by deps will
    actually execute, as a set of argument names (the eight legacy
    tool attributes plus "mmseqs" / "iqtree").

    Phase 7 (BJ's decision 2026-12-16): dependency checks are engine-
    and mode-aware. Through Phase 6 every run demanded all eight
    legacy tools (plus MMseqs2 for any modern run) even when the
    selected path executes none of them — a modern core-genome run
    died at startup on a missing CD-HIT it would never invoke. The
    sets below are derived from the code's actual usage:

    - MAFFT aligns in every mode (core, target, marker) and engine.
    - Target-protein mode runs JACKHMMER only; marker mode runs
      HMMSEARCH only (both then share the alignment/tree stages).
    - Legacy core mode runs CD-HIT, plus HMMBUILD/HMMSEARCH unless
      --Fast_Cluster skips the HMM refinement rounds; modern core
      mode runs MMseqs2 instead.
    - trimAl runs for Weight filtering (both engines) and for the
      legacy Trim mode; the modern Trim mode dropped the trimAl
      stage in Phase 6.
    - --POCP (core mode, either engine) runs MMseqs2 for its
      all-against-all search.
    - --Marker_Check (with --Genome_Report, core mode, either engine)
      runs HMMSEARCH.
    - Tree tools follow the tree stage that will run: FastTree alone
      under legacy --Fast_Phylogeny, FastTree + RAxML for the legacy
      engine, IQ-TREE 2 for the modern engine (with or without
      --Fast_Phylogeny), none under --No_Tree.

    A namespace that does not describe a recognisable run (no valid
    engine attribute — e.g. a bare test namespace) demands the full
    set, preserving the pre-Phase-7 behaviour for such callers.
    """
    Engine = getattr(deps, "engine", None)
    if Engine not in ("modern", "legacy"):
        return {"cdhit", "jackhmmer", "hmmbuild", "hmmsearch", "mafft",
                "trimal", "fasttree", "raxml", "mmseqs", "iqtree"}
    Filtering = getattr(deps, "Alignment_Filtering", None)
    Target = getattr(deps, "Target_Proteins", "") or ""
    Marker = getattr(deps, "Marker_Proteins", "") or ""
    Required = {"mafft"}
    if Target:
        Required.add("jackhmmer")
    elif Marker:
        Required.add("hmmsearch")
    elif Engine == "legacy":
        Required.add("cdhit")
        if not getattr(deps, "Fast_Cluster", False):
            Required.update(("hmmbuild", "hmmsearch"))
    else:
        Required.add("mmseqs")
    if getattr(deps, "Genome_Report", False) and getattr(deps, "Marker_Check", False) \
            and not Target and not Marker:
        Required.add("hmmsearch")
    if getattr(deps, "POCP", False) and not Target and not Marker:
        # PoCP's own Qin-criteria search runs on MMseqs2 in both
        # engines (review fix, 2026-12-17).
        Required.add("mmseqs")
    if Filtering == "Weight" or (Engine == "legacy" and Filtering in ("Trim", None)):
        Required.add("trimal")
    if not getattr(deps, "No_Tree", False):
        if getattr(deps, "Fast_Phylogeny", False) and Engine == "legacy":
            Required.add("fasttree")
        elif Engine == "legacy":
            Required.update(("fasttree", "raxml"))
        else:
            Required.add("iqtree")
            if getattr(deps, "Concordance", False):
                # --Concordance builds its gene trees with FastTreeMP.
                Required.add("fasttree")
    return Required


def Prepare_Dependencies(Dependency_Dir, stdout_messenger, stderr_messenger, deps):
    """Checks dependencies and sets dependency variables.

    deps is the parsed-arguments namespace (attributes: cdhit,
    jackhmmer, hmmbuild, hmmsearch, mafft, trimal, fasttree, raxml,
    Threads), supplied by the caller — Phase 2 removed the legacy
    internal check_arguments() call, which parsed sys.argv inside this
    library function.

    Phase 3: the bundled Dependencies/ binaries were removed from
    this branch, so there is no bundled fallback anymore — every tool
    must resolve (on PATH, or via an explicit path) or the run stops
    with the legacy "Unable to execute X dependency" message for the
    first missing tool. Dependency_Dir is retained as a parameter for
    signature compatibility with existing callers; it is no longer
    used to locate tools.

    Phase 7: only the tools Required_Tools(deps) selects for the
    configured engine/mode are DEMANDED; the other paths still
    resolve (to "" when unavailable) and are returned as before, so
    the 9-value return contract is unchanged.
    """
    Threads = deps.Threads
    CDHIT = deps.cdhit if _tool_available(deps.cdhit) else ""
    JACKHMMER = deps.jackhmmer if _tool_available(deps.jackhmmer) else ""
    HMMBUILD = deps.hmmbuild if _tool_available(deps.hmmbuild) else ""
    HMMSEARCH = deps.hmmsearch if _tool_available(deps.hmmsearch) else ""
    MAFFT = deps.mafft if _tool_available(deps.mafft) else ""
    TrimAl = deps.trimal if _tool_available(deps.trimal) else ""
    FastTree = deps.fasttree if _tool_available(deps.fasttree) else ""
    RAxML = deps.raxml if _tool_available(deps.raxml) else ""
    if Threads == 0:
        if isinstance(multiprocessing.cpu_count(), int):
            Threads = multiprocessing.cpu_count()
        else:
            Threads = 1
    # Phase 2: the resolved paths are verified by existence +
    # executable check, not by executing them as legacy GLIMPS did.
    # Phase 3: with the bundled copies gone, an unresolved REQUIRED
    # tool is fatal here — the first missing one raises with the same
    # legacy "Unable to execute X dependency" message. Phase 7: tools
    # the selected configuration will not execute are not demanded
    # (see Required_Tools); they still resolve to "" above.
    Required = Required_Tools(deps)
    for Tool_Path, Tool_Name, Tool_Attr in ((CDHIT, "CD-Hit", "cdhit"), (JACKHMMER, "JackHMMer", "jackhmmer"),
                                            (HMMBUILD, "HMMBuild", "hmmbuild"), (HMMSEARCH, "HMMSearch", "hmmsearch"),
                                            (MAFFT, "MAFFT", "mafft"), (TrimAl, "TrimAl", "trimal"),
                                            (FastTree, "FastTree", "fasttree"), (RAxML, "RAxML", "raxml")):
        if Tool_Attr in Required and not _tool_available(Tool_Path):
            raise PipelineError("\nUnable to execute " + Tool_Name + " dependency. Check binaries and permissions.\n")
    return CDHIT, JACKHMMER, HMMBUILD, HMMSEARCH, MAFFT, TrimAl, FastTree, RAxML, Threads


# Initial processing of genome files are handled by the following functions
def Replace_Chars(Text):
    """Replaces special characters in genome names"""
    Replacement_Dict = {" ": "_", "'": "", ":": "_", "/": "_", ",": "_", "(": "_", ")": "_"}
    for target, replacement in Replacement_Dict.items():
        Text = Text.replace(target, replacement)
    return Text

# TODO Detect and translate nucleotide sequences
def Process_Genome_Files(Input_Dir, Genome_Dir, Log_Dir, Output):
    """Copies genome files to data directory and assigns IDs to proteins"""
    Genome_Dictionary = {}
    AllGenomeProts = []
    Genomes = []
    Accepted_Filetypes = [".fasta", ".fsa", ".faa", ".fas"]
    # Sorted enumeration (Phase 6 reassessment recommendation 2, BJ's
    # decision 2026-12-15): genome IDs are assigned in this order, and
    # raw os.listdir order is filesystem-dependent — unsorted intake
    # made cross-machine runs assign different IDs to the same genomes
    # (desktop 2,693 vs VM 2,683 core families before the determinism
    # work). Sorting makes ID assignment a pure function of the file
    # names; the verification showed sorted intake reproducing the
    # canonical outputs byte-for-byte across machines.
    for fasta in sorted(os.listdir(Input_Dir)):
        if os.path.splitext(fasta)[1].lower() in Accepted_Filetypes:
            Genomes.append(fasta)
        else:
            if len(os.path.splitext(fasta)[1]) > 0:
                Output.error(fasta + " is of an unsupported file type and will not be included in the analysis\n")

    def Assign_Protein_ID(Input_Genome, Output_Directory, GenID):
        """Local function to assign unique 10 digit ID to each protein"""
        ProteinID = 0
        with open(Input_Genome) as InGen:
            with open(os.path.join(Output_Directory, Replace_Chars(os.path.basename(Input_Genome))), "w+") as OutGen:
                Char_Count = 0
                for line in InGen:
                    if line.startswith(">") and line.endswith("\n"):
                        Char_Count = 0
                        ProteinID += 1
                        if ProteinID == 1:
                            OutGen.write(">" + str(GenID).zfill(4) + str(ProteinID).zfill(6) + "\n")
                        else:
                            OutGen.write("\n" + ">" + str(GenID).zfill(4) + str(ProteinID).zfill(6) + "\n")
                    elif line[0].isalpha() and ProteinID > 0:
                        line_content = []
                        for char in line:
                            # Phase 7 (BJ's decision 2026-12-16): the
                            # legacy drop of upper-case O/U/B/Z/J/X is
                            # FIXED — those are valid residue codes
                            # (B/Z ambiguity, X unknown, U
                            # selenocysteine, O pyrrolysine, J Leu/Ile
                            # ambiguity) and are now retained and
                            # upper-cased like every other letter,
                            # matching the long-standing treatment of
                            # their lower-case forms. This code is the
                            # shared input processing for BOTH engines,
                            # so the fix changes modern outputs too,
                            # and it breaks Python 2 baseline equivalence
                            # for proteins containing these residues.
                            if char.isalpha() and Char_Count < 60:
                                Char_Count += 1
                                line_content.append(char.upper())
                            elif char.isalpha() and Char_Count >= 60:
                                Char_Count = 1
                                line_content.append("\n")
                                line_content.append(char.upper())
                        else:
                            OutGen.write("".join(line_content))

    for GenomeID, Genome_File in enumerate(Genomes, 1):
        no_space_file_name = Replace_Chars(Genome_File)
        Assign_Protein_ID(os.path.join(Input_Dir, Genome_File), Genome_Dir, GenomeID)
        Genome_Dictionary[str(GenomeID).zfill(4)] = os.path.splitext(no_space_file_name)[0]
        with open(os.path.join(Genome_Dir, no_space_file_name), "r") as Gen:
            if GenomeID == 1:
                AllGenomeProts += Gen.readlines()
            else:
                AllGenomeProts.append("\n")
                AllGenomeProts += Gen.readlines()
        Count = GenomeID - 1
        if Count > 1 and Count % 10 == 0:
            Output.write("%s input files completed initial processing...\n" % Count)
    else:
        with open(os.path.join(Genome_Dir, "ConcatenatedGenomeFiles"), "w") as AllGenomes:
            AllGenomes.writelines(AllGenomeProts)
    with open(os.path.join(Log_Dir, "Genome_ID.tsv"), "w") as GenDict:
        GenDict.write("Genome ID\tGenome Name\n")
        for key in sorted(Genome_Dictionary.keys()):
            GenDict.write(key + "\t" + Genome_Dictionary[key] + "\n")
    return Genome_Dictionary


# Identification of protein families using CD-HIT and HMMer is handled by the following functions
def CDHIT_Subprocess(CDHIT, Log_Dir, Output, Input_File, Output_File, Threshold, Word_Size):
    """Runs subprocess for CDHIT

    Always one thread (-T 1). With several threads CD-HIT assigns a few
    proteins to different clusters from one run to the next, so the
    same input could give slightly different families."""
    CDHIT_Output = ""
    cmd = [CDHIT, "-i", Input_File, "-o", Output_File, "-c", Threshold, "-n", Word_Size, "-s", "0.5", "-M", "0", "-T",
           "1"]
    try:
        CDHIT_Output = subprocess.check_output(cmd, stderr=subprocess.STDOUT, text=True)
    except subprocess.CalledProcessError as call_err:
        with open(os.path.join(Log_Dir, "CDHIT.txt"), "a") as CDHIT_Log:
            CDHIT_Log.write(CDHIT_Output)
            CDHIT_Log.write("\n" + "Command: " + str(call_err.cmd) + "\nError: " + str(call_err.output))
        raise PipelineError("\nCD-HIT Error. Check Logs.\n")
    except OSError as os_err: # TODO More verbose OS Error
        with open(os.path.join(Log_Dir, "CDHIT.txt"), "a") as CDHIT_Log:
            CDHIT_Log.write(CDHIT_Output)
            CDHIT_Log.write("\n" + str(os_err.strerror))
        raise PipelineError("\nCD-HIT Error. Check Logs.\n")
    with open(os.path.join(Log_Dir, "CDHIT.txt"), "a") as CDHIT_Log:
        CDHIT_Log.write(CDHIT_Output)


def Parse_Clusters(Clusters, Input_File):
    """Converts CDHIT output into a nested list of protein families

    Member lines accumulate into Primary_Cluster (the representative,
    marked '*') and Additional_Clusters; each cluster is merged into
    Clusters when the next cluster header is seen, and the trailing
    cluster is flushed at end-of-file. The EOF flush is a fix (BJ's
    decision, 2026-12-16): the Python 2 original flushed only on the
    next header, so the final cluster of every .clstr file was
    silently dropped."""
    with open(Input_File + ".clstr", "r") as Cluster_File:
        Clusters_Reps = [x[0] for x in Clusters]
        Primary_Cluster = ""
        Additional_Clusters = []

        def Flush_Cluster():
            nonlocal Additional_Clusters
            if Primary_Cluster != "":
                if Primary_Cluster not in Clusters_Reps:
                    Clusters.append([Primary_Cluster])
                    Clusters_Reps.append(Primary_Cluster)
                if len(Additional_Clusters) > 0:
                    for clust in Additional_Clusters:
                        Secondary_Cluster = clust
                        if Primary_Cluster in Clusters_Reps and Secondary_Cluster in Clusters_Reps:
                            Primary_Index = Clusters_Reps.index(Primary_Cluster)
                            Secondary_Index = Clusters_Reps.index(Secondary_Cluster)
                            Clusters[Primary_Index] += Clusters[Secondary_Index]
                            del Clusters[Secondary_Index]
                            del Clusters_Reps[Secondary_Index]
                        else:
                            Primary_Index = Clusters_Reps.index(Primary_Cluster)
                            Clusters[Primary_Index].append(Secondary_Cluster)
                    else:
                        Additional_Clusters = []

        for line in Cluster_File:
            if line[0].isdigit():
                if line.endswith("*\n"):
                    Primary_Cluster = re.search(">..........", line).group(0)
                else:
                    Additional_Clusters.append(re.search(">..........", line).group(0))
            else:
                Flush_Cluster()
        Flush_Cluster()
    return Clusters


def Run_CDHIT(Genome_Dir, CDHIT, Log_Dir, ConcatenatedGenomeFile, Output):
    """Completes iterative CDHIT clustering"""
    Clusters = []
    Input_File = ConcatenatedGenomeFile
    Output_File = os.path.join(Genome_Dir, "CDHIT_Clusters_0.9")
    Threshold = "0.9"
    Word_Size = "5"
    CDHIT_Subprocess(CDHIT, Log_Dir, Output, Input_File, Output_File, Threshold, Word_Size)
    Wait_Count = 0
    while not os.path.exists(Output_File):
        time.sleep(0.1)
        Wait_Count += 1
        if Wait_Count > 30:
            raise PipelineError("\nGLIMPSe pipeline Error. Check Logs.\n")
    Clusters = Parse_Clusters(Clusters, Output_File)
    Input_File = Output_File
    Output_File = os.path.join(Genome_Dir, "CDHIT_Clusters_0.8")
    Threshold = "0.8"
    Word_Size = "5"
    CDHIT_Subprocess(CDHIT, Log_Dir, Output, Input_File, Output_File, Threshold, Word_Size)
    Wait_Count = 0
    while not os.path.exists(Output_File):
        time.sleep(0.1)
        Wait_Count += 1
        if Wait_Count > 30:
            raise PipelineError("\nGLIMPSe pipeline Error. Check Logs.\n")
    Clusters = Parse_Clusters(Clusters, Output_File)
    Input_File = Output_File
    Output_File = os.path.join(Genome_Dir, "CDHIT_Clusters_0.7")
    Threshold = "0.7"
    Word_Size = "4"
    CDHIT_Subprocess(CDHIT, Log_Dir, Output, Input_File, Output_File, Threshold, Word_Size)
    Wait_Count = 0
    while not os.path.exists(Output_File):
        time.sleep(0.1)
        Wait_Count += 1
        if Wait_Count > 30:
            raise PipelineError("\nGLIMPSe pipeline Error. Check Logs.\n")
    Clusters = Parse_Clusters(Clusters, Output_File)
    Input_File = Output_File
    Output_File = os.path.join(Genome_Dir, "CDHIT_Clusters_0.6")
    Threshold = "0.6"
    Word_Size = "4"
    CDHIT_Subprocess(CDHIT, Log_Dir, Output, Input_File, Output_File, Threshold, Word_Size)
    Wait_Count = 0
    while not os.path.exists(Output_File):
        time.sleep(0.1)
        Wait_Count += 1
        if Wait_Count > 30:
            raise PipelineError("\nGLIMPSe pipeline Error. Check Logs.\n")
    Clusters = Parse_Clusters(Clusters, Output_File)
    return Clusters, Output_File


def Parse_Fasta(fasta):
    """Converts Fasta file into a dictionary which uses fasta descriptions as keys"""
    Parsed = {}
    with open(fasta, "r") as Input:
        CurrentDesc = ""
        for line in Input:
            if line.startswith(">"):
                if line.count("|") > 0:
                    CurrentDesc = line.split("|")[-1].split("[")[0].strip()
                else:
                    CurrentDesc = line.rstrip()
                Parsed[CurrentDesc] = ""
            else:
                Parsed[CurrentDesc] += line.rstrip()
    return Parsed


def Parse_HMM(HMM):
    """Reads profile names from HMM profile files"""
    Names = []
    with open(HMM, "r") as Input:
        for line in Input:
            if line.startswith("NAME  "):
                Names.append(line[6:].strip())
    return Names


def Create_Prot_Files(Protein_Dir, Concat_Gen_Dict, Clusters):
    """Generates fasta file from fasta dictionary

    Empty clusters are skipped (no file written): since 2026-12-16
    Protein_Family_Filter blanks dropped clusters instead of
    deleting them, so an empty entry is a tombstone that must keep
    its numbering slot without producing a file."""
    for index, item in enumerate(Clusters, 1):
        if not item:
            continue
        if not os.path.exists(os.path.join(Protein_Dir, "Protein_Family_" + str(index) + ".fasta")):
            with open(os.path.join(Protein_Dir, "Protein_Family_" + str(index) + ".fasta"), "w") as ProtFile:
                for sub_item in item:
                    ProtFile.write(sub_item + "\n")
                    ProtFile.write(Concat_Gen_Dict[sub_item] + "\n")


def Remove_Singletons(Nested_List):
    """Returns an output protein family list containing only multi-protein families"""
    copy_list = [x[:] for x in Nested_List]
    removal_list = []
    for item in copy_list:
        if len(item) < 2:
            removal_list.append(item)
    for item in removal_list:
        copy_list.remove(item)
    return copy_list


def Remove_Changed_Clusters(Directory, Old_Clusters, New_Clusters):
    """Compares two lists of proteins to identify differences.
    Deletes protein files from the data directory that differ between the two lists."""
    Rename_Dict = {}
    for ProtFam in Old_Clusters:
        Path = os.path.join(Directory, "Protein_Family_" + str(Old_Clusters.index(ProtFam) + 1))
        if ProtFam not in New_Clusters:
            if os.path.exists(Path + ".fasta"):
                os.remove(Path + ".fasta")
            if os.path.exists(Path):
                os.remove(Path)
        elif ProtFam in New_Clusters:
            if not Old_Clusters.index(ProtFam) == New_Clusters.index(ProtFam):
                if os.path.exists(Path + ".fasta"):
                    Rename_Dict[Old_Clusters.index(ProtFam)] = (os.path.basename(Path) + ".fasta", "Protein_Family_" + str(New_Clusters.index(ProtFam) + 1) + ".fasta")
                if os.path.exists(Path):
                    Rename_Dict[str(Old_Clusters.index(ProtFam))] = (os.path.basename(Path), "Protein_Family_" + str(New_Clusters.index(ProtFam) + 1))
    # Rename_Dict mixes int keys (the .fasta entry) and str keys (the
    # extensionless HMM-profile entry) for the same family index.
    # Python 2 sorted those mixed keys (ints first, then strings);
    # Python 3 raises TypeError. The key function below reproduces the
    # Python 2 ordering exactly: int keys ascending, then str keys
    # lexicographically.
    for key in sorted(Rename_Dict.keys(), key=lambda k: (isinstance(k, str), k)):
        if os.path.exists(os.path.join(Directory, Rename_Dict[key][1])):
            os.remove(os.path.join(Directory, Rename_Dict[key][1]))
        shutil.move(os.path.join(Directory, Rename_Dict[key][0]), os.path.join(Directory, Rename_Dict[key][1]))


def Run_HMMBUILD(Alignment_Dir, Protein_Alignment, HMMBUILD, Output):
    """Runs HMMBuild subprocess"""
    cmd = [HMMBUILD, "--cpu", "1", os.path.join(Alignment_Dir, os.path.splitext(Protein_Alignment)[0]),
           os.path.join(Alignment_Dir, Protein_Alignment)]
    HMMBUILD_Output = ""
    try:
        HMMBUILD_Output = subprocess.check_output(cmd, stderr=subprocess.STDOUT, text=True)
    except subprocess.CalledProcessError as call_err:
        HMMBUILD_Output += "\n" + "Command: " + str(call_err.cmd) + "\nError: " + str(call_err.output)
        Output.error("\nHMMBUILD Error. Check Logs.\n")
    except OSError as os_err:
        HMMBUILD_Output += "\n" + str(os_err.strerror)
        Output.error("\nHMMBUILD Error. Check Logs.\n")
    return HMMBUILD_Output


def Run_HMMSEARCH(Alignment_Dir, Protein_Alignment, index, Genome_Dir, Representative_File, HMMSEARCH, Output):
    """Runs HMMSearch subprocess"""
    cmd = [HMMSEARCH, "-E", "1e-5", "--incE", "1e-20", "--noali", "--cpu", "1", os.path.join(Alignment_Dir, Protein_Alignment),
           os.path.join(Genome_Dir, Representative_File)]
    HMMSEARCH_Output = ""
    try:
        HMMSEARCH_Output = subprocess.check_output(cmd, stderr=subprocess.STDOUT, text=True)
    except subprocess.CalledProcessError as call_err:
        HMMSEARCH_Output += "\n" + "Command: " + str(call_err.cmd) + "\nError: " + str(call_err.output)
        Output.error("\nHMMSEARCH Error. Check Logs.\n")
    except OSError as os_err:
        HMMSEARCH_Output += "\n" + str(os_err.strerror)
        Output.error("\nHMMSEARCH Error. Check Logs.\n")
    Return_Tuple = (index, HMMSEARCH_Output)
    return Return_Tuple


def _Check_HMMER(Outputs, Names, Tool):
    """Stops the run when any parallel hmmbuild/hmmsearch job failed.

    Run_HMMBUILD and Run_HMMSEARCH return the program's own output on
    success and error text, which starts with a line break, on failure.
    A failed job would otherwise only leave its family unmerged."""
    Failed = [Name for Name, Text in zip(Names, Outputs) if Text.startswith("\n")]
    if Failed:
        raise PipelineError("\n" + Tool + " Error: failed for " + str(len(Failed)) +
                            " protein family file(s): " + ", ".join(Failed[:10]) + ". Check Logs.\n")


def _hmmer_hit_target_id(line):
    """Extracts the target sequence ID from an HMMER3 hit-table row.

    Phase 3: field-based replacement for the legacy fixed-column slice
    (``line[60:90]``). A hit row is recognised structurally: the first
    fields are the full-sequence E-value and score and the best-domain
    E-value (all floats), and the target ID is the first later field
    that is a GLIMPS protein ID — an all-digit token of at least 10
    characters (IDs are assigned by Process_Genome_Files as a 4-digit
    genome number plus a 6-digit protein number, zero-padded, and only
    grow longer with larger inputs). Header rows, divider lines,
    domain-annotation rows and pipeline-statistics lines do not match
    this shape and yield None. Validated against the legacy parser on
    the committed fixtures and on fresh hmmsearch/jackhmmer output
    (baseline diff in CHANGELOG.md, Phase 3 item 2).
    """
    fields = line.split()
    if len(fields) < 4:
        return None
    try:
        float(fields[0])
        float(fields[1])
        float(fields[3])
    except ValueError:
        return None
    for field in fields[2:]:
        if len(field) >= 10 and field.isdigit():
            return field
    return None


def _Merge_Allowed(Primary_Genomes, Secondary_Genomes, Genome_Num):
    """The family-merge rule shared by both engines (legacy
    HMM_Clustering and modern MMseqs_Merge_Round): a primary cluster
    may absorb a secondary cluster when their combined distinct-genome
    count is less than the genome total, OR when it is exactly the
    genome total AND the two genome sets are disjoint — a clean
    completion, where the merged family covers every genome exactly
    once. Combined counts above the total, and exact-total merges
    whose genome sets overlap (the merged family would carry two
    proteins from a shared genome while still missing another), are
    refused.

    History: until 2026-12-16 both engines used the stricter legacy
    form (combined count strictly less than the total), which refused
    every family-completing merge — a divergent genome silently lost
    core families that were still reported as core (external review
    finding, verified by simulation and by replay of the canonical
    6-genome run). The disjoint-completion form above is BJ's
    decision of 2026-12-16, applied to BOTH engines; it changes
    results (canonical 6-genome core count 2,683 -> 2,680 in replay,
    with 5-of-6-genome families falling 1,015 -> 732). The plain
    combined <= total variant was priced in the same replay (2,719)
    and NOT adopted: it also admits overlapping exact-total merges.
    Genome sets are passed as sets of genome-ID prefixes."""
    Combined = len(Primary_Genomes) + len(Secondary_Genomes)
    if Combined < Genome_Num:
        return True
    return Combined == Genome_Num and Primary_Genomes.isdisjoint(Secondary_Genomes)


def HMM_Clustering(Genome_Dir, Alignment_Dir, HMMBUILD, HMMSEARCH, CDHIT_Clusters, CDHIT_Clusters_Only_Multi, Log_Dir, Representative_File, Threads, Output):
    """Runs HMMBuild and HMMSearch on all proteins in input directory and parses output

    Cross-cluster merges follow _Merge_Allowed (the disjoint-
    completion rule, BJ's decision 2026-12-16 — see its docstring;
    this replaces the legacy strict combined < total form)."""
    Accepted_Filetypes = [".fasta", ".fsa", ".faa", ".fas"]
    Alignments = []
    Profiles = []
    HMM_Clusters = [x[:] for x in CDHIT_Clusters]
    HMM_Cluster_Reps = [x[0] for x in HMM_Clusters]
    HMMBuildPool = multiprocessing.Pool(Threads)
    HMMBUILDQueue = []
    for Protein_Alignment in os.listdir(Alignment_Dir):
        if os.path.splitext(Protein_Alignment)[1].lower() in Accepted_Filetypes and not os.path.exists(
                os.path.splitext(Protein_Alignment)[0]):
            HMMBUILDQueue.append(
                HMMBuildPool.apply_async(Run_HMMBUILD, args=(Alignment_Dir, Protein_Alignment, HMMBUILD, Output)))
            Alignments.append(Protein_Alignment)
            Profiles.append(os.path.splitext(Protein_Alignment)[0])
    HMMBuildOut = [result.get() for result in HMMBUILDQueue]
    HMMBuildPool.close()
    HMMBuildPool.join()
    with open(os.path.join(Log_Dir, "HMMBuild.txt"), "w") as HMMer_Log:
        HMMer_Log.writelines(HMMBuildOut)
    _Check_HMMER(HMMBuildOut, Alignments, "HMMBUILD")
    Alignments.sort()
    Profiles.sort()
    Output.write("Performing profile HMM searches using HMMSearch...\n")
    HMMSearchPool = multiprocessing.Pool(Threads)
    HMMSEARCHQueue = []
    for index, Protein_Alignment in enumerate(Profiles):
        HMMSEARCHQueue.append(HMMSearchPool.apply_async(Run_HMMSEARCH, args=(Alignment_Dir, Protein_Alignment, index, Genome_Dir, Representative_File, HMMSEARCH, Output)))
    HMMSearchOut = [result.get() for result in HMMSEARCHQueue]
    HMMSearchPool.close()
    HMMSearchPool.join()
    with open(os.path.join(Log_Dir, "HMMSearch.txt"), "w") as HMMer_Log:
        HMMer_Log.writelines([Out[1] for Out in HMMSearchOut])
    _Check_HMMER([Out[1] for Out in HMMSearchOut], Profiles, "HMMSEARCH")
    Exit_Terms = ["------ inclusion threshold ------", "[No hits detected that satisfy reporting thresholds]",
                  "Domain annotation for each sequence:"]
    Genome_Num = len([x for x in os.listdir(Genome_Dir) if os.path.splitext(x)[1].lower() in Accepted_Filetypes])
    for output in HMMSearchOut:
        Primary_Cluster = CDHIT_Clusters_Only_Multi[int(Profiles[output[0]].split("_")[-1]) - 1][0]
        Primary_Cluster_Whole = CDHIT_Clusters_Only_Multi[int(Profiles[output[0]].split("_")[-1]) - 1]
        try:
            Primary_Index = HMM_Clusters.index(Primary_Cluster_Whole)
        except (IndexError, ValueError):
            continue
        Primary_Genomes = [ID[:5] for ID in HMM_Clusters[Primary_Index]]
        for ID in Primary_Genomes:
            if Primary_Genomes.count(ID) > 1:
                Primary_Genomes.remove(ID)
        Primary_Len = len(Primary_Genomes)
        if Primary_Len < Genome_Num:
            for line in output[1].splitlines():
                if Exit_Terms[0] in line or Exit_Terms[1] in line or Exit_Terms[2] in line:
                    break
                Hit_ID = _hmmer_hit_target_id(line)
                if Hit_ID is None:
                    continue
                Secondary_Cluster = ">" + Hit_ID
                if Primary_Cluster != Secondary_Cluster:
                    try:
                        Secondary_Index = HMM_Cluster_Reps.index(Secondary_Cluster)
                        Secondary_Genomes = [ID[:5] for ID in HMM_Clusters[Secondary_Index]]
                        for ID in Secondary_Genomes:
                            if Secondary_Genomes.count(ID) > 1:
                                Secondary_Genomes.remove(ID)
                        Secondary_Len = len(Secondary_Genomes)
                        if _Merge_Allowed(set(Primary_Genomes), set(Secondary_Genomes), Genome_Num):
                            HMM_Clusters[Primary_Index].extend(HMM_Clusters[Secondary_Index])
                            del HMM_Clusters[Secondary_Index]
                            del HMM_Cluster_Reps[Secondary_Index]
                        break
                    except (IndexError, ValueError):
                        continue
    return HMM_Clusters


def HMM_Representative_File(Genome_Dir, Concat_Gen_Dict, HMM_Clusters):
    """Generates a file with a single protein representing each protein family for accelerated searching"""
    with open(os.path.join(Genome_Dir, "HMM_Clusters"), "w") as Rep_File:
        for cluster in HMM_Clusters:
            Rep_File.write(cluster[0] + "\n")
            Rep_File.write(Concat_Gen_Dict[cluster[0]] + "\n")


def ClusterCoreProts(Genome_Dir, Protein_Dir, Alignment_Dir, CDHIT, MAFFT, HMMBUILD, HMMSEARCH, Log_Dir, Threads, Output, Fast_Cluster):
    """Automated core protein family identification"""
    ConcatenatedGenomeFile = os.path.join(Genome_Dir, "ConcatenatedGenomeFiles")
    Output.write("Iteratively clustering proteins...\n")
    CDHIT_Clusters, Cluster_File = Run_CDHIT(Genome_Dir, CDHIT, Log_Dir, ConcatenatedGenomeFile, Output)
    Output.write("Iterative clustering step complete.\n")
    Concat_Gen_Dict = Parse_Fasta(ConcatenatedGenomeFile)
    CDHIT_Clusters_Only_Multi = Remove_Singletons(CDHIT_Clusters)
    Create_Prot_Files(Protein_Dir, Concat_Gen_Dict, CDHIT_Clusters_Only_Multi)
    if Fast_Cluster:
        return CDHIT_Clusters_Only_Multi, Concat_Gen_Dict
    else:
        Output.write("Aligning " + str(len(os.listdir(Protein_Dir))) + " putative protein families...\n")
        ParallelAlignment(Protein_Dir, Alignment_Dir, MAFFT, Log_Dir, Threads, True, [], Output)
        Output.write("Protein family alignment step complete.\n")
        Output.write("Building HMM profiles for protein families...\n")
        HMM_Clusters_1 = HMM_Clustering(Genome_Dir, Alignment_Dir, HMMBUILD, HMMSEARCH, CDHIT_Clusters,
                                        CDHIT_Clusters_Only_Multi, Log_Dir, os.path.basename(Cluster_File), Threads,
                                        Output)
        HMM_Clusters_Only_Multi_1 = Remove_Singletons(HMM_Clusters_1)
        Remove_Changed_Clusters(Protein_Dir, CDHIT_Clusters_Only_Multi, HMM_Clusters_Only_Multi_1)
        Remove_Changed_Clusters(Alignment_Dir, CDHIT_Clusters_Only_Multi, HMM_Clusters_Only_Multi_1)
        Create_Prot_Files(Protein_Dir, Concat_Gen_Dict, HMM_Clusters_Only_Multi_1)
        Output.write("Aligning modified protein families...\n")
        ParallelAlignment(Protein_Dir, Alignment_Dir, MAFFT, Log_Dir, Threads, True, [], Output)
        HMM_Representative_File(Genome_Dir, Concat_Gen_Dict, HMM_Clusters_1)
        Output.write("Building HMM profiles for modified protein families...\n")
        HMM_Clusters_2 = HMM_Clustering(Genome_Dir, Alignment_Dir, HMMBUILD, HMMSEARCH, HMM_Clusters_1,
                                        HMM_Clusters_Only_Multi_1, Log_Dir, "HMM_Clusters", Threads, Output)
        HMM_Clusters_Only_Multi_2 = Remove_Singletons(HMM_Clusters_2)
        Remove_Changed_Clusters(Protein_Dir, HMM_Clusters_Only_Multi_1, HMM_Clusters_Only_Multi_2)
        Remove_Changed_Clusters(Alignment_Dir, HMM_Clusters_Only_Multi_1, HMM_Clusters_Only_Multi_2)
        Create_Prot_Files(Protein_Dir, Concat_Gen_Dict, HMM_Clusters_Only_Multi_2)
        return HMM_Clusters_Only_Multi_2, Concat_Gen_Dict


# ---------------------------------------------------------------------------
# Phase 4 — modern engine (MMseqs2). These functions implement the opt-in
# `--engine modern` core-genome identification path. The legacy engine
# above (CD-HIT cascade + HMM refinement rounds) is untouched; the modern
# engine mirrors its stage structure and cluster semantics so the two can
# be compared on identical inputs:
#   * cascaded clustering at the legacy thresholds 0.9/0.8/0.7/0.6 with
#     representative chaining (the analogue of Run_CDHIT + Parse_Clusters);
#   * two merge rounds (the analogue of the two HMM_Clustering rounds),
#     driven by MMseqs2 iterative profile search (reps vs reps,
#     --num-iterations 2) instead of hmmbuild/hmmsearch, applying the
#     merge rule both engines share (_Merge_Allowed): a primary
#     cluster merges the first qualifying secondary cluster when their
#     combined distinct-genome count is less than the genome total,
#     or exactly the total with disjoint genome sets (a clean
#     completion). The rule was the legacy strict combined < total
#     form, applied verbatim, until BJ's 2026-12-16 decision — see
#     _Merge_Allowed.
# Deliberate mechanism differences (threshold/coverage semantics, the
# profile content of an iterative search vs a cluster-MSA HMM, and
# MMseqs e-values vs HMMER e-values) are enumerated in CHANGELOG.md.
# ---------------------------------------------------------------------------

def _mmseqs_run(MMseqs, Args, Log_Dir):
    """Runs one mmseqs subcommand, mirroring the CDHIT_Subprocess error
    pattern: output is appended to Logs/MMseqs.txt; a failed call logs
    the command and error there and raises PipelineError."""
    cmd = [MMseqs] + Args
    try:
        MMseqs_Output = subprocess.check_output(cmd, stderr=subprocess.STDOUT, text=True)
    except subprocess.CalledProcessError as call_err:
        with open(os.path.join(Log_Dir, "MMseqs.txt"), "a") as MMseqs_Log:
            MMseqs_Log.write("\n" + "Command: " + str(call_err.cmd) + "\nError: " + str(call_err.output))
        raise PipelineError("\nMMseqs Error. Check Logs.\n")
    except OSError as os_err:
        with open(os.path.join(Log_Dir, "MMseqs.txt"), "a") as MMseqs_Log:
            MMseqs_Log.write("\n" + str(os_err.strerror))
        raise PipelineError("\nMMseqs Error. Check Logs.\n")
    with open(os.path.join(Log_Dir, "MMseqs.txt"), "a") as MMseqs_Log:
        MMseqs_Log.write(MMseqs_Output)
    return MMseqs_Output


def Parse_MMseqs_Clusters(Cluster_TSV):
    """Converts an MMseqs easy-cluster <prefix>_cluster.tsv file into a
    nested list of protein families. Each cluster is a list of protein
    IDs in GLIMPS form ('>' + 10-digit ID), representative first,
    duplicates removed.

    Phase 6 determinism fix (BJ's decision, 2026-12-15): the returned
    order is canonical — clusters sorted by representative ID, members
    after the representative sorted by ID. mmseqs easy-cluster at
    --threads > 1 emits the same row set in varying row order
    (Phase 6 verified: sorted contents identical, order is not), and
    the merge rounds' greedy first-hit rule amplifies that jitter
    into membership differences. Canonicalising here — the single
    point every cascade step's output flows through — makes the
    cluster structure a pure function of the TSV's row set, so modern
    runs are byte-reproducible at any thread count. (Protein IDs are
    zero-padded, so string order is numeric order.)"""
    Clusters = []
    By_Rep = {}
    with open(Cluster_TSV, "r") as Cluster_File:
        for line in Cluster_File:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            Rep = ">" + parts[0]
            Member = ">" + parts[1]
            if Rep not in By_Rep:
                By_Rep[Rep] = [Rep]
                Clusters.append(By_Rep[Rep])
            if Member not in By_Rep[Rep]:
                By_Rep[Rep].append(Member)
    Canonical = [[cluster[0]] + sorted(cluster[1:]) for cluster in Clusters]
    Canonical.sort(key=lambda cluster: cluster[0])
    return Canonical


def Run_MMseqs_EasyCluster(MMseqs, Log_Dir, Input_File, Work_Dir, Name, Threshold, Threads, GPU_Mode):
    """Runs one mmseqs easy-cluster step and returns its clusters.

    Parameters mirror the legacy CD-HIT step as evaluated in Phase 3:
    -c 0.5 --cov-mode 1 approximates CD-HIT's -s 0.5 length-difference
    cut-off (Phase 3 found cluster sets identical to CD-HIT's at
    --min-seq-id 0.9 under these settings)."""
    Prefix = os.path.join(Work_Dir, Name)
    cmd = [MMseqs, "easy-cluster", Input_File, Prefix, os.path.join(Work_Dir, Name + "_tmp"),
           "--min-seq-id", Threshold, "-c", "0.5", "--cov-mode", "1",
           "--threads", str(Threads)]
    if GPU_Mode == "gpu":
        cmd += ["--gpu", "1"]
    _mmseqs_run(MMseqs, cmd[1:], Log_Dir)
    return Parse_MMseqs_Clusters(Prefix + "_cluster.tsv")


def _Write_Rep_File(File_Path, Clusters, Concat_Gen_Dict):
    """Writes the representative (first member) sequence of each cluster
    to a FASTA file — the modern analogue of the representative files
    the legacy cascade and HMM rounds pass between steps."""
    with open(File_Path, "w") as Rep_File:
        for cluster in Clusters:
            Rep_File.write(cluster[0] + "\n")
            Rep_File.write(Concat_Gen_Dict[cluster[0]] + "\n")


def Run_MMseqs_Cascade(Genome_Dir, MMseqs, Log_Dir, ConcatenatedGenomeFile, Concat_Gen_Dict, Threads, GPU_Mode, Output):
    """Cascaded MMseqs2 clustering at the legacy CD-HIT thresholds
    (0.9, 0.8, 0.7, 0.6). Each round clusters the previous round's
    representative sequences; memberships are then expanded through
    the representative chaining, exactly as Parse_Clusters merges
    CD-HIT clusters round over round. Returns all clusters (singletons
    included), representative first in each cluster."""
    Work_Dir = os.path.join(Genome_Dir, "MMseqs_Work")
    if not os.path.exists(Work_Dir):
        os.mkdir(Work_Dir)
    Clusters = None
    Input_File = ConcatenatedGenomeFile
    Thresholds = ["0.9", "0.8", "0.7", "0.6"]
    for Step, Threshold in enumerate(Thresholds):
        New_Clusters = Run_MMseqs_EasyCluster(MMseqs, Log_Dir, Input_File, Work_Dir,
                                              "MMseqs_Clusters_" + Threshold, Threshold,
                                              Threads, GPU_Mode)
        if Clusters is None:
            Clusters = New_Clusters
        else:
            Old_By_Rep = {cluster[0]: cluster for cluster in Clusters}
            Expanded = []
            for New_Cluster in New_Clusters:
                Merged = []
                for Rep in New_Cluster:
                    Merged.extend(Old_By_Rep[Rep])
                Expanded.append(Merged)
            Clusters = Expanded
        if Step < len(Thresholds) - 1:
            Input_File = os.path.join(Work_Dir, "MMseqs_Reps_" + Threshold + ".fasta")
            _Write_Rep_File(Input_File, Clusters, Concat_Gen_Dict)
    return Clusters


# Set the first time a GPU merge-round search fails in this process:
# some MMseqs2 builds' GPU kernels do not cover every device (BJ's
# RTX 5070 Ti / Blackwell sm_120 validation: the libmarv PSSM kernel
# has no image for the device and the prefilter aborts — see
# CHANGELOG.md). Once set, later merge rounds of the run go
# straight to the CPU search instead of crashing repeatedly.
_Mmseqs_GPU_Search_Unavailable = False


def MMseqs_Merge_Round(Genome_Dir, MMseqs, Log_Dir, Clusters, Concat_Gen_Dict, Genome_Num, Threads, GPU_Mode, Output, Round_Num):
    """One merge round of the modern engine — the analogue of one
    legacy HMM_Clustering round. An MMseqs2 iterative profile search
    (--num-iterations 2) of the multi-protein clusters' representatives
    against all clusters' representatives finds cross-cluster homologs;
    the shared merge rule (_Merge_Allowed, see the section comment
    above) is then applied: per primary cluster, the first hit (in
    search output order) whose cluster is different, not already
    consumed, and which _Merge_Allowed admits against the primary
    (combined distinct-genome count below Genome_Num, or exactly
    Genome_Num with disjoint genome sets) is merged, and the scan
    stops.
    Only hits with e-value <= 1e-20 are considered, mirroring the
    legacy hmmsearch --incE inclusion threshold.

    GPU grace: if the GPU search itself fails (e.g. the build's GPU
    PSSM kernel has no image for the device), the round's search is
    retried once on CPU against the original unpadded DBs and the
    failure is remembered for the rest of the run — a per-step
    fallback, so the easy-cluster GPU steps are unaffected."""
    global _Mmseqs_GPU_Search_Unavailable
    Work_Dir = os.path.join(Genome_Dir, "MMseqs_Work", "Merge_Round_" + str(Round_Num))
    if not os.path.exists(Work_Dir):
        os.makedirs(Work_Dir)
    Multi_Indices = [i for i, cluster in enumerate(Clusters) if len(cluster) > 1]
    if not Multi_Indices:
        return [cluster[:] for cluster in Clusters]
    All_Reps_File = os.path.join(Work_Dir, "All_Reps.fasta")
    _Write_Rep_File(All_Reps_File, Clusters, Concat_Gen_Dict)
    Query_File = os.path.join(Work_Dir, "Query_Reps.fasta")
    _Write_Rep_File(Query_File, [Clusters[i] for i in Multi_Indices], Concat_Gen_Dict)
    Target_DB = os.path.join(Work_Dir, "TargetDB")
    Query_DB = os.path.join(Work_Dir, "QueryDB")
    Result_DB = os.path.join(Work_Dir, "ResultDB")
    Hits_TSV = os.path.join(Work_Dir, "Hits.tsv")
    _mmseqs_run(MMseqs, ["createdb", All_Reps_File, Target_DB], Log_Dir)
    _mmseqs_run(MMseqs, ["createdb", Query_File, Query_DB], Log_Dir)
    Search_Query_DB, Search_Target_DB = Query_DB, Target_DB
    GPU_Search = GPU_Mode == "gpu" and not _Mmseqs_GPU_Search_Unavailable
    if GPU_Search:
        # The MMseqs2 GPU prefilter (ungappedprefilter/MARV) refuses
        # ordinary createdb databases ("Database ... is not a valid
        # GPU database / Please call: makepaddedseqdb ..."); the
        # easy-cluster steps above never hit this because easy-cluster
        # pads internally. Both DBs are therefore reformatted with
        # makepaddedseqdb before the search. A padded DB holds exactly
        # the same entries and FASTA IDs as its source (the padding is
        # intra-sequence: length padding plus tantan masking), so no
        # synthetic entries can appear in the hits — but the internal
        # entry order can differ, so convertalis must read the padded
        # DBs the search actually used, not the originals, or result
        # indices would resolve to the wrong sequences. Iterative
        # profile search is GPU-supported (the search workflow keeps
        # --num-iterations under --gpu and prefilters every iteration,
        # profiles included, with the ungapped GPU prefilter), so the
        # search parameters are unchanged. See CHANGELOG.md.
        Search_Query_DB = Query_DB + "_pad"
        Search_Target_DB = Target_DB + "_pad"
        _mmseqs_run(MMseqs, ["makepaddedseqdb", Query_DB, Search_Query_DB], Log_Dir)
        _mmseqs_run(MMseqs, ["makepaddedseqdb", Target_DB, Search_Target_DB], Log_Dir)
    Search_Cmd = ["search", Search_Query_DB, Search_Target_DB, Result_DB, os.path.join(Work_Dir, "Search_Tmp"),
                  "--num-iterations", "2", "-e", "1e-5", "--threads", str(Threads)]
    if GPU_Search:
        Search_Cmd += ["--gpu", "1"]
    try:
        _mmseqs_run(MMseqs, Search_Cmd, Log_Dir)
    except PipelineError:
        if not GPU_Search:
            raise
        # Graceful per-step fallback (CHANGELOG.md): the
        # GPU prefilter died — e.g. "no kernel image is available for
        # execution on the device" when the build's libmarv PSSM
        # kernels were not compiled for the device's compute
        # capability. Retry this round's search once on CPU against
        # the original unpadded DBs, under fresh result/tmp names so
        # the crashed GPU attempt's partial state cannot leak in, and
        # remember the failure so later rounds skip the GPU search.
        _Mmseqs_GPU_Search_Unavailable = True
        Output.write("MMseqs GPU merge-round search failed (Prefilter died — GPU kernel unavailable for this device/build); retrying merge round " + str(Round_Num) + " on CPU.\n")
        Output.write("GPU merge-round search disabled for this run; using CPU for remaining merge rounds.\n")
        Search_Query_DB, Search_Target_DB = Query_DB, Target_DB
        Result_DB = Result_DB + "_CPU"
        Search_Cmd = ["search", Query_DB, Target_DB, Result_DB, os.path.join(Work_Dir, "Search_Tmp_CPU"),
                      "--num-iterations", "2", "-e", "1e-5", "--threads", str(Threads)]
        _mmseqs_run(MMseqs, Search_Cmd, Log_Dir)
    _mmseqs_run(MMseqs, ["convertalis", Search_Query_DB, Search_Target_DB, Result_DB, Hits_TSV,
                         "--format-output", "query,target,evalue,fident,qcov,tcov"], Log_Dir)
    Hits = {}
    Hit_Stats = {}
    with open(Hits_TSV, "r") as Hits_File:
        for line in Hits_File:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            try:
                EValue = float(parts[2])
            except ValueError:
                continue
            Hits.setdefault(">" + parts[0], []).append((">" + parts[1], EValue))
            # Identity and coverages are recorded for the merge audit
            # log only; they play no part in the merge decision.
            Hit_Stats.setdefault((">" + parts[0], ">" + parts[1]), tuple(parts[3:6]))
    # Phase 6 determinism fix (BJ's decision, 2026-12-15): impose a
    # total order on each query's hits — best e-value first, target ID
    # as tie-break — before the greedy scan below takes the first
    # qualifying hit. convertalis output order varies with the search
    # thread count, so file order cannot be trusted to reproduce; the
    # e-value ranking also mirrors the legacy engine, whose hmmsearch
    # output is e-value-ranked.
    for Query_Hits in Hits.values():
        Query_Hits.sort(key=lambda hit: (hit[1], hit[0]))
    Merged = [cluster[:] for cluster in Clusters]
    Merge_Records = []
    Rep_Index = {cluster[0]: i for i, cluster in enumerate(Clusters)}
    for Primary_Index in Multi_Indices:
        Primary = Merged[Primary_Index]
        if not Primary:
            continue  # already consumed as a secondary earlier this round
        Primary_Genomes = set(ID[1:5] for ID in Primary)
        if len(Primary_Genomes) >= Genome_Num:
            continue
        for Target, EValue in Hits.get(Primary[0], []):
            if EValue > 1e-20:
                continue
            Secondary_Index = Rep_Index.get(Target)
            if Secondary_Index is None or Secondary_Index == Primary_Index:
                continue
            Secondary = Merged[Secondary_Index]
            if not Secondary:
                continue
            Secondary_Genomes = set(ID[1:5] for ID in Secondary)
            if _Merge_Allowed(Primary_Genomes, Secondary_Genomes, Genome_Num):
                Merge_Records.append(_Merge_Record(Round_Num, Primary, Secondary, Primary_Genomes,
                                                   Secondary_Genomes, Genome_Num, EValue,
                                                   Hit_Stats.get((Primary[0], Target), ())))
                Primary.extend(Secondary)
                Merged[Secondary_Index] = []
                break
    _Write_Merge_Log(Log_Dir, Merge_Records, Round_Num, Output)
    return [cluster for cluster in Merged if cluster]


_MERGE_LOG_NAME = "MMseqs_Merges.tsv"
_MERGE_LOG_HEADER = ("round\tprimary_rep\tsecondary_rep\tprimary_genomes\tsecondary_genomes"
                     "\tgenome_total\trule\tevalue\tfident\tqcov\ttcov\n")


def _Merge_Record(Round_Num, Primary, Secondary, Primary_Genomes, Secondary_Genomes, Genome_Num,
                  EValue, Stats):
    """One audit row for an accepted merge. rule is "completion" when
    the merge joined disjoint halves into a family covering every
    genome (the 2026-12-16 disjoint-completion rule), else
    "below_total" (the legacy rule)."""
    Rule = "completion" if (Primary_Genomes.isdisjoint(Secondary_Genomes)
                            and len(Primary_Genomes | Secondary_Genomes) == Genome_Num) else "below_total"
    Stats = list(Stats) + [""] * (3 - len(Stats))
    return [str(Round_Num), Primary[0].lstrip(">"), Secondary[0].lstrip(">"),
            str(len(Primary_Genomes)), str(len(Secondary_Genomes)), str(Genome_Num), Rule,
            repr(EValue)] + Stats[:3]


def _Write_Merge_Log(Log_Dir, Records, Round_Num, Output):
    """Appends a round's accepted merges to Logs/MMseqs_Merges.tsv and
    reports a one-line summary, so merges can be audited on real data:
    a completion merge whose representatives align over less than half
    of either protein (low qcov/tcov) is the signature of two families
    joined through a shared domain rather than true orthologs."""
    Path = os.path.join(Log_Dir, _MERGE_LOG_NAME)
    New_File = not os.path.exists(Path)
    with open(Path, "a") as Merge_Log:
        if New_File:
            Merge_Log.write(_MERGE_LOG_HEADER)
        for Record in Records:
            Merge_Log.write("\t".join(Record) + "\n")
    Completions = [Record for Record in Records if Record[6] == "completion"]

    def Low_Coverage(Record):
        try:
            return min(float(Record[9]), float(Record[10])) < 0.5
        except ValueError:
            return False

    Output.write("Merge round %d: %d merges (%d family completions, %d of them with <50%% alignment "
                 "coverage of either representative). Details: Logs/%s\n"
                 % (Round_Num, len(Records), len(Completions), sum(1 for r in Completions if Low_Coverage(r)),
                    _MERGE_LOG_NAME))


def ClusterCoreProts_MMseqs(Genome_Dir, Protein_Dir, MMseqs, Log_Dir, Threads, Output, Fast_Cluster, GPU_Mode="cpu"):
    """Automated core protein family identification — Phase 4 modern
    engine (MMseqs2). Drop-in counterpart of ClusterCoreProts: same
    inputs/outputs (multi-protein clusters and the concatenated-genome
    dictionary), same Protein_Family_N.fasta bookkeeping, so every
    downstream stage (filtering, matrices, alignment, trimming,
    concatenation, tree) is shared with the legacy engine unchanged."""
    ConcatenatedGenomeFile = os.path.join(Genome_Dir, "ConcatenatedGenomeFiles")
    Concat_Gen_Dict = Parse_Fasta(ConcatenatedGenomeFile)
    Genome_Num = len(set(ID[1:5] for ID in Concat_Gen_Dict))
    # A rerun (e.g. --resume) starts a fresh merge audit log.
    if os.path.exists(os.path.join(Log_Dir, _MERGE_LOG_NAME)):
        os.remove(os.path.join(Log_Dir, _MERGE_LOG_NAME))
    Output.write("Clustering proteins with MMseqs2 (cascaded easy-cluster)...\n")
    Clusters = Run_MMseqs_Cascade(Genome_Dir, MMseqs, Log_Dir, ConcatenatedGenomeFile,
                                   Concat_Gen_Dict, Threads, GPU_Mode, Output)
    Output.write("MMseqs2 clustering step complete.\n")
    Clusters_Only_Multi = Remove_Singletons(Clusters)
    Create_Prot_Files(Protein_Dir, Concat_Gen_Dict, Clusters_Only_Multi)
    if Fast_Cluster:
        return Clusters_Only_Multi, Concat_Gen_Dict
    for Round_Num in (1, 2):
        Output.write("Performing MMseqs2 iterative profile search merge round " + str(Round_Num) + "...\n")
        Merged = MMseqs_Merge_Round(Genome_Dir, MMseqs, Log_Dir, Clusters, Concat_Gen_Dict,
                                    Genome_Num, Threads, GPU_Mode, Output, Round_Num)
        Merged_Only_Multi = Remove_Singletons(Merged)
        Remove_Changed_Clusters(Protein_Dir, Clusters_Only_Multi, Merged_Only_Multi)
        Create_Prot_Files(Protein_Dir, Concat_Gen_Dict, Merged_Only_Multi)
        Clusters, Clusters_Only_Multi = Merged, Merged_Only_Multi
    return Clusters_Only_Multi, Concat_Gen_Dict


def _cuda_available():
    """True if an NVIDIA GPU is visible through nvidia-smi. Never raises:
    any failure simply means 'no usable CUDA device'."""
    if shutil.which("nvidia-smi") is None:
        return False
    try:
        subprocess.check_call(["nvidia-smi", "-L"], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    except (subprocess.CalledProcessError, OSError):
        return False
    return True


def _mmseqs_gpu_capable(MMseqs):
    """True if the mmseqs binary advertises a --gpu option (MMseqs2-GPU
    builds list it in the easy-cluster help; builds without the option
    do not). Any failure to even produce help means 'not capable'.
    Note this is a heuristic capability check: whether the GPU path
    actually executes on a given machine is what the hardware
    validation script in scripts/validate_gpu.sh establishes."""
    try:
        Help_Out = subprocess.check_output([MMseqs, "easy-cluster", "--help"],
                                           stderr=subprocess.STDOUT, text=True)
    except (subprocess.CalledProcessError, OSError):
        return False
    return "--gpu" in Help_Out


def resolve_gpu_mode(GPU_Requested, MMseqs, Output):
    """Decides the compute mode for the modern engine's MMseqs2 calls:
    'gpu' only when GPU was requested AND a CUDA device is visible AND
    the mmseqs binary advertises GPU support. Every other case falls
    back to 'cpu' — silently apart from the log line written here, so
    the mode actually used is always recorded in the run output
    (Phase 4 item 2)."""
    if not GPU_Requested:
        Output.write("MMseqs compute mode: CPU (GPU not requested).\n")
        return "cpu"
    if not _cuda_available():
        Output.write("MMseqs compute mode: CPU (GPU requested, but no CUDA device detected; falling back to CPU).\n")
        return "cpu"
    if not _mmseqs_gpu_capable(MMseqs):
        Output.write("MMseqs compute mode: CPU (GPU requested, but this MMseqs build does not advertise GPU support; falling back to CPU).\n")
        return "cpu"
    Output.write("MMseqs compute mode: GPU (CUDA device detected; MMseqs advertises GPU support).\n")
    return "gpu"


# Longest family name taken from a target protein's header: the name
# also names files, and file systems stop at 255 characters.
TARGET_NAME_MAX = 150


def Read_Target_Queries(Target_Proteins):
    """(query name, family name) for each target protein, in file order.

    The query name is the header's first word, which is what jackhmmer
    prints. The family name comes from the whole header (after the last
    "|", so UniProt headers start at the entry name). It names the
    family's files and table row, so characters that are unsafe there
    are replaced, long headers are cut, and repeats get _2, _3, ...
    (compared ignoring case, because some file systems do)."""
    Queries = []
    Used = set()
    with open(Target_Proteins, "r") as Input:
        for line in Input:
            if not line.startswith(">"):
                continue
            Header = line[1:].strip()
            Query_Name = Header.split()[0] if Header else ""
            Label = Header.split("|")[-1].split("[")[0].strip() if "|" in Header else Header
            Base = re.sub(r'[\s\\*?"<>;|]', "_", Replace_Chars(Label))[:TARGET_NAME_MAX]
            Base = Base or "Target_" + str(len(Queries) + 1)
            Name, Count = Base, 2
            while Name.lower() in Used:
                Name = Base + "_" + str(Count)
                Count += 1
            Used.add(Name.lower())
            Queries.append((Query_Name, Name))
    return Queries


def Run_JACKHMMER(Target_Queries, Target_Proteins, ConcatenatedGenomeFile, JACKHMMER, Log_Dir, Output):
    """Runs jackhmmer on the target proteins and parses its output.

    jackhmmer reports the targets in file order, so each "Query:" line
    is matched to the next entry of Target_Queries (from
    Read_Target_Queries). Within a family the first hit per genome is
    kept, so a family never holds more than one protein per genome."""
    Protein_Fams = {Name: [] for _, Name in Target_Queries}
    JACKHMMER_Output = ""
    cmd = [JACKHMMER, "-E", "1e-5", "--incE", "1e-20", "--noali", Target_Proteins, ConcatenatedGenomeFile]
    try:
        JACKHMMER_Output = subprocess.check_output(cmd, stderr=subprocess.STDOUT, text=True)
    except subprocess.CalledProcessError as call_err:
        with open(os.path.join(Log_Dir, "JACKHMMER.txt"), "a") as HMMer_Log:
            HMMer_Log.write(JACKHMMER_Output)
            HMMer_Log.write("\n" + "Command: " + str(call_err.cmd) + "\nError: " + str(call_err.output))
        raise PipelineError("\nJACKHMMER Error. Check Logs.\n")
    except OSError as os_err:
        with open(os.path.join(Log_Dir, "JACKHMMER.txt"), "a") as HMMer_Log:
            HMMer_Log.write(JACKHMMER_Output)
            HMMer_Log.write("\n" + str(os_err.strerror))
        raise PipelineError("\nJACKHMMER Error. Check Logs.\n")
    with open(os.path.join(Log_Dir, "JACKHMMER.txt"), "a") as HMMer_Log:
        HMMer_Log.write(JACKHMMER_Output)
    Exit_Terms = ["------ inclusion threshold ------", "[No hits detected that satisfy reporting thresholds]"]
    Prot_Found = False
    Prot_Name = ""
    Query_Count = 0
    for line in JACKHMMER_Output.splitlines():
        if line.startswith("Query:"):
            Query_Name = line.split(":", 1)[1].split()[0]
            if Query_Count >= len(Target_Queries) or Target_Queries[Query_Count][0] != Query_Name:
                raise PipelineError("\nJACKHMMER Error: its results do not match the target file at query " +
                                    Query_Name + ". Check that the target file is a FASTA file with a name "
                                    "for every protein.\n")
            Prot_Name = Target_Queries[Query_Count][1]
            Query_Count += 1
            Prot_Found = True
        elif Exit_Terms[0] in line or Exit_Terms[1] in line:
            Prot_Found = False
        elif "@@ Round:" in line:
            Prot_Found = True
        elif Prot_Found and _hmmer_hit_target_id(line) is not None:
            Hit_ID = _hmmer_hit_target_id(line)
            for ID in Protein_Fams[Prot_Name]:
                if Hit_ID.startswith(ID[1:5]):
                    break
            else:
                Protein_Fams[Prot_Name].append(">" + Hit_ID)
    return Protein_Fams


def Find_Proteins(Genome_Dir, Protein_Dir, GLIMPSe_Output_Dir, Genome_Dictionary, Target_Proteins, JACKHMMER, PAMatrix, Log_Dir, Output):
    """Protein family identification based on input fasta files"""
    ConcatenatedGenomeFile = os.path.join(Genome_Dir, "ConcatenatedGenomeFiles")
    Concat_Gen_Dict = Parse_Fasta(ConcatenatedGenomeFile)
    Target_Queries = Read_Target_Queries(Target_Proteins)
    Output.write("Performing JACKHMMer serches for protein families...\n")
    Protein_Fams = Run_JACKHMMER(Target_Queries, Target_Proteins, ConcatenatedGenomeFile, JACKHMMER, Log_Dir, Output)
    Create_Named_Prot_Files(Protein_Dir, Concat_Gen_Dict, Protein_Fams, Output)
    if PAMatrix:
        Output.write("Producing Presence Absence Matrix...\n")
        Build_PAMatrix(Protein_Fams, GLIMPSe_Output_Dir, Genome_Dictionary, Output)
    return Protein_Fams


def _Marker_Profile_Records(Marker_File):
    """Split an assembled marker HMM file into (name, accession, text)
    records, preserving each profile exactly as shipped."""
    Records = []
    Current = []
    Name = None
    Accession = None
    with open(Marker_File) as Marker_Profiles:
        for Line in Marker_Profiles:
            Current.append(Line)
            if Line.startswith("NAME  "):
                Name = Line[6:].strip()
            elif Line.startswith("ACC   "):
                Accession = Line[6:].strip()
            elif Line.rstrip("\n") == "//":
                Records.append((Name, Accession, "".join(Current)))
                Current = []
                Name = None
                Accession = None
    if Current and "".join(Current).strip():
        raise PipelineError(
            "\nGTDB marker profile file is incomplete: a profile has no "
            "terminating // line.\n")
    return Records


def _Split_Marker_Profiles(Marker_Names, Marker_File, Log_Dir):
    """Write TIGRFAM and Pfam subsets of an assembled marker file.

    GTDB-Tk searches the sources at different per-model cutoffs
    (TIGRFAM --cut_nc, Pfam --cut_ga), and hmmsearch accepts only one
    model-specific threshold option per run, so marker mode makes two
    searches. Records keep their assembled (TSV) order within each
    subset; Marker_HMMSEARCH merges the hits back into Marker_Names
    order, so family ordering downstream is unchanged.
    """
    Records = _Marker_Profile_Records(Marker_File)
    if [Name for Name, _Accession, _Text in Records] != list(Marker_Names):
        raise PipelineError(
            "\nGTDB marker profile names do not match the marker list.\n")
    Subsets = {"TIGR": ("--cut_nc", "tigrfam", []),
               "PF": ("--cut_ga", "pfam", [])}
    for Name, Accession, Text in Records:
        for Prefix, (_Cutoff, _Label, Texts) in Subsets.items():
            if Accession and Accession.startswith(Prefix):
                Texts.append(Text)
                break
        else:
            raise PipelineError(
                "\nGTDB marker profile " + str(Name) + " has accession " +
                str(Accession) + ", which is neither TIGRFAM (TIGR...) "
                "nor Pfam (PF...); refusing to guess its score cutoff.\n")
    Stem = os.path.splitext(os.path.basename(Marker_File))[0]
    Searches = []
    for _Prefix, (Cutoff, Label, Texts) in Subsets.items():
        if not Texts:
            continue
        Subset_File = os.path.join(Log_Dir, Stem + "." + Label + ".hmm")
        with open(Subset_File, "w") as Subset:
            Subset.write("".join(Texts))
        Searches.append((Cutoff, Subset_File))
    return Searches


def Marker_HMMSEARCH(Marker_Names, Marker_File, ConcatenatedGenomeFile, HMMSEARCH, Log_Dir, Output):
    """Runs HMMSearch using GTDB Markers and parses output.

    Each marker is judged by its own published score cutoff, applied
    the way GTDB-Tk applies it (2026-12-23): TIGRFAM profiles with
    --cut_nc, Pfam profiles with --cut_ga, replacing the former
    blanket --incE 1e-20 (which missed genuine markers scoring below
    that E-value, e.g. bac120's TIGR00964/secE). Two searches are
    made over source subsets; hits are merged into the original
    marker order. Within a family the first hit per genome is kept,
    as before; a protein may still appear in more than one family.
    """
    Protein_Fams = {Replace_Chars(Name): [] for Name in Marker_Names}
    if not Marker_Names:
        return Protein_Fams
    Exit_Terms = ["------ inclusion threshold ------", "[No hits detected that satisfy reporting thresholds]", "Domain annotation for each sequence:"]
    for Cutoff, Subset_File in _Split_Marker_Profiles(
            Marker_Names, Marker_File, Log_Dir):
        HMMSEARCH_Output = ""
        cmd = [HMMSEARCH, Cutoff, "--noali", Subset_File, ConcatenatedGenomeFile]
        try:
            HMMSEARCH_Output = subprocess.check_output(cmd, stderr=subprocess.STDOUT, text=True)
        except subprocess.CalledProcessError as call_err:
            with open(os.path.join(Log_Dir, "HMMSEARCH.txt"), "a") as HMMer_Log:
                HMMer_Log.write(HMMSEARCH_Output)
                HMMer_Log.write("\n" + "Command: " + str(call_err.cmd) + "\nError: " + str(call_err.output))
            raise PipelineError("\nHMMSEARCH Error. Check Logs.\n")
        except OSError as os_err:
            with open(os.path.join(Log_Dir, "HMMSEARCH.txt"), "a") as HMMer_Log:
                HMMer_Log.write(HMMSEARCH_Output)
                HMMer_Log.write("\n" + str(os_err.strerror))
            raise PipelineError("\nHMMSEARCH Error. Check Logs.\n")
        with open(os.path.join(Log_Dir, "HMMSEARCH.txt"), "a") as HMMer_Log:
            HMMer_Log.write(HMMSEARCH_Output)
        Prot_Found = False
        Prot_Name = ""
        for line in HMMSEARCH_Output.splitlines():
            if "Query:" in line:
                Prot_Found = True
                # Match the query's profile name exactly (2026-12-23). The
                # old substring test (query in Name) filed each query under
                # the first profile whose name merely contained it: in ar53,
                # Ribosomal_L1 (PF00687) hits went to Ribosomal_L10
                # (PF00466), so L1 vanished as a family and genomes lacking
                # L10 were reported with their L1 sequence as L10. bac120
                # has no such name pair, so its results do not change.
                Query_Name = line.split("Query:", 1)[1].split()[0]
                Prot_Name = Replace_Chars(Query_Name) if Query_Name in Marker_Names else ""
                if not Prot_Name:
                    Prot_Found = False
            elif Exit_Terms[0] in line or Exit_Terms[1] in line:
                Prot_Found = False
            elif Prot_Found and _hmmer_hit_target_id(line) is not None:
                Hit_ID = _hmmer_hit_target_id(line)
                for ID in Protein_Fams[Prot_Name]:
                    if Hit_ID.startswith(ID[1:5]):
                        break
                else:
                    Protein_Fams[Prot_Name].append(">" + Hit_ID)
    return Protein_Fams


def Marker_Set_Available(Marker_Dir, Marker_Proteins):
    """A GTDB set is usable if its assembled search file is present or
    its folder of individual marker profiles is."""
    return os.path.exists(os.path.join(Marker_Dir, Marker_Proteins + ".hmm")) or \
        os.path.isdir(os.path.join(Marker_Dir, Marker_Proteins))


def Assemble_Marker_File(Marker_Dir, Marker_Proteins, Destination):
    """Concatenate a GTDB set's individual marker profiles into one
    HMM search file, in the order of the set's marker-info TSV
    (alphabetical order if no TSV is present)."""
    Set_Dir = os.path.join(Marker_Dir, Marker_Proteins)
    TSVs = sorted(glob.glob(os.path.join(
        Marker_Dir, Marker_Proteins + "_msa_marker_info_*.tsv")))
    Ordered = []
    if TSVs:
        with open(TSVs[0]) as TSV_File:
            next(TSV_File)
            for Line in TSV_File:
                if Line.strip():
                    Accession = Line.split("\t")[0].split("_", 1)[-1]
                    Ordered.append(os.path.join(Set_Dir, Accession + ".hmm"))
    else:
        Ordered = sorted(glob.glob(os.path.join(Set_Dir, "*.hmm")))
    if not Ordered or not all(os.path.exists(Path) for Path in Ordered):
        raise PipelineError("Cannot locate selected GTDB marker set HMM profiles.\n")
    with open(Destination, "wb") as Out_File:
        for Path in Ordered:
            with open(Path, "rb") as In_File:
                Data = In_File.read()
            Out_File.write(Data if Data.endswith(b"\n") else Data + b"\n")
    return Destination


def Find_Marker_Proteins(Genome_Dir, Protein_Dir, GLIMPSe_Output_Dir, Genome_Dictionary, HMMSEARCH, PAMatrix, Log_Dir, Marker_Dir, Marker_Proteins, Output):
    """Protein family identification using GTDB marker sets"""
    Marker_File = os.path.join(Marker_Dir, Marker_Proteins + ".hmm")
    if not os.path.exists(Marker_File):
        # The profiles ship as one file per marker; assemble the set's
        # search file in the run's log folder on first use.
        if not os.path.isdir(os.path.join(Marker_Dir, Marker_Proteins)):
            raise PipelineError("Cannot locate selected GTDB marker set HMM profiles.\n")
        Marker_File = Assemble_Marker_File(
            Marker_Dir, Marker_Proteins,
            os.path.join(Log_Dir, Marker_Proteins + ".hmm"))
    ConcatenatedGenomeFile = os.path.join(Genome_Dir, "ConcatenatedGenomeFiles")
    Concat_Gen_Dict = Parse_Fasta(ConcatenatedGenomeFile)
    Marker_Names = Parse_HMM(Marker_File)
    Output.write("Performing HMMSearch serches for protein families...\n")
    Protein_Fams = Marker_HMMSEARCH(Marker_Names, Marker_File, ConcatenatedGenomeFile, HMMSEARCH, Log_Dir, Output)
    Create_Named_Prot_Files(Protein_Dir, Concat_Gen_Dict, Protein_Fams, Output)
    if PAMatrix:
        Output.write("Producing Presence Absence Matrix...\n")
        Build_PAMatrix(Protein_Fams, GLIMPSe_Output_Dir, Genome_Dictionary, Output)
    return Protein_Fams


def Check_Marker_Copies(Genome_Dictionary, Genome_Dir, HMMSEARCH, Log_Dir, Marker_Dir, Threads, Output):
    """Marker-gene records for the genome report's quality section,
    {genome ID: genome_report.marker_check record}: both GTDB sets are
    searched in every genome, at the score cut-offs marker mode uses,
    and all copies are counted (marker mode keeps one per genome).

    The searches write to Logs/Report_Markers and touch nothing the
    rest of the run reads."""
    Work_Dir = os.path.join(Log_Dir, "Report_Markers")
    if os.path.exists(Work_Dir):
        shutil.rmtree(Work_Dir)
    os.mkdir(Work_Dir)
    Sizes, Searches = {}, []
    for Marker_Set in genome_report.MARKER_SETS:
        Marker_File = Assemble_Marker_File(Marker_Dir, Marker_Set, os.path.join(Work_Dir, Marker_Set + ".hmm"))
        Marker_Names = Parse_HMM(Marker_File)
        Sizes[Marker_Set] = len(Marker_Names)
        Searches += [(Marker_Set, Cutoff, Subset_File)
                     for Cutoff, Subset_File in _Split_Marker_Profiles(Marker_Names, Marker_File, Work_Dir)]
    # Process_Genome_Files wrote one file per genome; the ID in its
    # first header says which genome it is.
    Genome_Files = {}
    for Name in os.listdir(Genome_Dir):
        Path = os.path.join(Genome_Dir, Name)
        if Name != "ConcatenatedGenomeFiles" and os.path.isfile(Path):
            with open(Path) as Genome:
                ID = Genome.readline()[1:5]
            if ID in Genome_Dictionary:
                Genome_Files[ID] = Path

    def Search(Job):
        ID, (Marker_Set, Cutoff, Subset_File) = Job
        Table = os.path.join(Work_Dir, "%s.%s.tbl" % (ID, os.path.basename(Subset_File)))
        subprocess.run([HMMSEARCH, "--cpu", "0", Cutoff, "--noali", "-o", os.devnull, "--tblout", Table,
                        Subset_File, Genome_Files[ID]], check=True, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, text=True)
        return ID, Marker_Set, Table

    Tables = {ID: {Marker_Set: [] for Marker_Set in Sizes} for ID in Genome_Dictionary}
    try:
        with multiprocessing.pool.ThreadPool(Threads) as Pool:
            for ID, Marker_Set, Table in Pool.imap_unordered(
                    Search, [(ID, Job) for ID in sorted(Genome_Files) for Job in Searches]):
                Tables[ID][Marker_Set].append(Table)
    except (OSError, subprocess.CalledProcessError) as err:
        with open(os.path.join(Log_Dir, "HMMSEARCH.txt"), "a") as HMMer_Log:
            HMMer_Log.write("\nGenome report marker search: %s\n%s" % (err, getattr(err, "output", "") or ""))
        raise PipelineError("\nHMMSEARCH Error. Check Logs.\n")
    Records = {}
    for ID, Sets in Tables.items():
        Hits = {Marker_Set: genome_report.marker_hits(Files, {}) for Marker_Set, Files in Sets.items()}
        Records[ID] = genome_report.marker_check(Hits, Sizes)
    shutil.rmtree(Work_Dir)
    return Records


def Create_Named_Prot_Files(Protein_Dir, Concat_Gen_Dict, Protein_Fams, Output):
    """Creates output protein files for named protein families"""
    for item in Protein_Fams.keys():
        if len(Protein_Fams[item]) > 1:
            with open(os.path.join(Protein_Dir, item + ".fasta"), "w") as ProtFile:
                for sub_item in Protein_Fams[item]:
                    ProtFile.write(sub_item + "\n")
                    ProtFile.write(Concat_Gen_Dict[sub_item] + "\n")
        else:
            Output.error(
                "Less than 2 copies of " + item.lstrip(">") + " were identified in the input genomes. " + item.lstrip(
                    ">") + " will not be included in further analysis.\n")


def Build_PAMatrix(HMM_Clusters, GLIMPSe_Output_Dir, Genome_Dictionary, Output):
    """Generates PA Matrix"""
    ProtMatrix = {}
    IDs = sorted(Genome_Dictionary.keys())
    if isinstance(HMM_Clusters, list):
        Cluster_Dict = {}
        for num, item in enumerate(HMM_Clusters, 1):
            Cluster_Dict["Protein_Family_" + str(num)] = item
    elif isinstance(HMM_Clusters, dict):
        Cluster_Dict = HMM_Clusters.copy()
    else:
        raise PipelineError("\nGLIMPSe pipeline Error. Check Logs.\n")
    with open(os.path.join(GLIMPSe_Output_Dir, "PA_Matrix.tsv"), "w") as PAMatrix:
        OutHeader = ""
        for ID in IDs:
            ProtMatrix[ID] = ""
            OutHeader = OutHeader + "\t" + Genome_Dictionary[ID]
        OutRows = []
        for Protein_Fam in Cluster_Dict.keys():
            OutRow = "\n" + Protein_Fam
            ProtDist = 0
            for ID in IDs:
                for Protein in Cluster_Dict[Protein_Fam]:
                    if Protein.startswith(">" + str(ID)):
                        OutRow = OutRow + "\t" + "1"
                        ProtDist += 1
                        break
                else:
                    OutRow = OutRow + "\t" + "0"
            else:
                OutRows.append((ProtDist, OutRow))
        OutRows.sort()
        OutRows.reverse()
        PAMatrix.write(OutHeader)
        for item in OutRows:
            for index, binary in enumerate(item[1].split("\t")):
                if index > 0:
                    ProtMatrix[IDs[index - 1]] = ProtMatrix[IDs[index - 1]] + binary
            if item[0] > 1:
                PAMatrix.write(item[1])
    return ProtMatrix, OutHeader


# Qin et al. (2014), J Bacteriol 196:2210, "A proposed genus boundary
# for the prokaryotes based on genomic insights": a protein of genome A
# is conserved in genome B when it has a BLASTP match in B with
# e-value < 1e-5, sequence identity > 40% and an alignable region
# > 50% of the query protein's length.
POCP_MAX_EVALUE = 1e-5
POCP_MIN_IDENTITY = 0.4
POCP_MIN_QUERY_COVERAGE = 0.5


def _POCP_Max_Seqs(Genome_Number):
    """Hits kept per query. A protein needs a hit in every other genome
    (plus room for paralogs), so the cap grows with the genome count;
    300 is MMseqs2's default and the floor."""
    return max(300, 4 * Genome_Number)


def Build_POCP(GLIMPSe_Output_Dir, Genome_Dictionary, Genome_Dir, MMseqs, Threads, Log_Dir, Output,
               GPU_Mode="cpu"):
    """Generates the PoCP (Percentage of Conserved Proteins) Matrix by
    the published method of Qin et al. (2014).

    PoCP(A, B) = (C_A + C_B) / (T_A + T_B), where C_A is the number of
    A's proteins with a qualifying match in B (e-value < 1e-5,
    identity > 40%, alignment covering > 50% of the A protein) and T_A
    is A's total protein count.

    Review fix (2026-12-17): the Phase 7 version used the right formula
    but decided "conserved" by family membership — a protein counted
    as conserved in B only if GLIMPS placed it in a family holding a
    B protein. Families are built by clustering down to 60% identity
    and by merges limited by the genome-count rule, so homologs at
    40-60% identity, or split across families, were counted as not
    conserved, and a pair's value could change when other genomes were
    added to the run. Neither matches the published definition, on
    which the 50% genus boundary rests. Conservation is now decided
    directly from an all-against-all MMseqs2 search with Qin's
    thresholds (MMseqs2 in place of BLASTP; identity is
    alignment-length based, as in BLAST), independently of the
    families, so it is a property of the genome pair alone. The
    diagonal is 1.0. Values are fractions in [0, 1].

    GPU (review round 3, 2026-12-17): with GPU_Mode "gpu" the search
    runs on MMseqs2-GPU (createdb -> makepaddedseqdb -> search --gpu 1
    -> convertalis on the padded DB, as in the merge rounds). The GPU
    uses MMseqs2's ungapped prefilter instead of the k-mer prefilter;
    the MMseqs2-GPU paper reports equal or higher sensitivity, so a
    GPU run can find slightly more qualifying hits than a CPU run. If
    the GPU search fails (or failed earlier in this run), the CPU
    easy-search below is used, exactly as before."""
    global _Mmseqs_GPU_Search_Unavailable
    Proteome = os.path.join(Genome_Dir, "ConcatenatedGenomeFiles")
    IDs = sorted(Genome_Dictionary.keys())
    Totals = {ID: 0 for ID in IDs}
    for Protein_ID in Parse_Fasta(Proteome):
        Genome = Protein_ID[1:5]
        if Genome in Totals:
            Totals[Genome] += 1
    Work_Dir = os.path.join(Genome_Dir, "POCP_Search")
    if os.path.exists(Work_Dir):
        shutil.rmtree(Work_Dir)
    os.makedirs(Work_Dir)
    Hits_TSV = os.path.join(Work_Dir, "Hits.tsv")
    Filters = ["-e", str(POCP_MAX_EVALUE),
               "--min-seq-id", str(POCP_MIN_IDENTITY),
               "-c", str(POCP_MIN_QUERY_COVERAGE), "--cov-mode", "2",
               "--max-seqs", str(_POCP_Max_Seqs(len(IDs))),
               "--threads", str(Threads)]
    Format = ["--format-output", "query,target,evalue,fident,qcov"]
    Done = False
    if GPU_Mode == "gpu" and not _Mmseqs_GPU_Search_Unavailable:
        Seq_DB = os.path.join(Work_Dir, "ProteomeDB")
        Padded_DB = Seq_DB + "_pad"
        Result_DB = os.path.join(Work_Dir, "ResultDB")
        try:
            _mmseqs_run(MMseqs, ["createdb", Proteome, Seq_DB], Log_Dir)
            _mmseqs_run(MMseqs, ["makepaddedseqdb", Seq_DB, Padded_DB], Log_Dir)
            _mmseqs_run(MMseqs, ["search", Padded_DB, Padded_DB, Result_DB, os.path.join(Work_Dir, "gpu_tmp")]
                        + Filters + ["--gpu", "1"], Log_Dir)
            # convertalis must read the padded DB the search used: its
            # internal entry order can differ from the source DB's.
            _mmseqs_run(MMseqs, ["convertalis", Padded_DB, Padded_DB, Result_DB, Hits_TSV] + Format, Log_Dir)
            Output.write("PoCP search ran on the GPU.\n")
            Done = True
        except PipelineError:
            _Mmseqs_GPU_Search_Unavailable = True
            Output.write("MMseqs GPU PoCP search failed; retrying on CPU.\n")
    if not Done:
        _mmseqs_run(MMseqs, ["easy-search", Proteome, Proteome, Hits_TSV, os.path.join(Work_Dir, "tmp")]
                    + Filters + Format, Log_Dir)
    Conserved = _POCP_Conserved_Sets(Hits_TSV, Totals)
    with open(os.path.join(GLIMPSe_Output_Dir, "PoCP_Matrix.tsv"), "w") as PoCPMatrix:
        PoCPMatrix.write("\t" + "\t".join(Genome_Dictionary[ID] for ID in IDs))
        for ID_1 in IDs:
            OutRow = "\n" + Genome_Dictionary[ID_1]
            for ID_2 in IDs:
                if ID_1 == ID_2:
                    Value = 1.0
                else:
                    Denominator = Totals[ID_1] + Totals[ID_2]
                    Matched = len(Conserved.get((ID_1, ID_2), ())) + len(Conserved.get((ID_2, ID_1), ()))
                    Value = float(Matched) / float(Denominator) if Denominator else 0.0
                OutRow = OutRow + "\t" + str(Value)
            PoCPMatrix.write(OutRow)


def _POCP_Conserved_Sets(Hits_TSV, Totals):
    """{(A, B): set of A's protein IDs with a qualifying hit in B},
    from MMseqs2 rows query, target, evalue, fident, qcov. The
    thresholds are re-checked here (strictly, as Qin states them), so
    the result does not depend on how MMseqs2 rounds its own filters."""
    Conserved = {}
    with open(Hits_TSV, "r") as Hits_File:
        for line in Hits_File:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                continue
            Query, Target = parts[0], parts[1]
            Genome_A, Genome_B = Query[0:4], Target[0:4]
            if Genome_A == Genome_B or Genome_A not in Totals or Genome_B not in Totals:
                continue
            try:
                EValue, Identity, Coverage = float(parts[2]), float(parts[3]), float(parts[4])
            except ValueError:
                continue
            if EValue < POCP_MAX_EVALUE and Identity > POCP_MIN_IDENTITY and Coverage > POCP_MIN_QUERY_COVERAGE:
                Conserved.setdefault((Genome_A, Genome_B), set()).add(Query)
    return Conserved


PARALOG_KMER = 3
PARALOG_MAX_REFERENCES = 50


def _Kmer_Set(Sequence, K=PARALOG_KMER):
    Sequence = Sequence.replace("-", "").upper()
    return {Sequence[i:i + K] for i in range(len(Sequence) - K + 1)}


def _Keep_Best_Paralogs(Cluster, Concat_Gen_Dict):
    """Reduces a family to one protein per genome (review round 3,
    2026-12-17). For a genome with several copies, the copy kept is the
    one with the highest mean 3-mer Jaccard similarity to reference
    members from the OTHER genomes: their single-copy members when any
    exist (the likeliest orthologs), otherwise all their members; at
    most 50 references, taken in cluster order, bound the cost in large
    paralog families. A divergent paralog or a fragment shares fewer
    k-mers with the orthologs and loses. Ties keep the earlier copy, so
    a genome's choice only changes when the similarity says it should.

    Previously the first-listed copy was kept, an arbitrary choice set
    by clustering output order, which could put an out-paralog or a
    fragment into the supermatrix. Single-copy genomes and member order
    are unchanged."""
    By_Genome = {}
    for ID in Cluster:
        By_Genome.setdefault(ID[1:5], []).append(ID)
    if all(len(IDs) == 1 for IDs in By_Genome.values()):
        return Cluster[:]
    Kmers = {}

    def Kmers_Of(ID):
        if ID not in Kmers:
            Kmers[ID] = _Kmer_Set(Concat_Gen_Dict.get(ID, ""))
        return Kmers[ID]

    Keep = set()
    for Genome, IDs in By_Genome.items():
        if len(IDs) == 1:
            Keep.add(IDs[0])
            continue
        Single = [ID for G, Members in By_Genome.items() if G != Genome and len(Members) == 1 for ID in Members]
        Others = Single if Single else [ID for ID in Cluster if ID[1:5] != Genome]
        References = Others[:PARALOG_MAX_REFERENCES]
        if not References:
            Keep.add(IDs[0])
            continue
        Best_ID, Best_Score = IDs[0], -1.0
        for ID in IDs:
            Own = Kmers_Of(ID)
            Score = 0.0
            for Reference in References:
                Other = Kmers_Of(Reference)
                Union = len(Own | Other)
                Score += (len(Own & Other) / float(Union)) if Union else 0.0
            Score /= len(References)
            if Score > Best_Score:
                Best_ID, Best_Score = ID, Score
        Keep.add(Best_ID)
    return [ID for ID in Cluster if ID in Keep]


def Protein_Family_Filter(Protein_Dir, Alignment_Dir, Concat_Gen_Dict, HMM_Clusters, GLIMPSe_Output_Dir,
                          Genome_Dictionary, PAMatrix, POCP, Single_Copy, Output):
    """Generates protein matricies and filters paralogs/single copy

    Numbering invariant (2026-12-16 fix): the PA matrix is built from
    HMM_Clusters before filtering, so family numbering must never
    shift during filtering — dropped clusters are BLANKED, not
    deleted (the Single_Copy branch already worked this way), keeping
    row Protein_Family_N aligned with file Protein_Family_N.fasta.
    Previously the non-Single_Copy branch deleted singleton entries,
    shifting every later family's file one position against its PA
    row (verified 2026-12-16)."""
    Accepted_Clusters = [x[:] for x in HMM_Clusters]
    ProtMatrix, OutHeader = {}, ""
    if PAMatrix:
        Output.write("Producing Presence Absence Matrix...\n")
        ProtMatrix, OutHeader = Build_PAMatrix(HMM_Clusters, GLIMPSe_Output_Dir, Genome_Dictionary, Output)
    # POCP is accepted for signature compatibility but no longer used
    # here: since the 2026-12-17 review fix PoCP is computed from its
    # own sequence search (Build_POCP), not from the families.
    if Single_Copy:
        Removed_Clusters = []
        for item in Accepted_Clusters:
            IDs_Only = [x[1:5] for x in item]
            for ID in item:
                if IDs_Only.count(ID[1:5]) > 1:
                    Removed_Clusters.append(item)
                    break
        for item in Removed_Clusters:
            Accepted_Clusters[Accepted_Clusters.index(item)] = []
    elif not Single_Copy:
        # One protein per genome per family: where a genome has several
        # copies, keep the one most similar to the family's other genomes
        # (review round 3, 2026-12-17; previously the first-listed copy).
        Accepted_Clusters = [_Keep_Best_Paralogs(item, Concat_Gen_Dict) for item in Accepted_Clusters]
        # Blank (do not delete) clusters the dedup reduced to
        # singletons: deleting them would renumber every later
        # family against the PA matrix built above.
        Accepted_Clusters = [cluster if len(cluster) > 1 else [] for cluster in Accepted_Clusters]
        Remove_Changed_Clusters(Protein_Dir, HMM_Clusters, Accepted_Clusters)
        Remove_Changed_Clusters(Alignment_Dir, HMM_Clusters, Accepted_Clusters)
        Create_Prot_Files(Protein_Dir, Concat_Gen_Dict, Accepted_Clusters)
    return Accepted_Clusters


def Determine_Protein_Distribution(Protein_Distribution, Protein_Clusters, Genome_Dictionary, Output):
    """Assesses the distribution of protein families among genomes

    The threshold comparison is epsilon-tolerant (2026-12-16 fix):
    Genome_Number * Protein_Distribution is not always exact in
    floating point (25 * 0.56 = 14.000000000000002), which silently
    excluded families sitting exactly on the requested distribution
    (a family in exactly 14 of 25 genomes failed -d 0.56)."""
    Accepted_Proteins = []
    Genome_Number = len(Genome_Dictionary.keys())
    if isinstance(Protein_Clusters, list):
        Cluster_Dict = {}
        for num, item in enumerate(Protein_Clusters, 1):
            Cluster_Dict["Protein_Family_" + str(num)] = item
    elif isinstance(Protein_Clusters, dict):
        Cluster_Dict = Protein_Clusters.copy()
    else:
        raise PipelineError("\nGLIMPSe pipeline Error. Check Logs.\n")
    Protein_Names = Cluster_Dict.keys()
    for Protein_Name in Protein_Names:
        if len(Cluster_Dict[Protein_Name]) >= Genome_Number * Protein_Distribution - 1e-9:
            Accepted_Proteins.append(str(Protein_Name) + ".fasta")
    if len(Accepted_Proteins) < 1:
        raise PipelineError("\nNo identified proteins meet protein distribution threshold\n")
    else:
        Prot_Num = len(Accepted_Proteins)
        Output.write("GLIMPS pipeline has identified " + str(Prot_Num) + " protein(s) which meet all selected criteria for core genome.\n")
    return Accepted_Proteins


# Alignment and trimming of proteins is handled by the following functions
def Calculate_AIs(Alignment_Dir, Alignment, AIs):
    """Calculates Aamino Acid Identity for a given amino acid alignment

    Pair semantics (2026-12-16 fix, BJ's decision): a cross-genome
    pair maps to the unique AIs key holding both genome IDs;
    same-genome (paralog) pairs are SKIPPED entirely; and when
    several cross-genome pairs in one alignment map to the same key,
    the maximum identity is kept — the best-matching pair represents
    the family for that genome pair.

    This replaces the legacy mapping, under which a paralog pair was
    stored under the first AIs key containing its genome and the
    last-processed pair won the key. That let a paralog comparison
    overwrite the cross-genome value (verified 2026-12-16: cross
    pairs 0.8/0.0 with a 0.2 paralog pair stored 0.2; elsewhere a 1.0
    ortholog comparison surfaced as 0.0) — worst under --Single_Copy,
    where multi-copy families still fed AAI. The Phase 6 version of
    this docstring documented the legacy mapping as a deliberate
    legacy-semantics preservation (fuzz-verified identical to legacy,
    CHANGELOG.md); BJ's 2026-12-16 decision reverses that
    preservation. AAI values therefore change for any family carrying
    multiple proteins from one genome."""
    AI_Dict = {}
    Percent_ID = 0.0
    Aligned_Seqs = Parse_Fasta(os.path.join(Alignment_Dir, Alignment))
    Sorted_Seqs = sorted(Aligned_Seqs.keys())
    for index_1, key_1 in enumerate(Sorted_Seqs):
        for index_2 in range(index_1 + 1,len(Sorted_Seqs)):
            key_2 = Sorted_Seqs[index_2]
            genome_1 = key_1[1:5]
            genome_2 = key_2[1:5]
            if genome_1 == genome_2:
                continue
            elif (genome_1, genome_2) in AIs:
                key = (genome_1, genome_2)
            elif (genome_2, genome_1) in AIs:
                key = (genome_2, genome_1)
            else:
                continue
            seq_1 = Aligned_Seqs[key_1]
            seq_2 = Aligned_Seqs[key_2]
            identical = sum(1 for index, char in enumerate(seq_1)
                            if char == seq_2[index] and char != "-")
            length_1 = len(seq_1) - seq_1.count("-")
            length_2 = len(seq_2) - seq_2.count("-")
            Percent_ID = float(identical) / float(min(length_1, length_2))
            if key not in AI_Dict or Percent_ID > AI_Dict[key]:
                AI_Dict[key] = Percent_ID
    Return_List = [Alignment, AI_Dict]
    return Return_List


def Calculate_AAI(Alignment_Dir, Genome_Dictionary, Log_Dir, GLIMPSe_Output_Dir, Threads):
    """Generates AAI matrix"""
    IDs = sorted(Genome_Dictionary.keys())
    AIs = {}
    for ID_1 in IDs:
        for ID_2 in IDs:
            if IDs.index(ID_2) > IDs.index(ID_1):
                AIs[(ID_1, ID_2)] = []
    Accepted_Filetypes = [".fasta", ".fsa", ".faa", ".fas"]
    AIPool = multiprocessing.Pool(Threads)
    AIQueue = []
    # Phase 6 determinism fix (BJ's decision, 2026-12-15): iterate in
    # sorted filename order. The per-genome-pair identity lists are
    # averaged in queue order, and os.listdir order follows the
    # alignment files' completion order, which varies run to run —
    # leaving the AAI matrix differing by ~1 ULP between otherwise
    # identical runs. Sorting fixes the summation order (values move
    # by at most 1 ULP; PA/PoCP/tree outputs are unaffected).
    for Alignment in sorted(os.listdir(Alignment_Dir)):
        if os.path.splitext(Alignment)[1].lower() in Accepted_Filetypes:
            AIQueue.append(AIPool.apply_async(func=Calculate_AIs, args=(Alignment_Dir, Alignment, AIs)))
    AIOut = [result.get() for result in AIQueue]
    AIPool.close()
    AIPool.join()
    for result in AIOut:
        Align = result[0]
        for key in result[1].keys():
            AIs[key].append((Align, result[1][key]))
    AAIs = {}
    for key in sorted(AIs.keys()):
        AI_List = []
        total = float(0)
        if len(AIs[key]) < 1:
            AAIs[key] = "N/A"
        else:
            for item in AIs[key]:
                AI_List.append(item[1])
                total += item[1]
            Average = total / float(len(AI_List))
            AAIs[key] = Average
    AAI_Matrix = [""]
    for ID in IDs:
        AAI_Matrix[0] += "\t" + Genome_Dictionary[ID]
        AAI_Matrix.insert(IDs.index(ID) + 1, "\n" + Genome_Dictionary[ID])
        for key_1 in sorted(AAIs.keys()):
            if ID == key_1[1]:
                AAI_Matrix[IDs.index(ID) + 1] += "\t" + str(AAIs[key_1])
        else:
            AAI_Matrix[IDs.index(ID) + 1] += "\t" + "1"
            for key_2 in sorted(AAIs.keys()):
                if ID == key_2[0]:
                    AAI_Matrix[IDs.index(ID) + 1] += "\t" + str(AAIs[key_2])
    with open(os.path.join(Log_Dir, "Amino Acid Identities.tsv"), "w") as Log:
        Log.write("Genome 1\tGenome 2\tAmino Acid Identities\n")
        for key in sorted(AIs.keys()):
            Log.write(Genome_Dictionary[key[0]] + "\t" + Genome_Dictionary[key[1]])
            for item in AIs[key]:
                Log.write("\t" + os.path.splitext(item[0])[0] + ": " + str(item[1]))
            else:
                Log.write("\n")
    with open(os.path.join(GLIMPSe_Output_Dir, "AAI_Matrix.tsv"), "w") as Out:
        Out.writelines(AAI_Matrix)


def _Check_Alignments(ClustalOut, Protein_Files):
    """Raises PipelineError when any parallel MAFFT job failed.

    Align_Proteins returns a non-empty string only on failure (the
    error text destined for Logs/MAFFT.txt); an empty string means
    success. Until 2026-12-16 the results were only written to the
    log and never checked, so a failed alignment silently dropped
    its family from every downstream stage (or crashed the run much
    later with an unrelated error). Failures are now fatal and name
    the affected family files."""
    Failed = [name for name, result in zip(Protein_Files, ClustalOut) if result]
    if Failed:
        raise PipelineError("\nMAFFT Error: alignment failed for " + str(len(Failed)) +
                            " protein family file(s): " + ", ".join(Failed) + ". Check Logs.\n")


def Align_Proteins(Protein_Dir, Protein_File, Alignment_Dir, MAFFT, Count, First_Run, Output):
    """Runs MAFFT

    Return contract: the returned string is empty on success and
    carries the error text on failure; ParallelAlignment treats any
    non-empty return as a failed job (see _Check_Alignments).

    Phase 3 item 5b: MAFFT replaced Clustal Omega as the aligner
    (baseline diff in CHANGELOG.md). MAFFT writes the alignment to
    stdout, so it is captured and written to the alignment file here;
    MAFFT's stderr progress output is discarded on success (the
    legacy Clustal Omega wrapper returned the tool's verbose output
    as the log string, so Logs/MAFFT.txt now only accumulates error
    returns). --thread 1 because GLIMPS parallelises across families
    with its own pool, exactly as the legacy --threads=1 did.

    --anysymbol (Phase 7): required by the OUBZJX fix — MAFFT's
    default alphabet rejects U (and O) as illegal characters, so a
    family containing a selenocysteine/pyrrolysine residue failed
    the whole alignment stage once those residues stopped being
    dropped at input processing. --anysymbol only widens the
    accepted alphabet; verified byte-identical output on
    standard-alphabet alignments.
    """
    MAFFT_Output = ""
    Accepted_Filetypes = [".fasta", ".fsa", ".faa", ".fas"]
    if os.path.splitext(Protein_File)[1].lower() in Accepted_Filetypes:
        cmd = [MAFFT, "--auto", "--anysymbol", "--thread", "1", os.path.join(Protein_Dir, Protein_File)]
        try:
            Alignment = subprocess.check_output(cmd, stderr=subprocess.PIPE, text=True)
            with open(os.path.join(Alignment_Dir, Protein_File), "w") as Alignment_Out:
                Alignment_Out.write(Alignment)
        except subprocess.CalledProcessError as call_err:
            MAFFT_Output += "\n" + "Command: " + str(call_err.cmd) + "\nError: " + str(
                call_err.output if call_err.output else call_err.stderr)
            Output.error("\nMAFFT Error. Check Logs.\n")
            return MAFFT_Output
        except OSError as os_err:
            MAFFT_Output += "\n" + str(os_err.strerror)
            Output.error("\nMAFFT Error. Check Logs.\n")
            return MAFFT_Output
    if not First_Run:
        if Count % 25 == 0:
            Output.write("Alignment of %d Protein families complete...\n" % Count)
    return MAFFT_Output


def _Read_Sequences(Path):
    """[(header, sequence), ...] of a FASTA file, in file order. Text
    before the first header is returned under an empty header."""
    Records = []
    with open(Path, "r") as Input:
        for Line in Input:
            if Line.startswith(">"):
                Records.append((Line.rstrip(), []))
            else:
                if not Records:
                    Records.append(("", []))
                Records[-1][1].append(Line.strip())
    return [(Header, "".join(Lines)) for Header, Lines in Records]


def _Alignment_Is_Complete(Protein_Path, Alignment_Path):
    """True when the alignment holds exactly the family's proteins, in
    order and in full, all padded to one length."""
    Aligned = _Read_Sequences(Alignment_Path)
    if len({len(Sequence) for _, Sequence in Aligned}) != 1:
        return False
    return [(Header, Sequence.replace("-", "").upper()) for Header, Sequence in Aligned] == \
        [(Header, Sequence.upper()) for Header, Sequence in _Read_Sequences(Protein_Path)]


def Remove_Incomplete_Alignments(Protein_Dir, Alignment_Dir, Output):
    """Deletes alignments an interrupted run left cut short, so that a
    resumed run makes them again: ParallelAlignment keeps every
    alignment file that exists. Comparing with the family's proteins
    also catches files lost to a power cut, which writing under a
    temporary name would not."""
    Removed = 0
    for Alignment in sorted(os.listdir(Alignment_Dir)):
        Protein_Path = os.path.join(Protein_Dir, Alignment)
        Alignment_Path = os.path.join(Alignment_Dir, Alignment)
        if os.path.isfile(Protein_Path) and not _Alignment_Is_Complete(Protein_Path, Alignment_Path):
            os.remove(Alignment_Path)
            Removed += 1
    if Removed:
        Output.write("Resume: %d incomplete alignment(s) from the interrupted run will be made again.\n" % Removed)


def ParallelAlignment(Protein_Dir, Alignment_Dir, MAFFT, Log_Dir, Threads, First_Run, Accepted_Proteins, Output):
    """Manages parallel instances of MAFFT"""
    AlignPool = multiprocessing.Pool(Threads)
    ClustalQueue = []
    if len(Accepted_Proteins) > 0:
        for Count, Accepted_Protein in enumerate(Accepted_Proteins, 1):
            ClustalQueue.append(AlignPool.apply_async(func=Align_Proteins, args=(Protein_Dir, Accepted_Protein, Alignment_Dir, MAFFT, Count, First_Run, Output)))
        ClustalOut = [result.get() for result in ClustalQueue]
        AlignPool.close()
        AlignPool.join()
        with open(os.path.join(Log_Dir, "MAFFT.txt"), "a") as Clustal_Log:
            Clustal_Log.writelines(ClustalOut)
        _Check_Alignments(ClustalOut, Accepted_Proteins)
    else:
        Accepted_Filetypes = [".fasta", ".fsa", ".faa", ".fas"]
        Accepted_Proteins_Files = []
        for Protein_File in os.listdir(Protein_Dir):
            if os.path.splitext(Protein_File)[1].lower() in Accepted_Filetypes and not os.path.exists(os.path.join(Alignment_Dir, Protein_File)):
                Accepted_Proteins_Files.append(Protein_File)
        for Count, Accepted_Proteins_File in enumerate(Accepted_Proteins_Files, 1):
            ClustalQueue.append(AlignPool.apply_async(func=Align_Proteins, args=(Protein_Dir, Accepted_Proteins_File, Alignment_Dir, MAFFT, Count, First_Run, Output)))
        ClustalOut = [result.get() for result in ClustalQueue]
        AlignPool.close()
        AlignPool.join()
        with open(os.path.join(Log_Dir, "MAFFT.txt"), "a") as Clustal_Log:
            Clustal_Log.writelines(ClustalOut)
        _Check_Alignments(ClustalOut, Accepted_Proteins_Files)


# Not used. Based on the weighted TrimAl algorithm described in Chang, Di Tommaso, & Notredame (2014).
def Create_Weighted_Alignments(Alignment_Dir, Accepted_Proteins, TrimAl, Output):
    """Generates weighted alignments"""
    Alignment_Length = 0
    for Alignment_File in Accepted_Proteins:
        try:
            TrimAl_Output = subprocess.check_output([
                TrimAl,
                "-in",
                os.path.join(Alignment_Dir, Alignment_File),
                "-sgc"
            ], text=True)
        except subprocess.CalledProcessError as call_err:
            raise PipelineError("\nTrimAl Error.\n" + "\n" + "Command: " + str(call_err.cmd) + "\nError: " + str(call_err.output))
        except OSError as os_err:
            raise PipelineError("\nTrimAl Error.\n" + "\nError: " + str(os_err.strerror))
        seq_score = []
        for line in TrimAl_Output.splitlines():
            score_str = re.search("(\t\t).*\t(.*)", line)
            if score_str is not None:
                score_flt = float(score_str.group(2).strip())
                column_multiplier = round(10 * 0.9 * score_flt + 1)
                seq_score.append(column_multiplier)
        with open(os.path.join(Alignment_Dir, Alignment_File), "r") as Unweighted_Alignment:
            All_Sequences_In_Alignment = {}
            Sequence_Name = ""
            for line in Unweighted_Alignment:
                if line.startswith(">"):
                    Sequence_Name = line
                    All_Sequences_In_Alignment[Sequence_Name] = ""
                else:
                    All_Sequences_In_Alignment[Sequence_Name] += line.strip()
            with open(os.path.join(Alignment_Dir, "Weighted_" + Alignment_File), "w") as Weighted_Alignment:
                First_Line = True
                for Sequence_Key in All_Sequences_In_Alignment.keys():
                    if First_Line:
                        Weighted_Alignment.write(Sequence_Key)
                        First_Line = False
                        Alignment_Length += len(All_Sequences_In_Alignment[Sequence_Key])
                    else:
                        Weighted_Alignment.write("\n" + Sequence_Key)
                    Weighted_Sequence = []
                    for index, character in enumerate(All_Sequences_In_Alignment[Sequence_Key]):
                        count = 0
                        while count < seq_score[index]:
                            Weighted_Sequence.append(character)
                            count += 1
                    else:
                        Weighted_Sequence = "".join(Weighted_Sequence)
                        Weighted_Alignment.write(Weighted_Sequence)
                # End the last line: Insert_Filler_Sequences appends the
                # genomes that lack this family to the same file.
                Weighted_Alignment.write("\n")
    return Alignment_Length

def Create_Trimmed_Alignments(Alignment_Dir, Accepted_Proteins, TrimAl, Polymorphic, Output):
    """Generates trimmed alignments"""
    for Alignment_File in Accepted_Proteins:
        try:
            subprocess.check_call([
                TrimAl,
                "-in",
                os.path.join(Alignment_Dir, Alignment_File),
                "-out",
                os.path.join(Alignment_Dir, "Trimmed_" + Alignment_File),
                "-automated1"
            ])
        except subprocess.CalledProcessError as call_err:
            raise PipelineError("\nTrimAl Error.\n" + "\n" + "Command: " + str(call_err.cmd) + "\nError: " + str(call_err.output))
        except OSError as os_err:
            raise PipelineError("\nTrimAl Error.\n" + "\nError: " + str(os_err.strerror))
        if Polymorphic == True:
            Align_In = Parse_Fasta(os.path.join(Alignment_Dir, "Trimmed_" + Alignment_File))
            Align_In_Keys = list(Align_In.keys())
            Invariants = []
            for index in range(len(Align_In[Align_In_Keys[0]])):
                for key in Align_In:
                    if Align_In[Align_In_Keys[0]][index] != Align_In[key][index]:
                        break
                else:
                    Invariants.append(index)
            Invariants.reverse()
            for index in Invariants:
                for key in Align_In:
                    Align_In[key] = Align_In[key][:index] + Align_In[key][(index + 1):]
            with open(os.path.join(Alignment_Dir, "Trimmed_" + Alignment_File), "w") as Align_Out:
                for key in Align_In:
                    Align_Out.write(key + "\n" + Align_In[key] + "\n")

def Insert_Filler_Sequences(Accepted_Proteins, Alignment_Dir, Genome_Dictionary, Use_Raw=False):
    """Inserts blank sequences from organisms missing in an alignment

    Use_Raw (Phase 6 follow-up): read the unmodified MAFFT alignment
    files instead of the Weighted_/Trimmed_ derivatives — used by the
    modern engine, whose trimAl stage is dropped. Default False keeps
    the legacy file selection exactly as before."""
    for alignment in Accepted_Proteins:
        if Use_Raw:
            Alignment_File = alignment
        elif os.path.exists(os.path.join(Alignment_Dir, "Weighted_" + alignment)):
            Alignment_File = "Weighted_" + alignment
        else:
            Alignment_File = "Trimmed_" + alignment
        align_length = 0
        align_string = []
        desc_found = False
        for Genome_ID in Genome_Dictionary:
            key_found = False
            with open(os.path.join(Alignment_Dir, Alignment_File), "a+") as Align:
                Align.seek(0, 0)
                for line in Align:
                    if not desc_found and align_length == 0 and line.startswith(">"):
                        desc_found = True
                    elif desc_found and not line.startswith(">"):
                        align_string.append(line.strip())
                    elif desc_found and align_length == 0 and line.startswith(">"):
                        align_string = "".join(align_string)
                        align_length = len(align_string)
                        desc_found = False
                    if line.startswith(">" + Genome_ID):
                        key_found = True
                else:
                    if not key_found:
                        filler = "".join([">", Genome_ID, "\n", "-" * align_length, "\n"])
                        Align.write(filler)


def Concatenate_Alignments(Accepted_Proteins, Alignment_Dir, Concatenated_Dir, Genome_Dictionary, GLIMPSe_Output_Dir, Output, Use_Raw=False):
    """Concatenates all trimmed/weighted alignments (or, with
    Use_Raw=True, the raw MAFFT alignments — modern engine, Phase 6
    follow-up)"""
    Insert_Filler_Sequences(Accepted_Proteins, Alignment_Dir, Genome_Dictionary, Use_Raw=Use_Raw)
    Alignment_Length = 0
    Concatenated_Sequence = {}
    Genome_IDs = Genome_Dictionary.keys()
    Current_ID = ""
    for alignment in Accepted_Proteins:
        if Use_Raw:
            Alignment_File = alignment
        elif os.path.exists(os.path.join(Alignment_Dir, "Weighted_" + alignment)):
            Alignment_File = "Weighted_" + alignment
        else:
            Alignment_File = "Trimmed_" + alignment
        with open(os.path.join(Alignment_Dir, Alignment_File), "r") as align:
            for line in align:
                if line[1:5] in Genome_IDs:
                    Current_ID = line[1:5]
                    if Current_ID not in Concatenated_Sequence:
                        Concatenated_Sequence[Current_ID] = []
                elif not line.startswith(">"):
                    Concatenated_Sequence[Current_ID].append(line.rstrip())
    for Genome_ID in Genome_IDs:
        Concatenated_Sequence[Genome_ID] = "".join(Concatenated_Sequence[Genome_ID])
        if re.search("[a-zA-Z]", Concatenated_Sequence[Genome_ID]) is None:
            Output.write("Homologs for " + Genome_Dictionary[Genome_ID] + " were not identified for any protein. " +
                         Genome_Dictionary[Genome_ID] + " will be excluded from further analysis.\n")
        else:
            with open(os.path.join(Concatenated_Dir, "Concatenated_Alignment.fasta"), "a") as AlignOut:
                AlignOut.write(">" + Genome_Dictionary[Genome_ID] + "\n" + Concatenated_Sequence[Genome_ID] + "\n")
        if Alignment_Length == 0:
            Alignment_Length = len(Concatenated_Sequence[Genome_ID])
    shutil.copy(os.path.join(Concatenated_Dir, "Concatenated_Alignment.fasta"),
                os.path.join(GLIMPSe_Output_Dir, "Concatenated_Alignment.fasta"))
    return Alignment_Length


# Phylogenetic tree construction is handled by the following functions
# TODO Add option to build individual phylogenetic tree for each protein
def _FastTree_Env(Threads):
    """Environment for a FastTree invocation. FastTreeMP (the default
    binary since the Phase 6 switch, BJ's decision 2026-12-15) is the
    OpenMP build of FastTree: it takes no thread-count flag, its
    thread count is set through OMP_NUM_THREADS — the interface Phase 6
    measured (OMP_NUM_THREADS=4, tree byte-identical to the serial
    build). The serial binary simply ignores the variable, so it is
    set whenever a positive thread count is known."""
    env = os.environ.copy()
    if Threads:
        env["OMP_NUM_THREADS"] = str(Threads)
    return env


def Run_FastTree(Tree_Dir, Concatenated_Dir, FastTree, Log_Dir, Output, Threads=None):
    """Builds a phylogenetic tree using FastTree"""
    Input_Alignment = os.path.join(Concatenated_Dir, "Concatenated_Alignment.fasta")
    Output_Tree = os.path.join(Tree_Dir, "FastTree.nwk")
    FastTree_Output = ""
    cmd = [FastTree,
           "-spr",
           "6",
           "-mlacc",
           "3",
           "-slownni",
           "-slow",
           "-nosupport",
           "-out",
           Output_Tree,
           Input_Alignment
           ]
    try:
        FastTree_Proc = subprocess.Popen(cmd, stderr=subprocess.STDOUT, stdout=subprocess.PIPE, text=True, env=_FastTree_Env(Threads))
        FastTree_Output = FastTree_Proc.communicate()[0]
        if FastTree_Proc.returncode != 0:
            raise subprocess.CalledProcessError(FastTree_Proc.returncode, str(cmd), str(FastTree_Output))
        if os.path.getsize(Output_Tree) == 0:
            raise subprocess.CalledProcessError(1, str(cmd), str(FastTree_Output))
        else:
            with open(os.path.join(Log_Dir, "FastTree.txt"), "a") as FastTree_Log:
                FastTree_Log.write(FastTree_Output)
    except (subprocess.CalledProcessError, OSError):
        with open(os.path.join(Log_Dir, "FastTree.txt"), "a") as FastTree_Log:
            FastTree_Log.write(FastTree_Output)
        raise PipelineError("\nFastTree Error. Check Logs.\n")


def Run_FastTree_Full(Tree_Dir, Concatenated_Dir, FastTree, Log_Dir, Output, GLIMPSe_Output_Dir, Threads=None):
    """Builds a phylogenetic tree using FastTree and generates statistical branch support"""
    Input_Alignment = os.path.join(Concatenated_Dir, "Concatenated_Alignment.fasta")
    Output_Tree = os.path.join(Tree_Dir, "FastTree.nwk")
    FastTree_Output = ""
    cmd = [FastTree,
           "-spr",
           "6",
           "-mlacc",
           "3",
           "-slownni",
           "-slow",
           "-out",
           Output_Tree,
           Input_Alignment
           ]
    try:
        FastTree_Proc = subprocess.Popen(cmd, stderr=subprocess.STDOUT, stdout=subprocess.PIPE, text=True, env=_FastTree_Env(Threads))
        FastTree_Output = FastTree_Proc.communicate()[0]
        if FastTree_Proc.returncode != 0:
            raise subprocess.CalledProcessError(FastTree_Proc.returncode, str(cmd), str(FastTree_Output))
        if os.path.getsize(Output_Tree) == 0:
            raise subprocess.CalledProcessError(1, str(cmd), str(FastTree_Output))
        else:
            with open(os.path.join(Log_Dir, "FastTree.txt"), "a") as FastTree_Log:
                FastTree_Log.write(FastTree_Output)
    except (subprocess.CalledProcessError, OSError):
        with open(os.path.join(Log_Dir, "FastTree.txt"), "a") as FastTree_Log:
            FastTree_Log.write(FastTree_Output)
        raise PipelineError("\nFastTree Error. Check Logs.\n")
    try:
        import dendropy
    except ImportError:
        dendropy = None
        shutil.copy(os.path.join(Tree_Dir, "FastTree.nwk"),
                    os.path.join(GLIMPSe_Output_Dir, "Final_Tree.nwk"))
    if dendropy:
        with open(os.path.join(Tree_Dir, "FastTree.nwk"), "r") as In_Tree:
            Tree = dendropy.Tree.get_from_string(In_Tree.readline(), "newick")
        Tree.ladderize(ascending=False)
        with open(os.path.join(GLIMPSe_Output_Dir, "Final_Tree.nwk"), "w") as Out_Tree:
            Out_Tree.write(Tree.as_string(schema='newick'))


#: Residues RAxML 8.2.12 refuses in protein alignments. Verified
#: empirically against raxmlHPC-PTHREADS 8.2.12 (the version GLIMPS
#: calls, model PROTCATLG) on 2026-12-17: an alignment containing U,
#: O or J aborts with "ERROR: Bad base (<letter>)" — in either case —
#: while B, Z and X are accepted. U (selenocysteine) and O
#: (pyrrolysine) reach the supermatrix because the OUBZJX fix (Phase 7)
#: stopped deleting them from the input proteomes; J is the Leu/Ile
#: ambiguity code some annotation pipelines emit.
RAXML_REJECTED_RESIDUES = "UOJ"
_RAXML_SANITIZE_TABLE = str.maketrans("UOJuoj", "XXXxxx")


def Sanitize_RAxML_Sequence(Sequence):
    """Returns Sequence with every residue RAxML 8.2.12 rejects
    (RAXML_REJECTED_RESIDUES, either case) replaced by X, the fully
    ambiguous residue RAxML accepts. All other characters — the 20
    standard amino acids, the accepted ambiguity codes B, Z and X,
    gaps and stop symbols — pass through unchanged."""
    return Sequence.translate(_RAXML_SANITIZE_TABLE)


def Write_RAxML_Alignment(Input_Alignment, Tree_Dir):
    """Writes the copy of the concatenated alignment that RAxML reads,
    as Tree_Dir/Concatenated_Alignment_RAxML.fasta, with
    Sanitize_RAxML_Sequence applied to every sequence line (headers
    are copied verbatim).

    This copy exists because RAxML 8.2.12 rejects U, O and J residues
    that the canonical supermatrix legitimately contains since the
    OUBZJX fix (BJ's decision 2026-12-17: map them to X in the RAxML
    input only). The canonical Concatenated_Alignment.fasta, the
    per-family alignments and every matrix keep the true residues;
    FastTree also keeps reading the canonical file (it accepts U).
    Returns the path of the copy."""
    RAxML_Alignment = os.path.join(Tree_Dir, "Concatenated_Alignment_RAxML.fasta")
    with open(Input_Alignment, "r") as In_File, open(RAxML_Alignment, "w") as Out_File:
        for Line in In_File:
            if Line.startswith(">"):
                Out_File.write(Line)
            else:
                Out_File.write(Sanitize_RAxML_Sequence(Line))
    return RAxML_Alignment


def Run_RAxML(Tree_Dir, Concatenated_Dir, RAxML, Threads, Log_Dir, GLIMPSe_Output_Dir, Output, Seed=None):
    """Optimizes FastTree phylogeny using RAxML

    Both RAxML searches read a sanitized copy of the concatenated
    alignment (Write_RAxML_Alignment): RAxML 8.2.12 rejects the U, O
    and J residues the canonical supermatrix may contain, so they are
    mapped to X in the copy only.

    Seed: if given, it is used for both RAxML searches (the ML search and
    the SH-support search). If None, seeds are drawn at random exactly as
    legacy GLIMPS did (two independent draws). Either way, the seeds and
    the full command lines are written to the RAxML log and returned so
    the caller can record them in the Pipeline Log.
    """
    Input_Alignment = os.path.join(Concatenated_Dir, "Concatenated_Alignment.fasta")
    RAxML_Alignment = Write_RAxML_Alignment(Input_Alignment, Tree_Dir)
    Input_FastTree = os.path.join(Tree_Dir, "FastTree.nwk")
    Input_RAxML = os.path.join(Tree_Dir, "RAxML_result.ML")
    RAxML_Output = ""
    if Seed is not None:
        Seed_ML = Seed
        Seed_SH = Seed
    else:
        Seed_ML = random.randrange(1, 100000)
        Seed_SH = random.randrange(1, 100000)
    # RAxML 8 prefixes a relative -w with "/" ("/my_results/Data/...")
    # and then cannot open its output files, so a run with a relative
    # -o stopped here (2026-12-23). Pass the working directory absolute.
    RAxML_Work_Dir = os.path.abspath(Tree_Dir)
    cmd = [RAxML,
            "-f",
            "d",
            "-F",
            "-T",
            str(Threads),
            "-m",
            "PROTCATLG",
            "-n",
            "ML",
            "-p",
            str(Seed_ML),
            "-t",
            Input_FastTree,
            "-s",
            RAxML_Alignment,
            "-w",
            RAxML_Work_Dir
           ]
    cmd_ML = cmd
    try:
        RAxML_Proc = subprocess.Popen(cmd, stderr=subprocess.STDOUT, stdout=subprocess.PIPE, text=True)
        RAxML_Output = RAxML_Proc.communicate()[0]
        if RAxML_Proc.returncode != 0:
            raise subprocess.CalledProcessError(RAxML_Proc.returncode, str(cmd), str(RAxML_Output))
        count = 0
        while not os.path.exists(Input_RAxML) and count < 15:
                count += 1
                time.sleep(1)
        if not os.path.exists(Input_RAxML):
            raise subprocess.CalledProcessError(1, str(cmd), str(RAxML_Output))
    except (subprocess.CalledProcessError, OSError):
        with open(os.path.join(Log_Dir, "RAxML.txt"), "w") as RAxML_Log:
            RAxML_Log.write(RAxML_Output)
        raise PipelineError("\nRAxML Error. Check Logs.\n")
    else:
        cmd = [RAxML,
               "-f",
               "J",
               "-T",
               str(Threads),
               "-m",
               "PROTCATLG",
               "-n",
               "SH",
               "-p",
               str(Seed_SH),
               "-t",
               Input_RAxML,
               "-s",
               RAxML_Alignment,
               "-w",
               RAxML_Work_Dir
               ]
        SH_Output = subprocess.check_output(cmd, stderr=subprocess.STDOUT, text=True)
        with open(os.path.join(Log_Dir, "RAxML.txt"), "w") as RAxML_Log:
            RAxML_Log.write(RAxML_Output)
            RAxML_Log.write(SH_Output)
            RAxML_Log.write("\nRAxML ML command: " + " ".join(cmd_ML) + "\n")
            RAxML_Log.write("RAxML SH command: " + " ".join(cmd) + "\n")
    RAxML_Info = {"Seed_ML": Seed_ML, "Seed_SH": Seed_SH,
                  "Command_ML": " ".join(cmd_ML), "Command_SH": " ".join(cmd)}
    try:
        import dendropy
    except ImportError:
        dendropy = None
        shutil.copy(os.path.join(Tree_Dir, "RAxML_fastTreeSH_Support.SH"),
                    os.path.join(GLIMPSe_Output_Dir, "Final_Tree.nwk"))
    if dendropy:
        with open(os.path.join(Tree_Dir, "RAxML_fastTreeSH_Support.SH"), "r") as In_Tree:
            Tree = dendropy.Tree.get_from_string(RAxML_Brackets_To_Labels(In_Tree.readline()), "newick")
        Tree.ladderize(ascending=False)
        with open(os.path.join(GLIMPSe_Output_Dir, "Final_Tree.nwk"), "w") as Out_Tree:
            Out_Tree.write(Tree.as_string(schema='newick'))
    return RAxML_Info


def RAxML_Brackets_To_Labels(Newick):
    """Moves RAxML's bracketed branch supports to internal-node labels.

    `raxmlHPC -f J` writes SH-like supports as `(...):0.07[100]`.
    DendroPy reads square brackets as comments and drops them, so the
    legacy Final_Tree.nwk lost every support value whenever DendroPy
    was installed (it is in environment.yml). Fix 2026-12-18: rewrite
    to `(...)100:0.07`, the form IQ-TREE also uses, which DendroPy keeps."""
    return re.sub(r"\):([0-9.eE+-]+)\[([0-9.]+)\]", r")\2:\1", Newick)


def Strip_Newick_Support_Labels(Newick):
    """Returns a Newick string with every internal-node label removed.

    An internal-node label is the text immediately following a ")"
    (an SH-aLRT value such as "40", a bootstrap value, or an
    "SH-aLRT/UFBoot" pair) up to the next structural character
    (":(),;"). Tip labels, branch lengths and the tree structure are
    copied verbatim, so unlabelled and partially labelled trees pass
    through unchanged apart from the labels actually present.

    This exists for the modern engine's two-stage IQ-TREE run: a seed
    tree that still carries support labels makes IQ-TREE emit
    three-field labels (stale value / new SH-aLRT / new UFBoot) with
    the stale values potentially attached to the wrong branches, so
    the stage 1 tree is stripped before it seeds stage 2. Verified
    behaviour from the Phase 6 IQ-TREE scaling study (label check on
    the 25-taxon confirmation, 2026-12-16)."""
    Stripped = []
    Index = 0
    Length = len(Newick)
    while Index < Length:
        Char = Newick[Index]
        Stripped.append(Char)
        Index += 1
        if Char == ")":
            while Index < Length and Newick[Index] not in ":(),;":
                Index += 1
    return "".join(Stripped)


def _Tree_Has_Support_Labels(Newick, Fields=2):
    """True when a Newick tree's internal nodes carry SH-aLRT/UFBoot
    pair labels: at least one internal-node label is present and every
    internal-node label contains "/".

    This guards the modern tree stage against a subtle false success
    (verified 2026-12-16): IQ-TREE writes its .treefile immediately
    after the ML search, BEFORE the support analyses, so a run killed
    during bootstrapping (timeout, OOM, Ctrl-C) leaves a complete,
    non-empty treefile with no support labels — and a killed process
    can even exit 0 when the wrapper is what gets signalled. File
    existence and the return code therefore cannot certify that the
    supports were computed; the labels themselves are checked."""
    Index = 0
    Length = len(Newick)
    Found = False
    while Index < Length:
        if Newick[Index] == ")":
            Index += 1
            Start = Index
            while Index < Length and Newick[Index] not in ":(),;":
                Index += 1
            Label = Newick[Start:Index]
            if Label:
                if Fields == 2 and "/" not in Label:
                    return False
                if Fields == 1 and not _Is_Number(Label):
                    # SH-aLRT-only trees (the fast mode's) carry one
                    # SH-aLRT value per node.
                    return False
                Found = True
        else:
            Index += 1
    return Found


def _Is_Number(Text):
    try:
        float(Text)
        return True
    except ValueError:
        return False


def Parse_IQTree_Gamma_Alpha(Report_Text):
    """Extracts the fitted gamma shape alpha from an IQ-TREE .iqtree
    report, as the exact string IQ-TREE printed (e.g. "0.3557" from
    the line "Gamma shape alpha: 0.3557"). Returns None when no valid
    value is present. The report value is used rather than the .log
    value because the log rounds alpha to fewer digits."""
    for Line in Report_Text.splitlines():
        Match = re.search(r"Gamma shape alpha:\s*(\S+)", Line)
        if Match:
            try:
                Alpha = float(Match.group(1))
            except ValueError:
                return None
            if Alpha > 0:
                return Match.group(1)
            return None
    return None


_IQTREE_FINISHED_MESSAGE = "indicates that a previous run successfully finished"


def _Remove_IQTree_Prefix_Files(Tree_Dir, Prefix_Name):
    """Deletes every IQ-TREE output file of one run prefix (e.g. all
    "IQTree.*" files) — the treefile, checkpoint, logs and reports."""
    for File_Name in os.listdir(Tree_Dir):
        if File_Name.startswith(Prefix_Name + "."):
            os.remove(os.path.join(Tree_Dir, File_Name))


def Run_IQTree(Tree_Dir, Concatenated_Dir, IQTree, Threads, Log_Dir, GLIMPSe_Output_Dir, Output, Seed=None,
               Tracker=None, Resume=False, Fast_Phylogeny=False, Max_Memory=""):
    """Builds the modern-engine tree with a two-stage IQ-TREE 2 run.

    Phase 4 introduced Run_IQTree as a single full search seeded from
    the FastTree tree; the Phase 6 IQ-TREE scaling study (benchmark,
    25-taxon confirmation and subsampled-testbed fidelity runs,
    2026-12-15/16; BJ's decision 2026-12-16) replaced it with the
    validated two-stage configuration below and dropped the FastTree
    start from the modern path — the FastTree topology itself cost
    likelihood at 15 taxa, and the stage 1 search below matched the
    full reference search exactly at 25 taxa (RF 0, ΔlogL 0):

    Stage 1: a fast search with NO starting tree,
        iqtree2 -s <supermatrix> -m LG+F+G4 --fast
    which also yields the fitted gamma shape alpha. Stage 1 computes
    no support values: review round 3 (2026-12-17) dropped its
    --alrt 1000, whose labels were stripped before stage 2 seeding
    and never reported. Supports come from stage 2 — the seeded
    support search below, or, under --Fast_Phylogeny, a fixed-tree
    --alrt 1000 scoring of the stage 1 tree (-te, no second search).
    The model is
    LG+F+G4, superseding the Phase 6 reassessment's LG+F+I+G4: the
    scaling study's fixed-tree probes showed the +I component cost
    roughly half the single-search runtime with no likelihood or
    topology change (the benchmark's A2 arm), and LG+F+G4 was the
    common model every candidate was scored under.

    Stage 2: the support run, seeded from the stage 1 tree with all
    internal-node support labels stripped (see
    Strip_Newick_Support_Labels) and the stage 1 alpha passed as a
    fixed LG+F+G4{alpha}, so neither is re-estimated:
        iqtree2 -s <supermatrix> -m LG+F+G4{alpha} -t <stripped tree>
                -B 1000 --alrt 1000
    Stage 2 deliberately uses IQ-TREE's DEFAULT stopping behaviour —
    no --ninit/--nstop/--nstep/--nmax caps. Capped ("lean") searches
    were falsified by the fidelity study: their UFBoot values run
    systematically high against full searches, and at full-matrix
    scale they saved no time. The two-stage run's supports were
    indistinguishable from full-search seed-to-seed noise on 42
    pooled contested branches (bias +0.33 vs noise +0.20, zero
    promotions/demotions across the UFBoot 95 threshold).

    Branch supports are SH-aLRT / ultrafast-bootstrap pairs
    (--alrt 1000, -B 1000) in place of RAxML's -f J SH-like values —
    related in purpose, not the same statistic, and Final_Tree.nwk
    internal-node labels therefore carry "SH-aLRT/UFBoot" pairs in
    modern runs. Both stage prefixes live in Tree_Dir: stage 1 under
    "IQTree_stage1" (its label-stripped tree is written to
    IQTree_stage1_stripped.nwk) and stage 2 under "IQTree", so the
    final tree keeps its established path IQTree.treefile. Seed maps
    directly to IQ-TREE's --seed for BOTH stages; if None, a seed is
    drawn at random and logged, mirroring the Run_RAxML contract.

    Failure handling (2026-12-16 fix): both stages' exit codes are
    checked (previously ignored — a failed or killed run was accepted
    whenever a treefile existed), and the stage 2 treefile must carry
    SH-aLRT/UFBoot labels before success is declared, because IQ-TREE
    writes the treefile before the support analyses run.

    Resume (review fix, 2026-12-17): with Resume=True and a Tracker,
    each stage has its own completion marker ("iqtree_stage1",
    "iqtree_stage2"). A completed stage 1 is reused (its alpha, seed
    and command come from the marker), and an interrupted stage 2 is
    CONTINUED from IQ-TREE's own checkpoint (IQTree.ckp.gz, written
    every 60 s by default) by rerunning the same command without
    -redo, instead of restarting the multi-hour support search. If
    stage 1 reruns, every stage 2 file is deleted first, since a
    checkpoint built on the old stage 1 tree is no longer valid. If
    IQ-TREE reports that the checkpointed stage 2 already finished,
    the existing outputs are accepted (after the same label check).
    Returns an info dict for the Pipeline Log."""
    Input_Alignment = os.path.join(Concatenated_Dir, "Concatenated_Alignment.fasta")
    Stage1_Prefix = os.path.join(Tree_Dir, "IQTree_stage1")
    Stage1_Tree = Stage1_Prefix + ".treefile"
    Stage1_Report = Stage1_Prefix + ".iqtree"
    Stripped_Tree = os.path.join(Tree_Dir, "IQTree_stage1_stripped.nwk")
    Prefix = os.path.join(Tree_Dir, "IQTree")
    Output_Tree = Prefix + ".treefile"
    Checkpoint = Prefix + ".ckp.gz"
    IQTree_Output = ""
    Resume = bool(Resume and Tracker is not None)
    Stage1_State = Tracker.Read("iqtree_stage1") if Resume else None
    Stage1_Skipped = bool(Stage1_State is not None
                          and Stage1_State.get("alpha")
                          and os.path.exists(Stage1_Tree) and os.path.getsize(Stage1_Tree) > 0
                          and os.path.exists(Stripped_Tree) and os.path.getsize(Stripped_Tree) > 0)
    if Stage1_Skipped:
        Alpha = Stage1_State["alpha"]
        Seed_IQ = Stage1_State["seed"]
        cmd_stage1 = Stage1_State["command"]
        Output.write("IQ-TREE stage 1 already complete (resume); skipping.\n")
    else:
        if Tracker is not None:
            Tracker.Invalidate_From("iqtree_stage1")
        # A stage 2 checkpoint built on an older stage 1 tree must
        # never be continued.
        _Remove_IQTree_Prefix_Files(Tree_Dir, "IQTree")
        Seed_IQ = Seed if Seed is not None else random.randrange(1, 100000)
        Alpha = _Run_IQTree_Stage1(IQTree, Input_Alignment, Seed_IQ, Threads, Stage1_Prefix, Stage1_Tree,
                                   Stage1_Report, Stripped_Tree, Log_Dir, Max_Memory=Max_Memory)
        cmd_stage1 = _IQTree_Stage1_Command(IQTree, Input_Alignment, Seed_IQ, Threads, Stage1_Prefix,
                                            Max_Memory=Max_Memory)
        if Tracker is not None:
            Tracker.Mark("iqtree_stage1", {"alpha": Alpha, "seed": Seed_IQ, "command": cmd_stage1})
    cmd = [IQTree,
           "-s", Input_Alignment,
           "-m", "LG+F+G4{" + Alpha + "}",
           ]
    # --Fast_Phylogeny (review round 3, 2026-12-17, as a separate
    # SH-aLRT-only flag; BJ's merge 2026-12-20 gave the method this
    # name): no second tree search. SH-aLRT is scored on the stage 1
    # tree held fixed (-te). Dropping -B alone saved 0-5% (24/48
    # simulated taxa: 98->99 s, 226->215 s), because the ML search's
    # 100 unsuccessful iterations, not UFBoot, are the cost. In 7 of 7
    # simulated sets (24-48 taxa) the stage 1 --fast tree was
    # identical to the stage 2 search tree (logL within 0.001), and
    # SH-aLRT on the fixed tree took 1-2 s instead of 70-240 s.
    if Fast_Phylogeny:
        cmd += ["-te", Stripped_Tree]
    else:
        cmd += ["-t", Stripped_Tree, "-B", "1000"]
    cmd += ["--alrt", "1000",
            "--seed", str(Seed_IQ),
            "-T", str(Threads)] + _Memory_Args(Max_Memory) + [
            "--prefix", Prefix,
            "-redo"  # must stay last: a checkpoint continuation drops it
            ]
    Support_Fields = 1 if Fast_Phylogeny else 2
    _Report_Memory_Estimate(Stage1_Prefix + ".log", Max_Memory, Output, Fast_Phylogeny=Fast_Phylogeny)
    Stage2_State = Tracker.Read("iqtree_stage2") if Resume else None
    Stage2_Skipped = False
    if Stage2_State is not None and os.path.exists(Output_Tree):
        with open(Output_Tree, "r") as In_Tree:
            Stage2_Skipped = _Tree_Has_Support_Labels(In_Tree.read(), Support_Fields)
    if Stage2_Skipped:
        Output.write("IQ-TREE stage 2 already complete (resume); skipping.\n")
    else:
        Continue = Resume and Stage1_Skipped and os.path.exists(Checkpoint)
        Run_Cmd = cmd[:-1] if Continue else cmd
        if Continue:
            Output.write("Continuing IQ-TREE stage 2 from its checkpoint (resume)...\n")
        try:
            Stage2_Proc = subprocess.Popen(Run_Cmd, stderr=subprocess.STDOUT, stdout=subprocess.PIPE, text=True)
            IQTree_Output = Stage2_Proc.communicate()[0]
            Already_Finished = Continue and _IQTREE_FINISHED_MESSAGE in IQTree_Output
            if Stage2_Proc.returncode != 0 and not Already_Finished:
                raise subprocess.CalledProcessError(Stage2_Proc.returncode, str(Run_Cmd), str(IQTree_Output))
            if not os.path.exists(Output_Tree) or os.path.getsize(Output_Tree) == 0:
                raise subprocess.CalledProcessError(1, str(Run_Cmd), str(IQTree_Output))
            with open(os.path.join(Log_Dir, "IQTree.txt"), "a") as IQTree_Log:
                IQTree_Log.write(IQTree_Output)
                IQTree_Log.write("\nIQ-TREE stage 2 command: " + " ".join(Run_Cmd) + "\n")
        except (subprocess.CalledProcessError, OSError):
            with open(os.path.join(Log_Dir, "IQTree.txt"), "a") as IQTree_Log:
                IQTree_Log.write(IQTree_Output)
            raise PipelineError("\nIQ-TREE Error. Check Logs.\n")
    # A treefile that exists and is non-empty is NOT proof the support
    # analyses ran: IQ-TREE writes the treefile before bootstrapping,
    # so an interrupted stage 2 leaves a complete supportless tree
    # (see _Tree_Has_Support_Labels). Refuse to declare success
    # without SH-aLRT/UFBoot labels on the final tree.
    with open(Output_Tree, "r") as In_Tree:
        Final_Newick = In_Tree.read()
    if not _Tree_Has_Support_Labels(Final_Newick, Support_Fields):
        raise PipelineError("\nIQ-TREE Error: the stage 2 treefile carries no " +
                            ("SH-aLRT" if Fast_Phylogeny else "SH-aLRT/UFBoot") +
                            " support labels — the support run did not complete (interrupted?). Check Logs.\n")
    if Tracker is not None and not Stage2_Skipped:
        Tracker.Mark("iqtree_stage2", {})
    IQTree_Info = {"Tool": "IQ-TREE", "Seed": Seed_IQ,
                   "Command": "Stage 1: " + " ".join(cmd_stage1) + "; Stage 2: " + " ".join(cmd)}
    _Write_Final_Tree(Output_Tree, GLIMPSe_Output_Dir)
    return IQTree_Info


def _Write_Final_Tree(Output_Tree, GLIMPSe_Output_Dir):
    """Writes Final_Tree.nwk from an IQ-TREE treefile: ladderized with
    DendroPy when it is importable, copied verbatim otherwise."""
    try:
        import dendropy
    except ImportError:
        dendropy = None
    if dendropy is None:
        shutil.copy(Output_Tree,
                    os.path.join(GLIMPSe_Output_Dir, "Final_Tree.nwk"))
        return
    with open(Output_Tree, "r") as In_Tree:
        Tree = dendropy.Tree.get_from_string(In_Tree.readline(), "newick")
    Tree.ladderize(ascending=False)
    with open(os.path.join(GLIMPSe_Output_Dir, "Final_Tree.nwk"), "w") as Out_Tree:
        Out_Tree.write(Tree.as_string(schema='newick'))


def _IQTree_Stage1_Command(IQTree, Input_Alignment, Seed_IQ, Threads, Stage1_Prefix, Max_Memory=""):
    """Stage 1 fast search. No --alrt (review round 3, 2026-12-17):
    stage 1's support labels are stripped before seeding stage 2 and
    never reported, and computing them took 32% of stage 1's time on a
    48-taxon x 40,000-site test with an identical tree and likelihood."""
    return [IQTree,
           "-s", Input_Alignment,
           "-m", "LG+F+G4",
           "--fast",
           "--seed", str(Seed_IQ),
           "-T", str(Threads)] + _Memory_Args(Max_Memory) + [
           "--prefix", Stage1_Prefix,
           "-redo"
           ]


def _Run_IQTree_Stage1(IQTree, Input_Alignment, Seed_IQ, Threads, Stage1_Prefix, Stage1_Tree,
                       Stage1_Report, Stripped_Tree, Log_Dir, Max_Memory=""):
    """Runs the stage 1 fast search, checks it, writes the
    label-stripped seed tree and returns the fitted alpha string."""
    cmd_stage1 = _IQTree_Stage1_Command(IQTree, Input_Alignment, Seed_IQ, Threads, Stage1_Prefix,
                                        Max_Memory=Max_Memory)
    IQTree_Output = ""
    try:
        Stage1_Proc = subprocess.Popen(cmd_stage1, stderr=subprocess.STDOUT, stdout=subprocess.PIPE, text=True)
        IQTree_Output = Stage1_Proc.communicate()[0]
        if Stage1_Proc.returncode != 0:
            raise subprocess.CalledProcessError(Stage1_Proc.returncode, str(cmd_stage1), str(IQTree_Output))
        if not os.path.exists(Stage1_Tree) or os.path.getsize(Stage1_Tree) == 0:
            raise subprocess.CalledProcessError(1, str(cmd_stage1), str(IQTree_Output))
        with open(os.path.join(Log_Dir, "IQTree.txt"), "w") as IQTree_Log:
            IQTree_Log.write(IQTree_Output)
            IQTree_Log.write("\nIQ-TREE stage 1 command: " + " ".join(cmd_stage1) + "\n")
    except (subprocess.CalledProcessError, OSError):
        with open(os.path.join(Log_Dir, "IQTree.txt"), "w") as IQTree_Log:
            IQTree_Log.write(IQTree_Output)
        raise PipelineError("\nIQ-TREE Error. Check Logs.\n")
    # The fixed stage 1 alpha is part of the validated configuration:
    # if it cannot be read back, stop rather than silently running a
    # different (re-optimised) stage 2.
    Alpha = None
    if os.path.exists(Stage1_Report):
        with open(Stage1_Report, "r") as Report:
            Alpha = Parse_IQTree_Gamma_Alpha(Report.read())
    if Alpha is None:
        raise PipelineError("\nIQ-TREE Error: could not parse the fitted gamma shape alpha from the stage 1 report (" + Stage1_Report + "). Check Logs.\n")
    with open(Stage1_Tree, "r") as In_Tree:
        Stage1_Newick = In_Tree.read()
    with open(Stripped_Tree, "w") as Out_Tree:
        Out_Tree.write(Strip_Newick_Support_Labels(Stage1_Newick))
    return Alpha


# IQ-TREE memory per distinct pattern per (taxa - 2), calibrated on the
# 50-taxon Enterobacterales run (2026-12-17: 13,137.2 MiB peak for 48 x
# 356,462 patterns, UFBoot + SH-aLRT, LG+F+G4). The textbook figure for
# four rate categories x 20 states x 8 bytes is 640 B; the measured peak
# includes UFBoot's replicate data and IQ-TREE's other buffers.
IQTREE_BYTES_PER_PATTERN_TAXON = 805

# -mem budgets IQ-TREE's likelihood-vector store, not its total RSS, so
# the measured peak exceeds the cap (2026-12-18, mod50nouf6g: 6,656 MiB
# under -mem 6G = 6,144 MiB, x1.083; VM testbed: 137.6 MiB under 100M).
# Used for the printed guidance only.
IQTREE_PEAK_OVER_CAP = 1.08

# --Fast_Phylogeny: stage 2 is a fixed-tree SH-aLRT evaluation and
# never holds UFBoot's replicate data. Calibrated on mod50nouf
# (2026-12-18: 11,675.7 MiB peak for the same 48 x 356,462 patterns;
# the 805 B figure printed 13,135.6 MiB, 12.5% high). 805 / 1.125 =
# 716.
IQTREE_BYTES_PER_PATTERN_TAXON_FAST = 716


def _Memory_Args(Max_Memory):
    return ["-mem", Max_Memory] if Max_Memory else []


def _Available_Memory_Bytes():
    """Memory available to new processes, or None when it cannot be read.
    Linux and WSL: MemAvailable; macOS: total physical memory."""
    try:
        with open("/proc/meminfo", "r") as Meminfo:
            for line in Meminfo:
                if line.startswith("MemAvailable:"):
                    return int(line.split()[1]) * 1024
    except (OSError, ValueError, IndexError):
        pass
    if sys.platform == "darwin":
        try:
            return int(subprocess.check_output(["sysctl", "-n", "hw.memsize"], text=True).strip())
        except (OSError, ValueError, subprocess.CalledProcessError):
            return None
    return None


def _Parse_Alignment_Shape(Log_Text):
    """(sequences, distinct patterns) from an IQ-TREE log, or None."""
    Match = re.search(r"Alignment has (\d+) sequences with \d+ columns, (\d+) distinct patterns", Log_Text)
    return (int(Match.group(1)), int(Match.group(2))) if Match else None


def _Report_Memory_Estimate(Stage1_Log, Max_Memory, Output, Fast_Phylogeny=False):
    """Prints IQ-TREE stage 2's expected peak memory after stage 1, and
    a warning with a suggested --Max_Memory when it exceeds the memory
    available. Advisory only: the run continues either way. With
    --Fast_Phylogeny the lower fixed-tree rate is used (no UFBoot
    storage)."""
    try:
        with open(Stage1_Log, "r", errors="replace") as Log_File:
            Shape = _Parse_Alignment_Shape(Log_File.read())
    except OSError:
        return None
    if Shape is None:
        return None
    Taxa, Patterns = Shape
    Rate = IQTREE_BYTES_PER_PATTERN_TAXON_FAST if Fast_Phylogeny else IQTREE_BYTES_PER_PATTERN_TAXON
    Estimate = max(Taxa - 2, 1) * Patterns * Rate
    Available = _Available_Memory_Bytes()
    Output.write("IQ-TREE memory estimate: %.1f GB for %d genomes x %d distinct patterns%s.\n"
                 % (Estimate / 1e9, Taxa, Patterns,
                    "" if Available is None else " (%.1f GB available)" % (Available / 1e9)))
    if Max_Memory:
        Output.write("IQ-TREE memory capped at %s (--Max_Memory); expect a peak about %d%% above the cap.\n"
                     % (Max_Memory, round((IQTREE_PEAK_OVER_CAP - 1) * 100)))
    elif Available is not None and Estimate > 0.9 * Available:
        Suggested = max(1, int(Available * 0.75 / 2 ** 30))
        Output.write("WARNING: IQ-TREE may need more memory than is available and could be killed. "
                     "Rerun with --resume --Max_Memory %dG to cap it (slower, same tree).\n" % Suggested)
    return Estimate


def _Concordance_Command(IQTree, Species_Tree, Gene_Trees_File, Prefix, Threads):
    """The IQ-TREE 2 gene concordance (gCF) command (Phase 7). Kept as a
    separate builder so tests can assert its exact shape.

    Review fix (2026-12-17): site concordance is no longer requested
    here. The parsimony sCF (--scf) that this command used to add is
    the version IQ-TREE itself warns against ("You probably want the
    --scfl option"), and IQ-TREE 2.3.6 refuses --scfl together with
    --gcf, so the likelihood sCF runs as a separate command
    (_Site_Concordance_Command)."""
    return [IQTree,
            "-t", Species_Tree,
            "--gcf", Gene_Trees_File,
            "--prefix", Prefix,
            "-redo",
            "-T", str(Threads)
            ]


def _Site_Concordance_Command(IQTree, Species_Tree, Supermatrix, Model, Prefix, Threads, Seed=None, Max_Memory=""):
    """The IQ-TREE 2 likelihood-based site concordance (sCFL) command:
    the species tree is fixed (-te) and scored under the tree stage's
    own model, with 100 quartets sampled per branch. The quartets are
    random, so the run's --seed is passed for reproducible values."""
    return [IQTree,
            "-te", Species_Tree,
            "-s", Supermatrix,
            "-m", Model,
            "--scfl", "100",
            "--prefix", Prefix,
            "-redo",
            "-T", str(Threads)
            ] + (["--seed", str(Seed)] if Seed is not None else []) + _Memory_Args(Max_Memory)


def _Clade_Labels(Newick):
    """For each closing parenthesis of a Newick string, in text order:
    (set of tip names below it, its label). Tip names are taken up to
    the next ':,()' character; quoting is not used by GLIMPS trees."""
    Clades = []
    Stack = [[]]
    Index = 0
    Length = len(Newick)
    while Index < Length:
        Char = Newick[Index]
        if Char == "(":
            Stack.append([])
            Index += 1
        elif Char == ")":
            Index += 1
            Start = Index
            while Index < Length and Newick[Index] not in ":(),;":
                Index += 1
            Tips = Stack.pop()
            Clades.append((frozenset(Tips), Newick[Start:Index]))
            Stack[-1].extend(Tips)
        elif Char in ",;" or Char.isspace():
            Index += 1
        elif Char == ":":
            Index += 1
            while Index < Length and Newick[Index] not in "(),;":
                Index += 1
        else:
            Start = Index
            while Index < Length and Newick[Index] not in ":(),;":
                Index += 1
            Stack[-1].append(Newick[Start:Index].strip())
    return Clades


def _Split_Key(Tips, All_Tips):
    """An unrooted bipartition key: the side NOT holding the reference
    (alphabetically first) tip, so a clade and its complement — the
    same branch written under different rootings — share one key."""
    Reference = min(All_Tips)
    return frozenset(Tips) if Reference not in Tips else frozenset(All_Tips - Tips)


def _Merge_Concordance_Trees(GCF_Newick, SCF_Newick, Support_Fields=2):
    """Combines the gCF tree (labels SH-aLRT/UFBoot/gCF) and the sCF
    tree (labels SH-aLRT/UFBoot/sCF) into the gCF tree labelled
    SH-aLRT/UFBoot/gCF/sCF. The two trees are matched by BIPARTITION,
    not by position: the sCF run (-te) re-optimises branch lengths and
    IQ-TREE may write it under a different rooting. A value IQ-TREE did
    not report for a branch is written as NA, so every label has four
    fields. Trees with different tip sets or different branch sets are
    an error rather than a silently mismatched merge.

    Support_Fields is the number of support values before gCF: 2
    (SH-aLRT/UFBoot) normally, 1 under --Fast_Phylogeny, giving
    SH-aLRT/gCF/sCF labels."""
    GCF_Clades = _Clade_Labels(GCF_Newick)
    SCF_Clades = _Clade_Labels(SCF_Newick)
    All_Tips = max((Tips for Tips, _ in GCF_Clades), key=len, default=frozenset())
    SCF_Tips = max((Tips for Tips, _ in SCF_Clades), key=len, default=frozenset())
    if not All_Tips or All_Tips != SCF_Tips:
        raise PipelineError("\nConcordance Error: the gCF and sCF trees do not share a topology. Check Logs.\n")

    def Is_Branch(Tips):
        return 1 < len(Tips) < len(All_Tips) - 1

    SCF_By_Split = {}
    for Tips, Label in SCF_Clades:
        if Is_Branch(Tips):
            Fields = Label.split("/") if Label else []
            SCF_By_Split[_Split_Key(Tips, All_Tips)] = Fields[Support_Fields] if len(Fields) > Support_Fields else "NA"
    GCF_Splits = {_Split_Key(Tips, All_Tips) for Tips, _ in GCF_Clades if Is_Branch(Tips)}
    if GCF_Splits != set(SCF_By_Split):
        raise PipelineError("\nConcordance Error: the gCF and sCF trees do not share a topology. Check Logs.\n")
    Clades = iter(GCF_Clades)

    def Relabel(Match):
        Tips, Label = next(Clades)
        if not Label or not Is_Branch(Tips):
            return Match.group(0)
        Fields = Label.split("/")
        while len(Fields) < Support_Fields + 1:
            Fields.append("NA")
        return ")" + "/".join(Fields[:Support_Fields + 1] + [SCF_By_Split[_Split_Key(Tips, All_Tips)]])

    return re.sub(r"\)([^:(),;]*)", Relabel, GCF_Newick)


def _Concordance_Model(Tree_Dir):
    """The tree stage's model for the sCF scoring: LG+F+G4 with the
    alpha the stage 2 report states (stage 2 holds the stage 1 alpha
    fixed), or plain LG+F+G4 when no report is available."""
    Report = os.path.join(Tree_Dir, "IQTree.iqtree")
    if os.path.exists(Report):
        with open(Report, "r") as Report_File:
            Alpha = Parse_IQTree_Gamma_Alpha(Report_File.read())
        if Alpha is not None:
            return "LG+F+G4{" + Alpha + "}"
    return "LG+F+G4"


def _Build_Gene_Tree(Job):
    """Pool worker: builds one family's gene tree with FastTreeMP
    (LG model, no support values — the concordance computation only
    needs the topologies). Each worker pins OMP_NUM_THREADS=1; the
    parallelism comes from the pool, in the style of the alignment
    stage. Returns True only when a non-empty tree file resulted."""
    FastTree, Input_Alignment, Output_Tree = Job
    try:
        Proc = subprocess.Popen([FastTree, "-lg", "-nosupport", "-out", Output_Tree, Input_Alignment],
                                stderr=subprocess.STDOUT, stdout=subprocess.PIPE, text=True,
                                env=_FastTree_Env(1))
        Proc.communicate()
    except OSError:
        return False
    return Proc.returncode == 0 and os.path.exists(Output_Tree) and os.path.getsize(Output_Tree) > 0


def _Newick_Root(Text):
    """(children, suffix) of a Newick string's root node, or None when
    the string is not a parenthesised tree. children are the verbatim
    top-level child strings; suffix is whatever follows the root's
    closing paren (a label and/or ':length'), '' when absent."""
    Text = Text.strip()
    if Text.endswith(";"):
        Text = Text[:-1].rstrip()
    if not Text.startswith("("):
        return None
    Depth = 0
    for Index, Char in enumerate(Text):
        if Char == "(":
            Depth += 1
        elif Char == ")":
            Depth -= 1
            if Depth == 0:
                return _Split_Top_Level(Text[1:Index]), Text[Index + 1:]
    return None


def _Split_Top_Level(Inner):
    """Splits a Newick child list at its depth-0 commas, returning the
    verbatim child strings."""
    Parts, Depth, Current = [], 0, ""
    for Char in Inner:
        if Char == "(":
            Depth += 1
        elif Char == ")":
            Depth -= 1
        if Char == "," and Depth == 0:
            Parts.append(Current)
            Current = ""
        else:
            Current += Char
    Parts.append(Current)
    return Parts


def _Parse_Newick_Child(Child):
    """Parses one Newick child into (head, label, length, children).

    head is the child's text up to its suffix (a leaf's name, or an
    internal node's parenthesised child list including the closing
    paren); label is the node label after the head ('' when absent —
    for a leaf the name is part of head, not the label); length is the
    float after ':', or None when there is no ':'; children is the
    internal node's top-level child list, or None for a leaf. Returns
    None when a ':' suffix is present but not a number — the caller
    then leaves the tree untouched rather than guess."""
    if Child.startswith("("):
        Root = _Newick_Root(Child)
        if Root is None:
            return None
        Children, Suffix = Root
        Head = Child[:len(Child) - len(Suffix)] if Suffix else Child
    else:
        Children, Head = None, Child.partition(":")[0]
        Suffix = Child[len(Head):]
    if ":" in Suffix:
        Label, _, Length_Text = Suffix.partition(":")
        try:
            Length = float(Length_Text)
        except ValueError:
            return None
    else:
        Label, Length = Suffix, None
    return Head, Label, Length, Children


def _Unroot_Gene_Tree(Newick):
    """Rewrites a gene tree whose root is degree-2 (bifurcating) as
    the unrooted trifurcation it represents; any other tree is
    returned byte-identical.

    FastTreeMP roots some near-star gene trees onto a single outlier,
    leaving a root with two children where the unrooted tree has a
    trifurcation. IQ-TREE 2.3.6 reads such a tree as rooted and its
    --gcf aborts ('Taxon not found in full tree: __root__') — latent
    Phase 7 bug, found at canonical scale in the 2026-12-17 review
    adoption (10 of 2,679 canonical gene trees). The rewrite
    dissolves the degree-2 root: one child subtree is promoted to
    root and the other is re-attached to it on an edge whose length
    is the SUM of the two dissolved edges, so every pairwise distance
    between taxa is preserved.

    Label rule: the gene trees are built with FastTreeMP -nosupport
    and carry no internal labels (verified: 0 of the 2,679 canonical
    trees has one, and none has a root suffix). Should a labelled
    tree ever be passed, the promoted child's node label is dropped
    with its dissolved edge (a root carries no label in an unrooted
    tree), the re-attached child keeps its label, and any root
    label/length after the closing paren is dropped — the root stem
    lies on no path between two taxa, so no distance changes. A
    missing edge length counts as 0 in the sum; when neither
    dissolved edge has a length, the merged edge gets none either.
    A two-taxon tree is returned unchanged: it has no trifurcation
    to rewrite to (and gene trees here always have >= 4 taxa)."""
    Root = _Newick_Root(Newick)
    if Root is None or len(Root[0]) != 2:
        return Newick
    Parsed = [_Parse_Newick_Child(Child) for Child in Root[0]]
    if any(Part is None for Part in Parsed):
        return Newick
    First, Second = Parsed
    if First[3] is None and Second[3] is None:
        return Newick
    Base, Other = (First, Second) if First[3] is not None else (Second, First)
    if First[2] is None and Second[2] is None:
        Other_Text = Other[0] + Other[1]
    else:
        # FastTreeMP prints at most 9 decimal places, so the exact
        # decimal sum has at most 9 too; rounding to 10 decimals
        # removes binary float noise (0.3 + 0.6 -> 0.8999999999999999)
        # without touching the inputs' own precision.
        Merged = round((First[2] or 0.0) + (Second[2] or 0.0), 10)
        Other_Text = Other[0] + Other[1] + ":" + repr(Merged)
    return "(" + ",".join(Base[3] + [Other_Text]) + ");"


def Run_Concordance(Tree_Dir, Concatenated_Dir, Alignment_Dir, Accepted_Proteins, Genome_Dictionary,
                    FastTree, IQTree, Threads, Log_Dir, Output, Use_Raw=False, Seed=None, Support_Fields=2,
                    Max_Memory=""):
    """Computes gene/site concordance factors for the modern tree.

    Phase 7 (BJ's decision 2026-12-16), opt-in via --Concordance.
    UFBoot/SH-aLRT saturate on concatenated supermatrices — they can
    read 100/100 on branches individual genes disagree with — so this
    stage adds the discordance signal: for every accepted family
    present in at least 4 genomes, a gene tree is built with
    FastTreeMP from the family's alignment (the same files the
    supermatrix was concatenated from, selected exactly as
    Concatenate_Alignments selects them), with sequences relabelled
    from protein IDs to genome names and the all-gap filler sequences
    Insert_Filler_Sequences added for missing genomes removed. The
    gene trees are pooled in Accepted_Proteins order and IQ-TREE 2
    then scores the stage 2 species tree (IQTree.treefile) in two
    calls (IQ-TREE 2.3.6 refuses --scfl together with --gcf). Gene
    trees whose FastTreeMP root is bifurcating (degree-2) are written
    to the pooled file unrooted (_Unroot_Gene_Tree): IQ-TREE reads a
    degree-2 root as a rooted tree and its --gcf aborts on it.

        iqtree2 -t <species tree> --gcf <gene trees>
                --prefix <Tree_Dir>/Concordance
        iqtree2 -te <species tree> -s <supermatrix> -m LG+F+G4{alpha}
                --scfl 100 --prefix <Tree_Dir>/Concordance_sCF

    The site concordance is the likelihood-based sCF (--scfl, review
    fix 2026-12-17); the parsimony --scf used before is the version
    IQ-TREE warns against. Concordance.cf.tree is then rewritten so
    every internal label reads SH-aLRT/UFBoot/gCF/sCF (four fields —
    parse accordingly). Per-branch tables: Concordance.cf.stat (gCF)
    and Concordance_sCF.cf.stat (sCF).

    Outputs are ADDITIONAL files in Tree_Dir (Concordance.cf.tree,
    Concordance.cf.branch, Concordance.cf.stat, Concordance_sCF.*, plus the gene-tree
    collection Concordance_Gene_Trees.nwk and the per-family inputs
    under Concordance_Gene_Alignments/ and Concordance_Gene_Trees/);
    Final_Tree.nwk and its SH-aLRT/UFBoot labels are untouched.
    Returns an info dict {"Tool", "Command", "Gene_Trees"}."""
    Supermatrix = os.path.join(Concatenated_Dir, "Concatenated_Alignment.fasta")
    Species_Tree = os.path.join(Tree_Dir, "IQTree.treefile")
    Gene_Alignment_Dir = os.path.join(Tree_Dir, "Concordance_Gene_Alignments")
    Gene_Tree_Dir = os.path.join(Tree_Dir, "Concordance_Gene_Trees")
    for Directory in (Gene_Alignment_Dir, Gene_Tree_Dir):
        if not os.path.exists(Directory):
            os.mkdir(Directory)
    Jobs = []
    Genome_Names = set(Genome_Dictionary.values())
    for Family in Accepted_Proteins:
        if Use_Raw:
            Alignment_File = Family
        elif os.path.exists(os.path.join(Alignment_Dir, "Weighted_" + Family)):
            Alignment_File = "Weighted_" + Family
        else:
            Alignment_File = "Trimmed_" + Family
        Sequences = Parse_Fasta(os.path.join(Alignment_Dir, Alignment_File))
        By_Genome = {}
        for Protein_ID, Sequence in Sequences.items():
            # Headers are protein IDs during a run, but genome names
            # once the output step (GenomeID2GenomeName) has renamed the
            # files — the state a --resume rerun of this stage meets.
            Genome_Name = Genome_Dictionary.get(Protein_ID[1:5])
            if Genome_Name is None and Protein_ID[1:] in Genome_Names:
                Genome_Name = Protein_ID[1:]
            if Genome_Name is None or Genome_Name in By_Genome:
                continue
            if not Sequence.strip("-"):
                # All-gap filler inserted for a genome missing from
                # this family — not a real sequence for the gene tree.
                continue
            By_Genome[Genome_Name] = Sequence
        if len(By_Genome) < 4:
            continue
        Gene_Alignment = os.path.join(Gene_Alignment_Dir, Family)
        with open(Gene_Alignment, "w") as Gene_File:
            for Genome_Name in sorted(By_Genome):
                Gene_File.write(">" + Genome_Name + "\n" + By_Genome[Genome_Name] + "\n")
        Gene_Tree = os.path.join(Gene_Tree_Dir, os.path.splitext(Family)[0] + ".nwk")
        Jobs.append((FastTree, Gene_Alignment, Gene_Tree))
    if not Jobs:
        raise PipelineError("\nConcordance Error: no accepted protein family is present in at least 4 genomes, so no gene trees can be built. Check Logs.\n")
    Gene_Pool = multiprocessing.Pool(Threads)
    Results = Gene_Pool.map(_Build_Gene_Tree, Jobs)
    Gene_Pool.close()
    Gene_Pool.join()
    Gene_Trees = [Job[2] for Job, Succeeded in zip(Jobs, Results) if Succeeded]
    if not Gene_Trees:
        raise PipelineError("\nConcordance Error: every gene tree build failed. Check Logs.\n")
    if len(Gene_Trees) < len(Jobs):
        Output.write("Concordance: %d of %d gene tree builds failed and were skipped.\n"
                     % (len(Jobs) - len(Gene_Trees), len(Jobs)))
    Gene_Trees_File = os.path.join(Tree_Dir, "Concordance_Gene_Trees.nwk")
    Unrooted = 0
    with open(Gene_Trees_File, "w") as Out_Trees:
        for Gene_Tree in Gene_Trees:
            with open(Gene_Tree, "r") as In_Tree:
                Raw_Tree = In_Tree.read().strip()
            # FastTreeMP can root a near-star gene tree onto a single
            # outlier, leaving a degree-2 root that IQ-TREE reads as
            # rooted and --gcf rejects; the collection file is written
            # with such roots dissolved (_Unroot_Gene_Tree). The
            # per-family files stay as FastTreeMP wrote them.
            Fixed_Tree = _Unroot_Gene_Tree(Raw_Tree)
            if Fixed_Tree != Raw_Tree:
                Unrooted += 1
            Out_Trees.write(Fixed_Tree + "\n")
    if Unrooted:
        Output.write("Concordance: unrooted %d gene tree(s) whose FastTreeMP root was "
                     "bifurcating, so IQ-TREE reads every gene tree as unrooted.\n" % Unrooted)
    Prefix = os.path.join(Tree_Dir, "Concordance")
    Site_Prefix = os.path.join(Tree_Dir, "Concordance_sCF")
    Commands = [_Concordance_Command(IQTree, Species_Tree, Gene_Trees_File, Prefix, Threads),
                _Site_Concordance_Command(IQTree, Species_Tree, Supermatrix, _Concordance_Model(Tree_Dir),
                                          Site_Prefix, Threads, Seed=Seed, Max_Memory=Max_Memory)]
    Concordance_Output = ""
    try:
        for cmd, Annotated_Tree in zip(Commands, (Prefix + ".cf.tree", Site_Prefix + ".cf.tree")):
            Proc = subprocess.Popen(cmd, stderr=subprocess.STDOUT, stdout=subprocess.PIPE, text=True)
            Step_Output = Proc.communicate()[0]
            Concordance_Output += Step_Output + "\nConcordance command: " + " ".join(cmd) + "\n"
            if Proc.returncode != 0:
                raise subprocess.CalledProcessError(Proc.returncode, str(cmd), str(Step_Output))
            if not os.path.exists(Annotated_Tree) or os.path.getsize(Annotated_Tree) == 0:
                raise subprocess.CalledProcessError(1, str(cmd), str(Step_Output))
    except (subprocess.CalledProcessError, OSError):
        with open(os.path.join(Log_Dir, "Concordance.txt"), "w") as Concordance_Log:
            Concordance_Log.write(Concordance_Output)
        raise PipelineError("\nConcordance Error. Check Logs.\n")
    with open(os.path.join(Log_Dir, "Concordance.txt"), "w") as Concordance_Log:
        Concordance_Log.write(Concordance_Output)
    # One tree carrying every statistic: SH-aLRT/UFBoot/gCF/sCF.
    with open(Prefix + ".cf.tree", "r") as GCF_File, open(Site_Prefix + ".cf.tree", "r") as SCF_File:
        Merged = _Merge_Concordance_Trees(GCF_File.read(), SCF_File.read(), Support_Fields)
    with open(Prefix + ".cf.tree", "w") as Out_Tree:
        Out_Tree.write(Merged)
    return {"Tool": "IQ-TREE concordance", "Command": " ; ".join(" ".join(cmd) for cmd in Commands),
            "Gene_Trees": len(Gene_Trees)}


def GenomeID2GenomeName(Protein_Dir, Alignment_Dir, Genome_Dictionary):
    """Renames Sequences in Alignment Files

    Phase 6: single pass per file with a dict lookup on line[1:5],
    replacing the legacy per-genome full rescan of every file (which
    mutated lines via list.index). Output bytes are unchanged: genome
    IDs are 4-char strings, so the legacy test `key in line[1:5]` on a
    4-char slice is equality and a line can match at most one key; a
    replaced line starts with the genome name and can never match a
    later key in the legacy rescans. Fuzz-verified byte-identical —
    see CHANGELOG.md."""
    for Directory in (Protein_Dir, Alignment_Dir):
        for File_Name in os.listdir(Directory):
            File_Path = os.path.join(Directory, File_Name)
            with open(File_Path, "r") as In_File:
                Lines = In_File.readlines()
            for index, line in enumerate(Lines):
                Genome_Name = Genome_Dictionary.get(line[1:5])
                if Genome_Name is not None:
                    Lines[index] = ">" + Genome_Name + "\n"
            with open(File_Path, "w") as Out_File:
                Out_File.writelines(Lines)


def GLIMPSe_log(Alignment_Dir, Protein_Distribution, Alignment_Length, HMMer_Time, MAFFT_Time, FastTree_Time,
                RAxML_Time, Pipeline_Time, Alignment_Filtering, Log_Dir, RAxML_Info=None, Tree_Info=None,
                Untrimmed=False, Accepted_Proteins=None):
    """Generates log for pipeline

    RAxML_Info (Phase 2): when supplied, the RAxML seeds and full command
    lines returned by Run_RAxML are recorded at the end of the log so a
    run can be reproduced.

    Tree_Info (Phase 4): when supplied (modern engine), it is a dict
    {"Tool", "Seed", "Command"} from Run_IQTree; the tree-optimizer
    duration line is labelled with the tool name instead of RAxML and
    the seed/command are recorded the same way. Legacy runs pass no
    Tree_Info and their log output is byte-identical to before.

    Untrimmed (Phase 6 follow-up): modern-engine runs no longer trim,
    so under Alignment_Filtering == "Trim" there are no Trimmed_
    files to count; the accepted-family count and list are taken from
    Accepted_Proteins and the length line is labelled untrimmed.
    Legacy runs never pass Untrimmed and are unaffected.
    """
    with open(os.path.join(Log_Dir, "Pipeline Log.txt"), "w") as log:
        Accepted_Protein_Number = 0
        if Alignment_Filtering == "Trim" and Untrimmed:
            Accepted_Names = [os.path.splitext(name)[0] for name in (Accepted_Proteins or [])]
            log.write("Number of accepted protein families in concatenated alignment = " + str(len(Accepted_Names)))
            log.write(
                "\nMinimum proportion of organisms (organisms identified/total number of organisms) in accepted protein families = " + str(
                    Protein_Distribution * 100) + "%")
            log.write("\nLenght of untrimmed concatenated alignment = " + str(Alignment_Length))
            log.write("\nThe following proteins were used in the concatenated alignment:")
            for name in Accepted_Names:
                log.write("\n" + name)
        elif Alignment_Filtering == "Trim":
            for alignment in os.listdir(Alignment_Dir):
                if alignment.startswith("Trimmed_"):
                    Accepted_Protein_Number += 1
            log.write("Number of accepted protein families in concatenated alignment = " + str(Accepted_Protein_Number))
            log.write(
                "\nMinimum proportion of organisms (organisms identified/total number of organisms) in accepted protein families = " + str(
                    Protein_Distribution * 100) + "%")
            log.write("\nLenght of trimmed concatenated alignment = " + str(Alignment_Length))
            log.write("\nThe following proteins were used in the concatenated alignment:")
            for alignment in os.listdir(Alignment_Dir):
                if alignment.startswith("Trimmed_"):
                    log.write("\n" + os.path.splitext(alignment)[0][8:])
        elif Alignment_Filtering == "Weight":
            for alignment in os.listdir(Alignment_Dir):
                if alignment.startswith("Weighted_"):
                    Accepted_Protein_Number += 1
            log.write("Number of accepted protein families in concatenated alignment = " + str(Accepted_Protein_Number))
            log.write(
                "\nMinimum proportion of organisms (organisms identified/total number of organisms) in accepted protein families = " + str(
                    Protein_Distribution * 100) + "%")
            log.write("\nLenght of unweighted concatenated alignment = " + str(Alignment_Length))
            log.write("\nThe following proteins were used in the concatenated alignment:")
            for alignment in os.listdir(Alignment_Dir):
                if alignment.startswith("Weighted_"):
                    log.write("\n" + os.path.splitext(alignment)[0][9:])
        log.write("\nProtein Family Identification Duration = " + str(round(HMMer_Time, 2)) + " seconds")
        log.write("\nDuration of Final MAFFT Alignments = " + str(round(MAFFT_Time, 2)) + " seconds")
        log.write("\nOperational time of FastTree = " + str(round(FastTree_Time, 2)) + " seconds")
        log.write("\nOperational time of " + (Tree_Info["Tool"] if Tree_Info is not None else "RAxML") + " = " + str(round(RAxML_Time, 2)) + " seconds")
        log.write("\nTotal operational time of pipeline = " + str(round(Pipeline_Time, 2)) + " seconds")
        if Tree_Info is not None:
            log.write("\n" + Tree_Info["Tool"] + " seed = " + str(Tree_Info["Seed"]))
            log.write("\n" + Tree_Info["Tool"] + " command = " + Tree_Info["Command"])
        if RAxML_Info is not None:
            log.write("\nRAxML seed (ML search) = " + str(RAxML_Info["Seed_ML"]))
            log.write("\nRAxML seed (SH support search) = " + str(RAxML_Info["Seed_SH"]))
            log.write("\nRAxML command (ML search) = " + RAxML_Info["Command_ML"])
            log.write("\nRAxML command (SH support search) = " + RAxML_Info["Command_SH"])


@dataclasses.dataclass
class PipelineConfig:
    """All parameters for Core_Pipeline (Phase 2).

    Field order matches the legacy Core_Pipeline positional signature
    exactly (with Seed, added in Phase 2 item 1, last), so a config can
    be built positionally from legacy argument tuples. The CLI builds
    one from the argparse namespace; the GUI may still call
    Core_Pipeline with the legacy positional arguments (see the shim in
    Core_Pipeline).
    """
    Input_Directory: str = ""
    Target_Proteins: str = ""
    Protein_Distribution: float = 0.8
    Alignment_Filtering: str = "Trim"
    PAMatrix: bool = False
    POCP: bool = False
    AAI: bool = False
    Single_Copy: bool = False
    Marker_Proteins: str = ""
    Fast_Cluster: bool = False
    Fast_Phylogeny: bool = False
    No_Tree: bool = False
    Polymorphic: bool = False
    Genome_Dir: str = ""
    Protein_Dir: str = ""
    Alignment_Dir: str = ""
    Concatenated_Dir: str = ""
    Tree_Dir: str = ""
    Log_Dir: str = ""
    GLIMPSe_Output_Dir: str = ""
    Marker_Dir: str = ""
    CDHIT: str = ""
    JACKHMMER: str = ""
    HMMBUILD: str = ""
    HMMSEARCH: str = ""
    MAFFT: str = ""
    TrimAl: str = ""
    FastTree: str = ""
    RAxML: str = ""
    Threads: int = 0
    stdout_messenger: object = None
    stderr_messenger: object = None
    Seed: object = None
    # Phase 4 fields, appended after Seed so the legacy positional
    # order (and every existing positional construction) is unchanged.
    Engine: str = "modern"
    MMseqs: str = ""
    IQTree: str = ""
    GPU: bool = False
    # Phase 7 fields, appended after the Phase 4 fields for the same
    # reason: --Concordance (modern-engine gCF/sCF) and --resume
    # (stage-level resume). Both default off.
    Concordance: bool = False
    Resume: bool = False
    # 2026-12-18, appended for the same reason.
    Max_Memory: str = ""
    # 2026-12-29, appended for the same reason.
    Genome_Report: bool = False
    Marker_Check: bool = False


def Inapplicable_Option_Warnings(config):
    """Warnings for options the chosen mode/engine will ignore.

    These combinations used to be silently dropped (the GUI greys
    them out, so only CLI and library callers could hit them). They
    warn rather than refuse: scripts may pass the flags harmlessly
    for every mode, and the run's results are unaffected. The
    combinations that cannot work at all (--Concordance or
    --Max_Memory without the GLIMPS v2 tree stage) still refuse in
    Core_Pipeline. config.Engine must already be normalised to
    legacy/modern.
    """
    Warnings = []
    if config.Target_Proteins or config.Marker_Proteins:
        Mode = "target-protein" if config.Target_Proteins else "marker"
        for Flag, Chosen in (("--POCP", config.POCP),
                             ("--Single_Copy", config.Single_Copy),
                             ("--Fast_Cluster", config.Fast_Cluster),
                             ("--Genome_Report", config.Genome_Report),
                             ("--Marker_Check", config.Marker_Check)):
            if Chosen:
                Warnings.append(
                    "%s only applies to core-genome mode; it will be "
                    "ignored in %s mode." % (Flag, Mode))
    elif config.Marker_Check and not config.Genome_Report:
        Warnings.append("--Marker_Check adds to --Genome_Report; it will be ignored without it.")
    if config.Polymorphic and not (config.Engine == "legacy"
                                   and config.Alignment_Filtering == "Trim"):
        Warnings.append(
            "--Polymorphic only applies to GLIMPS v1 with Trim "
            "alignment filtering; it will be ignored.")
    if config.GPU and config.Engine == "legacy":
        Warnings.append(
            "--gpu only applies to GLIMPS v2 (MMseqs2); it will be "
            "ignored with GLIMPS v1.")
    return Warnings


def Core_Pipeline(*args, **kwargs):
    """Main pipeline.

    Phase 2: takes a single PipelineConfig, or — as a compatibility
    shim — the legacy positional arguments (or field-name keywords),
    which are converted to a PipelineConfig. Field order is unchanged,
    so existing callers (the GUI) keep working.
    """
    if len(args) == 1 and isinstance(args[0], PipelineConfig) and not kwargs:
        config = args[0]
    else:
        config = PipelineConfig(*args, **kwargs)
    # Accept the v1 / v2 names from library callers too (the CLI already
    # normalises them in check_engine); internal values stay legacy/modern.
    config.Engine = ENGINE_ALIASES.get(str(config.Engine).strip().lower(), config.Engine)
    Input_Directory = config.Input_Directory
    Target_Proteins = config.Target_Proteins
    Protein_Distribution = config.Protein_Distribution
    Alignment_Filtering = config.Alignment_Filtering
    PAMatrix = config.PAMatrix
    POCP = config.POCP
    AAI = config.AAI
    Single_Copy = config.Single_Copy
    Marker_Proteins = config.Marker_Proteins
    Fast_Cluster = config.Fast_Cluster
    Fast_Phylogeny = config.Fast_Phylogeny
    No_Tree = config.No_Tree
    Polymorphic = config.Polymorphic
    Genome_Dir = config.Genome_Dir
    Protein_Dir = config.Protein_Dir
    Alignment_Dir = config.Alignment_Dir
    Concatenated_Dir = config.Concatenated_Dir
    Tree_Dir = config.Tree_Dir
    Log_Dir = config.Log_Dir
    GLIMPSe_Output_Dir = config.GLIMPSe_Output_Dir
    Marker_Dir = config.Marker_Dir
    CDHIT = config.CDHIT
    JACKHMMER = config.JACKHMMER
    HMMBUILD = config.HMMBUILD
    HMMSEARCH = config.HMMSEARCH
    MAFFT = config.MAFFT
    TrimAl = config.TrimAl
    FastTree = config.FastTree
    RAxML = config.RAxML
    Threads = config.Threads
    stdout_messenger = config.stdout_messenger
    stderr_messenger = config.stderr_messenger
    Seed = config.Seed
    Engine = config.Engine
    # Callers that never set the Phase 4 fields (the GUI, which builds
    # its call from the legacy positional arguments) get the CLI's own
    # argparse defaults, resolved on PATH — otherwise a GUI run took
    # Engine="modern" with empty tool paths and died at the first
    # MMseqs step ("MMseqs Error"). The CLI is unaffected: main()
    # always passes its resolved values, and the empty values it can
    # pass (legacy engine, or IQ-TREE when no tree will be built) are
    # for configurations that never invoke these tools.
    MMseqs = config.MMseqs or "mmseqs"
    IQTree = config.IQTree or "iqtree2"
    GPU = config.GPU
    Concordance = config.Concordance
    Resume = config.Resume
    Max_Memory = config.Max_Memory
    # Core-genome mode only: the other modes look for chosen proteins,
    # so they do not see a genome's full set of families.
    Genome_Report = config.Genome_Report and not Target_Proteins and not Marker_Proteins
    Marker_Check = Genome_Report and config.Marker_Check
    Output = GLIMPS_Writer(stdout_messenger, stderr_messenger)
    Pipeline_Start = time.time()
    # BJ's merge (2026-12-20): on the modern engine --Fast_Phylogeny
    # is the quick tree mode — the two-stage run whose stage 2 scores
    # SH-aLRT on the stage 1 tree instead of searching (Run_IQTree's
    # fixed-tree variant). The method began as a separate SH-aLRT-only
    # flag (review round 3, 2026-12-17); BJ retired that flag and
    # gave the method this name, for consistency with the legacy
    # engine, whose --Fast_Phylogeny (FastTree, no RAxML) is
    # unchanged.
    if Concordance:
        # Phase 7: concordance factors are a modern-engine add-on to
        # the IQ-TREE tree stage; refuse the combinations that cannot
        # produce them, before any compute is spent.
        if Engine != "modern":
            raise PipelineError("\n--Concordance is only available with GLIMPS v2 (--engine v2); GLIMPS v1 does not produce concordance factors.\n")
        if No_Tree:
            raise PipelineError("\n--Concordance requires the GLIMPS v2 IQ-TREE tree stage; it cannot be combined with --No_Tree.\n")
    if Max_Memory and (Engine != "modern" or No_Tree):
        raise PipelineError("\n--Max_Memory caps IQ-TREE's memory, so it needs the GLIMPS v2 IQ-TREE tree stage.\n")
    Check_Target_File(Target_Proteins)
    for Warning in Inapplicable_Option_Warnings(config):
        Output.write("WARNING: %s\n" % Warning)
    # Phase 7 --resume: verify (or write) the run manifest before any
    # stage runs. Resume_Active gates every stage skip below; without
    # --resume it stays False and the run is the historical fresh run.
    Output_Directory = os.path.dirname(Log_Dir)
    Manifest = _Run_Manifest(config)
    Manifest_Path = os.path.join(Output_Directory, _RESUME_MANIFEST_NAME)
    Resume_Active = False
    if Resume:
        if os.path.exists(Manifest_Path):
            try:
                with open(Manifest_Path, "r") as Manifest_File:
                    Stored_Manifest = json.load(Manifest_File)
            except (OSError, ValueError):
                raise PipelineError("\n--resume: the run manifest in " + Output_Directory +
                                    " is unreadable, so the directory cannot be resumed safely. "
                                    "Run without --resume to start fresh.\n")
            Mismatches = _Manifest_Mismatches(Stored_Manifest, Manifest)
            if Mismatches:
                raise PipelineError("\n--resume: the output directory holds a different run "
                                    "(manifest mismatch: " + ", ".join(Mismatches) + "). Refusing to "
                                    "mix runs — use another output directory, or run without "
                                    "--resume to start fresh.\n")
            Changed_Tools = _Tool_Changes(Stored_Manifest, Manifest)
            if Changed_Tools:
                Output.write("WARNING (--resume): these tools changed since the interrupted attempt: " +
                             ", ".join(Changed_Tools) + ". Stages already completed were produced with "
                             "the earlier binaries; start a fresh run if that matters.\n")
            Resume_Active = True
        elif os.path.isdir(Genome_Dir) and os.listdir(Genome_Dir):
            raise PipelineError("\n--resume: the output directory contains data from a run with "
                                "no manifest (it predates --resume support, or was interrupted "
                                "before the manifest was written) and cannot be resumed safely. "
                                "Run without --resume to start fresh.\n")
    Tracker = _StageTracker(Log_Dir)
    with open(Manifest_Path, "w") as Manifest_File:
        json.dump(Manifest, Manifest_File, indent=2, sort_keys=True)
    Output.write(":::PIPELINE PREPERATION:::\n")
    if Marker_Proteins != "":
        # The GTDB marker profiles ship with GLIMPS (see the marker
        # folder's LICENCE_AND_ATTRIBUTION.md); there is no archive to
        # unpack, so a missing set means a broken installation.
        if not Marker_Set_Available(Marker_Dir, Marker_Proteins):
            raise PipelineError("Cannot locate selected GTDB marker set HMM profiles.\n")
    if Marker_Check:
        for Marker_Set in genome_report.MARKER_SETS:
            if not Marker_Set_Available(Marker_Dir, Marker_Set):
                raise PipelineError("Cannot locate the GTDB marker profiles that --Marker_Check uses.\n")
    Input_State = Tracker.Read("input_processing") if Resume_Active else None
    if Input_State is not None and os.path.exists(os.path.join(Log_Dir, "Genome_ID.tsv")) \
            and os.path.exists(os.path.join(Genome_Dir, "ConcatenatedGenomeFiles")):
        Genome_Dictionary = _Load_Genome_Dictionary(Log_Dir)
        Output.write("Initial processing of input files already complete (resume); skipping.\n")
    else:
        Output.write("Initial processing of input files...\n")
        Tracker.Invalidate_From("input_processing")
        Genome_Dictionary = Process_Genome_Files(Input_Directory, Genome_Dir, Log_Dir, Output)
        Tracker.Mark("input_processing", {})
        Output.write("Initial processing of input files complete.\n")

    Output.write("\nPipeline version: %s.\n" % ENGINE_NAMES.get(Engine, Engine))
    Output.write("\n:::PROTEIN FAMILY IDENTIFICATION:::\n")
    Family_State = Tracker.Read("family_identification") if Resume_Active else None
    Family_Skipped = Family_State is not None and all(
        os.path.exists(os.path.join(Protein_Dir, Family)) for Family in Family_State["accepted_proteins"]) \
        and (not Genome_Report or os.path.exists(os.path.join(GLIMPSe_Output_Dir, genome_report.REPORT_FILE)))
    if Family_Skipped:
        Accepted_Proteins = Family_State["accepted_proteins"]
        HMMer_Time = Family_State["hmmer_time"]
        Output.write("Protein family identification already complete (resume); skipping.\n")
    if not Family_Skipped:
        Tracker.Invalidate_From("family_identification")
    if Resume and not Family_Skipped:
        # A partial earlier attempt may have left truncated family
        # files behind (Create_Prot_Files skips existing files), so
        # clear them and let the stage re-execute cleanly. The v1
        # engine also aligns and profiles families while finding them,
        # and renumbers them between rounds: a kept alignment could
        # belong to another family, so those files go too.
        for Stale_Dir in (Protein_Dir, Alignment_Dir):
            for Stale_File in os.listdir(Stale_Dir):
                if Stale_File.startswith("Protein_Family_"):
                    os.remove(os.path.join(Stale_Dir, Stale_File))
    if not Family_Skipped and Target_Proteins:
        Output.write("Identifying protein families...\n")
        HMMer_Start = time.time()
        Protein_Clusters = Find_Proteins(Genome_Dir, Protein_Dir, GLIMPSe_Output_Dir, Genome_Dictionary, Target_Proteins, JACKHMMER, PAMatrix, Log_Dir, Output)
        HMMer_Time = time.time() - HMMer_Start
        Accepted_Proteins = Determine_Protein_Distribution(Protein_Distribution, Protein_Clusters, Genome_Dictionary, Output)
        Output.write("All protein families identiefied.\n")
    elif not Family_Skipped and Marker_Proteins != "":
        Output.write("Identifying protein families...\n")
        HMMer_Start = time.time()
        Protein_Clusters = Find_Marker_Proteins(Genome_Dir, Protein_Dir, GLIMPSe_Output_Dir, Genome_Dictionary, HMMSEARCH, PAMatrix, Log_Dir, Marker_Dir, Marker_Proteins, Output)
        HMMer_Time = time.time() - HMMer_Start
        Accepted_Proteins = Determine_Protein_Distribution(Protein_Distribution, Protein_Clusters, Genome_Dictionary, Output)
        Output.write("All protein families identiefied.\n")
    elif not Family_Skipped:
        Output.write("Identifying core protein families...\n")
        HMMer_Start = time.time()
        if Engine == "modern":
            GPU_Mode = resolve_gpu_mode(GPU, MMseqs, Output)
            HMM_Clusters, Concat_Gen_Dict = ClusterCoreProts_MMseqs(Genome_Dir, Protein_Dir, MMseqs, Log_Dir, Threads, Output, Fast_Cluster, GPU_Mode=GPU_Mode)
        else:
            HMM_Clusters, Concat_Gen_Dict = ClusterCoreProts(Genome_Dir, Protein_Dir, Alignment_Dir, CDHIT, MAFFT, HMMBUILD, HMMSEARCH, Log_Dir, Threads, Output, Fast_Cluster)
        HMMer_Time = time.time() - HMMer_Start
        if Genome_Report:
            Marker_Records = None
            if Marker_Check:
                Output.write("Checking marker genes for the genome comparison report...\n")
                Marker_Records = Check_Marker_Copies(Genome_Dictionary, Genome_Dir, HMMSEARCH, Log_Dir, Marker_Dir,
                                                     Threads, Output)
            Output.write("Writing genome comparison report...\n")
            genome_report.write_report(
                GLIMPSe_Output_Dir, Genome_Dictionary, genome_report.all_families(HMM_Clusters, Concat_Gen_Dict),
                Protein_Distribution,
                genome_report.original_headers(Input_Directory, (".fasta", ".fsa", ".faa", ".fas")),
                requested=[Name for Name, Chosen in (("aai", AAI), ("pocp", POCP)) if Chosen],
                markers=Marker_Records)
        Filtered_Clusters = Protein_Family_Filter(Protein_Dir, Alignment_Dir, Concat_Gen_Dict, HMM_Clusters, GLIMPSe_Output_Dir, Genome_Dictionary, PAMatrix, POCP, Single_Copy, Output)
        if POCP:
            Output.write("Producing Percentage of Conserved Proteins (PoCP) Matrix (Qin et al. 2014 criteria, MMseqs2 search)...\n")
            # --gpu applies to the modern engine only (its documented
            # scope); a legacy run's PoCP search stays on the CPU.
            Build_POCP(GLIMPSe_Output_Dir, Genome_Dictionary, Genome_Dir, MMseqs, Threads, Log_Dir, Output,
                       GPU_Mode=GPU_Mode if Engine == "modern" else "cpu")
        Accepted_Proteins = Determine_Protein_Distribution(Protein_Distribution, Filtered_Clusters, Genome_Dictionary, Output)
        Output.write("All protein families identiefied.\n")
    if not Family_Skipped:
        Tracker.Mark("family_identification", {"accepted_proteins": Accepted_Proteins, "hmmer_time": HMMer_Time})

    Output.write("\n:::PROTEIN FAMILY ALIGNMENT AND TRIMMING:::\n")
    Align_State = Tracker.Read("alignment") if Resume_Active else None
    if Align_State is not None:
        if AAI:
            Align_Skipped = os.path.exists(os.path.join(GLIMPSe_Output_Dir, "AAI_Matrix.tsv"))
        else:
            Align_Skipped = all(os.path.exists(os.path.join(Alignment_Dir, Family))
                                for Family in Accepted_Proteins)
    else:
        Align_Skipped = False
    if Align_Skipped:
        MAFFT_Time = Align_State["mafft_time"]
        Output.write("Protein family alignment already complete (resume); skipping.\n")
    if not Align_Skipped:
        Tracker.Invalidate_From("alignment")
    MAFFT_Start = time.time()
    if not Align_Skipped and AAI:
        if Resume_Active:
            Remove_Incomplete_Alignments(Protein_Dir, Alignment_Dir, Output)
        Output.write("Performing MAFFT alignments on all putative protein families...\n")
        ParallelAlignment(Protein_Dir, Alignment_Dir, MAFFT, Log_Dir, Threads, False, [], Output)
        MAFFT_Time = time.time() - MAFFT_Start
        Output.write("All MAFFT alignments complete.\n")
        Output.write("Producing Average Amino Acid Identity Matrix...\n")
        Calculate_AAI(Alignment_Dir, Genome_Dictionary, Log_Dir, GLIMPSe_Output_Dir, Threads)
        Output.write("Average Amino Acid Identity Matrix Produced.\n")
    elif not Align_Skipped and not AAI:
        Output.write("Performing MAFFT alignments on protein families which meet selected criteria for core genome...\n")
        ParallelAlignment(Protein_Dir, Alignment_Dir, MAFFT, Log_Dir, Threads, False, Accepted_Proteins, Output)
        MAFFT_Time = time.time() - MAFFT_Start
        Output.write("All MAFFT alignments complete.\n")
    elif not Align_Skipped:
        raise PipelineError("\nGLIMPSe pipeline error. Check Logs.\n")
    if not Align_Skipped:
        Tracker.Mark("alignment", {"mafft_time": MAFFT_Time})
    Alignment_Length = 0
    Concat_State = Tracker.Read("filtering_concatenation") if Resume_Active else None
    Concat_Skipped = Concat_State is not None \
        and os.path.exists(os.path.join(Concatenated_Dir, "Concatenated_Alignment.fasta")) \
        and os.path.getsize(os.path.join(Concatenated_Dir, "Concatenated_Alignment.fasta")) > 0 \
        and os.path.exists(os.path.join(GLIMPSe_Output_Dir, "Concatenated_Alignment.fasta"))
    if Concat_Skipped:
        Alignment_Length = Concat_State["alignment_length"]
        Output.write("Alignment filtering and concatenation already complete (resume); skipping.\n")
    if not Concat_Skipped:
        Tracker.Invalidate_From("filtering_concatenation")
    if Resume and not Concat_Skipped:
        # Concatenate_Alignments APPENDS to its output file: a
        # partial earlier attempt must not be concatenated twice.
        for Stale_Path in (os.path.join(Concatenated_Dir, "Concatenated_Alignment.fasta"),
                           os.path.join(GLIMPSe_Output_Dir, "Concatenated_Alignment.fasta")):
            if os.path.exists(Stale_Path):
                os.remove(Stale_Path)
    # Phase 6 follow-up (reassessment recommendation 4, BJ's decision
    # 2026-12-15): the modern engine drops the trimAl stage — trimming
    # bought no supported split at any stringency tested, cost a full
    # stage that grows with families x sites, and could delete a
    # family outright (-gt 0.9 removed Protein_Family_4175 silently).
    # Modern "Trim" runs therefore concatenate the raw MAFFT
    # alignments (the modern Polymorphic invariant-removal, which
    # lived inside the trimming stage, goes with it). The legacy
    # engine's Trim/Weight behaviour is unchanged.
    No_Trim = (Engine == "modern" and Alignment_Filtering == "Trim")
    if not Concat_Skipped and Alignment_Filtering == "Trim" and No_Trim:
        Output.write("Skipping alignment trimming (GLIMPS v2: trimAl stage dropped)...\n")
    elif not Concat_Skipped and Alignment_Filtering == "Trim":
        Output.write("Trimming alignments...\n")
        Create_Trimmed_Alignments(Alignment_Dir, Accepted_Proteins, TrimAl, Polymorphic, Output)
        Output.write("All alignments trimmed.\n")
    elif not Concat_Skipped and Alignment_Filtering == "Weight":
        Output.write("Creating weighted alignments...\n")
        Alignment_Length = Create_Weighted_Alignments(Alignment_Dir, Accepted_Proteins, TrimAl, Output)
        Output.write("Weighted alignments created.\n")
    Output.write("Concatenating alignments...\n")
    if not Concat_Skipped and Alignment_Filtering == "Trim":
        Alignment_Length = Concatenate_Alignments(Accepted_Proteins, Alignment_Dir, Concatenated_Dir, Genome_Dictionary, GLIMPSe_Output_Dir, Output, Use_Raw=No_Trim)
    elif not Concat_Skipped and Alignment_Filtering == "Weight":
        Concatenate_Alignments(Accepted_Proteins, Alignment_Dir, Concatenated_Dir, Genome_Dictionary, GLIMPSe_Output_Dir, Output)
    elif not Concat_Skipped:
        raise PipelineError("\nGLIMPSe pipeline error. Check Logs.\n")
    Output.write("Alignments concatenated.\n")
    if not Concat_Skipped:
        Tracker.Mark("filtering_concatenation", {"alignment_length": Alignment_Length})

    RAxML_Info = None
    Tree_Info = None
    Tree_State = Tracker.Read("tree") if Resume_Active else None
    if Tree_State is not None:
        if No_Tree:
            Tree_Skipped = True
        else:
            Tree_Skipped = os.path.exists(os.path.join(GLIMPSe_Output_Dir, "Final_Tree.nwk")) \
                and os.path.getsize(os.path.join(GLIMPSe_Output_Dir, "Final_Tree.nwk")) > 0
    else:
        Tree_Skipped = False
    if Tree_Skipped:
        FastTree_Time = Tree_State["fasttree_time"]
        RAxML_Time = Tree_State["raxml_time"]
        RAxML_Info = Tree_State["raxml_info"]
        Tree_Info = Tree_State["tree_info"]
        Output.write("Phylogenetic tree construction already complete (resume); skipping.\n")
    if not Tree_Skipped:
        Tracker.Invalidate_From("tree")
    if Resume and not Tree_Skipped and not No_Tree:
        # Partial FastTree/RAxML artefacts are cleared so the stage
        # re-executes cleanly (RAxML refuses to overwrite its own
        # outputs). IQ-TREE files are NOT cleared here: Run_IQTree
        # decides per stage what to reuse, and continues an
        # interrupted support run from IQ-TREE's own checkpoint
        # (review fix, 2026-12-17). Concordance files are handled by
        # the separate concordance stage below.
        for Stale_File in os.listdir(Tree_Dir):
            if Stale_File.startswith(("RAxML", "FastTree")):
                Stale_Path = os.path.join(Tree_Dir, Stale_File)
                if os.path.isdir(Stale_Path):
                    shutil.rmtree(Stale_Path)
                else:
                    os.remove(Stale_Path)
    if not Tree_Skipped and No_Tree:
        FastTree_Time = 0
        RAxML_Time = 0
    elif not Tree_Skipped:
        Output.write("\n:::PHYLOGENETIC TREE CONSTRUCTION:::\n")
        if Fast_Phylogeny and Engine == "legacy":
            Output.write("Building tree using FastTree...\n")
            FastTree_Start = time.time()
            Run_FastTree_Full(Tree_Dir, Concatenated_Dir, FastTree, Log_Dir, Output, GLIMPSe_Output_Dir, Threads=Threads)
            FastTree_Time = time.time() - FastTree_Start
            RAxML_Time = 0
            Output.write("Phylogenetic tree completed.\n")
        elif Engine == "modern":
            # Phase 6 follow-up (BJ's decision 2026-12-16): the
            # modern tree stage no longer builds a FastTree starting
            # tree — Run_IQTree's validated two-stage search starts
            # from its own --fast stage. FastTree still runs in the
            # legacy branch below and in the legacy Fast_Phylogeny
            # branch above, and for --Concordance.
            FastTree_Time = 0
            IQTree_Start = time.time()
            Output.write("Building tree using IQ-TREE (two-stage search)...\n")
            if Fast_Phylogeny:
                Output.write("Branch supports: SH-aLRT only (--Fast_Phylogeny).\n")
            Tree_Info = Run_IQTree(Tree_Dir, Concatenated_Dir, IQTree, Threads, Log_Dir, GLIMPSe_Output_Dir, Output,
                                   Seed=Seed, Tracker=Tracker, Resume=Resume_Active, Fast_Phylogeny=Fast_Phylogeny,
                                   Max_Memory=Max_Memory)
            RAxML_Time = time.time() - IQTree_Start
            Output.write("Final phylogenetic tree completed.\n")
        else:
            Output.write("Building initial tree using FastTree...\n")
            FastTree_Start = time.time()
            Run_FastTree(Tree_Dir, Concatenated_Dir, FastTree, Log_Dir, Output, Threads=Threads)
            FastTree_Time = time.time() - FastTree_Start
            Output.write("Using RaxML to optimize tree...\n")
            RAxML_Start = time.time()
            RAxML_Info = Run_RAxML(Tree_Dir, Concatenated_Dir, RAxML, Threads, Log_Dir, GLIMPSe_Output_Dir, Output, Seed=Seed)
            RAxML_Time = time.time() - RAxML_Start
            Output.write("Final phylogenetic tree completed.\n")
    if not Tree_Skipped:
        Tracker.Mark("tree", {"fasttree_time": FastTree_Time, "raxml_time": RAxML_Time,
                              "raxml_info": RAxML_Info, "tree_info": Tree_Info})

    if Genome_Report:
        Output.write("Completing the genome comparison report...\n")
        Newick = ""
        if not No_Tree:
            with open(os.path.join(GLIMPSe_Output_Dir, "Final_Tree.nwk"), "r") as Tree_File:
                Newick = Tree_File.read()
        genome_report.finish_report(GLIMPSe_Output_Dir,
                                    [Genome_Dictionary[ID] for ID in sorted(Genome_Dictionary)], Newick)

    # Concordance is its own resumable stage (review fix, 2026-12-17):
    # previously it lived inside the tree stage, so a concordance
    # failure discarded a finished IQ-TREE run on resume.
    if Concordance:
        Concordance_Tree = os.path.join(Tree_Dir, "Concordance.cf.tree")
        Concordance_State = Tracker.Read("concordance") if Resume_Active else None
        if Concordance_State is not None and os.path.exists(Concordance_Tree) \
                and os.path.getsize(Concordance_Tree) > 0:
            Output.write("Concordance factors already computed (resume); skipping.\n")
        else:
            Tracker.Invalidate_From("concordance")
            for Stale_File in os.listdir(Tree_Dir):
                if Stale_File.startswith("Concordance"):
                    Stale_Path = os.path.join(Tree_Dir, Stale_File)
                    if os.path.isdir(Stale_Path):
                        shutil.rmtree(Stale_Path)
                    else:
                        os.remove(Stale_Path)
            Output.write("Computing gene/site concordance factors...\n")
            Concordance_Info = Run_Concordance(Tree_Dir, Concatenated_Dir, Alignment_Dir, Accepted_Proteins,
                                               Genome_Dictionary, FastTree, IQTree, Threads, Log_Dir, Output,
                                               Use_Raw=No_Trim, Seed=Seed,
                                               Support_Fields=1 if Fast_Phylogeny else 2,
                                               Max_Memory=Max_Memory)
            Tracker.Mark("concordance", {"gene_trees": Concordance_Info["Gene_Trees"]})
            Output.write("Concordance factors computed from %d gene trees.\n" % Concordance_Info["Gene_Trees"])

    Output.write("\nWriting output files...\n")
    GenomeID2GenomeName(Protein_Dir, Alignment_Dir, Genome_Dictionary)
    Pipeline_Time = time.time() - Pipeline_Start
    GLIMPSe_log(Alignment_Dir, Protein_Distribution, Alignment_Length, HMMer_Time, MAFFT_Time, FastTree_Time, RAxML_Time, Pipeline_Time, Alignment_Filtering, Log_Dir, RAxML_Info=RAxML_Info, Tree_Info=Tree_Info, Untrimmed=No_Trim, Accepted_Proteins=Accepted_Proteins)
    if Resume_Active:
        # The stage durations above come from the attempt that
        # completed each stage; the total only covers this invocation.
        with open(os.path.join(Log_Dir, "Pipeline Log.txt"), "a") as Resume_Log:
            Resume_Log.write("\nResumed run: the total operational time above covers only this resumed "
                             "invocation; each stage duration is the one recorded by the attempt that "
                             "completed that stage.")
    Output.write("\nPipeline complete in %s seconds\nOutput files can be located in %s \n" % (str(round(Pipeline_Time, 2)), GLIMPSe_Output_Dir))


def main():
    global _RUNNING_AS_CLI
    _RUNNING_AS_CLI = True
    args = check_arguments()
    stdout_messenger = multiprocessing.Manager().Queue()
    stderr_messenger = multiprocessing.Manager().Queue()
    Output = GLIMPS_Writer(stdout_messenger, stderr_messenger)
    try:
        # Before Build_Output_Dirs, which clears the output folder.
        Check_Target_File(args.Target_Proteins)
        Genome_Dir, Protein_Dir, Alignment_Dir, Concatenated_Dir, Tree_Dir, Log_Dir, GLIMPSe_Output_Dir, Dependency_Dir, Marker_Dir = Build_Output_Dirs(
            args.Output_Directory, stdout_messenger, stderr_messenger, Resume=args.resume)
        CDHIT, JACKHMMER, HMMBUILD, HMMSEARCH, MAFFT, TrimAl, FastTree, RAxML, Threads = Prepare_Dependencies(Dependency_Dir, stdout_messenger, stderr_messenger, args)
        # Phase 4: the modern engine's extra tools are resolved here
        # (Prepare_Dependencies and its 9-value return are shared with
        # the GUI and unchanged). A missing modern tool raises the same
        # style of PipelineError as a missing legacy tool. Phase 7:
        # Required_Tools decides which are demanded — MMseqs2 only for
        # modern core-genome mode (target/marker modes never invoke
        # it), IQ-TREE only when the modern tree stage will run.
        Required = Required_Tools(args)
        MMseqs = ""
        IQTree = ""
        if "mmseqs" in Required:
            if not _tool_available(args.mmseqs):
                raise PipelineError("\nUnable to execute MMseqs dependency. Check binaries and permissions.\n")
            MMseqs = args.mmseqs
        if "iqtree" in Required:
            if not _tool_available(args.iqtree):
                raise PipelineError("\nUnable to execute IQ-TREE dependency. Check binaries and permissions.\n")
            IQTree = args.iqtree
        config = PipelineConfig(
            Input_Directory=args.Input_Directory, Target_Proteins=args.Target_Proteins,
            Protein_Distribution=args.Protein_Distribution, Alignment_Filtering=args.Alignment_Filtering,
            PAMatrix=args.PAMatrix, POCP=args.POCP, AAI=args.AAI, Single_Copy=args.Single_Copy,
            Marker_Proteins=args.Marker_Proteins, Fast_Cluster=args.Fast_Cluster,
            Fast_Phylogeny=args.Fast_Phylogeny, No_Tree=args.No_Tree, Polymorphic=args.Polymorphic,
            Genome_Dir=Genome_Dir, Protein_Dir=Protein_Dir, Alignment_Dir=Alignment_Dir,
            Concatenated_Dir=Concatenated_Dir, Tree_Dir=Tree_Dir, Log_Dir=Log_Dir,
            GLIMPSe_Output_Dir=GLIMPSe_Output_Dir, Marker_Dir=Marker_Dir,
            CDHIT=CDHIT, JACKHMMER=JACKHMMER, HMMBUILD=HMMBUILD, HMMSEARCH=HMMSEARCH,
            MAFFT=MAFFT, TrimAl=TrimAl, FastTree=FastTree, RAxML=RAxML,
            Threads=Threads, stdout_messenger=stdout_messenger,
            stderr_messenger=stderr_messenger, Seed=args.seed,
            Engine=args.engine, MMseqs=MMseqs, IQTree=IQTree, GPU=args.gpu,
            Concordance=args.Concordance, Resume=args.resume,
            Max_Memory=args.Max_Memory, Genome_Report=args.Genome_Report,
            Marker_Check=args.Marker_Check)
        Core_Pipeline(config)
    except PipelineError as err:
        # Phase 2: helpers raise PipelineError instead of calling
        # sys.exit(); present the same message and exit NON-ZERO so a
        # failed run is visible to scripts (legacy exited 0 on failure).
        Output.error(str(err))
        sys.exit(1)


if __name__ == '__main__':
    multiprocessing.freeze_support()
    main()
