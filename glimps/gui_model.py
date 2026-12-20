"""GLIMPS GUI model: everything the GUI does that does not need a display.

Design (2026-12-17 GUI rewrite)
-------------------------------
* One source of truth. The form is built from the pipeline's own
  argparse definitions (``glimps.pipeline.build_parser``): defaults,
  choice lists and option names come from there. This module only adds
  presentation — which page and section an option sits in, a short
  label, and when it applies. ``test_ui.py`` fails if a CLI option is
  neither placed in ``PAGES`` nor listed in ``NOT_IN_FORM``, so a new
  flag cannot be silently left out of the GUI.
* The GUI runs the real command line in a subprocess
  (``python -m glimps.pipeline ...``). Validation, dependency checks,
  logs and exit codes are therefore identical to a terminal run, a run
  can be cancelled, and the exact command is shown for reproducibility.
* Options that do not apply to the current choices (for example
  ``--Concordance`` with GLIMPS v1) are disabled in the form,
  with the reason shown, and are never passed to the pipeline.

The view (``glimps.ui``) only draws widgets for these fields and calls
the functions below.
"""

import json
import os
import queue
import shlex
import shutil
import signal
import subprocess
import sys
import threading
from dataclasses import dataclass, field
from typing import Callable, Optional, Tuple

from glimps import pipeline

GENOME_EXTENSIONS = (".fasta", ".fsa", ".faa", ".fas")
RESULT_FOLDERS = ("Data", "Logs", "GLIMPSe Output")
CORE, TARGET, MARKER = "core", "target", "marker"
# Internal engine values (as in run manifests and saved settings) and the
# --engine names a command shows: GLIMPS v1 / GLIMPS v2 (2026-12-20).
ENGINE_CLI = {"legacy": "v1", "modern": "v2"}


def _parser_actions():
    return {action.dest: action for action in pipeline.build_parser()._actions if action.dest != "help"}


ACTIONS = _parser_actions()

MARKER_LABELS = {
    "bacteria_and_archaea": "Bacteria and Archaea", "archaea": "Archaea", "bacteria": "Bacteria",
    "actinobacteria": "Actinobacteria", "alphaproteobacteria": "Alphaproteobacteria",
    "bacteroidetes": "Bacteroidetes", "betaproteobacteria": "Betaproteobacteria",
    "chlamydiae": "Chlamydiae", "chloroflexi": "Chloroflexi", "cyanobacteria": "Cyanobacteria",
    "deinococcus-thermus": "Deinococcus-Thermus", "deltaproteobacteria": "Deltaproteobacteria",
    "epsilonproteobacteria": "Epsilonproteobacteria", "firmicutes": "Firmicutes",
    "gammaproteobacteria": "Gammaproteobacteria", "spirochaetes": "Spirochaetes",
    "thermotogae": "Thermotogae",
}


# --- When an option applies ------------------------------------------------
# Each rule takes the current values and returns None when the option
# applies, or a short reason when it does not. They mirror the
# refusals in glimps.pipeline.Core_Pipeline.

def _core_only(values):
    return None if values.get("mode", CORE) == CORE else "Core-genome mode only"


def _modern_only(values):
    return None if values.get("engine") == "modern" else "GLIMPS v2 only"


def _needs_tree(values):
    return "Tree building is off" if values.get("No_Tree") else None


def _modern_full_tree(values):
    # GLIMPS v2 --Fast_Phylogeny runs the IQ-TREE stage as --No_UFBoot
    # (2026-12-19), so it no longer rules out these options.
    return _modern_only(values) or _needs_tree(values)


def _modern_no_ufboot_choice(values):
    return _modern_full_tree(values) or ("On with Fast phylogeny" if values.get("Fast_Phylogeny") else None)


def _legacy_trim_only(values):
    # The pipeline applies --Polymorphic only in GLIMPS v1's
    # Trim mode and ignores it otherwise (README, option table).
    if values.get("engine") != "legacy":
        return "GLIMPS v1 only"
    return None if values.get("Alignment_Filtering", "Trim") == "Trim" else "Trim filtering only"


def _no_ufboot_implied(values):
    # GLIMPS v2 runs --Fast_Phylogeny as --No_UFBoot (2026-12-19), so the
    # form shows Skip UFBoot ticked (and greyed out) while that holds.
    if values.get("engine") == "modern" and values.get("Fast_Phylogeny") and not values.get("No_Tree"):
        return True
    return None


# Options whose effective value another option fixes: dest -> rule giving
# the value to display, or None when the user's own choice applies.
IMPLIED = {"No_UFBoot": _no_ufboot_implied}


def _all(*rules):
    def rule(values):
        for each in rules:
            reason = each(values)
            if reason:
                return reason
        return None
    return rule


@dataclass(frozen=True)
class Field:
    """One form control bound to one CLI option (``dest``).

    kind: check | choice | segmented | percent | number | seed | text |
    folder | file | tool. ``invert`` shows a negative flag as a positive checkbox
    (``--No_Tree`` as "Build a phylogenetic tree"). ``note`` is the
    GUI's own short help; the CLI help is used when it is empty."""
    dest: str
    label: str
    kind: str
    note: str = ""
    invert: bool = False
    applies: Optional[Callable[[dict], Optional[str]]] = None
    choices: Tuple[Tuple[str, str], ...] = ()


@dataclass(frozen=True)
class Section:
    title: str
    fields: Tuple[Field, ...]
    description: str = ""


@dataclass(frozen=True)
class Page:
    key: str
    title: str
    subtitle: str
    sections: Tuple[Section, ...] = field(default_factory=tuple)


TOOLS = (
    ("mafft", "MAFFT", "Aligns every protein family."),
    ("mmseqs", "MMseqs2", "GLIMPS v2 clustering; also the PoCP search."),
    ("iqtree", "IQ-TREE 2", "GLIMPS v2 tree and supports."),
    ("fasttree", "FastTree", "GLIMPS v1 trees; concordance gene trees."),
    ("raxml", "RAxML", "GLIMPS v1 tree."),
    ("cdhit", "CD-HIT", "GLIMPS v1 clustering."),
    ("hmmbuild", "hmmbuild", "GLIMPS v1 HMM refinement."),
    ("hmmsearch", "hmmsearch", "GLIMPS v1 HMM refinement; marker mode."),
    ("jackhmmer", "jackhmmer", "Target-protein mode."),
    ("trimal", "trimAl", "Weight filtering; GLIMPS v1 Trim filtering."),
)

PAGES = (
    Page("setup", "Run setup", "Where your genomes are, where results go, and how families are found.", (
        Section("Folders", (
            Field("Input_Directory", "Genome folder", "folder",
                  "Protein FASTA files, one per genome (.faa, .fasta, .fas, .fsa)."),
            Field("Output_Directory", "Output folder", "folder",
                  "Results go here. Earlier GLIMPS results in this folder are replaced unless you resume."),
            Field("resume", "Resume an interrupted run in this folder", "check",
                  "Skips completed stages. The settings and genomes must match the interrupted run."),
        )),
        Section("Protein families", (
            Field("mode", "Families to use", "mode"),
            Field("engine", "GLIMPS version", "segmented",
                  "GLIMPS v2: MMseqs2 + IQ-TREE 2 (default). GLIMPS v1: CD-HIT + HMMER + RAxML, for "
                  "reproducing earlier results.",
                  choices=(("modern", "GLIMPS v2"), ("legacy", "GLIMPS v1"))),
            Field("Protein_Distribution", "Present in at least", "percent",
                  "Share of genomes a family must be found in to be used."),
            Field("Single_Copy", "Single-copy families only", "check",
                  "Drop families where any genome has more than one copy.", applies=_core_only),
            Field("Fast_Cluster", "Fast clustering", "check",
                  "Skip the refinement rounds after the first clustering (faster, may split families).",
                  applies=_core_only),
        )),
    )),
    Page("outputs", "Outputs", "Matrices and the tree.", (
        Section("Matrices", (
            Field("PAMatrix", "Presence/absence matrix", "check", "Which families each genome has."),
            Field("POCP", "PoCP matrix", "check",
                  "Percentage of conserved proteins (Qin et al. 2014) from an all-against-all search.",
                  applies=_core_only),
            Field("AAI", "Average amino acid identity matrix", "check",
                  "Aligns every family, not just the core set, so it adds run time."),
        )),
        Section("Phylogeny", (
            Field("No_Tree", "Build a phylogenetic tree", "check", invert=True),
            Field("Fast_Phylogeny", "Fast phylogeny", "check",
                  "GLIMPS v2: IQ-TREE fast search with SH-aLRT supports only (turns on Skip UFBoot). "
                  "GLIMPS v1: FastTree tree only, no RAxML step.", applies=_needs_tree),
        )),
    )),
    Page("tree", "Tree & supports", "How the tree is built and which support values are reported.", (
        Section("Support values", (
            Field("No_UFBoot", "Skip UFBoot (large trees)", "check",
                  "SH-aLRT only, scored on the fast-search tree with no second search: much faster. "
                  "Departs from reporting both SH-aLRT and UFBoot.", applies=_modern_no_ufboot_choice),
            Field("Concordance", "Gene and site concordance factors", "check",
                  "Adds gCF/sCF from per-family gene trees: shows where genes disagree.",
                  applies=_modern_full_tree),
        ), "GLIMPS v2: SH-aLRT and ultrafast bootstrap (UFBoot) by default."),
        Section("Alignment", (
            Field("Alignment_Filtering", "Alignment filtering", "choice",
                  "Trim (default; GLIMPS v2 keeps alignments untrimmed) or Weight (repeat each "
                  "column 1-10 times by its trimAl gap score).",
                  choices=(("Trim", "Trim"), ("Weight", "Weight"))),
            Field("Polymorphic", "Variable positions only", "check",
                  "Remove positions identical in every genome before building the tree.",
                  applies=_legacy_trim_only),
        )),
        Section("Reproducibility", (
            Field("seed", "Random seed", "seed", "Leave blank for a random seed; the seed used is logged.",
                  applies=_needs_tree),
        )),
    )),
    Page("performance", "Performance", "Threads, IQ-TREE memory and GPU.", (
        Section("Compute", (
            Field("Threads", "Threads", "number", "Number of CPU threads to use."),
            Field("Max_Memory", "IQ-TREE memory cap", "text",
                  "For example 12G. Blank means no cap. IQ-TREE then recomputes instead of storing: slower, "
                  "same tree. Use it when the memory estimate printed after IQ-TREE stage 1 exceeds your RAM. "
                  "The peak runs about 8% above the cap, so set it to no more than about 90% of free memory.",
                  applies=_modern_full_tree),
            Field("gpu", "Use the GPU for MMseqs2", "check",
                  "Needs an NVIDIA GPU and a GPU build of MMseqs2; falls back to the CPU otherwise.",
                  applies=_modern_only),
        )),
    )),
    Page("tools", "Tools", "External programs. Only the ones your settings need are checked.", (
        Section("Programs", tuple(Field(dest, label, "tool", note) for dest, label, note in TOOLS)),
    )),
)

# CLI options deliberately not drawn as their own control.
NOT_IN_FORM = {
    "Target_Proteins": "part of the 'Families to use' choice",
    "Marker_Proteins": "part of the 'Families to use' choice",
}


def form_fields():
    return [f for page in PAGES for section in page.sections for f in section.fields]


def field_by_dest():
    return {f.dest: f for f in form_fields()}


# --- Values ------------------------------------------------------------------

def cpu_count():
    try:
        return max(1, len(os.sched_getaffinity(0)))
    except (AttributeError, OSError):
        return max(1, os.cpu_count() or 1)


def default_values():
    """Form values before any user input: the CLI defaults, except
    that folders start empty and threads start at the CPU count."""
    values = {dest: action.default for dest, action in ACTIONS.items()}
    values.update({
        "Input_Directory": "", "Output_Directory": "", "Target_Proteins": "", "Marker_Proteins": "",
        "mode": CORE, "Threads": cpu_count(), "seed": None,
        "Protein_Distribution": int(round(ACTIONS["Protein_Distribution"].default * 100)),
    })
    return values


def implied_value(dest, values):
    """The value another option fixes for ``dest``, or None."""
    rule = IMPLIED.get(dest)
    return rule(values) if rule else None


def uses_ufboot(values):
    """Whether the run will report UFBoot (GLIMPS v2 full tree stage)."""
    if values.get("engine") != "modern" or values.get("No_Tree"):
        return False
    return not (values.get("No_UFBoot") or implied_value("No_UFBoot", values))


def disabled_reason(dest, values):
    """Why the option ``dest`` does not apply, or None."""
    form_field = field_by_dest().get(dest)
    if form_field is None or form_field.applies is None:
        return None
    return form_field.applies(values)


def _namespace(values):
    """The values as the argparse namespace the pipeline would see."""
    import argparse
    namespace = argparse.Namespace(**{dest: action.default for dest, action in ACTIONS.items()})
    for dest in ACTIONS:
        if dest in values:
            setattr(namespace, dest, values[dest])
    mode = values.get("mode", CORE)
    namespace.Target_Proteins = values.get("Target_Proteins", "") if mode == TARGET else ""
    namespace.Marker_Proteins = values.get("Marker_Proteins", "") if mode == MARKER else ""
    for dest in ACTIONS:
        if disabled_reason(dest, values):
            setattr(namespace, dest, ACTIONS[dest].default)
    return namespace


def build_argv(values):
    """The command-line arguments for the current form values.

    Folders, the distribution and threads are always written out;
    every other option only when it applies and differs from the CLI
    default, so the command stays short and reads like one typed by
    hand. Disabled options are never passed."""
    namespace = _namespace(values)
    argv = ["-i", values.get("Input_Directory", ""), "-o", values.get("Output_Directory", "")]
    argv += ["-d", "%.2f" % (float(values.get("Protein_Distribution", 80)) / 100.0)]
    argv += ["-t", str(int(values.get("Threads", cpu_count())))]
    mode = values.get("mode", CORE)
    if mode == TARGET:
        argv += ["-p", values.get("Target_Proteins", "")]
    elif mode == MARKER:
        argv += ["-m", values.get("Marker_Proteins", "")]
    skip = {"Input_Directory", "Output_Directory", "Protein_Distribution", "Threads",
            "Target_Proteins", "Marker_Proteins"}
    for dest, action in ACTIONS.items():
        if dest in skip:
            continue
        value = getattr(namespace, dest)
        option = next(s for s in action.option_strings if s.startswith("--"))
        if action.nargs == 0:  # store_true
            if value:
                argv.append(option)
        elif dest == "engine":
            if value != action.default:  # written with the v1/v2 names users see
                argv += [option, ENGINE_CLI.get(value, value)]
        elif value not in (None, "") and value != action.default:
            argv += [option, str(value)]
    return argv


def format_command(argv, program="glimps"):
    if sys.platform.startswith("win"):
        return subprocess.list2cmdline([program] + list(argv))
    return " ".join([program] + [shlex.quote(a) for a in argv])


# --- Tools --------------------------------------------------------------------

def resolve_tool(path):
    """The executable a tool setting points to, or None."""
    if not path:
        return None
    found = shutil.which(path)
    if found:
        return found
    if os.path.isfile(path) and os.access(path, os.X_OK):
        return path
    return None


def tool_status(values):
    """{tool dest: (needed, resolved path or None)} for every tool.

    The chosen mode decides which tools are needed even before its file
    or marker set is picked, so a placeholder stands in for an empty one."""
    probe = dict(values)
    if probe.get("mode") == TARGET and not probe.get("Target_Proteins"):
        probe["Target_Proteins"] = "<target proteins>"
    if probe.get("mode") == MARKER and not probe.get("Marker_Proteins"):
        probe["Marker_Proteins"] = "<marker set>"
    needed = pipeline.Required_Tools(_namespace(probe))
    return {dest: (dest in needed, resolve_tool(values.get(dest, ""))) for dest, _, _ in TOOLS}


# --- Validation -----------------------------------------------------------------

def _genome_files(folder):
    try:
        return [f for f in os.listdir(folder) if os.path.splitext(f)[1].lower() in GENOME_EXTENSIONS]
    except OSError:
        return []


def validate(values):
    """(errors, warnings) for the current values. Errors block the run;
    warnings ask for confirmation."""
    errors, warnings = [], []
    input_dir = values.get("Input_Directory", "")
    output_dir = values.get("Output_Directory", "")
    if not input_dir:
        errors.append("Choose the genome folder.")
    elif not os.path.isdir(input_dir):
        errors.append("The genome folder does not exist: %s" % input_dir)
    else:
        genomes = _genome_files(input_dir)
        if not genomes:
            errors.append("The genome folder has no protein FASTA files (%s)." % ", ".join(GENOME_EXTENSIONS))
        elif len(genomes) < 4:
            warnings.append("Only %d genomes: a tree needs at least 4 to be informative." % len(genomes))
    if not output_dir:
        errors.append("Choose the output folder.")
    elif input_dir and os.path.abspath(output_dir) == os.path.abspath(input_dir):
        errors.append("Use an output folder separate from the genome folder.")
    if values.get("Max_Memory") and not disabled_reason("Max_Memory", values):
        try:
            pipeline.check_memory_limit(values["Max_Memory"])
        except Exception:
            errors.append("The IQ-TREE memory cap must look like 12G or 900M.")
    mode = values.get("mode", CORE)
    if mode == TARGET:
        target = values.get("Target_Proteins", "")
        if not target or not os.path.isfile(target):
            errors.append("Choose the FASTA file of target proteins.")
    if mode == MARKER and not values.get("Marker_Proteins"):
        errors.append("Choose a marker protein set.")
    status = tool_status(values)
    missing = sorted(label for dest, label, _ in TOOLS if status[dest][0] and not status[dest][1])
    if missing:
        errors.append("Not found: %s. Install them (see environment.yml) or set their paths on the "
                      "Tools page." % ", ".join(missing))
    if output_dir and os.path.isdir(output_dir):
        has_results = any(os.path.exists(os.path.join(output_dir, d)) for d in RESULT_FOLDERS)
        if values.get("resume"):
            if not os.path.exists(os.path.join(output_dir, "Run_Manifest.json")):
                warnings.append("Nothing to resume in the output folder; the run will start from the beginning.")
        elif has_results:
            warnings.append("The output folder holds earlier GLIMPS results. They will be replaced.")
    if (not disabled_reason("No_UFBoot", values)) and values.get("No_UFBoot"):
        warnings.append("Skip UFBoot reports SH-aLRT only, which departs from reporting both SH-aLRT "
                        "and UFBoot.")
    elif implied_value("No_UFBoot", values):
        warnings.append("Fast phylogeny with GLIMPS v2 skips UFBoot: the tree gets SH-aLRT supports only, "
                        "which departs from reporting both SH-aLRT and UFBoot.")
    if len(output_dir) > 100 and sys.platform.startswith("win"):
        warnings.append("The output path is %d characters long; Windows paths over 260 characters "
                        "can make the run fail." % len(output_dir))
    return errors, warnings


# --- Saved settings -------------------------------------------------------------

def settings_path():
    if sys.platform.startswith("win"):
        base = os.environ.get("APPDATA") or os.path.expanduser("~")
        return os.path.join(base, "GLIMPS", "gui_settings.json")
    if sys.platform == "darwin":
        return os.path.expanduser("~/Library/Application Support/GLIMPS/gui_settings.json")
    base = os.environ.get("XDG_CONFIG_HOME") or os.path.expanduser("~/.config")
    return os.path.join(base, "glimps", "gui_settings.json")


def load_settings(path=None):
    """Defaults overlaid with the last saved values. Unknown keys and
    values of the wrong type are ignored; any read error gives defaults."""
    values = default_values()
    try:
        with open(path or settings_path(), "r") as handle:
            saved = json.load(handle)
    except (OSError, ValueError):
        return values
    if not isinstance(saved, dict):
        return values
    for key, value in saved.items():
        if key not in values:
            continue
        default = values[key]
        if default is None or value is None or isinstance(value, type(default)) or \
                (isinstance(default, (int, float)) and isinstance(value, (int, float))
                 and not isinstance(value, bool)):
            values[key] = value
    return values


def save_settings(values, path=None):
    path = path or settings_path()
    try:
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w") as handle:
            json.dump({k: v for k, v in values.items() if k in default_values()}, handle, indent=2)
        return True
    except OSError:
        return False


# --- Progress -------------------------------------------------------------------

STAGES = (
    ("prep", "Preparation", ":::PIPELINE PREPERATION:::"),
    ("families", "Protein families", ":::PROTEIN FAMILY IDENTIFICATION:::"),
    ("alignment", "Alignment", ":::PROTEIN FAMILY ALIGNMENT AND TRIMMING:::"),
    ("concat", "Supermatrix", "Concatenating alignments"),
    ("tree", "Tree", ":::PHYLOGENETIC TREE CONSTRUCTION:::"),
    ("concordance", "Concordance", "Computing gene/site concordance factors"),
    ("done", "Finished", "Pipeline complete in"),
)


def stages_for(values):
    """The stage list for a run with these values."""
    keep = []
    for key, label, marker in STAGES:
        if key == "tree" and values.get("No_Tree"):
            continue
        if key == "concordance" and (disabled_reason("Concordance", values) or not values.get("Concordance")):
            continue
        if key == "done":  # shown by the run page's banner, not as a step
            continue
        keep.append((key, label, marker))
    return keep


def stage_in(text, stages):
    """Index of the latest stage whose marker appears in text, or None."""
    found = None
    for index, (_, _, marker) in enumerate(stages):
        if marker in text:
            found = index
    return found


# --- Running ---------------------------------------------------------------------

def pipeline_command():
    """The interpreter and module that run the CLI."""
    return [sys.executable, "-u", "-m", "glimps.pipeline"]


class PipelineRun:
    """Runs the pipeline CLI in a subprocess and streams its output.

    ``events()`` returns the ("out" | "err", text) chunks read so far;
    ``returncode`` is None while running. ``cancel()`` stops the whole
    process tree (IQ-TREE, MAFFT and MMseqs2 children included)."""

    def __init__(self, argv, command=None, cwd=None):
        self.argv = list(argv)
        self.command = list(command or pipeline_command()) + self.argv
        self._queue = queue.Queue()
        self.cancelled = False
        env = dict(os.environ)
        package_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        env["PYTHONPATH"] = package_root + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
        env["PYTHONUNBUFFERED"] = "1"
        kwargs = {}
        if sys.platform.startswith("win"):
            kwargs["creationflags"] = subprocess.CREATE_NEW_PROCESS_GROUP
        else:
            kwargs["start_new_session"] = True
        self.process = subprocess.Popen(self.command, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                        stdin=subprocess.DEVNULL, cwd=cwd, env=env, **kwargs)
        self._readers = [threading.Thread(target=self._read, args=(self.process.stdout, "out"), daemon=True),
                         threading.Thread(target=self._read, args=(self.process.stderr, "err"), daemon=True)]
        for reader in self._readers:
            reader.start()

    def _read(self, stream, tag):
        decoder = __import__("codecs").getincrementaldecoder("utf-8")("replace")
        while True:
            chunk = stream.read1(4096) if hasattr(stream, "read1") else stream.read(4096)
            if not chunk:
                break
            self._queue.put((tag, decoder.decode(chunk)))
        tail = decoder.decode(b"", final=True)
        if tail:
            self._queue.put((tag, tail))

    def events(self):
        chunks = []
        while True:
            try:
                chunks.append(self._queue.get_nowait())
            except queue.Empty:
                return chunks

    @property
    def returncode(self):
        code = self.process.poll()
        if code is None:
            return None
        # Report completion only after both streams are drained.
        if any(reader.is_alive() for reader in self._readers):
            return None
        return code

    def cancel(self):
        if self.process.poll() is not None:
            return
        self.cancelled = True
        if sys.platform.startswith("win"):
            subprocess.call(["taskkill", "/PID", str(self.process.pid), "/T", "/F"],
                            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            return
        try:
            os.killpg(self.process.pid, signal.SIGTERM)
        except OSError:
            return
        try:
            self.process.wait(timeout=5)
        except subprocess.TimeoutExpired:
            try:
                os.killpg(self.process.pid, signal.SIGKILL)
            except OSError:
                pass


def open_folder(path):
    """Opens a folder in the system file browser; returns False on failure."""
    try:
        if sys.platform.startswith("win"):
            os.startfile(path)  # noqa: S606 - Windows file browser
        elif sys.platform == "darwin":
            subprocess.Popen(["open", path])
        else:
            subprocess.Popen(["xdg-open", path])
        return True
    except (OSError, AttributeError):
        return False
