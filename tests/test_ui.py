"""Phase 3 item 1: GUI testability.

Legacy blocker (PORTING_NOTES #7): GLIMPS_UI could not be instantiated
in tests — construction created three multiprocessing managers and
entered mainloop(), and widget construction needs a display. Phase 3
adds two injectable constructor parameters to GUI (queue_factory and
run_mainloop) whose defaults reproduce the legacy behaviour exactly,
so on a real display nothing changes (BJ confirmed the GUI opens on
Windows before and the defaults are asserted below).

The display-free tests (AsyncTask flag conversion, ScriptOutput) run
everywhere. The construction test needs a Tk display: it skips
cleanly when Tk cannot connect (headless CI), and constructs the real
GUI when a display exists (e.g. under xvfb-run).
"""
import inspect
import queue
import sys

import pytest

try:
    import tkinter  # noqa: F401
except ImportError:
    pytest.skip("tkinter is not available in this environment",
                allow_module_level=True)

import GLIMPS_Pipeline as gp
import GLIMPS_UI


def test_gui_constructor_defaults_preserve_legacy_behaviour():
    params = inspect.signature(GLIMPS_UI.GUI.__init__).parameters
    assert params["queue_factory"].default is None
    assert params["run_mainloop"].default is True


def _make_task(**overrides):
    args = dict(
        Queue=queue.Queue(), Input_Directory="in", Output_Directory="out",
        Target_Proteins="", MarkerSet="", Threads=4,
        Protein_Distribution=80, PAMatrix=1, POCP=0, AAI=1, Phylogeny=1,
        Polymorphic=0, Single_Copy=1, Fast_Clust=0, Fast_Phylo=1,
        CDHIT="cd-hit", JACKHMMER="jackhmmer", HMMBUILD="hmmbuild",
        HMMSEARCH="hmmsearch", ClustalOmega="clustalo", TrimAl="trimal",
        FastTree="fasttree", RAxML="raxmlHPC-PTHREADS",
        stdout_messenger=queue.Queue(), stderr_messenger=queue.Queue())
    args.update(overrides)
    return GLIMPS_UI.AsyncTask(**args)


def test_async_task_flag_conversions():
    task = _make_task()
    # Legacy conversions, encoded as-is: distribution is a percentage
    # in the GUI and a fraction in the pipeline; the Phylogeny checkbox
    # maps onto the pipeline's No_Tree flag (checked -> False).
    assert task.Protein_Distribution == 0.8
    assert task.Alignment_Filtering == "Trim"
    assert task.PAMatrix is True
    assert task.POCP is False
    assert task.AAI is True
    assert task.Phylogeny is False
    assert task.Single_Copy is True
    assert task.Fast_Clust is False
    assert task.Fast_Phylo is True
    assert task.Threads == 4
    assert task.RAxML == "raxmlHPC-PTHREADS"


def test_async_task_phylogeny_unchecked_means_no_tree():
    assert _make_task(Phylogeny=0).Phylogeny is True


class _FakeWindow:
    """Duck-typed stand-in for the ScrolledText output window."""

    def __init__(self):
        self.inserted = []
        self.states = []

    def yview(self):
        return (0.0, 1.0)

    def config(self, state=None):
        self.states.append(state)

    def insert(self, where, string, tag):
        self.inserted.append((where, string, tag))

    def see(self, where):
        pass


def test_script_output_writes_tagged_text():
    window = _FakeWindow()
    out = GLIMPS_UI.ScriptOutput(window, "error")
    out.write("boom\n")
    out.flush()
    assert window.inserted == [("end", "boom\n", "error")]
    # NORMAL while writing, back to DISABLED afterwards (legacy order).
    import tkinter as tk
    assert window.states == [tk.NORMAL, tk.DISABLED]


def test_gui_construction_headless(monkeypatch):
    try:
        root = GLIMPS_UI.Tkinter.Tk()
    except Exception as err:  # TclError: no display
        pytest.skip("no Tk display available: %s" % err)
    root.withdraw()
    saved_stdout, saved_stderr = sys.stdout, sys.stderr
    fake_deps = ("cd-hit", "jackhmmer", "hmmbuild", "hmmsearch",
                 "clustalo", "trimal", "fasttree", "raxmlHPC-PTHREADS", 4)
    monkeypatch.setattr(gp, "Prepare_Dependencies",
                        lambda *a, **k: fake_deps)
    try:
        gui = GLIMPS_UI.GUI(root, queue_factory=queue.Queue,
                            run_mainloop=False)
        assert gui.RadioVar.get() == "core"
        assert gui.inFolder.get() == "No Input Directory Selected"
        assert gui.CDHIT.get() == "cd-hit"
        assert gui.RAxML.get() == "raxmlHPC-PTHREADS"
        assert gui.Threads.get() >= 1
        assert isinstance(gui.Queue, queue.Queue)
        assert isinstance(gui.stdout_messenger, queue.Queue)
        # Construction redirected stdout/stderr into the output window
        # (legacy behaviour) — restored by the finally block.
        assert isinstance(sys.stdout, GLIMPS_UI.ScriptOutput)
        assert isinstance(sys.stderr, GLIMPS_UI.ScriptOutput)
    finally:
        sys.stdout, sys.stderr = saved_stdout, saved_stderr
        root.destroy()
