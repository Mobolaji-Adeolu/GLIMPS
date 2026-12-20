"""GUI tests (2026-12-17 rewrite).

Most tests exercise ``glimps.gui_model`` and need no display. The
window tests at the end build the real Tk window and skip cleanly when
no display is available (run them under ``xvfb-run`` on Linux CI).
"""
import json
import os
import sys
import time

import pytest

from glimps import gui_model as model
from glimps import pipeline


def _values(**overrides):
    values = model.default_values()
    values.update({"Input_Directory": "/data/genomes", "Output_Directory": "/data/out"})
    values.update(overrides)
    return values


def _parse(values):
    return pipeline.build_parser().parse_args(model.build_argv(values))


# --- Every CLI option is in the GUI ----------------------------------------------------

def test_every_cli_option_is_in_the_form_or_explicitly_excluded():
    in_form = {f.dest for f in model.form_fields()}
    missing = set(model.ACTIONS) - in_form - set(model.NOT_IN_FORM)
    assert not missing, "CLI options with no GUI control: %s — add a Field to gui_model.PAGES" % sorted(missing)


def test_form_fields_refer_to_real_options():
    unknown = {f.dest for f in model.form_fields()} - set(model.ACTIONS) - {"mode"}
    assert not unknown


def test_new_round_options_are_exposed():
    fields = model.field_by_dest()
    for dest in ("engine", "gpu", "Concordance", "No_UFBoot", "resume", "seed", "Alignment_Filtering",
                 "mmseqs", "iqtree", "Fast_Cluster", "Polymorphic"):
        assert dest in fields


# --- Building the command line -----------------------------------------------------------

def test_defaults_give_a_short_command_that_parses_to_cli_defaults():
    values = _values()
    argv = model.build_argv(values)
    assert argv[:4] == ["-i", "/data/genomes", "-o", "/data/out"]
    args = _parse(values)
    assert args.engine == "modern" and args.Protein_Distribution == 0.8
    assert not args.Concordance and not args.No_UFBoot and args.seed is None


@pytest.mark.parametrize("percent", range(1, 101))
def test_every_percentage_round_trips_through_the_cli(percent):
    assert _parse(_values(Protein_Distribution=percent)).Protein_Distribution == pytest.approx(percent / 100)


def test_options_that_do_not_apply_are_never_passed():
    values = _values(engine="legacy", Concordance=True, No_UFBoot=True, gpu=True, Polymorphic=True)
    args = _parse(values)
    assert args.engine == "legacy" and not args.Concordance and not args.No_UFBoot and not args.gpu
    assert args.Polymorphic  # legacy Trim mode applies it
    no_tree = _parse(_values(No_Tree=True, Concordance=True, Fast_Phylogeny=True, seed=7))
    assert no_tree.No_Tree and not no_tree.Concordance and not no_tree.Fast_Phylogeny and no_tree.seed is None
    modern_poly = _parse(_values(Polymorphic=True))
    assert not modern_poly.Polymorphic  # the modern engine ignores it, so it is not sent


def test_modern_options_are_passed():
    args = _parse(_values(Concordance=True, No_UFBoot=True, gpu=True, seed=42, resume=True, Threads=3,
                          mmseqs="/opt/mmseqs", iqtree="/opt/iqtree2"))
    assert args.Concordance and args.No_UFBoot and args.gpu and args.resume
    assert args.seed == 42 and args.Threads == 3
    assert args.mmseqs == "/opt/mmseqs" and args.iqtree == "/opt/iqtree2"


def test_memory_cap_is_passed_only_where_it_applies(tmp_path, monkeypatch):
    assert _parse(_values(Max_Memory="12G")).Max_Memory == "12G"
    assert _parse(_values(Max_Memory="12G", engine="legacy")).Max_Memory == ""
    assert _parse(_values(Max_Memory="12G", No_Tree=True)).Max_Memory == ""
    monkeypatch.setattr(model, "resolve_tool", lambda path: "/usr/bin/x")
    errors, _ = model.validate(_values(Max_Memory="lots"))
    assert any("memory cap" in e for e in errors)


def test_family_modes():
    target = _parse(_values(mode=model.TARGET, Target_Proteins="/t.faa", Marker_Proteins="archaea"))
    assert target.Target_Proteins == "/t.faa" and target.Marker_Proteins == ""
    marker = _parse(_values(mode=model.MARKER, Marker_Proteins="firmicutes", Target_Proteins="/t.faa",
                            POCP=True, Single_Copy=True))
    assert marker.Marker_Proteins == "firmicutes" and marker.Target_Proteins == ""
    assert not marker.POCP and not marker.Single_Copy  # core-genome mode only


def test_disabled_reasons():
    assert model.disabled_reason("Concordance", _values(engine="legacy")) == "GLIMPS v2 only"
    assert model.disabled_reason("Concordance", _values(No_Tree=True)) == "Tree building is off"
    assert model.disabled_reason("No_UFBoot", _values(Fast_Phylogeny=True)) is None
    assert model.disabled_reason("Concordance", _values(Fast_Phylogeny=True)) is None
    assert model.disabled_reason("Max_Memory", _values(Fast_Phylogeny=True)) is None
    assert model.disabled_reason("POCP", _values(mode=model.MARKER)) == "Core-genome mode only"
    assert model.disabled_reason("Polymorphic", _values(engine="legacy", Alignment_Filtering="Weight")) \
        == "Trim filtering only"
    assert model.disabled_reason("Concordance", _values()) is None


def test_format_command_quotes_spaces():
    command = model.format_command(["-i", "/my genomes", "-o", "/out"])
    assert "glimps" in command and ("'/my genomes'" in command or '"/my genomes"' in command)


# --- Tools and validation ------------------------------------------------------------------

def test_tool_status_follows_the_settings():
    modern = model.tool_status(_values())
    assert modern["mmseqs"][0] and modern["iqtree"][0] and not modern["raxml"][0]
    legacy = model.tool_status(_values(engine="legacy"))
    assert legacy["cdhit"][0] and legacy["raxml"][0] and not legacy["iqtree"][0]
    target = model.tool_status(_values(mode=model.TARGET))  # needed before a file is chosen
    assert target["jackhmmer"][0] and not target["mmseqs"][0]


def _genome_dir(tmp_path, count=5):
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    for i in range(count):
        (genomes / ("g%d.faa" % i)).write_text(">p\nMKV\n")
    return genomes


def _all_tools_found(monkeypatch):
    monkeypatch.setattr(model, "resolve_tool", lambda path: "/usr/bin/" + (path or "x"))


def test_validate_accepts_a_good_setup(tmp_path, monkeypatch):
    _all_tools_found(monkeypatch)
    values = _values(Input_Directory=str(_genome_dir(tmp_path)), Output_Directory=str(tmp_path / "out"))
    assert model.validate(values) == ([], [])


def test_validate_errors(tmp_path, monkeypatch):
    monkeypatch.setattr(model, "resolve_tool", lambda path: None)
    errors, _ = model.validate(_values(Input_Directory="", Output_Directory="", mode=model.MARKER))
    text = " ".join(errors)
    assert "genome folder" in text and "output folder" in text and "marker" in text and "Not found" in text
    empty = tmp_path / "empty"
    empty.mkdir()
    errors, _ = model.validate(_values(Input_Directory=str(empty), Output_Directory=str(empty)))
    assert any("no protein FASTA" in e for e in errors) and any("separate" in e for e in errors)


def test_validate_warnings(tmp_path, monkeypatch):
    _all_tools_found(monkeypatch)
    out = tmp_path / "out"
    (out / "Data").mkdir(parents=True)
    values = _values(Input_Directory=str(_genome_dir(tmp_path, 3)), Output_Directory=str(out), No_UFBoot=True)
    _, warnings = model.validate(values)
    text = " ".join(warnings)
    assert "Only 3 genomes" in text and "replaced" in text and "SH-aLRT only" in text
    _, resumed = model.validate(dict(values, resume=True))
    assert any("Nothing to resume" in w for w in resumed)


# --- Settings ----------------------------------------------------------------------------

def test_settings_round_trip_and_bad_files(tmp_path):
    path = str(tmp_path / "s.json")
    values = _values(engine="legacy", Threads=3, seed=9, Concordance=True)
    assert model.save_settings(values, path)
    loaded = model.load_settings(path)
    assert loaded["engine"] == "legacy" and loaded["Threads"] == 3 and loaded["seed"] == 9
    (tmp_path / "bad.json").write_text("{not json")
    assert model.load_settings(str(tmp_path / "bad.json")) == model.default_values()
    (tmp_path / "typed.json").write_text(json.dumps({"Threads": "many", "unknown": 1, "PAMatrix": True}))
    typed = model.load_settings(str(tmp_path / "typed.json"))
    assert typed["Threads"] == model.cpu_count() and typed["PAMatrix"] is True and "unknown" not in typed


# --- Progress and the runner ----------------------------------------------------------------

def test_stages_follow_the_settings():
    keys = [k for k, _, _ in model.stages_for(_values())]
    assert keys == ["prep", "families", "alignment", "concat", "tree"]
    assert "concordance" in [k for k, _, _ in model.stages_for(_values(Concordance=True))]
    assert "tree" not in [k for k, _, _ in model.stages_for(_values(No_Tree=True))]


def test_stage_detection_uses_the_pipeline_headers():
    stages = model.stages_for(_values())
    assert model.stage_in("x\n:::PROTEIN FAMILY IDENTIFICATION:::\n", stages) == 1
    assert model.stage_in("Concatenating alignments...\n", stages) == 3
    assert model.stage_in("nothing", stages) is None


FAKE = ("import sys, time\n"
        "print(':::PIPELINE PREPERATION:::', flush=True)\n"
        "print('args=' + ' '.join(sys.argv[1:]), flush=True)\n"
        "sys.stderr.write('a warning\\n'); sys.stderr.flush()\n"
        "code = int(sys.argv[sys.argv.index('--code') + 1]) if '--code' in sys.argv else 0\n"
        "if '--sleep' in sys.argv:\n"
        "    import subprocess; subprocess.Popen([sys.executable, '-c', 'import time; time.sleep(60)'])\n"
        "    time.sleep(60)\n"
        "sys.exit(code)\n")


def _wait(run, timeout=20):
    events, start = [], time.time()
    while run.returncode is None and time.time() - start < timeout:
        events += run.events()
        time.sleep(0.05)
    return events + run.events()


def test_runner_streams_output_and_reports_success():
    run = model.PipelineRun(["-i", "x"], command=[sys.executable, "-c", FAKE])
    events = _wait(run)
    out = "".join(t for tag, t in events if tag == "out")
    assert ":::PIPELINE PREPERATION:::" in out and "args=-i x" in out
    assert any(tag == "err" and "a warning" in t for tag, t in events)
    assert run.returncode == 0 and not run.cancelled


def test_runner_reports_failure():
    run = model.PipelineRun(["--code", "1"], command=[sys.executable, "-c", FAKE])
    _wait(run)
    assert run.returncode == 1


@pytest.mark.skipif(sys.platform.startswith("win"), reason="process-group check uses POSIX calls")
def test_cancel_stops_the_whole_process_tree():
    run = model.PipelineRun(["--sleep"], command=[sys.executable, "-c", FAKE])
    time.sleep(1.0)
    run.cancel()
    _wait(run)
    assert run.cancelled and run.returncode is not None
    time.sleep(0.5)
    import subprocess
    listing = subprocess.run(["ps", "-eo", "pgid=,stat="], capture_output=True, text=True).stdout
    running = [line for line in listing.splitlines()
               if line.split()[0] == str(run.process.pid) and not line.split()[1].startswith("Z")]
    assert not running  # no child still running in the run's process group (zombies aside)


def test_runner_default_command_runs_the_real_cli():
    run = model.PipelineRun(["--help"])
    events = _wait(run, timeout=60)
    out = "".join(t for tag, t in events if tag == "out")
    assert run.returncode == 0 and "--No_UFBoot" in out and "--Concordance" in out


# --- The window ----------------------------------------------------------------------------

def _tk_root():
    tkinter = pytest.importorskip("tkinter")
    try:
        root = tkinter.Tk()
    except tkinter.TclError:
        pytest.skip("no display (run under xvfb-run)")
    root.withdraw()
    return root


@pytest.fixture
def app(tmp_path):
    root = _tk_root()
    from glimps import ui
    window = ui.App(root, run_mainloop=False, settings_path=str(tmp_path / "settings.json"),
                    command=[sys.executable, "-c", FAKE])
    yield window
    try:
        root.destroy()
    except Exception:
        pass


def test_window_builds_every_field_and_previews_the_command(app):
    assert set(app.rows) == {f.dest for f in model.form_fields()}
    app.rows["Input_Directory"].var.set("/data/genomes")
    app.rows["Output_Directory"].var.set("/data/out")
    app.rows["Concordance"].var.set(True)
    app.refresh()
    assert app.command_var.get() == model.format_command(model.build_argv(app.values))
    assert "--Concordance" in app.command_var.get()


def test_window_greys_out_options_that_do_not_apply(app):
    app.rows["engine"].var.set("legacy")
    app.refresh()
    assert app.rows["Concordance"].reason.cget("text") == "GLIMPS v2 only"
    assert app.rows["Concordance"].widgets[0].instate(["disabled"])
    assert "--Concordance" not in app.command_var.get()
    app.rows["engine"].var.set("modern")
    app.refresh()
    assert app.rows["Concordance"].widgets[0].instate(["!disabled"])


def test_window_runs_and_reports(app, tmp_path, monkeypatch):
    genomes = _genome_dir(tmp_path)
    _all_tools_found(monkeypatch)
    app.rows["Input_Directory"].var.set(str(genomes))
    app.rows["Output_Directory"].var.set(str(tmp_path / "out"))
    app.refresh()
    app.start_run()
    start = time.time()
    while app.run_state == "running" and time.time() - start < 20:
        app.root.update()
        time.sleep(0.05)
    assert app.run_state == "done"
    log = app.log.get("1.0", "end")
    assert ":::PIPELINE PREPERATION:::" in log and "a warning" in log
    assert app.stage_index == len(app.run_stages) - 1
    assert os.path.exists(tmp_path / "settings.json")  # settings saved on run


def test_engine_shown_as_v1_v2():
    # GLIMPS v1 / v2 naming (2026-12-20): the form and the command use the new names.
    assert dict(model.field_by_dest()["engine"].choices) == {"modern": "GLIMPS v2", "legacy": "GLIMPS v1"}
    argv = model.build_argv(_values(engine="legacy"))
    assert argv[argv.index("--engine") + 1] == "v1"
    assert "--engine" not in model.build_argv(_values())  # v2 is the default


def test_fast_phylogeny_no_longer_implies_skip_ufboot():
    # BJ's directive 2026-12-19: the two are separate settings — Fast
    # phylogeny fixes nothing about Skip UFBoot. A fast run still
    # reports no UFBoot (its single search is SH-aLRT only).
    assert model.implied_value("No_UFBoot", _values(Fast_Phylogeny=True)) is None
    assert model.implied_value("No_UFBoot", _values(Fast_Phylogeny=True, engine="legacy")) is None
    assert model.implied_value("No_UFBoot", _values()) is None
    assert not model.uses_ufboot(_values(Fast_Phylogeny=True)) and model.uses_ufboot(_values())
    assert not model.uses_ufboot(_values(No_UFBoot=True))


def test_validate_warns_that_v2_fast_phylogeny_has_no_ufboot(tmp_path, monkeypatch):
    _all_tools_found(monkeypatch)
    values = _values(Input_Directory=str(_genome_dir(tmp_path)), Output_Directory=str(tmp_path / "out"),
                     Fast_Phylogeny=True)
    _, warnings = model.validate(values)
    assert any("no UFBoot" in w for w in warnings)
    assert not any("Skip UFBoot" in w for w in warnings)  # the setting itself is not claimed on


def test_window_keeps_skip_ufboot_independent_of_fast_phylogeny(app):
    row = app.rows["No_UFBoot"]
    app.rows["Fast_Phylogeny"].var.set(True)
    app.refresh()
    assert not row.var.get() and row.widgets[0].instate(["!disabled"])
    assert row.reason.cget("text") == ""
    assert app.read_values()["No_UFBoot"] is False
    row.var.set(True)  # the user can still choose it alongside Fast phylogeny
    app.refresh()
    assert app.read_values()["No_UFBoot"] is True
    app.rows["Fast_Phylogeny"].var.set(False)
    app.refresh()
    assert row.var.get() and row.widgets[0].instate(["!disabled"])


def test_sidebar_shows_the_selected_version(app):
    assert app.version_label.cget("text") == "GLIMPS v2"
    app.rows["engine"].var.set("legacy")
    app.refresh()
    assert app.version_label.cget("text") == "GLIMPS v1"


def test_pixel_sizes_follow_the_screen_scale(monkeypatch):
    root = _tk_root()
    from glimps import ui
    try:
        monkeypatch.setenv("GLIMPS_UI_SCALE", "2")
        assert ui._ui_scale(root) == 2.0
        monkeypatch.delenv("GLIMPS_UI_SCALE")
        root.tk.call("tk", "scaling", 96.0 / 72.0 * 1.5)
        if sys.platform != "darwin":
            assert abs(ui._ui_scale(root) - 1.5) < 0.01  # Tk rounds scaling to whole DPI
    finally:
        root.destroy()
