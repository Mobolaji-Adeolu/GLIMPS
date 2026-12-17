"""Phase 2 item 4: PipelineConfig and the Core_Pipeline config shim.

The integration test drives Core_Pipeline end-to-end (core-genome mode,
Fast_Cluster + Fast_Phylogeny) with every external tool's subprocess
call mocked with side effects that fabricate plausible tool outputs.
No real binary is executed.

Platform note (found by BJ running the suite on Windows, 2026-12-14):
the pipeline's ParallelAlignment dispatches Align_Proteins through a
multiprocessing Pool. On Linux (fork) pool workers inherit the mocked
subprocess module; on Windows (spawn) they re-import the pipeline
unmocked, run the real (absent) tools, and produce no alignments — the
test then failed downstream in the trim step. The test therefore
substitutes a serial in-process stand-in for ParallelAlignment (same
logic, same log file), so the mocked tools apply on every platform.
Align_Proteins itself remains covered directly by
tests/test_subprocess_wrappers.py.
"""
import multiprocessing
import os
import shutil
from unittest import mock

import GLIMPS_Pipeline as gp

AAS = "ACDEFGHIKLMNPQRSTVWY"


# --- Config construction ---------------------------------------------------
LEGACY_POSITIONAL = (
    "in_dir", "targets.fa", 0.5, "Weight", True, True, False, True,
    "bacteria", True, False, True, True,
    "genome_dir", "protein_dir", "alignment_dir", "concat_dir", "tree_dir",
    "log_dir", "out_dir", "marker_dir",
    "cd-hit", "jackhmmer", "hmmbuild", "hmmsearch", "mafft", "trimal",
    "fasttree", "raxml", 4, "stdout_q", "stderr_q",
)


def test_config_positional_matches_legacy_order():
    cfg = gp.PipelineConfig(*LEGACY_POSITIONAL)
    assert cfg.Input_Directory == "in_dir"
    assert cfg.Protein_Distribution == 0.5
    assert cfg.Alignment_Filtering == "Weight"
    assert cfg.Marker_Proteins == "bacteria"
    assert cfg.GLIMPSe_Output_Dir == "out_dir"
    assert cfg.CDHIT == "cd-hit" and cfg.RAxML == "raxml"
    assert cfg.Threads == 4
    assert cfg.stdout_messenger == "stdout_q"
    assert cfg.Seed is None  # Phase 2 field, defaults to legacy random


def test_config_defaults():
    cfg = gp.PipelineConfig()
    assert cfg.Protein_Distribution == 0.8
    assert cfg.Alignment_Filtering == "Trim"
    assert cfg.PAMatrix is False and cfg.Threads == 0 and cfg.Seed is None


def test_config_from_kwargs():
    cfg = gp.PipelineConfig(Input_Directory="x", Seed=7, Threads=3)
    assert cfg.Input_Directory == "x" and cfg.Seed == 7 and cfg.Threads == 3


# --- Integration: Core_Pipeline via config, subprocesses mocked ------------
def _genome_records(genome_index):
    """6 shared families (family-specific 20-aa tag, one substitution per
    genome) + 2 proteins unique to the genome (own tags)."""
    records = []
    for fam in range(6):
        tag = AAS[fam] * 20
        body = "".join(AAS[(i + fam) % 20] for i in range(130))
        pos = 40 + genome_index
        replacement = AAS[(genome_index + 3) % 20]
        if body[pos] == replacement:
            replacement = AAS[(genome_index + 4) % 20]
        body = body[:pos] + replacement + body[pos + 1:]
        records.append(tag + body)
    for uniq in range(2):
        tag = (AAS[6 + genome_index] + AAS[12 + uniq]) * 10
        body = "".join(AAS[(i * (uniq + 2) + genome_index) % 20] for i in range(110))
        records.append(tag + body)
    return records


def _write_dataset(input_dir):
    os.makedirs(input_dir)
    for g in range(1, 5):
        with open(os.path.join(input_dir, "Genome%d.fasta" % g), "w") as fh:
            for i, seq in enumerate(_genome_records(g), 1):
                fh.write(">prot%d\n%s\n" % (i, seq))


def _read_fasta(path):
    seqs = {}
    name = None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:]
                seqs[name] = ""
            elif line:
                seqs[name] += line
    return seqs


def _cdhit_side_effect(cmd):
    in_path = cmd[cmd.index("-i") + 1]
    out_path = cmd[cmd.index("-o") + 1]
    seqs = _read_fasta(in_path)
    groups = {}
    order = []
    for prot_id, seq in seqs.items():
        key = seq[:20]
        if key not in groups:
            groups[key] = []
            order.append(key)
        groups[key].append(prot_id)
    with open(out_path, "w") as fh:
        for key in order:
            rep = groups[key][0]
            fh.write(">%s\n%s\n" % (rep, seqs[rep]))
    with open(out_path + ".clstr", "w") as fh:
        for ci, key in enumerate(order):
            fh.write(">Cluster %d\n" % ci)
            for mi, prot_id in enumerate(groups[key]):
                fh.write("%d\t150aa, >%s... %s\n" % (mi, prot_id, "*" if mi == 0 else ""))
        fh.write(">Cluster %d\n" % len(order))  # trailing header flushes last cluster
    return "cdhit-ok"


def _check_output_router(cmd, **kwargs):
    tool = os.path.basename(cmd[0])
    if tool == "cd-hit":
        return _cdhit_side_effect(cmd)
    if tool == "mafft":
        # MAFFT writes the alignment to stdout; the identity
        # "alignment" is the input file's own contents.
        with open(cmd[-1]) as fh:
            return fh.read()
    if tool == "mmseqs" and cmd[1] == "easy-search":
        # PoCP's Qin-criteria search (2026-12-17): no qualifying hits.
        open(cmd[4], "w").close()
        return "mmseqs-ok"
    raise AssertionError("unexpected check_output tool: %r" % (cmd,))


def _call_router(cmd, **kwargs):
    tool = os.path.basename(cmd[0])
    assert tool == "trimal", cmd
    shutil.copyfile(cmd[cmd.index("-in") + 1], cmd[cmd.index("-out") + 1])
    return 0


def _serial_parallel_alignment(Protein_Dir, Alignment_Dir, MAFFT,
                               Log_Dir, Threads, First_Run,
                               Accepted_Proteins, Output):
    """Serial stand-in for gp.ParallelAlignment (see module docstring):
    identical file selection and MAFFT.txt logging, but calls
    Align_Proteins in-process so the subprocess mocks apply."""
    outputs = []
    if len(Accepted_Proteins) > 0:
        for count, protein in enumerate(Accepted_Proteins, 1):
            outputs.append(gp.Align_Proteins(
                Protein_Dir, protein, Alignment_Dir, MAFFT,
                count, First_Run, Output))
    else:
        accepted_filetypes = [".fasta", ".fsa", ".faa", ".fas"]
        protein_files = [
            f for f in os.listdir(Protein_Dir)
            if os.path.splitext(f)[1].lower() in accepted_filetypes
            and not os.path.exists(os.path.join(Alignment_Dir, f))]
        for count, protein_file in enumerate(protein_files, 1):
            outputs.append(gp.Align_Proteins(
                Protein_Dir, protein_file, Alignment_Dir, MAFFT,
                count, First_Run, Output))
    with open(os.path.join(Log_Dir, "MAFFT.txt"), "a") as log:
        log.writelines(outputs)


class _FakePopen:
    returncode = 0  # the tree wrappers inspect it since the 2026-12-16 fix

    def __init__(self, cmd, **kwargs):
        self.cmd = cmd

    def communicate(self):
        out_path = self.cmd[self.cmd.index("-out") + 1]
        with open(out_path, "w") as fh:
            fh.write("((0001:0.1,0002:0.2):0.3,(0003:0.1,0004:0.2):0.3);\n")
        return ("ft-out", None)


def test_core_pipeline_via_config_mocked_tools(tmp_path):
    input_dir = str(tmp_path / "input")
    _write_dataset(input_dir)
    output_dir = str(tmp_path / "output")
    stdout_q = multiprocessing.Manager().Queue()
    stderr_q = multiprocessing.Manager().Queue()
    (Genome_Dir, Protein_Dir, Alignment_Dir, Concatenated_Dir, Tree_Dir,
     Log_Dir, GLIMPSe_Output_Dir, _dep, _marker) = gp.Build_Output_Dirs(
        output_dir, stdout_q, stderr_q)
    config = gp.PipelineConfig(
        Input_Directory=input_dir, Protein_Distribution=0.8,
        Alignment_Filtering="Trim", PAMatrix=True, POCP=True, AAI=False,
        Fast_Cluster=True, Fast_Phylogeny=True,
        Genome_Dir=Genome_Dir, Protein_Dir=Protein_Dir,
        Alignment_Dir=Alignment_Dir, Concatenated_Dir=Concatenated_Dir,
        Tree_Dir=Tree_Dir, Log_Dir=Log_Dir,
        GLIMPSe_Output_Dir=GLIMPSe_Output_Dir, Marker_Dir=str(tmp_path),
        CDHIT="cd-hit", JACKHMMER="jackhmmer", HMMBUILD="hmmbuild",
        HMMSEARCH="hmmsearch", MAFFT="mafft", TrimAl="trimal",
        FastTree="fasttree", RAxML="raxml", Threads=2,
        stdout_messenger=stdout_q, stderr_messenger=stderr_q, Seed=42,
        # Explicit since 2026-12-14: the PipelineConfig default
        # engine is now modern; this test exercises the legacy
        # engine via config with the legacy tool mocks below.
        Engine="legacy")
    with mock.patch.object(gp.subprocess, "check_output",
                           side_effect=_check_output_router), \
         mock.patch.object(gp.subprocess, "call", side_effect=_call_router), \
         mock.patch.object(gp.subprocess, "Popen", _FakePopen), \
         mock.patch.object(gp, "ParallelAlignment",
                           _serial_parallel_alignment):
        gp.Core_Pipeline(config)
    pa = (tmp_path / "output" / "GLIMPSe Output" / "PA_Matrix.tsv").read_text()
    assert pa.count("Protein_Family_") == 6
    assert (tmp_path / "output" / "GLIMPSe Output" / "PoCP_Matrix.tsv").exists()
    concat = _read_fasta(str(tmp_path / "output" / "GLIMPSe Output" / "Concatenated_Alignment.fasta"))
    assert len(concat) == 4
    assert {len(s) for s in concat.values()} == {900}
    tree = (tmp_path / "output" / "GLIMPSe Output" / "Final_Tree.nwk").read_text()
    assert "0001" in tree
    log = (tmp_path / "output" / "Logs" / "Pipeline Log.txt").read_text()
    assert "Number of accepted protein families in concatenated alignment = 6" in log
