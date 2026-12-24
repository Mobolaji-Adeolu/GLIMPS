"""The release version has one source (pyproject.toml) and several
hard-coded copies that must agree with it: glimps.__version__
(the literal in glimps/__init__.py), CITATION.cff, the Bioconda recipe, the
container definitions and .zenodo.json. A release bump that misses
one of them fails here instead of shipping inconsistent metadata.
"""
import json
import os
import re
import subprocess
import sys

import glimps

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _read(*parts):
    with open(os.path.join(ROOT, *parts), encoding="utf-8") as fh:
        return fh.read()


def _pyproject_version():
    match = re.search(r'(?m)^version = "([^"]+)"', _read("pyproject.toml"))
    assert match, "no version in pyproject.toml"
    return match.group(1)


def test_package_version_matches_pyproject():
    assert glimps.__version__ == _pyproject_version()


def _fake_other_install(tmp_path):
    """An environment where a different GLIMPS (9.9.9) is installed."""
    info = tmp_path / "site" / "glimps-9.9.9.dist-info"
    info.mkdir(parents=True)
    (info / "METADATA").write_text(
        "Metadata-Version: 2.1\nName: glimps\nVersion: 9.9.9\n")
    return dict(os.environ, PYTHONPATH=str(tmp_path / "site"))


def test_checkout_reports_its_own_version_beside_another_install(tmp_path):
    proc = subprocess.run(
        [sys.executable, os.path.join(ROOT, "GLIMPS_Pipeline.py"), "--version"],
        env=_fake_other_install(tmp_path), cwd=str(tmp_path),
        capture_output=True, text=True, timeout=120)
    assert proc.stdout.strip() == "GLIMPS %s" % _pyproject_version(), proc.stderr


def test_snakemake_manifest_records_the_configured_command(tmp_path):
    env = _fake_other_install(tmp_path)
    script = os.path.join(ROOT, "workflow", "scripts", "make_manifest.py")
    for command, expected in (
            ('"%s" "%s"' % (sys.executable, os.path.join(ROOT, "GLIMPS_Pipeline.py")),
             _pyproject_version()),
            ("no-such-glimps-command", "not captured")):
        manifest = tmp_path / "run_manifest.txt"
        subprocess.run([sys.executable, script, str(manifest), command, "run1: x"],
                       env=env, cwd=str(tmp_path), check=True, timeout=300)
        lines = manifest.read_text().splitlines()
        assert "glimps version: %s" % expected in lines
        assert "  run1: x" in lines


def test_citation_cff_version_matches():
    match = re.search(r'(?m)^version: "?([^"\n]+)"?$', _read("CITATION.cff"))
    assert match and match.group(1) == _pyproject_version()


def test_bioconda_recipe_version_matches():
    text = _read("packaging", "bioconda", "meta.yaml")
    match = re.search(r'{% set version = "([^"]+)" %}', text)
    assert match and match.group(1) == _pyproject_version()


def test_container_definitions_version_matches():
    version = _pyproject_version()
    dockerfile = _read("packaging", "container", "Dockerfile")
    assert set(re.findall(r"glimps:(\d+\.\d+\.\d+)", dockerfile)) == {version}
    apptainer = _read("packaging", "container", "glimps.def")
    assert re.search(r"(?m)^    Version %s$" % re.escape(version), apptainer)
    assert "GLIMPS %s" % version in apptainer


def test_zenodo_description_version_matches():
    metadata = json.loads(_read(".zenodo.json"))
    assert "Version %s" % _pyproject_version() in metadata["description"]
