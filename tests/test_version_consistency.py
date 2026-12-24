"""The release version has one source (pyproject.toml) and several
hard-coded copies that must agree with it: the source-checkout
fallback in glimps/__init__.py (via glimps.__version__ when the
package is not installed), CITATION.cff, the Bioconda recipe, the
container definitions and .zenodo.json. A release bump that misses
one of them fails here instead of shipping inconsistent metadata.
"""
import json
import os
import re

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
    # Installed: importlib.metadata reads the built metadata.
    # Source checkout: the literal fallback in glimps/__init__.py.
    assert glimps.__version__ == _pyproject_version()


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
