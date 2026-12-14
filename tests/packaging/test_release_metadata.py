"""Keep explicit release metadata consistent without Git version discovery."""

import json
import re
import runpy
from pathlib import Path
from packaging.version import Version

try:
    import tomllib
except ModuleNotFoundError:
    import tomli as tomllib


ROOT = Path(__file__).resolve().parents[2]


def test_explicit_release_metadata_agrees():
    """Source imports, distribution metadata, and Conda declare one version."""
    metadata = tomllib.loads((ROOT / "pyproject.toml").read_text())
    project = metadata["project"]
    assert "version" not in project.get("dynamic", [])
    version_file = ROOT / metadata["tool"]["mps-maintenance"]["version-file"]
    package = runpy.run_path(str(version_file))
    assert package["__version__"] == package["version"] == project["version"]
    assert package["version_tuple"] == Version(project["version"]).release
    recipe = (ROOT / "conda.recipe/meta.yaml").read_text()
    recipe_version = re.search(r"^  version: (.+)$", recipe, re.MULTILINE)[1].strip('"\'')
    assert recipe_version == project["version"]
    assert metadata["tool"]["mps-maintenance"]["version-method"] == "literal"
    dependencies = metadata["build-system"]["requires"] + project["dependencies"]
    assert not any("setuptools-scm" in item.replace("_", "-") for item in dependencies)

    zenodo = json.loads((ROOT / ".zenodo.json").read_text())
    assert zenodo["version"] == project["version"]

    citation = (ROOT / "CITATION.cff").read_text()
    assert re.search(r'^version: "(.+)"$', citation, re.MULTILINE)[1] == project["version"]


def test_candidate_version(tmp_path):
    """Keep the PEP 440 candidate suffix in the version string and numeric core in the tuple."""
    source = (ROOT / "PyMieSim" / "_version.py").read_text()
    candidate = tmp_path / "_version.py"
    candidate.write_text(re.sub(r'(?m)^__version__ = version = ".+"$', '__version__ = version = "6.8.0rc12"', source))
    package = runpy.run_path(str(candidate))
    assert package["version"] == package["__version__"] == "6.8.0rc12"
    assert package["version_tuple"] == package["__version_tuple__"] == (6, 8, 0)
    assert Version(package["version"]) < Version("6.8.0")
