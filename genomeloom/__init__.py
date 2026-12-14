"""GenomeLoom: An interactive, multi-omic genomic viewer for Oxford Nanopore wf-human-variation and wf-somatic-variation outputs."""
from importlib.metadata import version, PackageNotFoundError
import os
import tomllib

try:
    # Try to get the version from the installed package
    __version__ = version("genomeloom")
except PackageNotFoundError:
    # Fallback for raw clones: read directly from pyproject.toml
    try:
        pyproject_path = os.path.join(os.path.dirname(__file__), "..", "pyproject.toml")
        with open(pyproject_path, "rb") as f:
            data = tomllib.load(f)
        __version__ = data["project"]["version"]
    except Exception:
        __version__ = "0.0.0"
