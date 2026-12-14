"""GenomeLoom: An interactive, multi-omic genomic viewer for Oxford Nanopore wf-human-variation and wf-somatic-variation outputs."""
from importlib.metadata import version, PackageNotFoundError
import os

try:
    import tomllib
except ImportError:
    try:
        import tomli as tomllib
    except ImportError:
        tomllib = None

try:
    __version__ = version("genomeloom")
except PackageNotFoundError:
    if tomllib:
        try:
            pyproject_path = os.path.join(os.path.dirname(__file__), "..", "pyproject.toml")
            with open(pyproject_path, "rb") as f:
                data = tomllib.load(f)
            __version__ = data["project"]["version"]
        except Exception:
            __version__ = "0.2.3" # Fallback version
    else:
        __version__ = "0.2.3"
