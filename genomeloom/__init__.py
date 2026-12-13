"""GenomeLoom: a gTrack-style viewer for Oxford Nanopore wf-human-variation outputs."""
from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("genomeloom")
except PackageNotFoundError:          # running from a source checkout that is not installed
    __version__ = "0.1.0"
