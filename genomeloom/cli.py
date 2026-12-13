"""Command line entry point: `genomeloom` starts the app in the browser."""
import subprocess
import sys
from pathlib import Path

from genomeloom import __version__

APP = Path(__file__).with_name("app.py")

USAGE = f"""GenomeLoom {__version__}

Usage: genomeloom [STREAMLIT OPTIONS]

Starts the viewer and opens it in your browser. Any option is passed on to Streamlit, for example:

  genomeloom --server.port 8502        use another port
  genomeloom --server.headless true    do not open a browser (e.g. on a server)

Other commands:
  genomeloom-demo [FOLDER] [ALIAS] [--somatic]    write a small synthetic dataset to try the viewer
"""


def main(argv=None) -> int:
    args = list(sys.argv[1:] if argv is None else argv)
    if args[:1] in (["-h"], ["--help"]):
        print(USAGE)
        return 0
    if args[:1] in (["-V"], ["--version"]):
        print(__version__)
        return 0
    cmd = [sys.executable, "-m", "streamlit", "run", *args, str(APP)]
    try:
        return subprocess.call(cmd)
    except KeyboardInterrupt:
        return 130


if __name__ == "__main__":
    raise SystemExit(main())
