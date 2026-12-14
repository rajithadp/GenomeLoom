"""Entry points and packaging."""
import subprocess
import sys
from pathlib import Path
import importlib

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import genomeloom  # noqa: E402
from genomeloom import cli  # noqa: E402

try:
    import tomllib
except ImportError:
    import tomli as tomllib


def get_expected_version():
    """Get the version from installed metadata, or fallback to pyproject.toml."""
    from importlib.metadata import version, PackageNotFoundError
    try:
        return version("genomeloom")
    except PackageNotFoundError:
        meta = tomllib.loads((ROOT / "pyproject.toml").read_text())
        return meta["project"]["version"]


def test_version_and_app_path():
    # Dynamic check instead of hardcoded "0.2.0"
    assert genomeloom.__version__ == get_expected_version()
    assert cli.APP.name == "app.py" and cli.APP.exists()


def test_cli_help_and_version(capsys):
    assert cli.main(["--help"]) == 0
    assert "genomeloom-demo" in capsys.readouterr().out
    assert cli.main(["--version"]) == 0
    assert capsys.readouterr().out.strip() == get_expected_version()


def test_cli_passes_options_to_streamlit(monkeypatch):
    seen = {}
    monkeypatch.setattr(cli.subprocess, "call", lambda cmd: seen.setdefault("cmd", cmd) and 0)
    assert cli.main(["--server.port", "8502"]) == 0
    cmd = seen["cmd"]
    assert cmd[1:4] == ["-m", "streamlit", "run"]
    assert cmd[4:6] == ["--server.port", "8502"] and cmd[-1] == str(cli.APP)


def test_demo_command_writes_files(tmp_path):
    code = "from genomeloom.demo import main; main()"
    subprocess.run([sys.executable, "-c", code, str(tmp_path / "d"), "X", "--somatic"],
                   check=True, capture_output=True, cwd=ROOT)
    names = {p.name for p in (tmp_path / "d").iterdir()}
    assert {"X.wf_sv.vcf.gz", "X.wf-somatic-sv.vcf.gz", "genes.gtf.gz"} <= names


@pytest.mark.skipif(sys.version_info < (3, 11), reason="tomllib needs 3.11")
def test_pyproject_entry_points_resolve():
    meta = tomllib.loads((ROOT / "pyproject.toml").read_text())
    assert meta["project"]["version"] == genomeloom.__version__
    for target in meta["project"]["scripts"].values():
        mod, func = target.split(":")
        assert callable(getattr(importlib.import_module(mod), func))