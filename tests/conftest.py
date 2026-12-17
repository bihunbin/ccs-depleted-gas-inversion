import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "notebooks"))


def run_steps(config, *steps, env=None):
    """Run workflow notebooks headless (scripts/run_all.py); fail with the notebook error if one fails."""
    e = dict(os.environ, **(env or {}))
    r = subprocess.run([sys.executable, str(ROOT / "scripts" / "run_all.py"), "--config", str(config), "--steps", *steps],
                       cwd=ROOT, env=e, capture_output=True, text=True)
    assert r.returncode == 0, r.stdout[-3000:] + r.stderr[-6000:]
    return r


@pytest.fixture(scope="session")
def demo_run():
    """The demo workflow (synthetic data with known answers), near and far stack, from a clean output folder."""
    shutil.rmtree(ROOT / "outputs" / "demo", ignore_errors=True)
    run_steps(ROOT / "configs" / "demo.yaml", "00", "01", "02n", "03n", "04n", "02f", "03f", "04f", "05", "06", "08")
    return ROOT / "outputs" / "demo"
