"""Run the workflow notebooks in order, headless, for one project config.

    python scripts/run_all.py --config configs/demo.yaml
    python scripts/run_all.py --config configs/myfield.yaml --steps 01 02n 03n 04n

Executed copies are written to outputs/<project>/executed_notebooks/; the
notebooks in notebooks/ are not changed. Steps 02-04 run once per stack:
"02n" = near stack, "02f" = far stack.
"""
import argparse
import os
import sys
import time
from pathlib import Path

import nbformat
from nbclient import NotebookClient

ROOT = Path(__file__).resolve().parents[1]
NB = ROOT / "notebooks"
STEPS = {
    "00": ("00_setup_check_and_demo_data.ipynb", None),
    "00b": ("00b_near_stack_from_tgs_mdio.ipynb", None),
    "01": ("01_well_logs_rock_physics.ipynb", None),
    "02n": ("02_well_tie_wavelet.ipynb", "near"), "03n": ("03_low_frequency_model.ipynb", "near"),
    "04n": ("04_poststack_inversion_pylops.ipynb", "near"),
    "02f": ("02_well_tie_wavelet.ipynb", "far"), "03f": ("03_low_frequency_model.ipynb", "far"),
    "04f": ("04_poststack_inversion_pylops.ipynb", "far"),
    "05": ("05_porosity_co2_capacity.ipynb", None),
    "06": ("06_validation_against_references.ipynb", None),
    "08": ("08_co2_monitorability_gassmann.ipynb", None),
    "07": ("07_appendix_figures.ipynb", None),
}
DEFAULT = ["00", "01", "02n", "03n", "04n", "02f", "03f", "04f", "05", "06", "08"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default="configs/demo.yaml", help="project YAML (default: configs/demo.yaml)")
    ap.add_argument("--steps", nargs="*", default=None, help=f"steps to run (default: {' '.join(DEFAULT)}); also 00b, 07")
    ap.add_argument("--timeout", type=int, default=3600, help="seconds per cell")
    a = ap.parse_args()
    cfg = Path(a.config)
    cfg = cfg if cfg.is_absolute() else (Path.cwd() / cfg).resolve()
    if not cfg.exists():
        sys.exit(f"config not found: {cfg}")
    os.environ["CCS_CONFIG"] = str(cfg)
    os.environ["MPLBACKEND"] = "Agg"
    sys.path.insert(0, str(NB))
    import config as C                                   # resolves the output folder for this config
    out = C.OUT / "executed_notebooks"; out.mkdir(parents=True, exist_ok=True)
    steps = a.steps or DEFAULT
    if C.FAR_SEGY is None:
        steps = [s for s in steps if not s.endswith("f")]
    for s in steps:
        name, stack = STEPS[s]
        if stack:
            os.environ["CCS_RUN_STACK"] = stack
        else:
            os.environ.pop("CCS_RUN_STACK", None)
        nb = nbformat.read(NB / name, as_version=4)
        t0 = time.time()
        print(f"[{s:>3}] {name}{' (' + stack + ' stack)' if stack else ''} ...", flush=True)
        try:
            NotebookClient(nb, timeout=a.timeout, kernel_name="python3", resources={"metadata": {"path": str(NB)}}).execute()
        finally:
            nbformat.write(nb, out / (f"{Path(name).stem}_{stack}.ipynb" if stack else name))
        print(f"      done in {time.time() - t0:.0f} s", flush=True)
    print(f"all steps done; outputs in {C.OUT}")


if __name__ == "__main__":
    main()
