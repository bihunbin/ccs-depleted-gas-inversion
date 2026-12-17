"""The generic input readers, and the same demo wells given another way (X/Y locations
fitted from the SEG-Y headers, zone from a CSV tops file) must give the same rock physics."""
import json
import os
import subprocess
import sys

import numpy as np
import pytest
import yaml

from conftest import ROOT, run_steps

import ccsinv as S


def test_checkshot_formats(tmp_path):
    p = tmp_path / "cs.txt"; p.write_text("# md twt\n100 120\n50 60\n200 230\n")
    md, twt = S.read_checkshot(p, "2col")
    assert list(md) == [50, 100, 200] and list(twt) == [60, 120, 230]
    q = tmp_path / "occam.txt"; q.write_text("header\nMD TVDSS OWT\n100 90 0.06 200 190 0.115\n")
    md, twt = S.read_checkshot(q, "occam")
    assert np.allclose(md, [100, 200]) and np.allclose(twt, [120, 230])
    with pytest.raises(ValueError):
        S.read_checkshot(p, "unknown")


def test_tops_csv(tmp_path):
    p = tmp_path / "tops.csv"
    p.write_text("Well,Marker,MD,TVDSS\nWELL-1,Top Res,2000.5,1980\nWELL 1,Base Res,2100,2079\n")
    t = S.read_tops(p); tv = S.read_tops(p, col="tvdss")
    assert t["well1"] == {"Top Res": 2000.5, "Base Res": 2100.0} and tv["well1"]["Top Res"] == 1980


def test_template_config_loads(tmp_path):
    env = dict(os.environ, CCS_CONFIG=str(ROOT / "configs" / "template.yaml"), CCS_ROOT=str(ROOT))
    code = "import config as C; print(C.PROJECT, len(C.WELLS), C.RUN_PROP, C.INVERSION_ENGINE)"
    r = subprocess.run([sys.executable, "-c", code], cwd=ROOT / "notebooks", env=env, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert r.stdout.split() == ["myfield", "3", "AI", "python"]


def test_same_wells_given_as_xy_and_csv_tops(demo_run, tmp_path):
    cfg = yaml.safe_load((ROOT / "configs" / "demo.yaml").read_text())
    meta = json.loads((demo_run / "well_meta.json").read_text())
    sv = S.survey_from_segy(ROOT / "data" / "demo" / "demo_fullstack.sgy")
    assert sv["fit_residual_m"] < 1.0
    rows = ["well,marker,md,tvdss"]
    for w in cfg["wells"]:
        x, y = S.ic_to_xy(sv, w["location"]["il"], w["location"]["xl"])
        w["location"] = {"x": float(x), "y": float(y)}
        m = meta[w["name"]]
        rows += [f"{w['name']},Top Res,{m['top_md']},{m['top_md']}", f"{w['name']},Base Res,{m['base_md']},{m['base_md']}"]
    (tmp_path / "tops.csv").write_text("\n".join(rows) + "\n")
    cfg.update(project="demo_xy", output_dir=str(tmp_path / "out"), tops={"file": str(tmp_path / "tops.csv")},
               zone={"name": "Demo reservoir", "top_marker": "Top Res", "base_marker": "Base Res"})
    (tmp_path / "alt.yaml").write_text(yaml.safe_dump(cfg))
    run_steps(tmp_path / "alt.yaml", "01")
    a = json.loads((demo_run / "rock_physics.json").read_text())
    b = json.loads((tmp_path / "out" / "rock_physics.json").read_text())
    for k in ("a", "b"):
        assert np.isclose(a["ai_phi"][k], b["ai_phi"][k], rtol=1e-6)
    mb = json.loads((tmp_path / "out" / "well_meta.json").read_text())
    for n in meta:
        assert abs(mb[n]["il"] - meta[n]["il"]) < 0.01 and abs(mb[n]["xl"] - meta[n]["xl"]) < 0.01
