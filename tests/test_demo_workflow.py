"""End-to-end test on the synthetic demo (notebook 00 makes it, with the true answers saved)."""
import json

import numpy as np
import pandas as pd

from conftest import ROOT


def test_validation_report_all_pass(demo_run):
    rep = pd.read_csv(ROOT / "outputs" / "validation_report.csv")
    assert (rep["result"] == "PASS").all(), rep[rep["result"] != "PASS"]


def test_inversion_recovers_truth(demo_run):
    for sfx, true in (("", "demo_true_ai.npy"), ("_far", "demo_true_eif.npy")):
        q = json.loads((demo_run / f"inversion_qc{sfx}.json").read_text())
        assert q["r_blind_inverted"] > q["r_blind_lfm"], "blind well: inversion must beat the background model"
        prop = "ai" if sfx == "" else "eif"
        inv = np.load(demo_run / f"{prop}_inverted.npy"); tru = np.load(ROOT / "data" / "demo" / true)
        ok = np.isfinite(inv) & np.isfinite(tru)
        assert np.corrcoef(inv[ok][::7], tru[ok][::7])[0, 1] > 0.9


def test_capacity_and_monitorability(demo_run):
    cap = json.loads((demo_run / "capacity_results.json").read_text())
    mc = cap["mc_summary_Mt"]
    assert 0 < mc["P90 (low)"] < mc["P50 (mid)"] < mc["P10 (high)"]
    assert cap["net_method"] == "vpvs_seismic"
    assert (demo_run / "co2_monitorability.json").exists()
