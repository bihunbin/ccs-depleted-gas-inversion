# What the code reuses, and how it is validated

`notebooks/ccsinv.py` is glue code around established open-source libraries. Where a library already does a step, it is called rather than rewritten.

| Step | Code reused | Reference |
|---|---|---|
| SEG-Y read/write | segyio (`segyio.open`, `segyio.create`) | Equinor, github.com/equinor/segyio |
| LAS read/write | lasio | github.com/kinverarity1/lasio |
| Ricker wavelet, constant-phase rotation | bruges (`bruges.filters.ricker`, `rotate_phase`) | Agile Scientific, github.com/agilescientific/bruges |
| Synthetic modelling and post-stack inversion | PyLops (`pylops.avo.poststack.PoststackLinearModelling`, `PoststackInversion`), following the PyLops post-stack tutorial and the Transform 2021 Volve notebook | Ravasi & Vasconcelos (2020), SoftwareX 11, 100361, doi:10.1016/j.softx.2019.100361 |
| Inversion inside OpendTect | wmPlugins `wmpy/PyLops/ex_poststack_inversion.py` (External Attribute) | W. Mogg, github.com/waynegm/OpendTect-Plugins |
| Reference Poseidon wells, loader conventions | wtie | Tschannen, Ghanim & Ettrich (2022), Computers & Geosciences 164, 105120, doi:10.1016/j.cageo.2022.105120 |
| Elastic impedance, extended elastic impedance | — | Connolly (1999), The Leading Edge 18, 438–452; Whitcombe et al. (2002), Geophysics 67, 63–67 |
| Lamé parameters | — | Goodway, Chen & Downton (1997), SEG Expanded Abstracts, 183–186 |
| CO₂ and CH₄ properties | CoolProp (Span–Wagner equation of state for CO₂) | Bell et al. (2014), Ind. Eng. Chem. Res. 53, 2498–2508, doi:10.1021/ie4033999 |
| Brine properties | — | Batzle & Wang (1992), Geophysics 57, 1396–1408 |
| Fluid substitution | — | Gassmann (1951) |
| Rock-frame stress sensitivity | — | MacBeth (2004), Geophysics 69, 497–510 |
| Capacity, depleted gas | volumetric replacement | Akai et al. (2021), Energies 14, 3978 |
| Capacity, saline | DOE/NETL efficiency method (as in NETL CO2-SCREEN) | Goodman et al. (2011), IJGGC 5, 952–965 |

## Tests in notebook 06

Notebook 06 writes `outputs/validation_report.csv`; the reference run is in `results/validation_report.csv`. Every test passes on the demo.

| Test | What it checks |
|---|---|
| A | The PyLops 1-D post-stack tutorial is reproduced (relative model error < 1e-2) |
| B1–B3 | The bruges Ricker equals the analytic formula; a 180° rotation flips polarity; 360° is the identity |
| C | The OpendTect route (the exact wmPlugins call, trace by trace) and the notebook route (laterally regularised) both recover the true model of the synthetic cube |
| D1 | Synthetic known answer: inverted AI against true AI over the whole cube |
| D2 | The blind well (DEMO-3) is matched better by the inversion than by the background model |
| D3 | The well tie recovers the true wavelet phase |
| E1 | Real Poseidon wells (Boreas-1 and Torosa-1, from wtie): well ties |
| E2 | Real Poseidon wells: a 1-D PyLops inversion recovers the band-limited AI log |
| F | CoolProp's CO₂ critical point equals Span & Wagner (1996) |

## Automated tests

`pytest` (also run on every push by GitHub Actions, `.github/workflows/tests.yml`):

* `tests/test_demo_workflow.py` runs the whole demo (near and far stack) from a clean output folder and checks that every validation test passes, that both inversions correlate with the true model at r > 0.9, that the blind well beats the background model, and that the capacity P90 < P50 < P10.
* `tests/test_inputs.py` checks the checkshot and tops readers, that `configs/template.yaml` loads, and that the demo wells given another way (map X/Y with the survey fitted from the SEG-Y headers, zone from a CSV tops file) give the same rock-physics fit and well positions.

When the repository was made, notebook 01 run on the Poseidon OpendTect project reproduced the paper's `rock_physics.json` and per-well tables to within 1e-11.
