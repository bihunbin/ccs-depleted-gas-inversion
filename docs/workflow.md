# Workflow

## The idea in one paragraph

A depleted gas field is a candidate CO₂ store because its trap and seal have already held gas. Screening it needs two answers: **how much net sand** the reservoir holds, and **whether injected CO₂ can be seen** by time-lapse seismic. Acoustic impedance (AI) from a near-stack inversion maps porosity, but in many gas sands it cannot separate net from non-net sand. Adding a **far-stack inversion for elastic impedance EI(θ)** gives Vp/Vs, because ln(Vp/Vs) is very nearly a linear combination of ln AI and ln EI (Connolly, 1999; Whitcombe et al., 2002). Two post-stack inversions therefore replace a pre-stack simultaneous inversion. Vp/Vs maps net sand, AI maps porosity, and a Monte Carlo turns the pore volume into a CO₂ capacity range. Gassmann substitution, with and without the rock frame's stress sensitivity, tests the time-lapse signal.

## Steps and order

Notebooks 02–04 run **once per angle stack**: first `run_stack: near` (AI), then `run_stack: far` (EI). `scripts/run_all.py` does this for you (steps `02n 03n 04n 02f 03f 04f`).

| Step | Notebook | What it does | Main outputs (`outputs/<project>/`) |
|---|---|---|---|
| 0 | `00_setup_check_and_demo_data` | Package check; makes the synthetic demo data; checks that every file named in the config exists | `data/demo/` |
| 0b | `00b_near_stack_from_tgs_mdio` | **Poseidon only:** downloads a crop of the near, far or full stack from the TGS open MDIO bucket | `data/seismic/*_crop.sgy` |
| 1 | `01_well_logs_rock_physics` | Reads logs, checkshots, locations and tops; pseudo-density where density is missing; VSH, PHIE, net flags; AI–φ fit on net sand; Vp–AI fit; EI(θ) and EEI χ-scan; Vp/Vs from AI + EI; λρ and μρ (Goodway et al., 1997); leave-one-well-out test of which attribute separates net sand at unseen wells | `rock_physics.json`, `lame_parameters.json`, `well_meta.json`, `wells_depth/*.csv`, `las_for_opendtect/`, `opendtect_mathematics_formulas.txt` |
| 2 | `02_well_tie_wavelet` | Statistical (or OpendTect) wavelet; tie of each well (constant phase and bulk shift scan); seismic-to-synthetic scalar | `well_tie*.json`, `wells_time*.npz`, `wavelet_for_opendtect*.wvlt` |
| 3 | `03_low_frequency_model` | Zone horizons (from a base horizon, or the top horizon shifted to the well tops); background ln AI / ln EI below the cut frequency, interpolated along the horizons, **with and without the blind well** | `zone_horizons*.npz`, `background_log*_blind/_all.sgy` |
| 4 | `04_poststack_inversion_pylops` | **A:** pre-scan of the regularisation at the blind well with the exact External Attribute call. Inversion: in Python (`inversion_engine: python`) or in OpendTect (export the results). **B:** blind-well and all-well QC | `*_inverted.npy`, `inversion_qc*.json`, `*_from_opendtect.sgy` |
| 5 | `05_porosity_co2_capacity` | Porosity from AI; Vp/Vs and net-sand volumes; gas leg above the free-water level; NTG and porosity maps; Monte Carlo capacity with Spearman sensitivity; comparison with a constant well NTG | `capacity_results.json`, `capacity_maps.npz`, `vpvs_from_ai_eif.sgy`, `net_flag.sgy`, `porosity_net.sgy` |
| 6 | `06_validation_against_references` | Checks against the PyLops tutorial, bruges, the demo's known answers, two real Poseidon wells and CoolProp | `outputs/validation_report.csv` |
| 8 | `08_co2_monitorability_gassmann` | CH₄ → CO₂ (and brine → CO₂) Gassmann substitution in net sand at reservoir P–T; dry-frame stress sensitivity from laboratory pressure laws (MacBeth, 2004) | `co2_monitorability.json` |
| 7 | `07_appendix_figures` | **Poseidon only:** the paper's figures and captions | `figures/appendix/` |

## Capacity equation

Depleted gas (Akai et al., 2021):  M = PV · (1 − Sw) · Rf · ρCO₂(P, T) · (1 − F_inj)

PV is the net pore volume from the seismic (Σ φ · dz · A_bin over net samples, dz = Vp(AI) · Δt / 2). ρCO₂ comes from CoolProp (Span–Wagner equation of state). P, T, Sw, Rf and F_inj are sampled as triangular distributions from the P90 / P50 / P10 values in the config, together with the seismic NTG error and porosity bias measured at the wells. `capacity.mode: saline` uses the DOE/NETL efficiency-factor method instead (Goodman et al., 2011).

## QC gates

Written to `outputs/<project>/qc_gates.json`. A **WARN** is a result to report, not a failure.

| Gate | Checks | Target |
|---|---|---|
| G1 | Exported top horizon follows a well marker | mean offset ≤ 20 ms |
| G2a | AI–porosity transform on net sand | \|r\| ≥ 0.6 |
| G2b | AI separates net from non-net sand | balanced accuracy ≥ 0.70 |
| G2c | Vp/Vs (from AI + EI) separates net sand at unseen wells | balanced accuracy ≥ 0.65 |
| G2d | Vp/Vs recoverable from AI + EI | R² ≥ 0.95 |
| G3 | Well tie per well and stack | r ≥ 0.6 |
| G3c | Near–far alignment | ≤ 1 sample |
| G4a / G4b | Blind well: inversion beats the background model; r in the zone | r_inv > r_background; r ≥ 0.7 |
| G5a / G5b | Seismic NTG and net porosity against the logs | mean \|Δ\| ≤ 0.15 and ≤ 0.02 |

## Limitations

* Two post-stack inversions are not a pre-stack inversion: no density estimate, and the stacks must be amplitude-consistent and aligned (gate G3c).
* Resolution is about a quarter wavelength; thin sands are averaged.
* With few wells the background model is an inverse-distance interpolation between them.
* The capacity is static: no injectivity, pressure build-up or geomechanics.
* The rock-frame stress sensitivity uses laboratory pressure laws of analogue sandstones; core tests of the reservoir are needed to fix the sign of the time-lapse signal.
