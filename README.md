# ccs-depleted-gas-inversion

**Open, reproducible workflow for screening a depleted gas reservoir for CO₂ storage from post-stack seismic and well logs, using only free software.**

Two post-stack inversions — **near stack → acoustic impedance (AI)** and **far stack → elastic impedance EI(θ)** — give Vp/Vs without a pre-stack inversion. Vp/Vs maps net sand, AI maps porosity, a Monte Carlo gives the **static CO₂ storage capacity** with its uncertainty, and Gassmann substitution tests whether CO₂ replacing the remaining gas could be **seen by time-lapse seismic**. Every step is checked against a **blind well**.

The inversion can run either inside the free edition of **OpendTect** (wmPlugins PyLops External Attribute) or directly in Python with the **same PyLops call**, so the workflow also runs on a computer without OpendTect.

The repository holds the code of the case study on the **Poseidon field (Plover Formation, Browse Basin, NW Australia)** presented at the Seminar Nasional Dies Natalis ke-19 FTG Unpad (2026), and is written so that **other data sets can be run by changing one project file**.

```mermaid
flowchart LR
    A[Well logs<br/>LAS + checkshots + tops] --> B[01 Rock physics<br/>VSH, PHIE, net sand<br/>AI-phi, EI, Vp/Vs]
    S1[Near stack] --> C[02 Tie and wavelet]
    S2[Far stack] --> C
    B --> C --> D[03 Background models<br/>with / without blind well]
    D --> E[04 Inversion<br/>PyLops: Python or OpendTect<br/>blind-well QC]
    E -->|AI + EI| F[05 Vp/Vs net sand, porosity,<br/>NTG maps, CO2 capacity<br/>Monte Carlo]
    B --> G[08 CH4 to CO2 Gassmann<br/>+ rock-frame stress]
    F --> H[(capacity_results.json<br/>qc_gates.json)]
    G --> H
```

## What you get

| Step | Notebook | Output |
|---|---|---|
| Setup check, synthetic demo data | `00` | `data/demo/` with known true answers |
| Petrophysics and rock physics: VSH, PHIE, net sand, AI–φ transform, EI, EEI χ-scan, Vp/Vs from AI + EI, λρ–μρ, which attribute separates net sand at **unseen wells** | `01` | `rock_physics.json`, `lame_parameters.json`, LAS for OpendTect |
| Well tie and wavelet scaling (near and far stack) | `02` | wavelets, tie statistics |
| Zone horizons and background models (with and without the blind well) | `03` | background ln AI / ln EI volumes |
| Regularisation pre-scan at the blind well, inversion (Python or OpendTect), blind-well and all-well QC | `04` | inverted AI and EI, `inversion_qc*.json` |
| Vp/Vs and net-sand volumes, porosity, net-to-gross maps, capacity Monte Carlo with Spearman sensitivity | `05` | `capacity_results.json`, SEG-Y volumes |
| Validation against published code and real reference wells | `06` | `outputs/validation_report.csv` |
| CH₄ → CO₂ fluid substitution and rock-frame stress sensitivity (time-lapse monitorability) | `08` | `co2_monitorability.json` |
| Poseidon paper figures (case study only) | `07` | `figures/appendix/` |

QC gates (well-tie quality, blind-well test, near–far alignment, seismic vs well NTG and porosity) are written to `outputs/<project>/qc_gates.json`; a **WARN** is a result to report, not a failure.

## Quick start (synthetic demo, about 3 minutes)

```bash
git clone https://github.com/bihunbin/ccs-depleted-gas-inversion.git
cd ccs-depleted-gas-inversion
conda env create -f environment.yml          # or: pip install -r requirements.txt
conda activate ccsinv
python scripts/run_all.py --config configs/demo.yaml
```

This makes the synthetic data, runs every step on the near and far stacks, and writes the results to `outputs/demo/` (executed notebooks in `outputs/demo/executed_notebooks/`). The demo has known answers: the inverted AI should correlate with the true AI at r ≈ 0.98 and every line of `outputs/validation_report.csv` should read PASS. To work interactively instead, run `jupyter lab` in `notebooks/` and open the notebooks in order.

Run the tests with `pytest` (they run the demo from scratch and also check the input readers).

## Use your own data

1. Copy `configs/template.yaml` to `configs/<yourfield>.yaml` and fill it in: SEG-Y stacks, horizons, wells (LAS + checkshot + location), reservoir zone, cut-offs and the reservoir pressure and temperature.
2. Check the inputs: `python scripts/run_all.py --config configs/<yourfield>.yaml --steps 00`.
3. Run everything: `python scripts/run_all.py --config configs/<yourfield>.yaml`, or open the notebooks with `CCS_CONFIG=configs/<yourfield>.yaml` set (or copy your file to `configs/active.yaml`).

**Minimum inputs:** a cropped post-stack 3D SEG-Y (near stack, or a full stack), a top and a base horizon (or well tops), and at least three wells with sonic, density, gamma ray and neutron logs and a checkshot. A far-angle stack plus shear sonic in the wells adds the Vp/Vs net-sand route; without them the workflow runs on AI alone. Wells can be located by inline/crossline, by X/Y (the survey geometry is fitted from the SEG-Y headers) or by an OpendTect `.well` file.

Step-by-step instructions, every config field, input formats and common problems: **[docs/use_your_own_data.md](docs/use_your_own_data.md)**.

## Documentation

| Page | Contents |
|---|---|
| [docs/workflow.md](docs/workflow.md) | The method, the order of the steps, what each writes, the QC gates |
| [docs/use_your_own_data.md](docs/use_your_own_data.md) | Running the workflow on another field |
| [docs/opendtect_route.md](docs/opendtect_route.md) | Running the inversions inside free OpendTect (wmPlugins External Attribute) |
| [docs/poseidon_case_study.md](docs/poseidon_case_study.md) | Data sources and licences, how to reproduce the Poseidon results, the results |
| [docs/validation.md](docs/validation.md) | What the code reuses, and the tests against published code and real wells |

## Poseidon results (from `results/poseidon/`)

| Quantity | Value |
|---|---|
| Net-sand discriminator at unseen wells (balanced accuracy) | Vp/Vs from AI + EI(36°): 0.69 · λρ: 0.70 · AI alone: 0.48 |
| Blind well (Boreas-1), r with the log inside the reservoir | EI inversion 0.87 (background model 0.45) · AI inversion 0.01 |
| Gas leg above the 5,120 m TVDSS free-water level | 149 km², seismic NTG 0.11, net porosity 0.10 |
| Static CO₂ capacity, depleted-gas scenario (P90 / P50 / P10) | 61 / 90 / 123 Mt |
| Largest uncertainty (Spearman ρ with capacity) | net-to-gross 0.82, porosity 0.44, recovery factor 0.21 |

![Inversion sections](docs/img/poseidon_sections.png)
![Porosity, NTG and capacity](docs/img/poseidon_capacity.png)

## Repository layout

```
configs/      project files: demo.yaml, poseidon.yaml, template.yaml (start here for your data)
notebooks/    00–08 workflow notebooks; config.py (reads the project file), ccsinv.py (functions), pubfig.py (figure style)
scripts/      run_all.py: runs the notebooks headless, in order, for one project file
tests/        pytest: the demo end to end and the input readers
data/         reference_poseidon_wtie/ (two real wells used by the validation notebook); your data goes here
results/      the Poseidon results (JSON) and the validation report, for comparison
docs/         documentation and figures
outputs/      created when you run (not in git)
```

## Citation

If you use this workflow, please cite the paper and this repository (see `CITATION.cff`):

> Muhammad Bintang Sakti F. (2026, submitted). Kapasitas dan keterpantauan penyimpanan CO₂ pada reservoir gas deplesi: inversi seismik dan *rock physics* Formasi Plover, Lapangan Poseidon. *Bulletin of Scientific Contribution: Geology*, Special Issue SEMNAS FTG-19.

Please also cite the open-source code it builds on: PyLops (Ravasi & Vasconcelos, 2020), wtie (Tschannen et al., 2022), CoolProp (Bell et al., 2014) and the other packages listed in [docs/validation.md](docs/validation.md).

## Data and acknowledgements

No seismic or well data of the Poseidon field are stored here; [docs/poseidon_case_study.md](docs/poseidon_case_study.md) says where to download them. We thank dGB Earth Sciences for making the data available as an OpendTect project via their TerraNubis portal terranubis.com. The Poseidon data are provided by Geoscience Australia under a Creative Commons Attribution licence; the angle stacks used here come from the TGS open data release (CC BY 4.0), and the spliced well logs from Occam Technology (CC BY). The two reference wells in `data/reference_poseidon_wtie/` are redistributed from the wtie repository under CC BY 4.0 (see the `LICENSE` file there).

## Licence

Code: **GPL-3.0-or-later** (`LICENSE`), because `ccsinv.py` adapts code from wtie (GPL-3.0). Data in `data/reference_poseidon_wtie/` keep their own licence.
