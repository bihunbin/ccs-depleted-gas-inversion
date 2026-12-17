# Poseidon case study

Plover Formation gas reservoir, Poseidon field, Browse Basin, offshore NW Australia (reservoir at about 4.8–5.1 km). Settings: `configs/poseidon.yaml`. Results: `results/poseidon/`.

## Data (not stored in this repository)

| Data | Where | Licence |
|---|---|---|
| OpendTect project `Poseidon_3D`: survey, well tracks, Occam spliced logs, checkshots, well tops from the well reports, full stack (8-bit, AGC) | dGB Earth Sciences, **TerraNubis** portal (terranubis.com) | Geoscience Australia data, CC BY 3.0 AU (see `AAA readme_license.txt` in the project); spliced logs by Occam Technology, CC BY |
| Near (6–18°) and far (30–42°) angle stacks, 32-bit | TGS open data on AWS, bucket `s3://tgs-opendata-poseidon` (MDIO; no account needed). Notebook `00b` downloads a crop | CC BY 4.0 |
| Well completion reports (Poseidon-1 WCR Vol. 2 for P, T, Sw, FWL and cut-offs) | in the OpendTect project (`RawData/Wells_Reports`) or Geoscience Australia NOPIMS | as above |

**Acknowledgement requested by dGB:** "We thank dGB Earth Sciences for making the data available as an OpendTect project via their TerraNubis portal terranubis.com."

## Reproducing the results

1. Download the OpendTect project from TerraNubis and set `CCS_OD_PROJECT` to its folder (default `D:/OpendTect/Poseidon_3D`).
2. Run `00b` twice (`STACK = "near"`, then `"far"`) to write `data/seismic/near_stack_crop.sgy` and `far_stack_crop.sgy` (inlines 2300–3650, crosslines 1900–2800, step 2; 2,800–3,700 ms).
3. In OpendTect, import both crops and export the top Plover horizon as `data/horizons/Top_Plover_Hor.txt` (ASCII 3D: inline crossline Z ms).
4. `python scripts/run_all.py --config configs/poseidon.yaml` with `inversion_engine: python`, or follow [opendtect_route.md](opendtect_route.md) with `inversion_engine: opendtect` (the paper's route). Then `--steps 07` for the paper figures.

Notebook 01 depends only on the OpendTect project and reproduces `results/poseidon/rock_physics.json` exactly (checked to 1e-11 when this repository was made). The inversions in the paper were run in OpendTect; running them in Python uses the same PyLops call, so small differences come only from OpendTect's trace handling and export.

## Results

Wells: Boreas-1 (blind), Kronos-1, Poseidon-1 (pseudo-density), Poseidon-2; Poseidon North-1 not used (no checkshot or tops).

| Quantity | Value | File |
|---|---|---|
| Net sand at the three wells with full porosity logs | NTG 0.31–0.79, net porosity 0.09–0.11 | `rock_physics.json` |
| AI–porosity transform (net sand) | φ = 0.304 − 1.65 × 10⁻⁵ AI, r = −0.61, n = 590 | `rock_physics.json` |
| Balanced accuracy at unseen wells (net vs non-net sand) | Vp/Vs from AI + EI 0.69, λρ 0.70, EI(36°) 0.68, μρ 0.62, AI 0.48 | `rock_physics.json`, `lame_parameters.json` |
| Vp/Vs net-sand cut-off | 1.61 | `rock_physics.json` |
| Regularisation chosen at the blind well | near 0.3 %, far 10 % | `inversion_qc*.json` |
| Blind well (Boreas-1), r in the reservoir | AI 0.01 (0.70 over ±100 ms), EI 0.87 (background 0.45) | `inversion_qc*.json`, `inversion_zone_qc*.json` |
| Final EI volume, r at the wells | 0.90, 0.77, 0.78, −0.12 (Boreas-1, Kronos-1, Poseidon-1, Poseidon-2) | `inversion_qc_far.json` |
| Gas leg above 5,120 m TVDSS | 148.7 km², seismic NTG 0.111, net porosity 0.101 | `capacity_results.json` |
| Static CO₂ capacity (P90 / P50 / P10) | 61 / 90 / 123 Mt; with a constant well NTG 337 / 461 / 621 Mt | `capacity_results.json` |
| Spearman ρ with capacity | NTG 0.82, porosity 0.44, Rf 0.21, Sw −0.18 | `capacity_results.json` |
| AI change, CO₂ replacing depleted CH₄ | +1.0 % fluid only; −5.0 to −0.2 % with laboratory frame stress sensitivity | `co2_monitorability.json` |

QC gates with WARN in this case: AI alone as a net-sand discriminator (G2b), three of eight ties below r = 0.6 (G3), the AI blind-well r in the reservoir (G4b), and seismic vs well NTG (0.21) and net porosity (0.024) (G5a, G5b). They are reported in the paper as limitations.

## Paper

Muhammad Bintang Sakti F. (2026, submitted). Kapasitas dan keterpantauan penyimpanan CO₂ pada reservoir gas deplesi: inversi seismik dan *rock physics* Formasi Plover, Lapangan Poseidon. *Bulletin of Scientific Contribution: Geology*, Special Issue SEMNAS FTG-19.
