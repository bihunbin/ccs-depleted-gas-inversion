# Running the workflow on your own data

Everything that depends on the data set lives in **one project file** (YAML) in `configs/`. The notebooks and `ccsinv.py` do not need to be edited.

## 1. What you need

| Input | Required? | Format | Notes |
|---|---|---|---|
| Near-angle (or full) stack | **yes** | 3D post-stack SEG-Y, inline/crossline in the trace headers | Crop it to the area and a time window around the reservoir. One float32 cube = n_il × n_xl × n_t × 4 bytes; notebook 04 holds about four, so keep one cube under ~1.5 GB on an 8 GB computer. Use a stack **without AGC** if you can (`seismic.agc: true` otherwise). |
| Far-angle stack | optional | same grid as the near stack | Enables EI(θ), Vp/Vs and the seismic net-sand map. Without it, net-to-gross comes from the logs (`logs.net_method: ntg_wells`). |
| Top horizon | **yes** | ASCII: `inline crossline TWT_ms` (or `X Y TWT_ms`), as OpendTect's *Export ▸ Horizons ▸ ASCII 3D* writes it | Gaps are interpolated. |
| Base horizon **or** well tops | **yes** | horizon as above; tops as CSV | With tops, the base is built by shifting the top horizon to the tops at the wells. |
| Wells (≥ 3) | **yes** | LAS 2.0 | Sonic (DT), density (RHOB), gamma ray (GR), neutron (NPHI); shear sonic (DTS) for the far-stack route. Common mnemonics are recognised (see below). One well should be kept out as the **blind well**. |
| Checkshots / time–depth | **yes** | text, two columns `MD_m TWT_ms` (`#` comments), or the Occam format | Below the deepest checkshot the sonic is integrated. |
| Well locations | **yes** | in the config | inline/crossline, map X/Y, or an OpendTect `.well` file (deviated wells). |
| Reservoir pressure and temperature | **yes** | in the config (P90/P50/P10) | Drives the CO₂ density. |
| Saturation, recovery factor, free-water level | recommended | in the config | From well reports, or stated as assumptions. |

**Recognised LAS mnemonics** (case does not matter): DT: `DT DTC DTCO DT24 AC SONIC DTP BATC` · RHOB: `RHOB RHOZ DEN ZDEN RHO` · GR: `GR GRC SGR CGR GR_EDTC ECGR GRD GRARC` · NPHI: `NPHI TNPH NPOR CNC NPHI_LS TNP HTNP` · DTS: `DTS DTSM DTSH DTSD DT_S DTSHEAR` · RT: `RT RD LLD ILD RDEP AT90 RLA5`. Other names: add them to `DEFAULT_CURVE_MAP` at the top of `notebooks/ccsinv.py`. Depth in feet is converted to metres; neutron in percent is converted to fraction.

**Tops CSV:** columns `well, marker, md` and optionally `tvdss` (any order, header names not case sensitive). Well names are matched without spaces, hyphens and underscores, so `WELL-1`, `Well 1` and `well_1` are the same well. The OpendTect project's `WellTopsFromWellReports.xlsx` (well, formation, MD, TVDSS) also works.

## 2. Make the project file

```bash
cp configs/template.yaml configs/myfield.yaml
```

Fill in at least the fields marked REQUIRED in the template. The groups:

| Group | Fields |
|---|---|
| top level | `project` (output folder name), `inversion_engine` (`python` or `opendtect`), `run_stack` |
| `seismic` | `near_segy`, `far_segy`, `far_angle_deg` (mean angle of the far stack), header bytes, `bin_il_m` / `bin_xl_m` (metres between inlines / crosslines), optional OpendTect wavelets |
| `survey` | only if wells or horizons are in X/Y: `opendtect_survey`, or `from_segy: true` to fit the grid-to-map transform from the CDP X/Y headers |
| `horizons` | `top`, `base` |
| `zone` | `name`; `top_marker` / `base_marker` if the zone comes from tops; `gross_default_m`; markers to show on log plots |
| `tops` | `file` |
| `wells` | one entry per well: `name`, `las`, `checkshot`, `checkshot_format`, `location`, `role` (`lfm`, `blind`, `off`), `pseudo_density`, `tops_name`, `md_minus_tvdss` |
| `logs` | `dt_unit`, matrix and fluid density, GR clean/shale (default: 5th/95th percentile in the zone), net-sand cut-offs, `net_method` |
| `tie`, `background`, `inversion` | wavelet length, shift and phase scan, tie window; background cut frequency and interpolation power; regularisation values for the pre-scan, blind sub-volume size |
| `capacity` | `mode`, free-water level, P, T, Sw, recovery factor, injection loss (each P90 / P50 / P10), Monte Carlo size and seed |
| `monitorability` | brine salinity, pressure at the end of production, CO₂ fraction after injection, overburden stress |

## 3. Check, then run

```bash
python scripts/run_all.py --config configs/myfield.yaml --steps 00        # lists every input and whether it was found
python scripts/run_all.py --config configs/myfield.yaml --steps 01        # rock physics; look at the figures before going on
python scripts/run_all.py --config configs/myfield.yaml                   # everything (near and far stack)
```

Executed notebooks (with all figures and printed numbers) go to `outputs/myfield/executed_notebooks/`. To work interactively, start Jupyter with the config set:

```bash
# Linux / macOS
CCS_CONFIG=configs/myfield.yaml jupyter lab notebooks/
# Windows (Anaconda Prompt)
set CCS_CONFIG=configs\myfield.yaml
jupyter lab notebooks\
```

or copy your file to `configs/active.yaml`, which is used whenever `CCS_CONFIG` is not set. In Jupyter, run notebooks 02–04 twice: once with `run_stack: near`, then with `run_stack: far` (or set `CCS_RUN_STACK`).

## 4. Python or OpendTect for the inversion

* `inversion_engine: python` runs the same PyLops call as the OpendTect External Attribute (`pylops.avo.poststack.PoststackInversion`, trace by trace) inside notebook 04. Nothing else is needed.
* `inversion_engine: opendtect` stops notebook 04 after the pre-scan until you have run the inversion in OpendTect and exported `AI_blind_from_opendtect.sgy` and `AI_final_from_opendtect.sgy` (and the `EIF_…` files for the far stack) to `outputs/<project>/`. See [opendtect_route.md](opendtect_route.md).

## 5. Reading the results

* `outputs/<project>/qc_gates.json`: tie quality, blind-well test, near–far alignment, seismic vs well NTG and porosity. Look at these before trusting a number.
* `rock_physics.json` → `net_discrimination`: which attribute separates net sand at unseen wells. If AI alone scores near 0.5 (a coin flip), net sand must come from Vp/Vs or from the logs.
* `capacity_results.json`: deterministic volumes, Monte Carlo P90 / P50 / P10, Spearman sensitivity, and the same capacity with a constant well NTG for comparison.
* `co2_monitorability.json`: AI, EI and Vp/Vs changes for CO₂ replacing gas or brine, fluid only and with the rock-frame stress sensitivity.

## 6. Common problems

| Message | Cause and fix |
|---|---|
| `marker '…' not in the tops file` | `zone.top_marker` must match the tops file's marker name exactly; check `tops_name` for that well. |
| `no horizon point falls inside the grid` | The horizon's inline/crossline (or X/Y) range does not overlap the SEG-Y crop; check the header bytes and the survey geometry. |
| `x/y given but no survey geometry` | Set `survey.from_segy: true` (or `survey.opendtect_survey`). |
| `Cube needs … GB in RAM` | Crop the SEG-Y further (fewer lines, decimate by 2, shorter time window). |
| `…_from_opendtect.sgy not found` | You chose `inversion_engine: opendtect`: export the OpendTect results first, or switch to `python`. |
| `capacity.fwl_tvdss_m needs MD-TVDSS at every well` | Give `tvdss` in the tops file or `md_minus_tvdss` for each well, or set `fwl_tvdss_m: null`. |
| A well tie below r ≈ 0.5 | Check the checkshot format and the DT unit (`logs.dt_unit`); try a longer tie window or a wider shift range in `tie`. |
