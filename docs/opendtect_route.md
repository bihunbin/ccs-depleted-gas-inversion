# Running the inversions inside free OpendTect

The free edition of OpendTect has no commercial inversion plugin, but the free **wmPlugins** (W. Mogg) include a Python *External Attribute* that runs a PyLops post-stack inversion trace by trace: `wmpy/PyLops/ex_poststack_inversion.py`. This repository prepares its inputs (scaled seismic, wavelet, background model, regularisation value) and checks its outputs. `inversion_engine: python` runs exactly the same call in notebook 04 instead, so this page is only needed if you want the inversion done in OpendTect.

## 1. Python environment for OpendTect

1. Create the environment: `conda env create -f environment.yml` (name `ccsinv`).
2. In OpendTect: **Utilities ▸ Installation ▸ Python Settings** → *Custom environment* → your Anaconda folder → the `ccsinv` environment. The same dialog can add a toolbar button that starts Jupyter or an IDE with this environment.
3. **Utilities ▸ Installation ▸ Installation Manager** → install **wmPlugins** if missing. The PyLops scripts are then in `…/OpendTect/…/bin/python/wmpy/PyLops/`. Notebook 00 tries to find `ex_poststack_inversion.py` for you.

(Menu labels differ slightly between OpendTect 7.0 and 2026.)

## 2. Inputs written by the notebooks (per stack)

| | near stack (`run_stack: near`) | far stack (`run_stack: far`) |
|---|---|---|
| seismic | your `seismic.near_segy` | your `seismic.far_segy` |
| seismic scalar | `opendtect_seismic_scaling.txt` | `opendtect_seismic_scaling_far.txt` |
| wavelet | `wavelet_for_opendtect.wvlt` | `wavelet_for_opendtect_far.wvlt` |
| background model | `background_logAI_blind.sgy`, `background_logAI_all.sgy` | `background_logEIF_blind.sgy`, `background_logEIF_all.sgy` |
| regularisation | printed by notebook 04 part A (blind run and final run) | same |
| exports expected back | `AI_blind_from_opendtect.sgy`, `AI_final_from_opendtect.sgy` | `EIF_blind_from_opendtect.sgy`, `EIF_final_from_opendtect.sgy` |

All files are in `outputs/<project>/`. SEG-Y files are rev1, IEEE float, inline byte 189, crossline 193, CDP X/Y 181/185.

## 3. Steps in OpendTect

1. Import the background SEG-Y files (Survey ▸ Import ▸ Seismics ▸ SEG-Y) and the wavelet (Manage Wavelets ▸ Import).
2. Attribute set:
   * **Mathematics** `SEIS_SCALED = x0 * scalar` (scalar from the scaling file);
   * **External Attribute**: interpreter = the `ccsinv` python; file = `…/wmpy/PyLops/ex_poststack_inversion.py`; Seismic = `SEIS_SCALED`; Background Model = the `…_blind` volume; Wavelet = the matching wavelet; Regularization (%) = the value from notebook 04;
   * **Mathematics** `exp(x0)` on its output (the script returns the logarithm).
3. **Blind test:** Processing ▸ Create Volume output ▸ Attribute, on the sub-volume around the blind well (`inversion.blind_subvol` inlines/crosslines around it, same step as the crop), with the *BLIND run* regularisation → export as SEG-Y (`…_blind_from_opendtect.sgy`).
4. **Final:** the same with the `…_all` background over the whole crop → export (`…_final_from_opendtect.sgy`).
5. Run notebook 04 again for part B (QC), then continue with 05.

Notebook 01 also writes LAS files (AI, PHIE, VSH, NET, VS, VPVS, EI) and `opendtect_mathematics_formulas.txt` (porosity, Vp/Vs and net-sand formulas) for displaying the results as OpendTect attributes.
