# data/

Put your own inputs here (or anywhere, with paths in your project file). Nothing in this folder except `reference_poseidon_wtie/` is tracked by git.

| Folder | Contents |
|---|---|
| `demo/` | Synthetic data with known answers, made by notebook 00 (or `python scripts/run_all.py --steps 00`). |
| `reference_poseidon_wtie/` | Two real Poseidon wells (Boreas-1, Torosa-1: logs, time–depth, deviation, seismic trace along the well), redistributed from the wtie repository (Tschannen et al., 2022) under CC BY 4.0; see `LICENSE` there. Used by the validation notebook 06. |
| `seismic/` | Suggested place for SEG-Y crops (for Poseidon: `near_stack_crop.sgy`, `far_stack_crop.sgy` from notebook 00b). |
| `horizons/` | ASCII horizons: `inline crossline TWT_ms` (or `X Y TWT_ms`). |
| `wells/` | LAS files, checkshots (`MD_m TWT_ms`) and a tops CSV (`well, marker, md, tvdss`). |
