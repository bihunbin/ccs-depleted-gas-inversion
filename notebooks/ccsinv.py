"""
ccsinv.py — helper functions for the ccs-depleted-gas-inversion workflow
(post-stack seismic inversion of near and far angle stacks -> porosity, net sand
from Vp/Vs -> static CO2 storage capacity and time-lapse monitorability).

Author : Muhammad Bintang Sakti F. (Teknik Geofisika ITS), 2026
Licence: GPL-3.0-or-later (contains logic adapted from wtie, GPL-3.0)

Code base this module builds on (cite these in the abstract/paper):
  * PyLops  — Ravasi & Vasconcelos (2020), SoftwareX 11:100361,
              doi:10.1016/j.softx.2019.100361 ; github.com/PyLops/pylops
              Post-stack modelling/inversion follow the PyLops tutorial
              "Post-stack inversion" and Ravasi's Transform-2021 notebook
              github.com/PyLops/pylops_transform2021 (Poststack.ipynb).
  * segyio  — Equinor, github.com/equinor/segyio (SEG-Y I/O)
  * lasio   — github.com/kinverarity1/lasio (LAS I/O)
  * bruges  — Agile Scientific, github.com/agilescientific/bruges
              (Ricker wavelet, constant phase rotation)
  * wtie    — Tschannen, Ghanim & Ettrich (2022), Computers & Geosciences,
              doi:10.1016/j.cageo.2022.105120 ; github.com/dlseis/dlseis_well_tie
              (Poseidon Boreas-1 / Torosa-1 reference data + loader conventions)
  * wmPlugins ex_poststack_inversion.py — W. Mogg, github.com/waynegm/OpendTect-Plugins
              (same PyLops call used inside OpendTect via External Attribute)
  * CoolProp — Bell et al. (2014), Ind. Eng. Chem. Res. 53(6):2498-2508,
              doi:10.1021/ie4033999 (Span & Wagner CO2 EOS)
  * Storage equations — Goodman et al. (2011) IJGGC 5:952-965,
              doi:10.1016/j.ijggc.2011.03.010 (DOE/NETL, as in CO2-SCREEN);
              depleted gas: Akai et al. (2021) Energies 14(13):3978.
Libs   : numpy, scipy, pandas, matplotlib, segyio, lasio, pylops, bruges, CoolProp

Conventions
-----------
* Seismic cubes are numpy arrays shaped (n_inline, n_xline, n_time) in float32.
* Time axis `t` is two-way time in milliseconds (ms).
* Acoustic impedance (AI) unit: (m/s)*(g/cc).  log-AI = natural log of that.
* Synthetic modelling uses the PyLops operator  d = (w/2) * D[ln AI]  so that
  well tie, scaling and inversion are all consistent with each other.
"""
from __future__ import annotations

import json
import math
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import signal
from scipy.interpolate import griddata

# --------------------------------------------------------------------------
# 0. Small utilities
# --------------------------------------------------------------------------

def mem_gb(*shape, bytes_per=4):
    """Memory (GB) of an array with this shape (float32 by default)."""
    return float(np.prod(shape)) * bytes_per / 1024**3


def save_json(obj, path):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as f:
        json.dump(obj, f, indent=2, default=float)


def load_json(path):
    with open(path) as f:
        return json.load(f)


def corr(a, b):
    """Pearson correlation ignoring NaNs."""
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    ok = np.isfinite(a) & np.isfinite(b)
    if ok.sum() < 3:
        return np.nan
    return float(np.corrcoef(a[ok], b[ok])[0, 1])


# --------------------------------------------------------------------------
# 1. Well logs (LAS) and petrophysics
# --------------------------------------------------------------------------

DEFAULT_CURVE_MAP = {
    "DT":   ["DT", "DTC", "DTCO", "DT24", "AC", "SONIC", "DTP", "BATC"],
    "RHOB": ["RHOB", "RHOZ", "DEN", "ZDEN", "RHO"],
    "GR":   ["GR", "GRC", "SGR", "CGR", "GR_EDTC", "ECGR", "GRD", "GRARC"],
    "NPHI": ["NPHI", "TNPH", "NPOR", "CNC", "NPHI_LS", "TNP", "HTNP"],
    "RT":   ["RT", "RD", "LLD", "ILD", "RDEP", "AT90", "RLA5"],
    "DTS":  ["DTS", "DTSM", "DTSH", "DTSD", "DT_S", "DTSHEAR"],
}


def read_las(path, curve_map=None, null_values=(-999.25, -999.0, -9999.0)):
    """Read a LAS file and return a DataFrame with standard column names.

    Returns DataFrame indexed by DEPTH (m, as stored in the LAS) with any of
    DT, RHOB, GR, NPHI, RT found. Also returns a dict of units.
    """
    import lasio

    curve_map = curve_map or DEFAULT_CURVE_MAP
    las = lasio.read(str(path))
    df = las.df()
    df.index.name = "DEPTH"
    units = {c.mnemonic.upper(): (c.unit or "").upper() for c in las.curves}
    out = pd.DataFrame(index=df.index)
    found_units = {}
    upper_cols = {c.upper(): c for c in df.columns}
    for std, aliases in curve_map.items():
        for a in aliases:
            if a.upper() in upper_cols:
                col = upper_cols[a.upper()]
                out[std] = df[col].astype(float)
                found_units[std] = units.get(a.upper(), "")
                break
    out = out.replace(list(null_values), np.nan)
    # depth unit
    dunit = (las.curves[0].unit or "").upper()
    if dunit in ("F", "FT", "FEET", "FOOT"):
        out.index = out.index * 0.3048
        warnings.warn(f"{Path(path).name}: depth converted from ft to m")
    out = out.sort_index()
    return out, found_units


def dt_to_vp(dt, unit=""):
    """Sonic slowness -> P velocity (m/s). Handles us/ft and us/m."""
    dt = np.asarray(dt, float)
    unit = (unit or "").upper().replace(" ", "")
    if "US/M" in unit or "USEC/M" in unit:
        return 1e6 / dt
    if "US/F" in unit or "USEC/F" in unit or unit in ("", "US"):
        med = np.nanmedian(dt)
        if unit == "" and med > 180:  # probably us/m
            return 1e6 / dt
        return 304800.0 / dt
    raise ValueError(f"Unknown DT unit {unit}")


def density_porosity(rhob, rho_ma=2.65, rho_fl=1.0):
    phi = (rho_ma - np.asarray(rhob, float)) / (rho_ma - rho_fl)
    return np.clip(phi, 0.0, 0.45)


def vsh_from_gr(gr, gr_clean=None, gr_shale=None):
    gr = np.asarray(gr, float)
    gr_clean = np.nanpercentile(gr, 5) if gr_clean is None else gr_clean
    gr_shale = np.nanpercentile(gr, 95) if gr_shale is None else gr_shale
    return np.clip((gr - gr_clean) / (gr_shale - gr_clean), 0, 1)


def add_elastic_logs(df, dt_unit="", rho_ma=2.65, rho_fl=1.0,
                     gr_clean=None, gr_shale=None):
    """Add VP (m/s), AI ((m/s)*(g/cc)), PHID (v/v) and VSH (v/v)."""
    df = df.copy()
    if "DT" in df:
        df["VP"] = dt_to_vp(df["DT"], dt_unit)
    if "VP" in df and "RHOB" in df:
        df["AI"] = df["VP"] * df["RHOB"]
    if "RHOB" in df:
        df["PHID"] = density_porosity(df["RHOB"], rho_ma, rho_fl)
    if "GR" in df:
        df["VSH"] = vsh_from_gr(df["GR"], gr_clean, gr_shale)
    return df


def fit_ai_porosity(ai, phi, kind="linear"):
    """Fit porosity = f(AI).  kind = 'linear' (phi = a + b*AI) or 'log'
    (phi = a + b*ln AI). Returns dict with coefficients, r and rmse."""
    ai = np.asarray(ai, float)
    phi = np.asarray(phi, float)
    ok = np.isfinite(ai) & np.isfinite(phi)
    x = ai[ok] if kind == "linear" else np.log(ai[ok])
    b, a = np.polyfit(x, phi[ok], 1)
    pred = a + b * x
    r = corr(x, phi[ok])
    rmse = float(np.sqrt(np.mean((pred - phi[ok]) ** 2)))
    return {"kind": kind, "a": float(a), "b": float(b), "r": r, "rmse": rmse,
            "n": int(ok.sum())}


def ai_sand_cutoff(ai, is_sand, n_grid=200):
    """AI threshold that best separates net sand (is_sand=True, e.g. VSH <
    cutoff) from non-net at the wells (maximises balanced accuracy).
    Returns dict(cutoff, sand_below, balanced_accuracy)."""
    ai = np.asarray(ai, float); s = np.asarray(is_sand, bool)
    ok = np.isfinite(ai)
    ai, s = ai[ok], s[ok]
    best = {"balanced_accuracy": 0}
    for c in np.quantile(ai, np.linspace(0.02, 0.98, n_grid)):
        for below in (True, False):
            pred = ai < c if below else ai > c
            tpr = np.mean(pred[s]) if s.any() else 0
            tnr = np.mean(~pred[~s]) if (~s).any() else 0
            ba = 0.5 * (tpr + tnr)
            if ba > best["balanced_accuracy"]:
                best = {"cutoff": float(c), "sand_below": bool(below),
                        "balanced_accuracy": float(ba)}
    return best


def apply_ai_porosity(ai, fit, clip=(0.0, 0.40)):
    x = ai if fit["kind"] == "linear" else np.log(ai)
    return np.clip(fit["a"] + fit["b"] * x, *clip)


# --------------------------------------------------------------------------
# 2. Time–depth and depth->time log conversion
# --------------------------------------------------------------------------

def td_from_checkshot(path):
    """Checkshot ASCII with two columns: MD (m) and TWT (ms). '#' = comment."""
    arr = np.loadtxt(path, comments="#")
    md, twt = arr[:, 0], arr[:, 1]
    order = np.argsort(md)
    return md[order], twt[order]


def td_from_sonic(depth, vp, anchor_depth, anchor_twt):
    """Integrate sonic velocity to get TWT(depth), anchored at one marker
    (e.g. top reservoir depth & its seismic horizon time at the well)."""
    depth = np.asarray(depth, float)
    vp = pd.Series(vp).interpolate(limit_direction="both").to_numpy()
    dz = np.diff(depth, prepend=depth[0])
    owt_s = np.cumsum(dz / vp)            # one-way time (s)
    twt = 2000.0 * owt_s                  # ms
    twt_anchor = np.interp(anchor_depth, depth, twt)
    return depth, twt - twt_anchor + anchor_twt


def log_to_time(depth, values, td_depth, td_twt, t_axis, how="mean"):
    """Convert a depth log to regular TWT sampling (t_axis, ms) by averaging
    all depth samples that fall into each time bin (anti-aliasing)."""
    depth = np.asarray(depth, float)
    values = np.asarray(values, float)
    twt = np.interp(depth, td_depth, td_twt, left=np.nan, right=np.nan)
    dt = t_axis[1] - t_axis[0]
    edges = np.concatenate([t_axis - dt / 2, [t_axis[-1] + dt / 2]])
    ok = np.isfinite(twt) & np.isfinite(values)
    idx = np.digitize(twt[ok], edges) - 1
    out = np.full(len(t_axis), np.nan)
    v = values[ok]
    for i in range(len(t_axis)):
        m = idx == i
        if m.any():
            out[i] = np.mean(v[m]) if how == "mean" else np.median(v[m])
    # fill small gaps
    s = pd.Series(out).interpolate(limit=3, limit_area="inside")
    return s.to_numpy()


# --------------------------------------------------------------------------
# 3. SEG-Y and horizons
# --------------------------------------------------------------------------

def read_segy_cube(path, iline=189, xline=193, tmin=None, tmax=None):
    """Read a post-stack 3D SEG-Y (as exported from OpendTect) into memory.

    Returns dict: data (nil, nxl, nt) float32, ilines, xlines, t (ms), dt (ms),
    cdpx/cdpy (nil, nxl) coordinates (scaled), and the coordinate scalar.
    """
    import segyio

    with segyio.open(str(path), "r", iline=iline, xline=xline) as f:
        f.mmap()
        t = np.asarray(f.samples, float)
        ilines = np.asarray(f.ilines)
        xlines = np.asarray(f.xlines)
        nil, nxl, nt = len(ilines), len(xlines), len(t)
        i0 = 0 if tmin is None else int(np.searchsorted(t, tmin))
        i1 = nt if tmax is None else int(np.searchsorted(t, tmax, side="right"))
        gb = mem_gb(nil, nxl, i1 - i0)
        if gb > 2.0:
            warnings.warn(f"Cube needs {gb:.1f} GB in RAM. With 8 GB RAM, crop "
                          "the inline/xline range or time window first.")
        data = np.zeros((nil, nxl, i1 - i0), dtype=np.float32)
        for k, il in enumerate(ilines):
            data[k] = f.iline[il][:, i0:i1]
        sc = f.attributes(segyio.TraceField.SourceGroupScalar)[:]
        cx = f.attributes(segyio.TraceField.CDP_X)[:].astype(float)
        cy = f.attributes(segyio.TraceField.CDP_Y)[:].astype(float)
    scal = np.where(sc < 0, -1.0 / sc, np.where(sc > 0, sc, 1.0))
    cx = (cx * scal).reshape(nil, nxl)
    cy = (cy * scal).reshape(nil, nxl)
    return {"data": data, "ilines": ilines, "xlines": xlines, "t": t[i0:i1],
            "dt": float(t[1] - t[0]), "cdpx": cx, "cdpy": cy}


def write_segy_cube(path, data, ilines, xlines, t, cdpx=None, cdpy=None,
                    coord_scalar=-100):
    """Write a 3D cube (nil, nxl, nt) to SEG-Y rev1 (IEEE float, inline 189,
    xline 193, CDP X/Y 181/185) — ready for OpendTect SEG-Y import."""
    import segyio

    nil, nxl, nt = data.shape
    spec = segyio.spec()
    spec.iline, spec.xline = 189, 193
    spec.format = 5
    spec.sorting = segyio.TraceSortingFormat.INLINE_SORTING
    spec.samples = np.asarray(t, float)
    spec.ilines = np.asarray(ilines, int)
    spec.xlines = np.asarray(xlines, int)
    dt_us = int(round((t[1] - t[0]) * 1000))
    fac = -coord_scalar if coord_scalar < 0 else 1.0 / coord_scalar
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with segyio.create(str(path), spec) as f:
        tr = 0
        for i, il in enumerate(ilines):
            for j, xl in enumerate(xlines):
                h = {
                    segyio.TraceField.INLINE_3D: int(il),
                    segyio.TraceField.CROSSLINE_3D: int(xl),
                    segyio.TraceField.TRACE_SAMPLE_INTERVAL: dt_us,
                    segyio.TraceField.TRACE_SAMPLE_COUNT: nt,
                    segyio.TraceField.DelayRecordingTime: int(round(t[0])),
                    segyio.TraceField.SourceGroupScalar: int(coord_scalar),
                }
                if cdpx is not None:
                    h[segyio.TraceField.CDP_X] = int(round(cdpx[i, j] * fac))
                    h[segyio.TraceField.CDP_Y] = int(round(cdpy[i, j] * fac))
                f.header[tr] = h
                f.trace[tr] = np.asarray(data[i, j], np.float32)
                tr += 1
        f.bin.update(hdt=dt_us, hns=nt, format=5)


def write_wavelet_ascii(path, w, dt_ms, scale=1.0):
    """Single-column ASCII wavelet for OpendTect 'Import Wavelet (ASCII)'
    (set the sample rate dt_ms in the import dialog). If you invert the
    UNSCALED seismic inside OpendTect (wmPlugins PyLops external attribute),
    pass scale = seismic->synthetic scalar so the wavelet is w/scale."""
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    np.savetxt(path, np.asarray(w, float) / scale, fmt="%.8e",
               header=f"wavelet  dt={dt_ms} ms  n={len(w)}  (centre sample = t0)",
               comments="! ")


def read_horizon(path, ilines, xlines, cols=("il", "xl", "z"), skiprows=0,
                 fill=True, survey=None):
    """Read an ASCII horizon exported from OpendTect and grid it onto
    (ilines, xlines); Z = TWT in ms. Accepts either inline/crossline/Z or
    X/Y/Z exports: X/Y are converted to inline/crossline with the survey
    transform (`survey` = read_od_survey(...) or survey_from_segy(...); if None,
    the survey named in the project config is used) and averaged onto the nearest grid node. Missing nodes are filled by
    linear (then nearest) interpolation if fill=True."""
    df = pd.read_csv(path, sep=r"\s+|,|;", engine="python", header=None,
                     comment="#", skiprows=skiprows)
    df = df.iloc[:, :3].apply(pd.to_numeric, errors="coerce").dropna()
    df.columns = list(cols)
    ilines = np.asarray(ilines); xlines = np.asarray(xlines)
    a, b, z = (df[c].to_numpy(float) for c in cols)
    if np.nanmedian(np.abs(a)) > 1e5 or np.nanmedian(np.abs(b)) > 1e5:   # X/Y map coordinates
        if survey is None:
            import config as _C
            survey = load_survey(_C)
            if survey is None:
                raise ValueError("horizon has X/Y coordinates but no survey geometry is available: "
                                 "set survey.opendtect_survey or survey.from_segy in the config")
        a, b = xy_to_ic(survey, a, b)
        print(f"read_horizon: X/Y export converted to inline/crossline (inline {np.nanmin(a):.0f}-{np.nanmax(a):.0f}, "
              f"crossline {np.nanmin(b):.0f}-{np.nanmax(b):.0f})")
    dil = float(ilines[1] - ilines[0]) if len(ilines) > 1 else 1.0
    dxl = float(xlines[1] - xlines[0]) if len(xlines) > 1 else 1.0
    ii = np.rint((a - ilines[0]) / dil).astype(int)
    jj = np.rint((b - xlines[0]) / dxl).astype(int)
    ok = (ii >= 0) & (ii < len(ilines)) & (jj >= 0) & (jj < len(xlines)) & np.isfinite(z)
    ok &= (np.abs(a - (ilines[0] + ii * dil)) <= 0.5 * abs(dil)) & (np.abs(b - (xlines[0] + jj * dxl)) <= 0.5 * abs(dxl))
    if not ok.any():
        raise ValueError(f"no horizon point falls inside the grid (inline {ilines[0]}-{ilines[-1]}, crossline "
                         f"{xlines[0]}-{xlines[-1]}); file has inline {np.nanmin(a):.0f}-{np.nanmax(a):.0f}, "
                         f"crossline {np.nanmin(b):.0f}-{np.nanmax(b):.0f}")
    sums = np.zeros((len(ilines), len(xlines))); cnt = np.zeros_like(sums)
    np.add.at(sums, (ii[ok], jj[ok]), z[ok]); np.add.at(cnt, (ii[ok], jj[ok]), 1)
    grid = np.where(cnt > 0, sums / np.maximum(cnt, 1), np.nan)
    print(f"read_horizon: {ok.sum():,} points on the grid, {100 * np.isfinite(grid).mean():.1f}% of nodes picked"
          + (", gaps interpolated" if fill and np.isnan(grid).any() else ""))
    if fill and np.isnan(grid).any():
        I, J = np.meshgrid(np.arange(len(ilines)), np.arange(len(xlines)),
                           indexing="ij")
        known = np.isfinite(grid)
        pts = np.c_[I[known], J[known]]
        g = griddata(pts, grid[known], (I, J), method="linear")
        g2 = griddata(pts, grid[known], (I, J), method="nearest")
        grid = np.where(np.isfinite(g), g, g2)
    return grid


# --------------------------------------------------------------------------
# 4. Wavelets, synthetics and well tie
# --------------------------------------------------------------------------

def ricker(f_hz, dt_ms, length_ms=200):
    """Zero-phase Ricker wavelet via bruges.filters.ricker (Agile Scientific).
    Returns (w, t_ms)."""
    from bruges.filters import ricker as _ricker
    w, t = _ricker(length_ms / 1000.0, dt_ms / 1000.0, f_hz)
    return np.asarray(w, float), np.asarray(t, float) * 1000.0


def statistical_wavelet(traces, dt_ms, length_ms=160, taper=True):
    """Zero-phase statistical wavelet from the average amplitude spectrum of
    seismic traces (2D array n_traces x nt) around the target window
    (same idea as the statistical wavelet in the Transform-2021 PyLops tutorial
    and in OpendTect's wavelet extraction). Returns (w, t_ms), max|w| = 1."""
    traces = np.atleast_2d(traces)
    nt = traces.shape[1]
    win = signal.windows.tukey(nt, 0.2) if taper else np.ones(nt)
    nfft = int(2 ** np.ceil(np.log2(nt * 2)))
    amp = np.mean(np.abs(np.fft.rfft(traces * win, nfft, axis=1)), axis=0)
    w = np.fft.fftshift(np.fft.irfft(amp, nfft))
    nw = int(round(length_ms / dt_ms)) // 2 * 2 + 1
    c = nfft // 2
    w = w[c - nw // 2: c + nw // 2 + 1]
    w = w * signal.windows.hann(nw)
    w = w / np.max(np.abs(w))
    tw = (np.arange(nw) - nw // 2) * dt_ms
    return w, tw


def rotate_phase(w, deg):
    """Constant phase rotation (degrees) via bruges.filters.rotate_phase:
    A = w cos(phi) - H[w] sin(phi)."""
    from bruges.filters import rotate_phase as _rot
    return np.asarray(_rot(np.asarray(w, float), deg, degrees=True), float)


def amplitude_spectrum(x, dt_ms):
    nfft = int(2 ** np.ceil(np.log2(len(x) * 4)))
    f = np.fft.rfftfreq(nfft, dt_ms / 1000.0)
    a = np.abs(np.fft.rfft(x, nfft))
    return f, a / a.max()


def pylops_synthetic(ai_t, wav):
    """Synthetic trace from AI in time using the SAME operator as inversion."""
    from pylops.avo.poststack import PoststackLinearModelling

    m = np.log(np.asarray(ai_t, float))
    op = PoststackLinearModelling(wav / 2, nt0=len(m))
    return op @ m


def well_tie_scan(ai_t, seis_t, wav, shifts_samples=range(-10, 11),
                  phases=range(-180, 181, 15)):
    """Grid-search bulk time shift (samples) and constant phase (deg) that
    maximise correlation between synthetic and seismic at the well.
    NaNs in ai_t are ignored (only the logged interval is used)."""
    ok = np.isfinite(ai_t)
    ai_f = pd.Series(ai_t).interpolate(limit_direction="both").to_numpy()
    best = {"corr": -2}
    for ph in phases:
        w = rotate_phase(wav, ph)
        syn = pylops_synthetic(ai_f, w)
        for s in shifts_samples:
            syn_s = np.roll(syn, s)
            m = ok & np.roll(ok, s)
            m[:abs(s) + 3] = False
            m[-abs(s) - 3:] = False
            c = corr(syn_s[m], seis_t[m])
            if c > best["corr"]:
                best = {"corr": c, "shift_samples": int(s), "phase_deg": int(ph)}
    return best


def amplitude_scale(syn, seis, mask=None):
    """Scalar that maps seismic amplitudes to synthetic (reflectivity) units."""
    mask = np.isfinite(syn) & np.isfinite(seis) if mask is None else mask
    return float(np.std(syn[mask]) / np.std(seis[mask]))


# --------------------------------------------------------------------------
# 5. Low-frequency (background) model
# --------------------------------------------------------------------------

def lowpass(x, dt_ms, f_cut_hz, order=4):
    """Zero-phase Butterworth low-pass of a (NaN-filled) trace."""
    x = pd.Series(np.asarray(x, float)).interpolate(limit_direction="both")
    b, a = signal.butter(order, f_cut_hz / (0.5 * 1000.0 / dt_ms))
    return signal.filtfilt(b, a, x.to_numpy())


def _strat_coord(t, top, base, tmin, tmax):
    """Map time samples to (zone, u) with zones 0=above top, 1=between,
    2=below base and u in [0,1] = proportional position inside the zone."""
    t = np.asarray(t, float)
    zone = np.where(t < top, 0, np.where(t <= base, 1, 2))
    u = np.where(zone == 0, (t - tmin) / max(top - tmin, 1e-6),
        np.where(zone == 1, (t - top) / max(base - top, 1e-6),
                 (t - base) / max(tmax - base, 1e-6)))
    return zone, np.clip(u, 0, 1)


def build_lfm(wells_t, top, base, t, ilines, xlines, f_cut_hz=8.0, power=2.0,
              il_spacing=1.0, xl_spacing=1.0, exclude=()):
    """Horizon-guided low-frequency log-AI model by inverse-distance weighting.

    wells_t : dict name -> dict(il, xl, ai_t) with ai_t on the cube time axis.
    top, base : horizon grids (nil, nxl) in ms bounding the target interval.
    Each well log is low-passed, mapped to stratigraphic coordinates
    (proportional slicing in 3 zones) and interpolated laterally.
    Returns log-AI cube (nil, nxl, nt) float32.
    """
    dt = t[1] - t[0]
    tmin, tmax = t[0], t[-1]
    nu = 201
    ugrid = np.linspace(0, 1, nu)
    wl = []
    for name, w in wells_t.items():
        if name in exclude:
            continue
        i = int(np.argmin(np.abs(ilines - w["il"])))
        j = int(np.argmin(np.abs(xlines - w["xl"])))
        lai = lowpass(np.log(w["ai_t"]), dt, f_cut_hz)
        zone, u = _strat_coord(t, top[i, j], base[i, j], tmin, tmax)
        prof = np.zeros((3, nu))
        for z in range(3):
            m = zone == z
            if m.sum() >= 2:
                prof[z] = np.interp(ugrid, u[m], lai[m])
            else:  # zone missing at this well -> use nearest value
                prof[z] = lai[0] if z == 0 else lai[-1]
        wl.append((i, j, prof))
    if not wl:
        raise ValueError("No wells for LFM")
    nil, nxl, nt = len(ilines), len(xlines), len(t)
    lfm = np.zeros((nil, nxl, nt), dtype=np.float32)
    I = np.arange(nil)[:, None]
    J = np.arange(nxl)[None, :]
    wsum = np.zeros((nil, nxl))
    weights = []
    for (i, j, _) in wl:
        d = np.hypot((I - i) * il_spacing, (J - j) * xl_spacing)
        wgt = 1.0 / np.maximum(d, 0.5) ** power
        weights.append(wgt)
        wsum += wgt
    for a in range(nil):
        for b in range(nxl):
            zone, u = _strat_coord(t, top[a, b], base[a, b], tmin, tmax)
            ui = np.rint(u * (nu - 1)).astype(int)
            val = np.zeros(nt)
            for k, (_, _, prof) in enumerate(wl):
                val += weights[k][a, b] * prof[zone, ui]
            lfm[a, b] = val / wsum[a, b]
    return lfm


# --------------------------------------------------------------------------
# 6. Post-stack inversion (PyLops), chunked by inline for 8 GB RAM
# --------------------------------------------------------------------------

def invert_inline(seis2d, wav, lfm2d, epsR=1.0, epsI=None, iter_lim=150):
    """Model-based post-stack inversion of one inline.

    seis2d : (nxl, nt) scaled seismic;  lfm2d : (nxl, nt) background log-AI.
    Spatial (Laplacian) regularisation epsR links neighbouring traces.
    Returns AI (nxl, nt) and data residual (nxl, nt).
    """
    from pylops.avo.poststack import PoststackInversion

    d = np.asarray(seis2d, float).T          # (nt, nxl)
    m0 = np.asarray(lfm2d, float).T
    minv, res = PoststackInversion(d, wav / 2, m0=m0, explicit=False,
                                   simultaneous=True, epsR=epsR, epsI=epsI,
                                   **dict(iter_lim=iter_lim, damp=1e-4))
    return np.exp(minv.T).astype(np.float32), res.T.astype(np.float32)


def invert_cube(seis, wav, lfm, scale=1.0, epsR=1.0, epsI=None,
                iter_lim=150, verbose=True):
    """Invert a whole cube inline by inline (memory friendly)."""
    nil = seis.shape[0]
    ai = np.zeros_like(seis, dtype=np.float32)
    res = np.zeros_like(seis, dtype=np.float32)
    for k in range(nil):
        ai[k], res[k] = invert_inline(seis[k] * scale, wav, lfm[k],
                                      epsR=epsR, epsI=epsI, iter_lim=iter_lim)
        if verbose and (k % max(1, nil // 10) == 0 or k == nil - 1):
            print(f"  inline {k+1}/{nil} done")
    return ai, res


def relative_inversion_inline(seis2d, wav, epsR=1.0, iter_lim=150):
    """Band-limited (relative) inversion: same operator, zero background."""
    from pylops.avo.poststack import PoststackInversion

    d = np.asarray(seis2d, float).T
    minv, _ = PoststackInversion(d, wav / 2, m0=np.zeros_like(d),
                                 explicit=False, simultaneous=True, epsR=epsR,
                                 **dict(iter_lim=iter_lim, damp=1e-4))
    return minv.T.astype(np.float32)  # relative log-AI


# --------------------------------------------------------------------------
# 7. CO2 properties and storage capacity
# --------------------------------------------------------------------------

def co2_density(p_mpa, t_c):
    """CO2 density (kg/m3) from CoolProp (Span–Wagner EOS)."""
    try:
        import CoolProp.CoolProp as CP
        return float(CP.PropsSI("D", "P", p_mpa * 1e6, "T", t_c + 273.15, "CO2"))
    except Exception as e:  # pragma: no cover
        warnings.warn(f"CoolProp not available ({e}); give rho_co2 manually")
        return np.nan


def triangular_from_p(p10, p50, p90, n, rng):
    """Sample a triangular distribution using low/mode/high = p10/p50/p90.
    (Simple and transparent; documented in the abstract as an assumption.)"""
    lo, mode, hi = sorted([p10, p50, p90])[0], p50, sorted([p10, p50, p90])[2]
    return rng.triangular(lo, mode, hi, n)


def summarize_mc(x, label="CO2 capacity (Mt)"):
    """P90/P50/P10 in the 'exceedance' convention (P90 = low case)."""
    x = np.asarray(x)
    return pd.Series({
        "P90 (low)": np.percentile(x, 10),
        "P50 (mid)": np.percentile(x, 50),
        "P10 (high)": np.percentile(x, 90),
        "Mean": np.mean(x),
    }, name=label)


def spearman_sensitivity(inputs: dict, output):
    """Rank correlation between each Monte Carlo input and the output."""
    from scipy.stats import spearmanr

    return pd.Series({k: spearmanr(v, output)[0] for k, v in inputs.items()}
                     ).sort_values(key=np.abs, ascending=False)



# --------------------------------------------------------------------------
# 7b. Reference REAL data: Poseidon Boreas-1 & Torosa-1 shipped with wtie
#     (Tschannen et al., 2022; data CC-BY 4.0 Geoscience Australia /
#      ConocoPhillips, spliced logs courtesy Occam Technology).
#     Loader conventions (curves, units, TD tables) follow
#     wtie/utils/datasets/tutorial.py.
# --------------------------------------------------------------------------

def load_wtie_poseidon_well(folder, well="boreas1"):
    """Return dict(logs=DataFrame[MD index; DT,RHOB,GR,NPHI,RT,VP,AI],
    td=(md, twt_ms), seis=(t_ms, trace), name)."""
    import lasio, segyio
    folder = Path(folder) / well
    if well == "boreas1":
        df = lasio.read(folder / "Boreas1Decim.las").df()
        logs = pd.DataFrame({"DT": df["DTCO"], "RHOB": df["RHOB"],
                             "GR": df["ECGR"], "NPHI": df["TNPH"] / 100.0,
                             "RT": df["RD"]})
        td = pd.read_csv(folder / "Boreas1_vel.txt", header=None, sep=r"\s+",
                         skiprows=[0, 1], usecols=range(1, 7),
                         names=("md", "tvdss", "owt", "md2", "tvdss2", "owt2"))
        md = np.r_[td["md"].to_numpy(), td["md2"].to_numpy()]
        twt = 2000.0 * np.r_[td["owt"].to_numpy(), td["owt2"].to_numpy()]
        sgy = folder / "Boreas1_seismic_alongwell_0_0.sgy"
        name = "Boreas-1"
    elif well == "torosa1":
        df = lasio.read(folder / "Torosa1Decim.LAS").df()
        logs = pd.DataFrame({"DT": df["BATC"], "RHOB": df["RHOZ"],
                             "GR": df["GR"], "NPHI": df["HTNP"] / 100.0,
                             "RT": df["RD"]})
        tz = lasio.read(folder / "Torosa1_TZV_DEPTH_CS_CALIBRATED_LOGS.LAS").df()
        tz = tz.dropna(subset=["TIME"])
        md, twt = tz.index.to_numpy(float), tz["TIME"].to_numpy(float)
        sgy = folder / "Torosa1_seismic_alongwell_0_0.sgy"
        name = "Torosa-1"
    else:
        raise ValueError(well)
    o = np.argsort(md)
    md, twt = md[o], twt[o]
    logs.index.name = "DEPTH"
    logs = add_elastic_logs(logs, dt_unit="US/F")
    with segyio.open(str(sgy), "r", ignore_geometry=True) as f:
        t = np.asarray(f.samples, float)
        tr = np.asarray(f.trace[0], float)
    return {"name": name, "logs": logs, "td": (md, twt), "seis": (t, tr)}

# --------------------------------------------------------------------------
# 8. Demo data generator (synthetic Poseidon-like tilted block)
# --------------------------------------------------------------------------

def make_demo_data(outdir, seed=7):
    """Create a small synthetic dataset that mimics the real inputs:
    SEG-Y full stack, 3 LAS wells, checkshots and top/base horizons.
    Lets every notebook run end-to-end before the real data is plugged in."""
    import lasio
    rng = np.random.default_rng(seed)
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    ilines = np.arange(1000, 1060)
    xlines = np.arange(2000, 2080)
    dt = 4.0
    t = np.arange(1700, 2500 + dt, dt)
    nil, nxl, nt = len(ilines), len(xlines), len(t)
    I, J = np.meshgrid(np.arange(nil), np.arange(nxl), indexing="ij")

    # Horizons: tilted fault block with a normal fault at xline index 52
    top = 2000 + 0.8 * J + 0.3 * I + 6 * np.sin(I / 9.0)
    top = np.where(J > 52, top + 35, top)
    thick = 150 + 25 * np.cos(J / 15.0) - 0.2 * I
    base = top + thick

    # Porosity field inside reservoir (lateral trend + layering)
    phi_lat = 0.13 + 0.04 * np.sin(I / 12.0) * np.cos(J / 17.0) - 0.0004 * J
    ai = np.zeros((nil, nxl, nt))
    phi = np.zeros((nil, nxl, nt))
    vsh = np.zeros((nil, nxl, nt))
    trend = 9500 + 3.0 * (t - t[0])  # compaction trend (shale)
    layer_noise = signal.filtfilt(np.ones(3) / 3, 1, rng.normal(0, 1, nt))
    for a in range(nil):
        for b in range(nxl):
            inres = (t >= top[a, b]) & (t <= base[a, b])
            u = np.clip((t - top[a, b]) / thick[a, b], 0, 1)
            # sand/shale cycles inside reservoir
            sandy = inres & (np.sin(2 * np.pi * 3.2 * u + 0.3 * a / nil) > -0.35)
            p = np.where(sandy, phi_lat[a, b] + 0.02 * layer_noise, 0.04)
            v = np.where(sandy, 0.15, 0.85)
            ai_sand = 15200 - 32000 * p
            ai_shale = trend + 1800
            ai[a, b] = np.where(sandy, ai_sand, ai_shale) + 150 * layer_noise
            phi[a, b] = np.where(inres, p, 0.05)
            vsh[a, b] = np.where(inres, v, 0.9)
    ai = signal.filtfilt(np.ones(2) / 2, 1, ai, axis=2)

    # Seismic: 25 Hz Ricker rotated +20 deg, arbitrary amplitude, noise
    w, _ = ricker(25, dt, 160)
    w = rotate_phase(w, 20)
    from pylops.avo.poststack import PoststackLinearModelling
    op = PoststackLinearModelling(w / 2, nt0=nt, spatdims=(nil, nxl))
    seis = (op @ np.log(ai).transpose(2, 0, 1)).transpose(1, 2, 0)
    seis = seis + rng.normal(0, 0.12 * seis.std(), seis.shape)
    seis = (seis * 8000).astype(np.float32)

    # Far stack (added 22 Nov): Vp/Vs 1.60 (sand) / 1.85 (shale), EI(36 deg)
    # reflectivity, 20 Hz Ricker +10 deg, different arbitrary amplitude
    rho_c = np.where(vsh < 0.5, 2.65 * (1 - phi) + 1.0 * phi, 2.52)
    vp_c = ai / rho_c
    vpvs_c = np.where(vsh < 0.5, 1.60 + 0.6 * (phi - 0.12), 1.85) + 0.02 * layer_noise
    vs_c = vp_c / vpvs_c
    kk = float(np.mean((vs_c / vp_c) ** 2))
    eif = ei_log(vp_c, vs_c, rho_c, 36.0, kk, vp_c.mean(), vs_c.mean(), rho_c.mean())
    wf, _ = ricker(20, dt, 160)
    wf = rotate_phase(wf, 10)
    opf = PoststackLinearModelling(wf / 2, nt0=nt, spatdims=(nil, nxl))
    far = (opf @ np.log(eif).transpose(2, 0, 1)).transpose(1, 2, 0)
    far = far + rng.normal(0, 0.15 * far.std(), far.shape)
    far = (far * 5000).astype(np.float32)

    x0, y0, bin_il, bin_xl = 450000.0, 8450000.0, 25.0, 12.5
    cdpx = x0 + J * bin_xl
    cdpy = y0 + I * bin_il
    write_segy_cube(outdir / "demo_fullstack.sgy", seis, ilines, xlines, t,
                    cdpx, cdpy)
    write_segy_cube(outdir / "demo_farstack.sgy", far, ilines, xlines, t,
                    cdpx, cdpy)
    np.save(outdir / "demo_true_ai.npy", ai.astype(np.float32))
    np.save(outdir / "demo_true_phi.npy", phi.astype(np.float32))
    np.save(outdir / "demo_true_eif.npy", eif.astype(np.float32))
    np.save(outdir / "demo_true_vpvs.npy", vpvs_c.astype(np.float32))


    for name, hz in (("top", top), ("base", base)):
        df = pd.DataFrame({"il": I.ravel() + ilines[0],
                           "xl": J.ravel() + xlines[0], "z": hz.ravel()})
        df.to_csv(outdir / f"demo_hz_{name}.txt", sep=" ", index=False,
                  header=False, float_format="%.2f")

    # Wells: convert time logs to depth with a velocity model
    wells = {"DEMO-1": (15, 20), "DEMO-2": (40, 35), "DEMO-3": (25, 65),
             "DEMO-4": (50, 12)}
    meta = {}
    for name, (a, b) in wells.items():
        p = phi[a, b]
        rho = np.where(vsh[a, b] < 0.5, 2.65 * (1 - p) + 1.0 * p, 2.52)
        rho = rho + rng.normal(0, 0.01, nt)
        vp = ai[a, b] / rho
        # depth of first sample: 1700 ms TWT ~ 2400 m (arbitrary)
        z = 2400 + np.concatenate([[0], np.cumsum(vp[1:] * dt / 2000.0)])
        dz = 0.1524
        zz = np.arange(z[0], z[-1], dz)
        DT = 304800.0 / np.interp(zz, z, vp)
        RHOB = np.interp(zz, z, rho)
        GR = np.interp(zz, z, 30 + 100 * vsh[a, b]) + rng.normal(0, 4, len(zz))
        NPHI = np.interp(zz, z, p + 0.25 * vsh[a, b])
        DTS = 304800.0 / np.interp(zz, z, vp / vpvs_c[a, b])
        las = lasio.LASFile()
        las.well.WELL = name
        las.append_curve("DEPT", zz, unit="M")
        las.append_curve("DT", DT, unit="US/F")
        las.append_curve("RHOB", RHOB, unit="G/C3")
        las.append_curve("GR", GR, unit="GAPI")
        las.append_curve("NPHI", NPHI, unit="V/V")
        las.append_curve("DTS", DTS, unit="US/F")
        las.write(str(outdir / f"{name}.las"), version=2.0)
        cs = np.c_[z[::10], t[::10]]
        np.savetxt(outdir / f"{name}_checkshot.txt", cs, fmt="%.2f",
                   header="MD_m TWT_ms")
        meta[name] = {"il": int(ilines[a]), "xl": int(xlines[b])}
    save_json({"wells": meta, "true_wavelet_phase_deg": 20,
               "bin_il_m": bin_il, "bin_xl_m": bin_xl},
              outdir / "demo_meta.json")
    return meta


# --------------------------------------------------------------------------
# 9. Plot style (dataviz rules: one-hue sequential, blue-red diverging with
#    neutral midpoint, fixed categorical order, recessive grid)
# --------------------------------------------------------------------------
CAT = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300",
       "#6250d6", "#e34948"]
INK, INK2, MUTED, GRID = "#0b0b0b", "#52514e", "#898781", "#e1e0d9"
CMAP_SEIS = "RdBu_r"      # diverging: blue <-> red, neutral at zero
CMAP_PHI = "Blues"        # sequential magnitude (porosity, Vsh)
CMAP_AI = "Oranges"       # second sequential context (impedance)


def set_style():
    import matplotlib as mpl
    from cycler import cycler
    mpl.rcParams.update({
        "figure.dpi": 110, "savefig.dpi": 300, "font.size": 9,
        "font.family": "sans-serif",
        "axes.prop_cycle": cycler(color=CAT),
        "axes.edgecolor": "#c3c2b7", "axes.labelcolor": INK2,
        "axes.titlecolor": INK, "axes.titlesize": 10,
        "xtick.color": MUTED, "ytick.color": MUTED,
        "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
        "lines.linewidth": 1.6, "legend.frameon": False,
        "figure.facecolor": "white", "axes.facecolor": "#fcfcfb",
    })


def shift_nan(x, s):
    """Shift a 1-D array by s samples (positive = later), filling with NaN
    (no wrap-around, unlike np.roll)."""
    x = np.asarray(x, float)
    out = np.full_like(x, np.nan)
    if s > 0:
        out[s:] = x[:-s]
    elif s < 0:
        out[:s] = x[-s:]
    else:
        out[:] = x
    return out


# ==========================================================================
# v2 (22 Nov 2026) — helpers for the OpendTect-inversion route on Poseidon
# ==========================================================================

# --- OpendTect survey geometry ---------------------------------------------

def read_od_survey(path):
    """Parse an OpendTect .survey file: inline/crossline ranges, Z range and
    the BinID->XY affine transform (X = x0 + xi*inl + xc*crl, same for Y)."""
    txt = Path(path).read_text(errors="ignore")
    def grab(key):
        m = [l for l in txt.splitlines() if l.startswith(key)]
        return m[0].split(":", 1)[1].strip().split("`") if m else None
    il = list(map(float, grab("In-line range")))
    xl = list(map(float, grab("Cross-line range")))
    z = grab("Z range")
    cx = list(map(float, grab("Coord-X-BinID")))
    cy = list(map(float, grab("Coord-Y-BinID")))
    return {"il_range": il, "xl_range": xl, "z_range": z, "cx": cx, "cy": cy,
            "il_spacing_m": float(np.hypot(cx[1], cy[1])),
            "xl_spacing_m": float(np.hypot(cx[2], cy[2]))}


def ic_to_xy(sv, il, xl):
    il = np.asarray(il, float); xl = np.asarray(xl, float)
    x = sv["cx"][0] + sv["cx"][1] * il + sv["cx"][2] * xl
    y = sv["cy"][0] + sv["cy"][1] * il + sv["cy"][2] * xl
    return x, y


def xy_to_ic(sv, x, y):
    A = np.array([[sv["cx"][1], sv["cx"][2]], [sv["cy"][1], sv["cy"][2]]])
    il, xl = np.linalg.solve(A, np.vstack([np.atleast_1d(x) - sv["cx"][0],
                                           np.atleast_1d(y) - sv["cy"][0]]))
    return il, xl


def read_od_well_track(path):
    """OpendTect .well file -> DataFrame(x, y, z_tvdss, md). Returns None if
    the file holds no track."""
    parts = Path(path).read_text(errors="ignore").split("!")
    rows = []
    for p in parts[2:]:
        for line in p.strip().splitlines():
            v = line.split()
            if len(v) == 4:
                try:
                    rows.append(list(map(float, v)))
                except ValueError:
                    pass
    if not rows:
        return None
    return pd.DataFrame(rows, columns=["x", "y", "z", "md"])


def well_ic_at_md(track_path, sv, md):
    """Inline/crossline of a well at a given MD (default: reservoir level)."""
    tr = read_od_well_track(track_path)
    if tr is None or len(tr) < 2:
        txt = Path(track_path).read_text(errors="ignore")
        import re
        m = re.search(r"Surface coordinate: \(([\d.]+),([\d.]+)\)", txt)
        x, y = float(m.group(1)), float(m.group(2))
    else:
        x = np.interp(md, tr["md"], tr["x"]); y = np.interp(md, tr["md"], tr["y"])
    il, xl = xy_to_ic(sv, x, y)
    return float(il[0]), float(xl[0]), float(x), float(y)


def survey_from_segy(path, iline=189, xline=193, max_traces=50000):
    """Inline/crossline <-> X/Y transform fitted (least squares) to the CDP X/Y
    trace headers of a 3D SEG-Y, returned in the same form as read_od_survey.
    Use it when you have no OpendTect project: any SEG-Y with inline, crossline
    and CDP X/Y in its trace headers is enough."""
    import segyio
    with segyio.open(str(path), "r", iline=iline, xline=xline) as f:
        n = f.tracecount; step = max(1, n // max_traces)
        il = f.attributes(iline)[::step].astype(float)
        xl = f.attributes(xline)[::step].astype(float)
        sc = f.attributes(segyio.TraceField.SourceGroupScalar)[::step].astype(float)
        cx = f.attributes(segyio.TraceField.CDP_X)[::step].astype(float)
        cy = f.attributes(segyio.TraceField.CDP_Y)[::step].astype(float)
        ilines, xlines = np.asarray(f.ilines, float), np.asarray(f.xlines, float)
        t = np.asarray(f.samples, float)
    scal = np.where(sc < 0, -1.0 / np.where(sc == 0, 1, sc), np.where(sc > 0, sc, 1.0))
    x, y = cx * scal, cy * scal
    A = np.c_[np.ones_like(il), il, xl]
    if np.ptp(x) == 0 and np.ptp(y) == 0:
        raise ValueError(f"{path}: CDP X/Y headers are empty; export the SEG-Y with coordinates or use an OpendTect survey")
    bx = np.linalg.lstsq(A, x, rcond=None)[0]; by = np.linalg.lstsq(A, y, rcond=None)[0]
    res = float(np.sqrt(np.mean((A @ bx - x) ** 2 + (A @ by - y) ** 2)))
    if res > 5.0:
        warnings.warn(f"survey_from_segy: inline/crossline -> X/Y fit residual {res:.1f} m; check the header bytes")
    return {"il_range": [ilines.min(), ilines.max(), float(np.median(np.diff(ilines))) if len(ilines) > 1 else 1.0],
            "xl_range": [xlines.min(), xlines.max(), float(np.median(np.diff(xlines))) if len(xlines) > 1 else 1.0],
            "z_range": [t[0], t[-1], t[1] - t[0]], "cx": list(map(float, bx)), "cy": list(map(float, by)),
            "il_spacing_m": float(np.hypot(bx[1], by[1])), "xl_spacing_m": float(np.hypot(bx[2], by[2])),
            "fit_residual_m": res}


def load_survey(C):
    """Survey geometry named in the project config: an OpendTect .survey file,
    else the trace headers of the main SEG-Y (survey.from_segy), else None."""
    if getattr(C, "OD_SURVEY", None):
        return read_od_survey(C.OD_SURVEY)
    if getattr(C, "SURVEY_FROM_SEGY", False) and Path(C.SEISMIC_SEGY).exists():
        return survey_from_segy(C.SEISMIC_SEGY, C.SEGY_ILINE_BYTE, C.SEGY_XLINE_BYTE)
    return None


def well_position(w, sv=None, md=None):
    """(inline, crossline, X, Y) of a well, from whichever location the config
    gives: il/xl directly, x/y map coordinates (needs survey geometry), or an
    OpendTect .well file (position along the track at `md`)."""
    if w.get("il") is not None and w.get("xl") is not None:
        il, xl = float(w["il"]), float(w["xl"])
        x, y = (ic_to_xy(sv, il, xl) if sv is not None else (np.nan, np.nan))
        return il, xl, float(x), float(y)
    if w.get("x") is not None and w.get("y") is not None:
        if sv is None:
            raise ValueError(f"well {w.get('name', '')}: x/y given but no survey geometry (set survey.from_segy: true "
                             "or survey.opendtect_survey in the config)")
        il, xl = xy_to_ic(sv, w["x"], w["y"])
        return float(il[0]), float(xl[0]), float(w["x"]), float(w["y"])
    if w.get("wellfile"):
        if sv is None:
            raise ValueError("an OpendTect .well location needs survey.opendtect_survey (or survey.from_segy) in the config")
        return well_ic_at_md(w["wellfile"], sv, md if md is not None else 0.0)
    raise ValueError(f"well {w.get('name', '')}: give location.il/xl, location.x/y or location.opendtect_well")


def read_checkshot(path, fmt="2col"):
    """Time-depth pairs -> (MD m, TWT ms). fmt = '2col' (MD, TWT ms; '#' comments)
    or 'occam' (Occam/Geoscience Australia: MD, TVDSS, one-way time in s)."""
    fmt = (fmt or "2col").lower()
    if fmt in ("2col", "md_twt", "md_twt_ms"):
        return td_from_checkshot(path)
    if fmt == "occam":
        return read_occam_checkshot(path)
    raise ValueError(f"unknown checkshot format {fmt!r}: use '2col' or 'occam'")


def read_tops(path, col="md"):
    """Well tops -> {well_key: {marker: MD (or TVDSS)}}. Accepts the OpendTect
    project's WellTopsFromWellReports.xlsx (well, formation, MD, TVDSS) or a CSV
    with columns well, marker, md and optionally tvdss (header names are not
    case sensitive). well_key = wkey(well name)."""
    p = Path(path)
    if p.suffix.lower() in (".xlsx", ".xls"):
        return read_tops_xlsx(p, col=col)
    t = pd.read_csv(p, sep=None, engine="python", comment="#")
    low = {c.lower().strip(): c for c in t.columns}
    need = {"well": ("well", "well_name", "uwi"), "marker": ("marker", "formation", "fm", "top", "name"),
            "md": ("md", "md_m", "depth", "depth_md"), "tvdss": ("tvdss", "tvdss_m", "tvd_ss")}
    cols = {k: next((low[a] for a in al if a in low), None) for k, al in need.items()}
    if cols["well"] is None or cols["marker"] is None or cols["md"] is None:
        cols.update(zip(("well", "marker", "md", "tvdss"), list(t.columns) + [None] * 4))
    if cols.get(col) is None:
        return {}
    out = {}
    for _, r in t.dropna(subset=[cols["well"], cols[col]]).iterrows():
        out.setdefault(wkey(str(r[cols["well"]])), {})[str(r[cols["marker"]]).strip()] = float(r[cols[col]])
    return out


# --- Occam/Geoscience Australia inputs ------------------------------------

def read_occam_checkshot(path):
    """Occam checkshot txt: header lines, then 'MD  TVDSS  OWT(s)' (one or two
    triplets per line). Returns md (m RT) and TWT (ms, relative to SRD=MSL)."""
    vals = []
    for line in Path(path).read_text(errors="ignore").splitlines():
        v = line.replace(",", " ").split()
        try:
            f = list(map(float, v))
        except ValueError:
            continue
        for k in range(0, len(f) - 2, 3):
            vals.append(f[k:k + 3])
    a = np.unique(np.array(vals), axis=0)
    a = a[np.argsort(a[:, 0])]
    md, owt = a[:, 0], a[:, 2]
    keep = np.r_[True, np.diff(md) > 0]
    return md[keep], 2000.0 * owt[keep]


def read_tops_xlsx(path, col="md"):
    """WellTopsFromWellReports.xlsx -> {well_key: {formation: MD (or TVDSS)}}
    where well_key is lower-case without spaces/hyphens (e.g. 'poseidon1')."""
    t = pd.read_excel(path, header=0).iloc[:, :4]
    t.columns = ["well", "fm", "md", "tvdss"]
    out = {}
    for _, r in t.dropna(subset=["well", col]).iterrows():
        k = str(r["well"]).lower().replace(" ", "").replace("-", "").replace("_", "")
        out.setdefault(k, {})[str(r["fm"]).strip()] = float(r[col])
    return out


def wkey(name):
    return name.lower().replace(" ", "").replace("-", "").replace("_", "")


def td_checkshot_plus_sonic(md_cs, twt_cs, depth, vp):
    """Time-depth: checkshot where available, sonic integration (anchored to
    the deepest checkshot) below it. Returns (md, twt_ms) on the log depths."""
    depth = np.asarray(depth, float)
    vp = pd.Series(np.asarray(vp, float)).interpolate(limit_direction="both").to_numpy()
    twt = np.interp(depth, md_cs, twt_cs, left=np.nan, right=np.nan)
    below = depth > md_cs[-1]
    if below.any() and np.isfinite(vp[below]).any():
        dz = np.diff(depth[below], prepend=md_cs[-1])
        twt[below] = twt_cs[-1] + 2000.0 * np.cumsum(dz / vp[below])
    above = depth < md_cs[0]
    if above.any():
        twt[above] = np.interp(depth[above], md_cs, twt_cs)  # clamp
    return depth, twt


def gardner_fit(vp, rho):
    """Fit rho = a * Vp^b (Gardner-type, Gardner et al., 1974) on wells that
    have density, to build a pseudo-density where RHOB is missing."""
    vp = np.asarray(vp, float); rho = np.asarray(rho, float)
    ok = np.isfinite(vp) & np.isfinite(rho) & (vp > 0) & (rho > 0)
    b, ln_a = np.polyfit(np.log(vp[ok]), np.log(rho[ok]), 1)
    pred = np.exp(ln_a) * vp[ok] ** b
    return {"a": float(np.exp(ln_a)), "b": float(b),
            "r": corr(np.log(vp[ok]), np.log(rho[ok])),
            "rmse": float(np.sqrt(np.mean((pred - rho[ok]) ** 2))), "n": int(ok.sum())}


def phie_density_neutron(phid, phin):
    """Effective porosity from density & neutron porosity. Gas crossover
    (PHIN < PHID): root-mean-square average; otherwise arithmetic mean
    (standard quick-look, e.g. Asquith & Krygowski, 2004, AAPG Methods 16)."""
    d = np.asarray(phid, float); n = np.asarray(phin, float)
    gas = n < d
    phi = np.where(gas, np.sqrt((d ** 2 + n ** 2) / 2.0), (d + n) / 2.0)
    phi = np.where(np.isfinite(n), phi, d)
    return np.clip(phi, 0, 0.4)


# --- OpendTect wavelet & External Attribute emulation -----------------------

def read_od_wavelet(path):
    """OpendTect .wvlt (header up to the first '!', then samples, then '!')."""
    lines = Path(path).read_text(errors="ignore").splitlines()
    hdr, vals, bang = {}, [], 0
    for l in lines:
        if l.strip() == "!":
            bang += 1
            continue
        if bang == 1 and ":" in l:
            k, v = l.split(":", 1); hdr[k.strip()] = v.strip()
        elif bang >= 2 or (bang == 1 and ":" not in l):
            try:
                vals.append(float(l))
            except ValueError:
                pass
    w = np.array(vals)
    dt = float(hdr.get("Sample Rate", 4))
    i0 = int(hdr.get("Index First Sample", -(len(w) // 2)))
    return w, (np.arange(len(w)) + i0) * dt, dt


def write_od_wavelet(path, w, dt_ms, name="scaled"):
    """Write a wavelet in OpendTect .wvlt text layout (same 9-line header the
    wmPlugins script skips). Import it in OpendTect via Manage Wavelets >
    Import, or copy it into <project>/Seismics and register it there."""
    n = len(w)
    txt = ["dTect V7.0.10", "Wavelet file", pd.Timestamp.utcnow().strftime("%Y-%m-%dT%H:%M:%SZ"),
           "!", f"Length: {n}", f"Index First Sample: {-(n // 2)}",
           "Sample Rate.Unit: ms", f"Sample Rate: {dt_ms:g}", "!"]
    txt += [f"{v:.7g}" for v in w] + ["!"]
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text("\n".join(txt) + "\n")


def externalattrib_inversion_trace(seis_trace, wav, logai_background, epsI):
    """EXACT call of wmPlugins bin/python/wmpy/PyLops/ex_poststack_inversion.py
    (W. Mogg, GPL-3.0) for one trace: 1-D, explicit, epsI damping.
    Returns log-AI (the script's 'Impedance' output) and the residual."""
    from pylops.avo.poststack import PoststackInversion
    minv, res = PoststackInversion(np.asarray(seis_trace, float), wav / 2,
                                   m0=np.asarray(logai_background, float),
                                   explicit=True, simultaneous=False, epsI=epsI)
    return minv, res


def emulate_opendtect_inversion(cube, wav, lfm_logai, reg_pct=1.0):
    """Run the wmPlugins External Attribute on a whole cube exactly as
    OpendTect would (epsI = reg% * max of the FIRST trace). DEMO/testing only;
    on Poseidon the inversion is run inside OpendTect."""
    nil, nxl, nt = cube.shape
    epsI = reg_pct / 100.0 * np.max(cube[0, 0])
    out = np.zeros_like(cube, dtype=np.float32)
    for i in range(nil):
        for j in range(nxl):
            out[i, j] = externalattrib_inversion_trace(cube[i, j], wav, lfm_logai[i, j], epsI)[0]
    return out  # log-AI, like the OpendTect output 'Impedance'


# --- horizons --------------------------------------------------------------

def write_horizon_ascii(path, ilines, xlines, grid, step=1):
    """Write inline crossline Z(ms) for OpendTect horizon import (ASCII 3D)."""
    I, J = np.meshgrid(ilines, xlines, indexing="ij")
    df = pd.DataFrame({"il": I.ravel(), "xl": J.ravel(), "z": np.asarray(grid).ravel()})
    df = df[np.isfinite(df["z"])]
    if step > 1:
        df = df[(df["il"] % step == 0) & (df["xl"] % step == 0)]
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep=" ", index=False, header=False, float_format="%.2f")


def idw_grid(points_il, points_xl, values, ilines, xlines, power=2.0,
             il_spacing=1.0, xl_spacing=1.0):
    """Inverse-distance-weighted map of well values onto the (il, xl) grid."""
    I, J = np.meshgrid(ilines, xlines, indexing="ij")
    num = np.zeros(I.shape); den = np.zeros(I.shape)
    for a, b, v in zip(points_il, points_xl, values):
        d = np.hypot((I - a) * il_spacing, (J - b) * xl_spacing)
        w = 1.0 / np.maximum(d, 1.0) ** power
        num += w * v; den += w
    return num / den


# --- figures ---------------------------------------------------------------

def add_scalebar_north(ax, length_m=5000, loc=(0.06, 0.06), color="#0b0b0b"):
    """Scale bar + north arrow for maps plotted in projected metres."""
    x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim()
    sx = x0 + loc[0] * (x1 - x0); sy = y0 + loc[1] * (y1 - y0)
    ax.plot([sx, sx + length_m], [sy, sy], color=color, lw=3, solid_capstyle="butt")
    ax.text(sx + length_m / 2, sy + 0.02 * (y1 - y0), f"{length_m/1000:g} km",
            ha="center", va="bottom", fontsize=8, color=color)
    nx = x0 + 0.93 * (x1 - x0); ny = y0 + 0.86 * (y1 - y0)
    ax.annotate("N", xy=(nx, ny + 0.08 * (y1 - y0)), xytext=(nx, ny),
                ha="center", va="center", fontsize=9, color=color,
                arrowprops=dict(arrowstyle="-|>", color=color, lw=1.5))


def qc_gate(out_dir, name, value, target, passed, note=""):
    """Record a QC gate (PASS/WARN) in outputs/<mode>/qc_gates.json."""
    p = Path(out_dir) / "qc_gates.json"
    d = load_json(p) if p.exists() else {}
    d[name] = {"value": value, "target": target,
               "status": "PASS" if passed else "WARN", "note": note}
    save_json(d, p)
    print(f"[{'PASS' if passed else 'WARN'}] {name}: {value} (target {target}) {note}")


# --------------------------------------------------------------------------
# 11. Angle-stack rock physics (added 22 Nov 2026, far-stack EI route)
#     EI  : Connolly (1999) elastic impedance, normalised as in Whitcombe (2002)
#     EEI : Whitcombe, Connolly, Reagan & Redshaw (2002) extended elastic impedance
# --------------------------------------------------------------------------

def ei_log(vp, vs, rho, theta_deg, K, vp0, vs0, rho0):
    """Normalised elastic impedance EI(theta) (Connolly 1999; Whitcombe 2002).
    EI(0) = AI. Reflectivity at angle theta ~ 0.5 * d ln EI, so the wmPlugins
    post-stack script inverts a partial stack for ln EI exactly as for ln AI."""
    t = np.radians(theta_deg)
    a = 1 + np.tan(t) ** 2
    b = -8 * K * np.sin(t) ** 2
    c = 1 - 4 * K * np.sin(t) ** 2
    vp, vs, rho = (np.asarray(x, float) for x in (vp, vs, rho))
    return vp0 * rho0 * (vp / vp0) ** a * (vs / vs0) ** b * (rho / rho0) ** c


def eei_log(vp, vs, rho, chi_deg, K, vp0, vs0, rho0):
    """Extended elastic impedance EEI(chi) (Whitcombe et al., 2002)."""
    x = np.radians(chi_deg)
    p = np.cos(x) + np.sin(x)
    q = -8 * K * np.sin(x)
    r = np.cos(x) - 4 * K * np.sin(x)
    vp, vs, rho = (np.asarray(x_, float) for x_ in (vp, vs, rho))
    return vp0 * rho0 * (vp / vp0) ** p * (vs / vs0) ** q * (rho / rho0) ** r


def chi_scan(vp, vs, rho, targets: dict, K, vp0, vs0, rho0, chis=range(-90, 91, 1)):
    """Correlation of ln EEI(chi) with each target log (e.g. VSH, PHIE)."""
    rows = []
    for chi in chis:
        e = np.log(eei_log(vp, vs, rho, chi, K, vp0, vs0, rho0))
        rows.append({"chi": chi, **{f"r_{k}": corr(e, v) for k, v in targets.items()}})
    return pd.DataFrame(rows).set_index("chi")


def fit_vpvs_from_ai_ei(ai, ei):
    """ln(Vp/Vs) = c0*ln AI + c1*ln EI + c2, fitted at the wells. With EI at a
    far angle this is close to an identity, so two post-stack inversions
    (near -> AI, far -> EI) give Vp/Vs without a pre-stack inversion."""
    ai, ei = np.asarray(ai, float), np.asarray(ei, float)
    return np.c_[np.log(ai), np.log(ei), np.ones(len(ai))]


def vpvs_regression(ai, ei, vpvs):
    X = fit_vpvs_from_ai_ei(ai, ei)
    y = np.log(np.asarray(vpvs, float))
    ok = np.isfinite(X).all(1) & np.isfinite(y)
    c, *_ = np.linalg.lstsq(X[ok], y[ok], rcond=None)
    pred = X[ok] @ c
    r2 = 1 - np.sum((y[ok] - pred) ** 2) / np.sum((y[ok] - y[ok].mean()) ** 2)
    return {"c0": float(c[0]), "c1": float(c[1]), "c2": float(c[2]), "r2": float(r2), "n": int(ok.sum())}


def apply_vpvs_from_ai_ei(ai, ei, fit):
    return np.exp(fit["c0"] * np.log(ai) + fit["c1"] * np.log(ei) + fit["c2"])


def cutoff_balanced(x, y, n_grid=97):
    """Single cut-off on x that best separates y (bool) by balanced accuracy.
    Returns dict(cutoff, below=True if y is predicted for x <= cutoff, ba)."""
    x = np.asarray(x, float); y = np.asarray(y, bool)
    ok = np.isfinite(x); x, y = x[ok], y[ok]
    best = {"ba": 0.0, "cutoff": np.nan, "below": True}
    if y.all() or (~y).all():
        return best
    for q in np.nanpercentile(x, np.linspace(2, 98, n_grid)):
        for below in (True, False):
            p = (x <= q) if below else (x >= q)
            ba = 0.5 * (p[y].mean() + (~p[~y]).mean())
            if ba > best["ba"]:
                best = {"ba": float(ba), "cutoff": float(q), "below": below}
    return best


def apply_cutoff(x, cut):
    x = np.asarray(x, float)
    return (x <= cut["cutoff"]) if cut["below"] else (x >= cut["cutoff"])


def lowo_balanced_accuracy(x, y, groups):
    """Leave-one-well-out: cut-off fitted on the other wells, scored on the
    held-out well. Returns (mean, {well: ba})."""
    x = np.asarray(x, float); y = np.asarray(y, bool); g = np.asarray(groups)
    out = {}
    for w in pd.unique(g):
        tr, te = (g != w) & np.isfinite(x), (g == w) & np.isfinite(x)
        if te.sum() < 20 or y[te].all() or (~y[te]).all():
            continue
        c = cutoff_balanced(x[tr], y[tr]); p = apply_cutoff(x[te], c)
        out[str(w)] = float(0.5 * (p[y[te]].mean() + (~p[~y[te]]).mean()))
    return (float(np.mean(list(out.values()))) if out else np.nan), out


def rotate_attribute(ai, vpvs, chi_deg, ref):
    """AI–Vp/Vs rotation in standardised log space (the idea behind PEIL/CPEI,
    Avseth et al. 2014): cos(chi)*z(ln AI) + sin(chi)*z(ln Vp/Vs).
    ref = dict(mu_ai, sd_ai, mu_v, sd_v) from the wells."""
    x = np.radians(chi_deg)
    za = (np.log(ai) - ref["mu_ai"]) / ref["sd_ai"]
    zv = (np.log(vpvs) - ref["mu_v"]) / ref["sd_v"]
    return np.cos(x) * za + np.sin(x) * zv


# --------------------------------------------------------------------------
# 12. Fluid substitution for CO2 replacing CH4 (monitorability, notebook 08)
#     Gassmann (1951); brine: Batzle & Wang (1992); CH4, CO2, water: CoolProp
#     (Bell et al., 2014; Span & Wagner 1996 for CO2; Setzmann & Wagner 1991 for CH4)
# --------------------------------------------------------------------------

def gas_props(name, p_mpa, t_c):
    """Density (g/cc) and adiabatic bulk modulus K = rho*c^2 (GPa) from CoolProp."""
    import CoolProp.CoolProp as CP
    p, t = np.asarray(p_mpa, float) * 1e6, np.asarray(t_c, float) + 273.15
    rho = CP.PropsSI("D", "P", p, "T", t, name)
    c = CP.PropsSI("A", "P", p, "T", t, name)
    return rho / 1000.0, rho * c ** 2 / 1e9


def brine_props(p_mpa, t_c, salinity_frac):
    """Brine density (g/cc) and bulk modulus (GPa): Batzle & Wang (1992)
    eqs 27a-b (density) and 29 (salinity correction of velocity); pure-water
    velocity from CoolProp (IAPWS-95). salinity_frac = ppm / 1e6."""
    import CoolProp.CoolProp as CP
    P, T, S = float(p_mpa), float(t_c), float(salinity_frac)
    rw = 1 + 1e-6 * (-80 * T - 3.3 * T ** 2 + 0.00175 * T ** 3 + 489 * P - 2 * T * P + 0.016 * T ** 2 * P
                     - 1.3e-5 * T ** 3 * P - 0.333 * P ** 2 - 0.002 * T * P ** 2)
    rb = rw + S * (0.668 + 0.44 * S + 1e-6 * (300 * P - 2400 * P * S + T * (80 + 3 * T - 3300 * S - 13 * P + 47 * P * S)))
    vw = CP.PropsSI("A", "P", P * 1e6, "T", T + 273.15, "Water")
    vb = (vw + S * (1170 - 9.6 * T + 0.055 * T ** 2 - 8.5e-5 * T ** 3 + 2.6 * P - 0.0029 * T * P - 0.0476 * P ** 2)
          + S ** 1.5 * (780 - 10 * P + 0.16 * P ** 2) - 820 * S ** 2)
    return rb, rb * vb ** 2 / 1e6


def mix_fluid(sw, p_mpa, t_c, salinity_frac, f_co2=0.0, mixing="wood", brie_e=3.0):
    """Pore fluid = brine (sw) + gas phase (CO2 fraction f_co2, rest CH4).
    Gas-phase modulus by Wood, density linear. Brine–gas mixing: 'wood'
    (uniform) or 'brie' (patchy, Brie et al. 1995)."""
    rb, kb = brine_props(p_mpa, t_c, salinity_frac)
    rc, kc = gas_props("CarbonDioxide", p_mpa, t_c)
    rm, km = gas_props("Methane", p_mpa, t_c)
    rg = f_co2 * rc + (1 - f_co2) * rm
    kg = 1.0 / (f_co2 / kc + (1 - f_co2) / km) if 0 < f_co2 < 1 else (kc if f_co2 >= 1 else km)
    rho = sw * rb + (1 - sw) * rg
    if mixing == "brie":
        k = (kb - kg) * sw ** brie_e + kg
    else:
        k = 1.0 / (sw / kb + (1 - sw) / kg)
    return rho, k


def kmin_hill(vsh, k_q=36.6, mu_q=45.0, k_c=21.0, mu_c=7.0):
    """Mineral bulk modulus (GPa), Hill average of quartz and clay
    (moduli from Mavko et al., 2009)."""
    v = np.clip(np.asarray(vsh, float), 0, 1)
    kv = (1 - v) * k_q + v * k_c
    kr = 1.0 / ((1 - v) / k_q + v / k_c)
    return 0.5 * (kv + kr)


def gassmann_substitute(vp, vs, rho, phi, kmin, fluid_from, fluid_to):
    """Gassmann fluid substitution. vp, vs in m/s, rho in g/cc, moduli in GPa.
    fluid_* = (rho_fl, k_fl). Returns vp2, vs2, rho2 and a validity mask
    (0 < Kdry < Kmin)."""
    vp, vs, rho, phi, kmin = (np.asarray(x, float) for x in (vp, vs, rho, phi, kmin))
    r1, k1 = fluid_from; r2, k2 = fluid_to
    mu = rho * (vs / 1000) ** 2
    ks = rho * (vp / 1000) ** 2 - 4 / 3 * mu
    kdry = (ks * (phi * kmin / k1 + 1 - phi) - kmin) / (phi * kmin / k1 + ks / kmin - 1 - phi)
    ok = np.isfinite(kdry) & (kdry > 0) & (kdry < kmin)
    ks2 = kdry + (1 - kdry / kmin) ** 2 / (phi / k2 + (1 - phi) / kmin - kdry / kmin ** 2)
    rho2 = rho + phi * (r2 - r1)
    vp2 = np.sqrt((ks2 + 4 / 3 * mu) / rho2) * 1000
    vs2 = np.sqrt(mu / rho2) * 1000
    return vp2, vs2, rho2, ok


def aki_richards(vp1, vs1, rho1, vp2, vs2, rho2, theta_deg):
    """Aki–Richards (1980) P-P reflection coefficient, interface 1 over 2."""
    t = np.radians(np.asarray(theta_deg, float))
    vp, vs, rho = (vp1 + vp2) / 2, (vs1 + vs2) / 2, (rho1 + rho2) / 2
    dvp, dvs, drho = vp2 - vp1, vs2 - vs1, rho2 - rho1
    k = (vs / vp) ** 2
    return (0.5 * (1 - 4 * k * np.sin(t) ** 2) * drho / rho + 0.5 / np.cos(t) ** 2 * dvp / vp
            - 4 * k * np.sin(t) ** 2 * dvs / vs)
