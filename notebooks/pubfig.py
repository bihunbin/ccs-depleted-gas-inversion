"""pubfig — journal-style figure helpers for the paper figures (notebooks 07 and 08).

Figures are drawn at their printed size (full page width 183 mm = 7.2 in) with 7-8 pt text,
one sans-serif font, thin black frames, outward ticks and no background grid, so nothing is
shrunk when the PNG is placed in the abstract.
"""
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.path import Path
from matplotlib.patches import Rectangle, Polygon
import matplotlib.patheffects as pe

FULL_W = 7.2          # in, full page width (183 mm)
HALF_W = 3.5          # in, one column (89 mm)

# Industry log colours (Techlog / Petrel conventions)
LOG = dict(GR="#1f8a3b", RT="#111111", RHOB="#d62728", NPHI="#1f4fd6", PHIE="#1f77b4", VPVS="#6a3d9a",
           SAND="#f3d36b", SHALE="#9e9e9e", GAS="#ef8a62", NET="#a6611a", PORE="#cfe8ff")
BLIND = "#c62828"      # the one accent colour: the blind well everywhere
INK = "#111111"
GREY = "#6b6b6b"


def setup():
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "FreeSans", "Liberation Sans", "DejaVu Sans"],
        "font.size": 7.5, "axes.labelsize": 7.5, "axes.titlesize": 7.5, "xtick.labelsize": 7, "ytick.labelsize": 7,
        "legend.fontsize": 7, "legend.frameon": False, "legend.handlelength": 1.6,
        "axes.linewidth": 0.6, "axes.edgecolor": INK, "axes.labelcolor": INK, "axes.titlecolor": INK,
        "axes.facecolor": "white", "figure.facecolor": "white", "axes.grid": False,
        "axes.spines.top": True, "axes.spines.right": True, "axes.titlelocation": "left", "axes.titlepad": 3,
        "xtick.direction": "out", "ytick.direction": "out", "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.minor.size": 1.5, "ytick.minor.size": 1.5,
        "xtick.color": INK, "ytick.color": INK, "lines.linewidth": 0.9, "patch.linewidth": 0.6,
        "savefig.dpi": 400, "savefig.bbox": "tight", "savefig.pad_inches": 0.03, "figure.dpi": 110,
        "axes.unicode_minus": True, "mathtext.default": "regular",
        "axes.prop_cycle": mpl.cycler(color=["#1f4fd6", "#d62728", "#1f8a3b", "#e08a00", "#6a3d9a", "#555555"]),
    })


def letter(ax, s, x=-0.02, y=1.02, ha="right", fig=None):
    """Bold lower-case panel letter just outside the top-left corner."""
    ax.text(x, y, s, transform=ax.transAxes, fontsize=9, fontweight="bold", ha=ha, va="bottom", color=INK)


def halo(t, w=2.2):
    t.set_path_effects([pe.withStroke(linewidth=w, foreground="white")])
    return t


def gas_marker():
    """Marker path of the standard gas-well symbol (open circle with eight short rays)."""
    verts, codes = [], []
    circ = Path.unit_circle()
    for v, c in zip(circ.vertices * 0.45, circ.codes):
        verts.append(v); codes.append(c)
    for a in np.deg2rad(np.arange(0, 360, 45)):
        verts += [(0.45 * np.cos(a), 0.45 * np.sin(a)), (np.cos(a), np.sin(a))]; codes += [Path.MOVETO, Path.LINETO]
    return Path(verts, codes)


def gas_well(ax, x, y, ms=7, color=INK, zorder=6, mew=0.9):
    """Standard gas-well symbol: open circle with eight short rays."""
    verts, codes = [], []
    circ = Path.unit_circle()
    for v, c in zip(circ.vertices * 0.45, circ.codes):
        verts.append(v); codes.append(c)
    for a in np.deg2rad(np.arange(0, 360, 45)):
        verts += [(0.45 * np.cos(a), 0.45 * np.sin(a)), (np.cos(a), np.sin(a))]; codes += [Path.MOVETO, Path.LINETO]
    m = Path(verts, codes)
    ax.plot([x], [y], marker=m, ms=ms * 1.6, mfc="white", mec=color, mew=mew, ls="none", zorder=zorder)


def north_arrow(ax, x=0.94, y=0.80, h=0.11, color=INK):
    """Two-tone north arrow in axes fraction."""
    w = h * 0.36
    ax.add_patch(Polygon([[x, y + h], [x - w / 2, y], [x, y + h * 0.28]], closed=True, transform=ax.transAxes, fc=color, ec=color, lw=0.6, zorder=8))
    ax.add_patch(Polygon([[x, y + h], [x + w / 2, y], [x, y + h * 0.28]], closed=True, transform=ax.transAxes, fc="white", ec=color, lw=0.6, zorder=8))
    ax.text(x, y + h + 0.012, "N", transform=ax.transAxes, ha="center", va="bottom", fontsize=8, fontweight="bold", color=color, zorder=8)


def scalebar(ax, length_m, x=0.05, y=0.05, n=2, h=0.012, units_km=True, color=INK, data_scale=1.0):
    """Alternating black/white scale bar; x, y in axes fraction; length in metres of map units / data_scale."""
    x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim()
    L = length_m / data_scale / (x1 - x0)
    for k in range(n):
        ax.add_patch(Rectangle((x + k * L / n, y), L / n, h, transform=ax.transAxes, fc=color if k % 2 == 0 else "white", ec=color, lw=0.6, zorder=8))
    for k in range(n + 1):
        v = length_m * k / n
        lab = f"{v / 1000:g}" if units_km else f"{v:g}"
        halo(ax.text(x + k * L / n, y + h + 0.008, lab + (" km" if (k == n and units_km) else ""), transform=ax.transAxes, ha="center", va="bottom", fontsize=6.5, color=color, zorder=8))


def km_axes(ax, xlabel="Easting (km)", ylabel="Northing (km)"):
    """Show projected metres as km on both axes."""
    f = mpl.ticker.FuncFormatter(lambda v, _: f"{v / 1000:,.0f}")
    ax.xaxis.set_major_formatter(f); ax.yaxis.set_major_formatter(f)
    ax.set_xlabel(xlabel); ax.set_ylabel(ylabel)


def track_header(axh, curves, title=None):
    """Industry log-track header: one row per curve, name above its line/fill sample, scale ends below.
    curves: list of dict(name, lo, hi, color, ls='-', unit='', fill=None)."""
    axh.set_xlim(0, 1); axh.set_ylim(0, len(curves)); axh.set_xticks([]); axh.set_yticks([])
    for k, c in enumerate(curves[::-1]):
        yl = k + 0.42
        if c.get("fill"):
            axh.add_patch(Rectangle((0.05, yl - 0.10), 0.90, 0.20, fc=c["fill"], ec="none"))
        else:
            axh.plot([0.05, 0.95], [yl, yl], color=c["color"], ls=c.get("ls", "-"), lw=1.0)
        axh.text(0.5, yl + 0.16, c["name"] + (f" ({c['unit']})" if c.get("unit") else ""), ha="center", va="bottom", fontsize=5.8, color=INK)
        if c.get("lo") is not None:
            axh.text(0.04, yl - 0.14, f"{c['lo']:g}", ha="left", va="top", fontsize=5.3, color=GREY)
            axh.text(0.96, yl - 0.14, f"{c['hi']:g}", ha="right", va="top", fontsize=5.3, color=GREY)
    if title:
        axh.set_title(title, fontsize=6.5, loc="center", pad=2)


def corr(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    ok = np.isfinite(a) & np.isfinite(b)
    return float(np.corrcoef(a[ok], b[ok])[0, 1]) if ok.sum() > 2 else np.nan
