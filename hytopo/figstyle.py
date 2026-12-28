"""Matplotlib core from the local nature-figure house style, v2.8.1."""

import os
import matplotlib.pyplot as plt

try:
    from audit_panel_alignment import require_matplotlib_panel_alignment
except ImportError:
    require_matplotlib_panel_alignment = None
# --------------------------------------------------------------- geometry ---
MM = 1.0 / 25.4
COL_SINGLE = 89 * MM  # single column
COL_MID = 120 * MM
COL_DOUBLE = 183 * MM  # full page width

# Compact internal gutters for multi-panel plates.  These are spacing in axes
# units, as used by matplotlib GridSpec (not outer page margins).  Start here
# and only widen a gutter when the actual tick/axis labels need the clearance.
COMPACT_WSPACE = 0.22
COMPACT_HSPACE = 0.28
COMPACT_IMAGE_WSPACE = 0.08
COMPACT_IMAGE_HSPACE = 0.12

# ---------------------------------------------------------------- palette ---
# Muted, low-saturation families.  Deliberately not maximally separated hues:
# the figure should read as one object, not as a colour wheel.
SERIES = [
    "#C0524A",  # terracotta  - signal / first series
    "#3B6E9E",  # steel blue  - second series
    "#6FA287",
]  # sage        - third series
SERIES_TINT = ["#E8C4BE", "#BDD3E6", "#CFE3D6"]
SERIES_MARKER = ["o", "s", "^"]
SERIES_LS = ["-", "-", "--"]

NEUTRAL = {"light": "#CFCECE", "mid": "#767676", "dark": "#4D4D4D"}
INK = "#000000"  # house ink is pure black, not a soft grey
INK_SOFT = "#3A3A3A"  # only for secondary in-panel annotations
ACCENT = {"gold": "#D9B36A", "violet": "#9A4D8E", "teal": "#42949E"}

# element colours for 2-D structural formulae and molecule schematics
ELEM_COLOR = {
    "C": "#3A3A3A",
    "H": "#B0B0B0",
    "O": "#C62828",
    "N": "#1565C0",
    "S": "#C79100",
}
ELEM_DOT = {"C": 3.0, "H": 1.2, "O": 26.0, "N": 24.0, "S": 34.0}
ELEM_FONT = {"C": 4.6, "H": 4.2, "O": 5.0, "N": 5.0, "S": 5.2}

from matplotlib.colors import LinearSegmentedColormap as _LSC

CMAP_SEQ = _LSC.from_list(
    "house_seq", ["#FFFFFF", "#DCE9F2", "#9FC3DC", "#5C8FB8", "#2E5F8A", "#183C5A"]
)
CMAP_SEQ2 = _LSC.from_list(
    "house_seq2", ["#FFFFFF", "#E4EFE6", "#B7D6BC", "#7DB491", "#4A8A6A", "#27543F"]
)
CMAP_DIV = _LSC.from_list(
    "house_div", ["#3B6E9E", "#9FC3DC", "#F2F2F2", "#E0A79F", "#C0524A"]
)
CMAP_LOG = _LSC.from_list(
    "house_log", ["#FFFFFF", "#DCE9F2", "#9FC3DC", "#5C8FB8", "#2E5F8A", "#183C5A"]
)


# ------------------------------------------------------------------ style ---
def set_style(font_size: float = 8.4, axes_linewidth: float = 0.9) -> None:
    """Install the house rcParams.  Call once before building the figure."""
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica", "Liberation Sans"],
            "svg.fonttype": "none",  # keep text editable in SVG
            "pdf.fonttype": 42,  # editable TrueType in PDF
            "ps.fonttype": 42,
            "font.size": font_size,
            "axes.labelsize": font_size,
            "axes.labelcolor": INK,
            "text.color": INK,
            "axes.titlesize": font_size,
            "xtick.labelsize": font_size - 0.5,
            "ytick.labelsize": font_size - 0.5,
            "legend.fontsize": font_size - 0.5,
            # --- rule 1: closed four-sided frame, black ---
            "axes.spines.right": True,
            "axes.spines.top": True,
            "axes.spines.left": True,
            "axes.spines.bottom": True,
            "axes.edgecolor": INK,
            "axes.linewidth": axes_linewidth,
            # --- rule 2: ticks on the left and bottom only ---
            "xtick.top": False,
            "ytick.right": False,
            "xtick.direction": "out",
            "ytick.direction": "out",
            "xtick.major.width": axes_linewidth,
            "ytick.major.width": axes_linewidth,
            "xtick.major.size": 3.0,
            "ytick.major.size": 2.4,
            "xtick.major.pad": 4.6,
            "ytick.major.pad": 4.6,
            "xtick.minor.visible": False,
            "ytick.minor.visible": False,
            # --- rule 3: black ink everywhere ---
            "xtick.color": INK,
            "ytick.color": INK,
            "legend.frameon": False,
            "legend.handlelength": 1.4,
            "legend.handletextpad": 0.4,
            "legend.labelspacing": 0.25,
            "legend.borderpad": 0.1,
            "legend.columnspacing": 0.8,
            "lines.linewidth": 1.3,
            "lines.markersize": 2.6,
            "axes.grid": False,
            # Internal multi-panel gutters: compact by default.  Outer margins stay
            # in the GridSpec/subplot left/right/top/bottom parameters.
            "figure.subplot.wspace": COMPACT_WSPACE,
            "figure.subplot.hspace": COMPACT_HSPACE,
            "figure.dpi": 150,
            "savefig.bbox": "tight",
            "savefig.pad_inches": 0.02,
        }
    )


def boxed(ax, which: str = "both") -> None:
    """Draw the full four-sided frame but tick only the left and bottom axes."""
    for sp in ax.spines.values():
        sp.set_visible(True)
        sp.set_edgecolor(INK)
    ax.tick_params(
        axis="both",
        which="both",
        top=False,
        right=False,
        labeltop=False,
        labelright=False,
        direction="out",
    )
    if which == "y":
        ax.tick_params(axis="x", which="both", bottom=False, labelbottom=False)


def add_panel_label(ax, label, x=0.0, y=1.0, dx=-4.5, dy=2.5, fontsize=8, color=INK):
    """Bold panel letter anchored to the plot-area corner (not the figure)."""
    from matplotlib.transforms import ScaledTranslation

    off = ScaledTranslation(dx / 72, dy / 72, ax.figure.dpi_scale_trans)
    ax.text(
        x,
        y,
        label,
        transform=ax.transAxes + off,
        fontsize=fontsize,
        fontweight="bold",
        color=color,
        ha="left",
        va="bottom",
    )


def save_figure(fig, path, formats=("svg", "pdf", "png"), dpi=600, alignment_kw=None):
    """Run the blocking multi-panel alignment gate, then export.

    Pass ``alignment_kw={}`` for a multi-panel figure; pass ``None`` (default)
    for a single-panel figure, where the gate reports NOT APPLICABLE.
    """
    base = path[:-4] if path.endswith((".svg", ".pdf", ".png")) else path
    os.makedirs(os.path.dirname(base) or ".", exist_ok=True)
    if alignment_kw is None and len(fig.axes)>1 and all(a.get_label()!='<colorbar>' for a in fig.axes):
        alignment_kw={}
    if alignment_kw is not None and require_matplotlib_panel_alignment:
        require_matplotlib_panel_alignment(
            fig,
            json_out=base + ".alignment.json",
            overlay_svg=base + ".alignment.svg",
            tolerance_pt=1.5,
            gutter_tolerance_pt=1.5,
            strict=True,
            **alignment_kw,
        )
    for f in formats:
        kw = {}
        if f in ("png", "tif", "tiff"):
            kw["dpi"] = dpi
        fig.savefig(f"{base}.{f}", **kw)
    return base
