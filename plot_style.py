"""Matplotlib style shared by run_amplifier.py and replicate_note.py.

Palette, typography and the outside notes panel follow the house plotting guide:
Arial at 8 pt, inward ticks on all four sides, no grid, mathtext without external LaTeX,
600 dpi PNG plus PDF with editable (Type 42) text, legends and notes outside the axes.
"""
import logging
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

FONT_SIZE = 8.0

COLORS = {
    "primary": "#385C9E",
    "neutral": "#4D4D4D",
    "warm_accent": "#9E403D",
    "cool_accent": "#477A57",
    "purple_accent": "#6B5B95",
    "teal_accent": "#3F7F82",
    "brown_accent": "#7D5C46",
    "grey_accent": "#6F6F6F",
    "highlight": "#EED671",
    "annotation": "#767676",
    "text": "#272727",
    "axes": "#000000",
    "background": "#FFFFFF",
}

HIGHLIGHT_ALPHA = 0.24

MUTED_CLASSIC_COLORS = [
    "#385C9E",
    "#7891B8",
    "#C4CEDD",
    "#F7F7F4",
    "#E2C2BC",
    "#BE7773",
    "#9E403D",
]

MUTED_CLASSIC_CMAP = LinearSegmentedColormap.from_list("muted_classic", MUTED_CLASSIC_COLORS, N=256)

COLOR_CYCLE = [
    COLORS["primary"],
    COLORS["warm_accent"],
    COLORS["cool_accent"],
    COLORS["purple_accent"],
    COLORS["teal_accent"],
    COLORS["brown_accent"],
    COLORS["grey_accent"],
]

LINEWIDTH = {
    "primary": 1.5,
    "secondary": 1.5,
    "reference": 1.5,
}

DASHED = (0, (5, 2))


def configure_plot_style() -> None:
    """Apply the project Matplotlib style without external LaTeX."""
    # fontTools reports Arial's old header timestamps while embedding the font; harmless.
    logging.getLogger("fontTools").setLevel(logging.ERROR)
    plt.rcParams.update(
        {
            "figure.facecolor": COLORS["background"],
            "axes.facecolor": COLORS["background"],
            "axes.edgecolor": COLORS["axes"],
            "axes.labelcolor": COLORS["text"],
            "text.color": COLORS["text"],
            "xtick.color": COLORS["axes"],
            "ytick.color": COLORS["axes"],
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "DejaVu Sans", "sans-serif"],
            "font.size": FONT_SIZE,
            "axes.labelsize": FONT_SIZE,
            "axes.titlesize": FONT_SIZE,
            "xtick.labelsize": FONT_SIZE,
            "ytick.labelsize": FONT_SIZE,
            "legend.fontsize": FONT_SIZE,
            "axes.linewidth": 0.8,
            "axes.prop_cycle": plt.cycler(color=COLOR_CYCLE),
            "axes.spines.top": True,
            "axes.spines.right": True,
            "xtick.top": True,
            "ytick.right": True,
            "xtick.direction": "in",
            "ytick.direction": "in",
            "legend.frameon": False,
            "axes.grid": False,
            "text.usetex": False,
            "mathtext.fontset": "cm",
            "axes.formatter.use_mathtext": True,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "savefig.facecolor": "white",
            "savefig.bbox": "tight",
        }
    )


def create_figure_with_notes(side="right", panel_size=2.0, axes_size=(4.2, 3.24)):
    """Return (fig, ax, notes_ax): the plot axes plus an empty panel to its right
    (side="right") or below it (side="bottom") for the legend, comments and fit results.
    The canvas grows by panel_size inches, so the data box keeps its normal size."""
    width, height = axes_size
    if side == "right":
        fig = plt.figure(figsize=(width + panel_size, height), constrained_layout=True)
        ax, notes_ax = fig.subplots(1, 2, width_ratios=[width, panel_size])
    elif side == "bottom":
        fig = plt.figure(figsize=(width, height + panel_size), constrained_layout=True)
        ax, notes_ax = fig.subplots(2, 1, height_ratios=[height, panel_size])
    else:
        raise ValueError("side must be 'right' or 'bottom'")
    notes_ax.axis("off")
    return fig, ax, notes_ax


def create_panels(n_panels, axes_size=(2.6, 2.2), panel_size=1.9, side="right", n_rows=1):
    """Several data panels plus one shared legend-and-notes panel, to the right of the whole
    grid (side="right") or below it (side="bottom"). Returns (fig, axes, notes_ax), with
    axes a flat list in reading order."""
    width, height = axes_size
    n_cols = int(np.ceil(n_panels/n_rows))
    if side == "right":
        fig = plt.figure(figsize=(n_cols*width + panel_size, n_rows*height), constrained_layout=True)
        grid = fig.add_gridspec(n_rows, n_cols + 1, width_ratios=[width]*n_cols + [panel_size])
        axes = [fig.add_subplot(grid[i // n_cols, i % n_cols]) for i in range(n_panels)]
        notes_ax = fig.add_subplot(grid[:, n_cols])
    elif side == "bottom":
        fig = plt.figure(figsize=(n_cols*width, n_rows*height + panel_size), constrained_layout=True)
        grid = fig.add_gridspec(n_rows + 1, n_cols, height_ratios=[height]*n_rows + [panel_size])
        axes = [fig.add_subplot(grid[i // n_cols, i % n_cols]) for i in range(n_panels)]
        notes_ax = fig.add_subplot(grid[n_rows, :])
    else:
        raise ValueError("side must be 'right' or 'bottom'")
    notes_ax.axis("off")
    return fig, axes, notes_ax


def label_panels(axes):
    """Letter the panels (a), (b), ... at the top left, above the box."""
    for i, ax in enumerate(axes):
        ax.set_title(f"({chr(97 + i)})", loc="left")


def shared_handles(axes):
    """Legend handles and labels of several axes, each label once, in drawing order."""
    handles, labels = [], []
    for ax in axes:
        for handle, label in zip(*ax.get_legend_handles_labels()):
            if label not in labels and not label.startswith("_"):
                handles.append(handle)
                labels.append(label)
    return handles, labels


def add_notes(ax, notes_ax, lines=(), side="right", legend=True, ncol=1, handles_labels=None):
    """Fill the panel: the whole legend at its top-left corner, then the comment block,
    under the legend in a right panel and beside it in a bottom panel. Pass
    handles_labels=shared_handles(axes) for a legend shared by several panels."""
    style = dict(ha="left", va="top", linespacing=1.5)
    text = "\n".join(lines)
    if not legend:
        return notes_ax.text(0.0, 1.0, text, transform=notes_ax.transAxes, **style)
    handles, labels = ax.get_legend_handles_labels() if handles_labels is None else handles_labels
    leg = notes_ax.legend(handles, labels, loc="upper left", bbox_to_anchor=(0.0, 1.0),
                          borderaxespad=0.0, borderpad=0.0, ncol=ncol)
    if not text:
        return leg
    if side == "right":
        offset, anchor = (0, -10), (0.0, 0.0)
    else:
        offset, anchor = (14, 0), (1.0, 1.0)
    return notes_ax.annotate(text, xy=anchor, xycoords=leg, xytext=offset,
                             textcoords="offset points", **style)


def fmt_scientific(val: float, precision: int = 1) -> str:
    """Format a number as mathematical scientific notation, a x 10^b."""
    exponent = int(np.floor(np.log10(abs(val)))) if val != 0 else 0
    coeff = val/(10**exponent)
    return rf"${coeff:.{precision}f} \times 10^{{{exponent}}}$"


def export_figure(fig: plt.Figure, output_stem: Path) -> None:
    """Save a 600 dpi PNG and a PDF with editable text, then close the figure."""
    output_stem = Path(output_stem)
    output_stem.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_stem.with_suffix(".png"), dpi=600)
    fig.savefig(output_stem.with_suffix(".pdf"))
    plt.close(fig)
