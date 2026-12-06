"""One typographic and colour style for every figure in the repository.

Follows the figure guides of Nature and Cell Press:
  * one sans-serif family, Arial (Helvetica where Arial is missing), embedded
    as TrueType so text stays editable in the PDF;
  * three sizes only: 8 pt bold lowercase panel labels, 7 pt axis labels and
    titles, 6 pt tick labels, legends and annotations; nothing smaller;
  * sentence case, units in parentheses, variables (sigma, rho, S) in italics,
    en dashes in ranges;
  * black text; colour is carried by the data, not by words;
  * Wong (2011, Nature Methods 8:441) colour-blind-safe colours.
"""

import matplotlib.pyplot as plt

PANEL, LABEL, SMALL = 8, 7, 6                 # pt
MM = 1 / 25.4                                 # inches per mm

BLACK, GREY = "#000000", "#808080"
BLUE, VERMILION, PURPLE = "#0072B2", "#D55E00", "#CC79A7"   # Wong (2011)
GREEN = "#009E73"
SHADE = "#ececec"


def apply():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial", "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold", "mathtext.sf": "Arial",
        "font.size": LABEL, "axes.labelsize": LABEL, "axes.titlesize": LABEL,
        "xtick.labelsize": SMALL, "ytick.labelsize": SMALL,
        "legend.fontsize": SMALL, "legend.title_fontsize": SMALL,
        "legend.frameon": False,
        "text.color": BLACK, "axes.labelcolor": BLACK,
        "xtick.color": BLACK, "ytick.color": BLACK,
        "axes.linewidth": 0.5, "lines.linewidth": 1.0, "lines.markersize": 3,
        "xtick.major.width": 0.5, "ytick.major.width": 0.5,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "xtick.major.pad": 2, "ytick.major.pad": 2, "axes.labelpad": 2.5,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.unicode_minus": True,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "savefig.facecolor": "white", "savefig.dpi": 600,
    })


def panel_label(ax, letter, x=-0.02, y=1.0):
    """Bold lowercase panel letter, top-left of an axes."""
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=PANEL,
            fontweight="bold", va="bottom", ha="right")
