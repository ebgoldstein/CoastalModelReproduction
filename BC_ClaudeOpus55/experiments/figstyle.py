"""Shared plotting style: one validated palette, recessive axes, thin marks."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

INK = "#0b0b0b"
INK2 = "#52514e"
GRID = "#dddcd6"
SURFACE = "#fcfcfb"
BLUE = "#2a78d6"      # series 1: this model
ORANGE = "#eb6834"    # series 2: published values
AQUA = "#1baf7a"
YELLOW = "#eda100"
MUTED = "#a3a299"

# diverging: two hues with a neutral grey mid-point (erosion blue, accretion orange)
DIVERGE = LinearSegmentedColormap.from_list("ero_acc", ["#12477f", BLUE, "#e9e8e4", ORANGE, "#8f3410"])
# sequential, one hue light -> dark (coarse fraction)
COARSE = LinearSegmentedColormap.from_list("coarse", ["#f3efe6", "#d8b97a", "#a8742a", "#5e3a0d"])
# diverging for composition anomaly: fine (aqua) - neutral - coarse (brown)
FINECOARSE = LinearSegmentedColormap.from_list("fine_coarse", ["#0b6b4b", AQUA, "#e9e8e4", "#b9813a", "#5e3a0d"])

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9, "axes.titleweight": "bold",
    "axes.titlelocation": "left", "axes.edgecolor": MUTED, "axes.linewidth": 0.6,
    "axes.labelcolor": INK2, "text.color": INK, "xtick.color": INK2, "ytick.color": INK2,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.5, "lines.linewidth": 1.6,
    "lines.markersize": 5, "legend.frameon": False, "legend.fontsize": 8, "figure.dpi": 110,
    "savefig.dpi": 150, "savefig.bbox": "tight",
})


def bare(ax):
    """Map-style axes: no grid."""
    ax.grid(False)
    return ax
