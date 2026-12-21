"""Minimal publication figure style, self-contained so the pipeline has no
dependency beyond matplotlib."""
import matplotlib as mpl
import matplotlib.pyplot as plt

BASE, SMALL, TINY = 8, 7, 6
GREY = "#5A5A5A"
LIGHT = "#BDBDBD"
FOCAL = "#C2362F"          # the ovine isolate, used nowhere else
ACCENT = "#1F5C8B"         # P. mirabilis reference material
NEUTRAL = "#4D4D4D"
OK = "#2E7D5B"
WARN = "#B8860B"


def apply_style():
    mpl.rcParams.update({
        "figure.dpi": 150, "savefig.dpi": 600,
        "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "font.size": BASE, "axes.titlesize": BASE, "axes.labelsize": BASE,
        "xtick.labelsize": TINY, "ytick.labelsize": TINY,
        "legend.fontsize": SMALL, "legend.frameon": False,
        "axes.titlelocation": "left", "axes.titleweight": "normal",
        "axes.titlepad": 6,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": 0.7, "xtick.major.width": 0.7, "ytick.major.width": 0.7,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "lines.linewidth": 1.1, "lines.markersize": 4,
        "mathtext.default": "regular",
    })


def panel_letter(ax, letter, dx=-0.09, dy=1.02):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=BASE + 2,
            fontweight="bold", va="bottom", ha="left")


def panel_letters_fig(fig, coords):
    """Place panel letters in figure coordinates so they cannot collide with
    left-aligned panel titles. `coords` is [(letter, x, y), ...]."""
    for letter, x, y in coords:
        fig.text(x, y, letter, fontsize=BASE + 2, fontweight="bold",
                 va="top", ha="left")


# Proteus and Providencia both begin with P and both appear in these figures,
# so a one-letter abbreviation is ambiguous. Abbreviations are chosen to stay
# distinct within the genera used here.
GENUS_ABBR = {"Proteus": "P", "Providencia": "Pr", "Morganella": "M",
              "Escherichia": "E", "Salmonella": "S", "Klebsiella": "K"}


def italic_species(name):
    """'Proteus mirabilis' -> mathtext italic, abbreviating the genus
    unambiguously (Providencia -> Pr., not P.)."""
    parts = name.replace("_", " ").split()
    if len(parts) >= 2:
        g, s = parts[0], parts[1]
        return r"$\mathit{%s.\,%s}$" % (GENUS_ABBR.get(g, g[0]), s)
    return name


def check_overlaps(fig):
    r = fig.canvas.get_renderer()
    # Annotation.get_window_extent includes the leader arrow, so an arrow
    # running back to its anchor was being reported as a text collision. Only
    # the glyphs matter here, so the base-class extent is used for annotations.
    def _extent(t):
        if isinstance(t, mpl.text.Annotation):
            return mpl.text.Text.get_window_extent(t, r)
        return t.get_window_extent(r)

    texts = [(t, _extent(t)) for t in fig.findobj(mpl.text.Text)
             if t.get_text().strip() and t.get_visible()]
    bad = []
    for i, (a, ba) in enumerate(texts):
        for b, bb in texts[i + 1:]:
            if not ba.overlaps(bb):
                continue
            # say where, so the offending pair can be found without guesswork
            bad.append("%r@[%.0f,%.0f,%.0f,%.0f] vs %r@[%.0f,%.0f,%.0f,%.0f]"
                       % (a.get_text()[:24], ba.x0, ba.y0, ba.x1, ba.y1,
                          b.get_text()[:24], bb.x0, bb.y0, bb.x1, bb.y1))
    return bad
