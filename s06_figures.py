"""Step 6 - render every manuscript figure.

Figure 1 is the clinical photograph supplied by the authors and is not
regenerated here. Figures 2-7 are produced from the analysis outputs.
"""
import os, io, re, json, math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch
from collections import Counter
from Bio import Phylo

from common import OUT, DATA, read_fasta, sha256
from figstyle import (apply_style, panel_letter, panel_letters_fig, italic_species,
                      check_overlaps, FOCAL, ACCENT, GREY, LIGHT, NEUTRAL, OK, WARN,
                      BASE, SMALL, TINY)
import treeplot

apply_style()
FIG = os.path.join(OUT, "figures")
TREES = os.path.join(OUT, "trees")
derep = json.load(open(os.path.join(DATA, "derep.json"), encoding="utf-8"))
iso = derep["isolate"]
s02 = json.load(open(os.path.join(OUT, "s02_identity.json"), encoding="utf-8"))
s05 = json.load(open(os.path.join(OUT, "s05_antibiogram.json"), encoding="utf-8"))
try:
    s04 = json.load(open(os.path.join(OUT, "s04_variant_effects.json"), encoding="utf-8"))
except Exception:                                                  # noqa: BLE001
    s04 = {"variants": [], "ureC_functional_sites": [], "pdb_files": {}}
poscounts = json.load(open(os.path.join(DATA, "position_counts.json"), encoding="utf-8"))

saved = []


def finish(fig, name):
    png = os.path.join(FIG, name + ".png")
    fig.savefig(png)
    fig.savefig(os.path.join(FIG, name + ".pdf"))
    bad = check_overlaps(fig)
    if bad:
        # printing this was useless: the warnings scrolled past in the log and
        # two reviewers found the overlaps before we did
        raise SystemExit("ERROR: %s has %d overlapping text pair(s): %s"
                         % (name, len(bad), bad[:6]))
    plt.close(fig)
    saved.append(png)
    print("  wrote", png)


def load_tree(name):
    p = os.path.join(TREES, name + ".treefile")
    return Phylo.read(p, "newick") if os.path.exists(p) else None


def tip_label(t, kind="species"):
    n = (t.name or "").strip("'\"")
    if "GC7137" in n:
        return r"%s GC7137 — this study" % italic_species("Proteus mirabilis")
    n = n.replace("_outgroup", "")
    parts = n.split("_")
    if kind == "species" and len(parts) >= 3 and parts[0][0].isupper():
        sp = " ".join(parts[:2])
        acc = "_".join(parts[2:])
        return "%s  %s" % (italic_species(sp), acc)
    if kind == "species" and len(parts) == 2 and parts[0][0].isupper():
        return italic_species(" ".join(parts))
    if n.startswith("COLLAPSED_"):
        return "%s variants" % n.split("_")[1]
    return n


# =====================================================  Figure 2 - 16S  =====
tr = load_tree("16S")
if tr:
    fig = plt.figure(figsize=(7.0, 4.4))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.35, 1.0], wspace=0.55)
    ax = fig.add_subplot(gs[0, 0])
    treeplot.draw_tree(ax, tr, label_fn=lambda t: tip_label(t), focal="GC7137")
    ax.set_title("16S rRNA gene, type strains")

    ax2 = fig.add_subplot(gs[0, 1])
    rows = [r for r in __import__("csv").DictReader(
        open(os.path.join(OUT, "tables", "table4_16S_identity.csv"), encoding="utf-8"))
        if r["genus"] == "Proteus"]
    rows.sort(key=lambda r: float(r["pct_identity_trimmed"]))
    y = range(len(rows))
    vals = [float(r["pct_identity_trimmed"]) for r in rows]
    cols = [FOCAL if r["species"] == "Proteus mirabilis" else LIGHT for r in rows]
    for i, (v, c) in enumerate(zip(vals, cols)):
        ax2.plot([min(vals) - 0.25, v], [i, i], color=LIGHT, lw=0.7, zorder=1)
        ax2.plot([v], [i], "o", ms=4.5, color=c, zorder=3)
    ax2.axvline(98.7, color=NEUTRAL, lw=0.8, ls=(0, (4, 2)), zorder=2)
    ax2.text(98.7, -1.1, "98.7% species\nthreshold", fontsize=TINY, color=NEUTRAL,
             ha="center", va="bottom")
    ax2.set_yticks(list(y))
    ax2.set_yticklabels([italic_species(r["species"]) for r in rows], fontsize=TINY)
    ax2.set_xlabel("16S identity to GC7137 (%)")
    ax2.set_xlim(min(vals) - 0.25, 99.55)
    ax2.set_ylim(-1.6, len(rows) - 0.4)
    nab = s02["16S"]["n_proteus_species_above_98_7"]
    WORD = {1: "One", 2: "Two", 3: "Three", 4: "Four", 5: "Five", 6: "Six",
            7: "Seven", 8: "Eight", 9: "Nine", 10: "Ten", 11: "Eleven"}
    ax2.set_title("%s of %s $\\mathit{Proteus}$ species exceed\nthe species threshold"
                  % (WORD.get(nab, nab), WORD.get(len(rows), len(rows)).lower()), fontsize=BASE)
    # to the right of the marker and on its own line: above-left it landed on
    # the species labels of the neighbouring panel
    ax2.annotate("%.2f%%" % vals[-1], (vals[-1], len(rows) - 1), xytext=(5, 0),
                 textcoords="offset points", fontsize=TINY, color=FOCAL,
                 ha="left", va="center")
    panel_letters_fig(fig, [("a", 0.005, 0.995), ("b", 0.545, 0.995)])
    treeplot.support_key(fig)
    finish(fig, "figure2_16S")

def collapse_away_from_focal(tree, focal_sub="GC7137", min_tips=4):
    """Replace any clade of >= min_tips tips that does not contain the isolate
    with a single tip, so a dense intraspecies tree stays readable. The clade
    holding the isolate is never collapsed, so its neighbours keep their labels.
    Branch length of the stand-in is the original stem plus the mean depth of
    the tips it replaces, so the tree stays to scale."""
    from Bio.Phylo.BaseTree import Clade

    def has_focal(cl):
        return any(focal_sub in (t.name or "") for t in cl.get_terminals())

    def walk(cl):
        for i, ch in enumerate(list(cl.clades)):
            if ch.is_terminal():
                continue
            tips = ch.get_terminals()
            if not has_focal(ch) and len(tips) >= min_tips:
                d = ch.depths(unit_branch_lengths=False)
                mean_depth = sum(d[t] for t in tips) / float(len(tips))
                cl.clades[i] = Clade(
                    branch_length=(ch.branch_length or 0.0) + mean_depth,
                    name="COLLAPSED_%d" % len(tips))
            else:
                walk(ch)

    walk(tree.root)
    return tree


# ==========================  Figures 3 and 4 - protein phylogenies  =========
for num, key, label in ((3, "ureC", "UreC"), (4, "tpsB", "TpsB")):
    tg, tp = load_tree("%s_genus" % key), load_tree("%s_pm" % key)
    if not tg:
        continue
    n_pm = len(tp.get_terminals()) if tp else 0
    dense = n_pm > 55
    height = max(3.6, min(9.0, 0.145 * n_pm + 2.0)) if not dense else 7.6
    fig = plt.figure(figsize=(7.2, height))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.25, 1.0], wspace=0.30)
    ax = fig.add_subplot(gs[0, 0])
    treeplot.draw_tree(ax, tg, label_fn=lambda t: tip_label(t), focal="GC7137", xpad=0.42)
    ax.set_title("%s, one protein per $\\mathit{Proteus}$ species" % label)
    if tp:
        ax2 = fig.add_subplot(gs[0, 1])
        if dense:
            # collapse clades away from the isolate so the panel is readable
            n_before = len(tp.get_terminals())
            tp = collapse_away_from_focal(tp, "GC7137", min_tips=4)
            n_after = len(tp.get_terminals())
            treeplot.draw_tree(ax2, tp, label_fn=lambda t: tip_label(t, "acc"),
                               focal="GC7137", xpad=0.40)
            ax2.text(0.0, -0.075,
                     "clades not containing the isolate are collapsed; "
                     "%d tips shown for %d variants.\nThe full Newick tree is "
                     "supplementary data." % (n_after, n_before - 2),
                     transform=ax2.transAxes, fontsize=TINY, color=GREY, va="top")
            print("  [figure%d] collapsed %d tips to %d" % (num, n_before, n_after))
        else:
            treeplot.draw_tree(ax2, tp, label_fn=lambda t: tip_label(t, "acc"), focal="GC7137",
                               xpad=0.34)
        ax2.set_title("%s, every distinct $\\mathit{P.\\,mirabilis}$ variant (n = %d)"
                      % (label, n_pm - 2))
    panel_letters_fig(fig, [("a", 0.005, 0.995), ("b", 0.555, 0.995)])
    treeplot.support_key(fig)
    finish(fig, "figure%d_%s_phylogeny" % (num, key))

# ====================  Figure 5 - population test of the substitutions  =====
order = [("UreC", "ureC"), ("TpsB", "tpsB")]
# Positions at which the two independent tpsB clones disagree: these cannot be
# attributed to the isolate and are drawn as unresolved rather than private.
_s08p = os.path.join(OUT, "s08_chromatograms.json")
_s08 = json.load(open(_s08p, encoding="utf-8")) if os.path.exists(_s08p) else {}
CLONE_DISCORDANT = {("TpsB", (int(_d["position"]) - 1) // 3 + 1)
                    for _d in (_s08.get("tpsB_clone_comparison", {}) or {}).get("detail", [])}

subs = s02["substitutions"]
panels = [r for r in subs if r["claimed_in_original"] or r["pct_with_isolate_residue"] < 2]
panels.sort(key=lambda r: (r["protein"] != "UreC", r["position"]))
ncol = 4
nrow = int(math.ceil(len(panels) / ncol))
fig, axes = plt.subplots(nrow, ncol, figsize=(7.2, 1.85 * nrow + 0.5), squeeze=False)
for ax in axes.ravel():
    ax.axis("off")
for i, r in enumerate(panels):
    ax = axes[i // ncol][i % ncol]
    ax.axis("on")
    key = "ureC" if r["protein"] == "UreC" else "tpsB"
    dist = Counter(poscounts[key][str(r["position"])]["genus"])
    n = sum(dist.values())
    isores = r["isolate_residue"]
    if isores not in dist:
        dist[isores] = 0
    items = sorted(dist.items(), key=lambda x: -x[1])
    ys = list(range(len(items)))[::-1]
    for y, (res, c) in zip(ys, items):
        pct = 100.0 * c / n
        focal = res == isores
        ax.plot([0, max(pct, 0.0)], [y, y], color=FOCAL if focal else LIGHT,
                lw=2.6 if focal else 2.0, solid_capstyle="butt", zorder=2)
        ax.plot([max(pct, 0.0)], [y], "o", ms=4.0 if focal else 3.0,
                color=FOCAL if focal else GREY, zorder=3)
        lab = "%s  %s" % (res, ("{:,}".format(c) if c else "0"))
        ax.text(max(pct, 0) + 3.5, y, lab, fontsize=TINY, va="center",
                color=FOCAL if focal else NEUTRAL,
                fontweight="bold" if focal else "normal")
    verdict = r["verdict"]
    if (r["protein"], r["position"]) in CLONE_DISCORDANT:
        verdict = "one clone only"
    short = ("one clone only" if verdict == "one clone only" else
             "private" if "private to" in verdict else
             "essentially private" if "essentially" in verdict else
             "rare (%.2f%%)" % r["pct_with_isolate_residue"] if "rare" in verdict else
             "common (%.0f%%)" % r["pct_with_isolate_residue"] if "common" in verdict else
             "no substitution")
    col = (GREY if short == "one clone only" else
           FOCAL if "private" in short else WARN if "rare" in short else NEUTRAL)
    ttl = "%s %s%d%s" % (r["protein"], r["majority_residue"], r["position"], isores)
    if r["isolate_residue"] == r["majority_residue"]:
        ttl = "%s %s%d (claimed insertion)" % (r["protein"], isores, r["position"])
    # the category used to be a separate text object, which collided first with
    # the title and then with a bar label; as the title's second line it cannot
    # collide with anything, and the title carries the category colour
    ax.set_title("%s\n%s" % (ttl, short), fontsize=SMALL, color=col)
    ax.set_xlim(-2, 128)
    ax.set_ylim(-0.8, len(items) - 0.2)
    ax.set_yticks([])
    ax.set_xticks([0, 50, 100])
    ax.spines["left"].set_visible(False)
    if i // ncol == nrow - 1:
        ax.set_xlabel("% of $\\mathit{Proteus}$ genomes")
_priv = [r for r in subs if r["n_with_isolate_residue"] == 0
         and (r["protein"], r["position"]) not in CLONE_DISCORDANT]
_fails = [r for r in subs if r["claimed_in_original"]
          and (r["pct_with_isolate_residue"] >= 2
               or r["isolate_residue"] == r["majority_residue"]
               or (r["protein"], r["position"]) in CLONE_DISCORDANT)]
_W = {0: "No", 1: "One", 2: "Two", 3: "Three", 4: "Four", 5: "Five"}
fig.suptitle("%s substitution%s %s private to the ovine isolate once the population\n"
             "and the second clone are taken into account; %s previously reported "
             "finding%s %s not"
             % (_W.get(len(_priv), len(_priv)), "" if len(_priv) == 1 else "s",
                "is" if len(_priv) == 1 else "are",
                _W.get(len(_fails), len(_fails)).lower(), "" if len(_fails) == 1 else "s",
                "is" if len(_fails) == 1 else "are"),
             fontsize=BASE, x=0.005, ha="left", y=1.0)
fig.text(0.005, -0.02,
         "Residue counts are genome assemblies in GenBank encoding a full-length protein "
         "(UreC n = %s; TpsB n = %s)."
         % ("{:,}".format(s02["population"]["ureC"]["n_genomes"]),
            "{:,}".format(s02["population"]["tpsB"]["n_genomes"])),
         fontsize=TINY, color=GREY, ha="left")
fig.tight_layout(rect=(0, 0, 1, 0.97))
finish(fig, "figure5_substitution_frequency")

# ==================  Figure 6 - domain context and structure  ===============
DOMAINS = {
    "UreC": [("Urease_alpha", 3, 119, "#9FB8CE"), ("Amidohydro_1", 125, 453, "#6E93B5")],
    "TpsB": [("POTRA_2", 39, 114, "#C9B8D8"), ("POTRA_3", 125, 167, "#A98FC2"),
             ("ShlB $\\beta$-barrel", 172, 482, "#7E63A0")],
}
LENS = {"UreC": len(iso["ureC"]), "TpsB": len(iso["tpsB"])}
keep = [r for r in s02["substitutions"]
        if r["isolate_residue"] != r["majority_residue"]
        and r["pct_with_isolate_residue"] < 2]

fig = plt.figure(figsize=(7.2, 5.2))
gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.15], width_ratios=[1.15, 1.0],
                      hspace=0.30, wspace=0.26)
axd = fig.add_subplot(gs[0, :])
for j, prot in enumerate(("UreC", "TpsB")):
    y = 1 - j
    axd.add_patch(Rectangle((1, y - 0.1), LENS[prot], 0.2, facecolor="#E8E8E8",
                            edgecolor="none", zorder=1))
    for nm, a, b, c in DOMAINS[prot]:
        axd.add_patch(Rectangle((a, y - 0.17), b - a, 0.34,
                                facecolor=c, edgecolor="none", zorder=2))
        axd.text((a + b) / 2, y, nm, ha="center", va="center", fontsize=TINY,
                 color="white", zorder=3)
    axd.text(-30, y, prot, ha="right", va="center", fontsize=BASE, fontweight="bold")
    axd.text(LENS[prot] + 12, y, "%d aa" % LENS[prot], ha="left", va="center",
             fontsize=TINY, color=GREY)
    here = sorted((r for r in keep if r["protein"] == prot), key=lambda r: r["position"])
    last_x, tier = -1e9, 0
    for r in here:
        p = r["position"]
        tier = (tier + 1) % 2 if p - last_x < 55 else 0
        last_x = p
        h = 0.40 + 0.26 * tier
        lab = "%s%d%s" % (r["majority_residue"], p, r["isolate_residue"])
        withdrawn = (r["protein"], p) in CLONE_DISCORDANT
        private = r["n_with_isolate_residue"] == 0 and not withdrawn
        col = GREY if withdrawn else (FOCAL if private else WARN)
        axd.plot([p, p], [y + 0.18, y + h], color=col, lw=0.9,
                 ls=":" if withdrawn else "-")
        axd.plot([p], [y + h], "v", ms=4, color=col,
                 mfc="white" if withdrawn else col)
        axd.text(p, y + h + 0.06, lab, ha="center", va="bottom", fontsize=TINY,
                 color=col, fontweight="bold" if private else "normal",
                 style="italic" if withdrawn else "normal")
for s in s04.get("ureC_functional_sites", []):
    axd.plot([s["pos"]], [1 - 0.235], "^", ms=3.2, color=OK, clip_on=False)
axd.text(LENS["UreC"] + 60, 1 - 0.30, "Ni(II) ligands and\ncatalytic proton donor",
         fontsize=TINY, color=OK, ha="left", va="center")
axd.text(-130, -0.62,
         "red: private   gold: rare   grey, open, dotted: withdrawn "
         "(the second $\\mathit{tpsB}$ clone carries the majority residue)",
         fontsize=TINY, color=GREY, ha="left", va="center")
axd.set_xlim(-130, 860)
axd.set_ylim(-0.80, 2.05)
axd.axis("off")
axd.set_title("The UreC substitution adjoins the catalytic proton donor; the TpsB\n"
              "substitutions lie outside the substrate-recognition POTRA domains",
              fontsize=BASE)

# --- Ca trace of the UreC AlphaFold model, projected on its two main axes
axs = fig.add_subplot(gs[1, 0])
pdb = s04.get("pdb_files", {}).get("ureC")
drew = False
if pdb and os.path.exists(os.path.join(DATA, pdb)):
    xyz = {}
    for ln in open(os.path.join(DATA, pdb), encoding="utf-8"):
        if ln.startswith("ATOM") and ln[12:16].strip() == "CA":
            xyz[int(ln[22:26])] = (float(ln[30:38]), float(ln[38:46]), float(ln[46:54]))
    if xyz:
        import numpy as np
        idx = sorted(xyz)
        M = np.array([xyz[i] for i in idx])
        M = M - M.mean(0)
        U, S, Vt = np.linalg.svd(M, full_matrices=False)
        P = M @ Vt[:2].T
        axs.plot(P[:, 0], P[:, 1], color=LIGHT, lw=0.8, zorder=1)
        sites = {s["pos"]: s for s in s04.get("ureC_functional_sites", [])}
        for p, s in sites.items():
            if p in xyz:
                k = idx.index(p)
                axs.plot(P[k, 0], P[k, 1], "o", ms=4.5, color=OK, mec="white", mew=0.5, zorder=3)
        if 318 in xyz:
            k = idx.index(318)
            axs.plot(P[k, 0], P[k, 1], "o", ms=7, color=FOCAL, mec="white", mew=0.7, zorder=4)
            axs.annotate("V318A", (P[k, 0], P[k, 1]), xytext=(20, 18),
                         textcoords="offset points", fontsize=SMALL, color=FOCAL,
                         fontweight="bold",
                         arrowprops=dict(arrowstyle="-", lw=0.7, color=FOCAL))
        if 320 in xyz:
            k = idx.index(320)
            # one short word: the two-line form kept colliding with whatever it
            # was moved next to, and the panel title already says what His320 is
            axs.annotate("His320", (P[k, 0], P[k, 1]), xytext=(-8, 14),
                         textcoords="offset points", fontsize=TINY, color=OK, ha="right",
                         arrowprops=dict(arrowstyle="-", lw=0.7, color=OK))
        axs.set_aspect("equal")
        axs.axis("off")
        nearest = next((r["nearest_functional_site"] for r in s04["variants"]
                        if r["protein"] == "UreC" and r["position"] == 318), "")
        # the stored string uses a plain A for angstrom; render the symbol
        nearest = re.sub(r"at ([\d.]+) A\b", "at \\1 \u00c5", nearest)
        axs.set_title("UreC AlphaFold model, C$\\alpha$ trace", fontsize=BASE)
        if nearest:
            axs.text(0.0, -0.02, nearest, transform=axs.transAxes, fontsize=TINY,
                     color=GREY, va="top")
        drew = True
if not drew:
    axs.axis("off")
    axs.text(0.5, 0.5, "AlphaFold model unavailable", ha="center", va="center",
             fontsize=SMALL, color=GREY)

# --- per-site Shannon entropy
axe = fig.add_subplot(gs[1, 1])
for j, (prot, key) in enumerate((("UreC", "ureC"), ("TpsB", "tpsB"))):
    seqs = list(derep[key]["uniq"].keys())
    L = LENS[prot]
    ent = []
    for p in range(L):
        col = Counter(s[p] for s in seqs)
        n = sum(col.values())
        ent.append(-sum((c / n) * math.log(c / n, 2) for c in col.values() if c))
    off = j * 3.0
    axe.plot(range(1, L + 1), [e + off for e in ent], color=ACCENT if j == 0 else "#7E63A0",
             lw=0.5)
    axe.axhline(off, color=LIGHT, lw=0.6)
    axe.text(L + 8, off + 1.1, prot, fontsize=SMALL, va="center",
             color=ACCENT if j == 0 else "#7E63A0")
    for r in keep:
        if r["protein"] != prot:
            continue
        p = r["position"]
        _wd = (r["protein"], p) in CLONE_DISCORDANT
        axe.plot([p], [ent[p - 1] + off], "v", ms=4, zorder=4,
                 color=GREY if _wd else FOCAL,
                 mfc="white" if _wd else FOCAL)
axe.set_xlabel("residue position")
axe.set_ylabel("Shannon entropy (bits)")
axe.set_yticks([0, 1, 2, 3, 4, 5])
axe.set_yticklabels(["0", "1", "2", "0", "1", "2"])
axe.set_xlim(0, max(LENS.values()) + 110)
axe.set_title("Ortholog entropy at each position; marked sites arrowed, "
              "withdrawn sites in grey", fontsize=BASE)
panel_letters_fig(fig, [("a", 0.005, 0.995), ("b", 0.005, 0.505), ("c", 0.525, 0.505)])
finish(fig, "figure6_structural_context")

# ======================  Figure 7 - antibiogram  ============================
tab = s05["table"]
interp = [r for r in tab if r["reporting_class"] == "interpretable"]
fig = plt.figure(figsize=(7.2, 5.0))
gs = fig.add_gridspec(1, 2, width_ratios=[1.35, 1.0], wspace=0.46)
ax = fig.add_subplot(gs[0, 0])
interp.sort(key=lambda r: (float(r["mean_zone_mm"]) if r["mean_zone_mm"] != "" else -1))
COLOR = {"Susceptible": OK, "Intermediate": WARN, "Resistant": FOCAL}
for i, r in enumerate(interp):
    has = r["mean_zone_mm"] != ""
    v = float(r["mean_zone_mm"]) if has else 0.0
    ax.plot([0, max(v, 0.35)], [i, i], color=LIGHT, lw=1.0, zorder=1)
    ax.plot([v if has else 0.35], [i], "o", ms=5 if has else 3.6,
            color=COLOR.get(r["interpretation"], GREY),
            mfc=COLOR.get(r["interpretation"], GREY) if has else "white",
            mec=COLOR.get(r["interpretation"], GREY), mew=1.0, zorder=3)
    m = re.search(r"S >= (\d+), R <= (\d+)", r["basis"])
    if m:
        s_min, r_max = int(m.group(1)), int(m.group(2))
        ax.plot([r_max + 0.5, s_min - 0.5], [i, i], color=WARN, lw=4.5, alpha=0.18,
                solid_capstyle="butt", zorder=2)
        ax.plot([s_min], [i], "|", ms=9, color=NEUTRAL, mew=1.0, zorder=4)
    _tx = (v if has else 0.35) + 0.9
    if m and has and _tx - 0.6 <= s_min <= _tx + 2.6:
        _tx = s_min + 1.1          # the tick would otherwise strike through the number
    ax.text(_tx, i, "%.1f" % v if has else "no zone",
            fontsize=TINY, va="center", ha="left", color=NEUTRAL)
ax.set_yticks(range(len(interp)))
ax.set_yticklabels([r["antimicrobial"] for r in interp], fontsize=TINY)
ax.set_xlabel("mean zone of inhibition (mm), n = 3")
ax.set_xlim(0, 29)
ax.set_ylim(-1.5, len(interp) - 0.2)
ax.set_title("No agent reaches the susceptible breakpoint")
ax.text(0.0, -0.165, "open circle = no measurable zone;   | susceptible breakpoint;\n"
                     "shaded band = intermediate range",
        transform=ax.transAxes, fontsize=TINY, color=GREY, ha="left", va="top")

ax2 = fig.add_subplot(gs[0, 1])
cats = [("CLSI breakpoint\napplied", s05["n_interpretable"], ACCENT),
        ("Intrinsic resistance\nof $\\mathit{Proteus}$ spp.", s05["n_intrinsic_resistance"], GREY),
        ("No breakpoint\nexists", s05["n_no_breakpoint"], LIGHT)]
ys = range(len(cats))
for i, (lab, n, c) in enumerate(cats):
    ax2.barh(i, n, color=c, height=0.52)
    ax2.text(n + 0.4, i, str(n), va="center", fontsize=SMALL, color=NEUTRAL)
ax2.set_yticks(list(ys))
ax2.set_yticklabels([c[0] for c in cats], fontsize=TINY)
ax2.invert_yaxis()
ax2.set_xlabel("number of discs")
ax2.set_xlim(0, max(c[1] for c in cats) * 1.25)
ax2.set_title("%d of the %d discs applied carry\nan interpretable breakpoint"
              % (s05["n_interpretable"], s05["n_discs_tested"]))
panel_letters_fig(fig, [("a", 0.005, 0.995), ("b", 0.615, 0.995)])
finish(fig, "figure7_antibiogram")

# ---------------------------------------------------------------- checksums
with open(os.path.join(OUT, "figure_checksums.txt"), "w", encoding="utf-8") as fh:
    for p in sorted(saved):
        fh.write("%s  %s\n" % (sha256(p), os.path.basename(p)))
print("figures written:", len(saved))
