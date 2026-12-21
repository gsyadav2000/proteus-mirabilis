"""Step 3 - model-based maximum-likelihood phylogenies.

MAFFT L-INS-i -> trimAl gappyout -> IQ-TREE ModelFinder + 1000 ultrafast
bootstrap + 1000 SH-aLRT replicates, outgroup-rooted.

Trees built:
  16S        type strains of every Proteus species + Morganella/Providencia/E. coli
  ureC_genus one representative per Proteus species + outgroup
  tpsB_genus one representative per Proteus species + outgroup
  ureC_pm    every distinct P. mirabilis UreC variant
  tpsB_pm    every distinct P. mirabilis TpsB variant
  concat     ureC+tpsB concatenated over assemblies carrying both

Writes results/trees/*.treefile, results/tables/tableS3_tree_statistics.csv,
       results/s03_phylogeny.json
"""
import os, re, json, csv, glob
from collections import Counter, OrderedDict
from common import (OUT, DATA, read_fasta, write_fasta, mafft, trimal, iqtree,
                    pairwise_identity, save_json)

TREES = os.path.join(OUT, "trees")
ALN = os.path.join(OUT, "aln")
derep = json.load(open(os.path.join(DATA, "derep.json"), encoding="utf-8"))
iso = derep["isolate"]
THREADS = int(os.environ.get("THREADS", "16"))


def safe(s):
    return re.sub(r"[^A-Za-z0-9_.]", "_", s)


# ----------------------------------------------------------------- 16S tree --
t16 = read_fasta(os.path.join(DATA, "16S_typestrains.fna"))
recs16 = [("Pmirabilis_GC7137_PX473043", iso["16S_trimmed"])] + [(safe(n), s) for n, s in t16]
og16 = next((safe(n) for n, _ in t16 if n.startswith("Escherichia")), None)

# --------------------------------------------------- protein taxon selection --
def species_reps(key):
    """Best-scoring sequence per named Proteus species."""
    d = derep[key]
    out = {}
    for seq, accs in d["uniq"].items():
        org = d["org"].get(accs[0], "?")
        if not org.startswith("Proteus"):
            continue
        sp = " ".join(org.split()[:2])
        if len(sp.split()) < 2 or sp.split()[1] in ("sp.", "sp"):
            continue
        p, _, _ = pairwise_identity(iso[key], seq, protein=True)
        if p > out.get(sp, (0, None, None))[0]:
            out[sp] = (p, accs[0], seq)
    return out


def pm_variants(key):
    d = derep[key]
    out = []
    for seq, accs in d["uniq"].items():
        if d["org"].get(accs[0], "").startswith("Proteus mirabilis"):
            out.append((accs[0], seq))
    return out


def outgroup_rec(key):
    """Closest non-Proteus orthologue, so the ingroup is not compressed to zero."""
    og = derep["outgroups"][key]
    if not og:
        return None
    scored = []
    for d, s in og:
        p, _, _ = pairwise_identity(iso[key], s, protein=True)
        scored.append((p, d, s))
    scored.sort(reverse=True)
    p, d, s = scored[0]
    org = re.search(r"\[([^\]]+)\]", d)
    nm = safe(" ".join(org.group(1).split()[:2])) if org else safe(d.split()[0])
    print("  outgroup for %s: %s (%s, %.1f%% identity)" % (key, d.split()[0], nm, p))
    return (nm + "_outgroup", s)


jobs = []
jobs.append(dict(name="16S", recs=recs16, protein=False, outgroup=og16,
                 title="16S rRNA gene, type strains"))

for key, label in (("ureC", "UreC"), ("tpsB", "TpsB")):
    reps = species_reps(key)
    og = outgroup_rec(key)
    recs = [("%s_GC7137" % label, iso[key])]
    for sp, (p, acc, seq) in sorted(reps.items(), key=lambda x: -x[1][0]):
        recs.append((safe(sp.replace(" ", "_") + "_" + acc), seq))
    if og:
        recs.append(og)
    jobs.append(dict(name="%s_genus" % key, recs=recs, protein=True,
                     outgroup=og[0] if og else None,
                     title="%s, one representative per Proteus species" % label))

    pmv = pm_variants(key)
    nonpm = sorted(((p, acc, seq) for sp, (p, acc, seq) in reps.items()
                    if sp != "Proteus mirabilis"), reverse=True)[:2]
    recs = [("%s_GC7137" % label, iso[key])] + [(safe(a), s) for a, s in pmv]
    recs += [(safe(a) + "_" + "outgroup", s) for _, a, s in nonpm]
    jobs.append(dict(name="%s_pm" % key, recs=recs, protein=True,
                     outgroup=safe(nonpm[0][1]) + "_outgroup" if nonpm else None,
                     title="%s, all distinct P. mirabilis variants" % label))

# ------------------------------------------- concatenated ureC + tpsB tree ----
def assembly_map(key):
    d = derep[key]
    m = {}
    for seq, accs in d["uniq"].items():
        for acc in accs:
            for asm, org in d["acc2asm"].get(acc, {}).items():
                if org.startswith("Proteus"):
                    m[asm] = (org, seq)
    return m


au, at = assembly_map("ureC"), assembly_map("tpsB")
shared = sorted(set(au) & set(at))
pairs = OrderedDict()
for asm in shared:
    org = au[asm][0]
    pairs.setdefault((au[asm][1], at[asm][1]), []).append((asm, org))
# Sampling for the concatenated matrix, stated exactly as the sort key works:
# every distinct non-*P. mirabilis* UreC-TpsB haplotype pair is taken first
# (False sorts before True), and the remaining slots up to the cap are filled
# with the *P. mirabilis* pairs carried by the most assemblies. One assembly
# represents each pair. This is a deliberate design - it keeps every congeneric
# species in the tree while bounding the number of near-identical
# *P. mirabilis* tips - and the figure caption and Methods must describe it
# this way and not as "the most widely represented pairs".
ranked = sorted(pairs.items(), key=lambda kv: (
    kv[1][0][1].startswith("Proteus mirabilis"), -len(kv[1])))
CONCAT_CAP = 120
concat_u = [("Concat_GC7137", iso["ureC"])]
concat_t = [("Concat_GC7137", iso["tpsB"])]
for (u, t), members in ranked[:CONCAT_CAP]:
    asm, org = members[0]
    sp = " ".join(org.split()[:2])
    nm_ = safe("%s_%s" % (sp.replace(" ", "_"), asm))
    concat_u.append((nm_, u))
    concat_t.append((nm_, t))
n_non_pm = sum(1 for (_, _), mem in ranked[:CONCAT_CAP]
               if not mem[0][1].startswith("Proteus mirabilis"))
if len(concat_u) > 3:
    non_pm = [n for n, _ in concat_u
              if not n.startswith(("Concat", "Proteus_mirabilis"))]
    jobs.append(dict(name="concat", protein=True,
                     outgroup=non_pm[0] if non_pm else None,
                     # each locus is aligned on its own and the two alignments
                     # are then concatenated, so the partition boundary is
                     # exact rather than inferred from a trimmed concatenation
                     concat_parts=[("ureC", concat_u), ("tpsB", concat_t)],
                     recs=concat_u,
                     title=("Concatenated UreC+TpsB, partitioned by locus; every distinct "
                            "non-*P. mirabilis* haplotype pair (%d) plus the most widely "
                            "represented *P. mirabilis* pairs to a cap of %d, one assembly "
                            "each" % (n_non_pm, CONCAT_CAP))))

# --------------------------------------------------------------- run the jobs
stats, summary = [], {}
PARTITION_SPANS = {}

def _support_label(lbl):
    """IQ-TREE writes 'SH-aLRT/UFboot' as the internal node label."""
    if not lbl:
        return "", ""
    m = re.match(r"^\s*(\d+\.?\d*)\s*/\s*(\d+\.?\d*)\s*$", str(lbl))
    return (float(m.group(1)), float(m.group(2))) if m else ("", "")


def isolate_support(treefile):
    """Support at the branches that actually carry the paper's claims: the node
    subtending the isolate and its sister group, and the smallest clade that
    contains the isolate together with every *P. mirabilis*-labelled tip.
    Tree-wide medians say nothing about either, so both are reported."""
    from Bio import Phylo
    out = dict(isolate_node_SHaLRT="", isolate_node_UFboot="",
               isolate_node_n_taxa="", isolate_sister_taxa="",
               pmirabilis_clade_SHaLRT="", pmirabilis_clade_UFboot="",
               pmirabilis_clade_n_taxa="")
    try:
        t = Phylo.read(treefile, "newick")
    except Exception as exc:                       # a tree that will not parse
        sys.stderr.write("WARNING: cannot read %s (%s)\n" % (treefile, exc))
        return out
    iso = [x for x in t.get_terminals() if "GC7137" in (x.name or "")]
    if len(iso) != 1:
        sys.stderr.write("WARNING: %s has %d isolate tips\n" % (treefile, len(iso)))
        return out
    iso = iso[0]
    path = t.get_path(iso)
    par = path[-2] if len(path) > 1 else t.root
    a, u = _support_label(par.name)
    sis = sorted((x.name or "") for x in par.get_terminals() if x is not iso)
    out.update(isolate_node_SHaLRT=a, isolate_node_UFboot=u,
               isolate_node_n_taxa=par.count_terminals(),
               isolate_sister_taxa="; ".join(sis)[:160])
    mir = [x for x in t.get_terminals()
           if "mirabilis" in (x.name or "").lower() and x is not iso]
    if mir:
        node = t.common_ancestor([iso] + mir)
        a2, u2 = _support_label(node.name)
        out.update(pmirabilis_clade_SHaLRT=a2, pmirabilis_clade_UFboot=u2,
                   pmirabilis_clade_n_taxa=node.count_terminals())
    return out


for job in jobs:
    nm = job["name"]
    if len(job["recs"]) < 4:
        print("skip %s (only %d taxa)" % (nm, len(job["recs"])))
        continue
    raw = os.path.join(ALN, nm + ".fasta")
    partition = None
    if job.get("concat_parts"):
        # align each locus separately, trim each, then concatenate the two
        # alignments; the partition ranges are then exact by construction
        blocks, order_, spans, at = {}, None, [], 1
        for locus, recs_ in job["concat_parts"]:
            rawl = os.path.join(ALN, "%s_%s.fasta" % (nm, locus))
            write_fasta(recs_, rawl)
            alnl = mafft(rawl, os.path.join(ALN, "%s_%s.aln" % (nm, locus)),
                         protein=True,
                         algorithm="linsi" if len(recs_) <= 200 else "fftnsi",
                         threads=THREADS)
            triml = trimal(alnl, os.path.join(ALN, "%s_%s.trim.aln" % (nm, locus)))
            seqs = read_fasta(triml)
            if len(seqs[0][1]) < 100:
                seqs = read_fasta(alnl)
            width = len(seqs[0][1])
            if any(len(sq) != width for _, sq in seqs):
                raise SystemExit("ERROR: %s %s alignment is ragged" % (nm, locus))
            blocks[locus] = dict(seqs)
            order_ = order_ or [n for n, _ in seqs]
            spans.append((locus, at, at + width - 1))
            at += width
        missing = [n for locus in blocks for n in order_ if n not in blocks[locus]]
        if missing:
            raise SystemExit("ERROR: %s missing from one locus: %s" % (nm, missing[:3]))
        cat = [(n, "".join(blocks[loc][n] for loc, _, _ in spans)) for n in order_]
        aln = os.path.join(ALN, nm + ".aln")
        write_fasta(cat, aln)
        partition = os.path.join(ALN, nm + ".partition.nex")
        with open(partition, "w", encoding="utf-8") as fh:
            fh.write("#nexus\nbegin sets;\n")
            for loc, a, b in spans:
                fh.write("  charset %s = %d-%d;\n" % (loc, a, b))
            fh.write("end;\n")
        print("  %s partitioned: %s" % (nm, "; ".join(
            "%s %d-%d" % (loc, a, b) for loc, a, b in spans)))
        PARTITION_SPANS.clear()
        PARTITION_SPANS.update({loc: (a, b) for loc, a, b in spans})
        trimmed = aln
        tcols = len(cat[0][1])
    else:
        write_fasta(job["recs"], raw)
        aln = mafft(raw, os.path.join(ALN, nm + ".aln"), protein=job["protein"],
                    algorithm="linsi" if len(job["recs"]) <= 200 else "fftnsi",
                    threads=THREADS)
        trimmed = trimal(aln, os.path.join(ALN, nm + ".trim.aln"))
        tcols = len(read_fasta(trimmed)[0][1])
        if tcols < 100:                   # gappyout too aggressive on tight sets
            trimmed = aln
        tcols = len(read_fasta(aln)[0][1])
    _prefix = os.path.join(TREES, nm)
    if os.environ.get("REUSE_TREES") and os.path.exists(_prefix + ".treefile") \
            and os.path.exists(_prefix + ".iqtree"):
        print("  %s: reusing the existing tree (REUSE_TREES)" % nm)
        tre = _prefix + ".treefile"
    else:
        tre = iqtree(trimmed, _prefix, "DNA" if not job["protein"] else "AA",
                     threads=THREADS, outgroup=job["outgroup"], partition=partition)
    log = open(os.path.join(TREES, nm + ".iqtree"), encoding="utf-8").read()
    model = re.search(r"Model of substitution:\s*(\S+)", log)
    if not model and partition:
        # a partitioned run reports one model per locus, not a single model
        per = re.findall(r"^\s*\d+\s+(\S+)\s+\S*\s*(\w+)\s*$", log, re.M)
        sch = os.path.join(TREES, nm + ".best_scheme.nex")
        models = []
        if os.path.exists(sch):
            models = re.findall(r"charpartition\s+\w+\s*=\s*(.+?);",
                                open(sch, encoding="utf-8").read(), re.S)
            if models:
                models = [x.strip() for x in models[0].replace("\n", " ").split(",")
                          if x.strip()]
        model_str = ("partitioned: " + "; ".join(models)) if models else \
                    "partitioned (per-locus models in the IQ-TREE log)"
    else:
        model_str = model.group(1) if model else ""
    lnl = re.search(r"Log-likelihood of the tree:\s*(-?[\d.]+)", log)
    treestr = open(tre, encoding="utf-8").read().strip()
    sup = re.findall(r"\)(\d+\.?\d*)/(\d+\.?\d*):", treestr)
    stats.append(dict(tree=nm, description=job["title"], n_taxa=len(job["recs"]),
                      alignment_columns=len(read_fasta(aln)[0][1]),
                      trimmed_columns=tcols,
                      model=model_str,
                      log_likelihood=float(lnl.group(1)) if lnl else "",
                      outgroup=job["outgroup"] or "midpoint",
                      n_branches_with_support=len(sup),
                      median_UFboot=sorted(float(b) for _, b in sup)[len(sup) // 2] if sup else "",
                      **isolate_support(tre)))
    summary[nm] = stats[-1]

with open(os.path.join(OUT, "tables", "tableS3_tree_statistics.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(stats[0]))
    w.writeheader()
    w.writerows(stats)
save_json({"trees": summary,
           "concat_partition_columns": {k: "%d-%d" % v for k, v in PARTITION_SPANS.items()},
           "n_assemblies_with_both_loci": len(shared),
           "n_distinct_concat_haplotypes": len(pairs)},
          "s03_phylogeny.json")
print(json.dumps(summary, indent=1))
