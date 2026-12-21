"""Step 1 - retrieve and curate every sequence set used downstream.

Writes results/data/*.fasta, results/tables/tableS2_dataset_provenance.tsv
and results/s01_datasets.json
"""
import os, re, csv, json
from collections import Counter, OrderedDict
from common import (OUT, DATA, cached, esearch, efetch, eget, read_fasta,
                    write_fasta, organism, accession, save_json)

ISOLATE = OrderedDict([("PX473043", "16S"), ("PX561323", "ureC"), ("PX561324", "tpsB")])
REF_GENOME = "CP072779.1"

# ---------------------------------------------------------------- isolate ---
gb = cached("isolate.gb", lambda: efetch("nuccore", list(ISOLATE), rettype="gb"))
iso = {}
for block in gb.split("//\n"):
    m = re.search(r"ACCESSION\s+(\S+)", block)
    if not m:
        continue
    acc = m.group(1)
    seq = "".join(re.findall(r"^\s*\d+\s([acgtn ]+)$", block, re.M)).replace(" ", "").upper()
    iso[acc] = seq

codon = {}
bases = "TCAG"
aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for i, b1 in enumerate(bases):
    for j, b2 in enumerate(bases):
        for k, b3 in enumerate(bases):
            codon[b1 + b2 + b3] = aas[i * 16 + j * 4 + k]


def translate(nt):
    return "".join(codon.get(nt[i:i + 3], "X") for i in range(0, len(nt) - 2, 3)).rstrip("*")


iso_16s  = iso["PX473043"]
iso_urec = translate(iso["PX561323"])
iso_tpsb = translate(iso["PX561324"])
assert len(iso_urec) == 567 and len(iso_tpsb) == 519, (len(iso_urec), len(iso_tpsb))

# primers from Table 1 - used to trim the primer footprint off the 16S read
P27F, P1492R = "AGAGTTTGATCACTGGCTCAG", "ACGGCTTTACCTTGTTACGACTT"
iso_16s_trim = iso_16s[len(P27F):len(iso_16s) - len(P1492R) + 1]

write_fasta([("PX473043_P_mirabilis_GC7137_16S", iso_16s)], os.path.join(DATA, "isolate_16S.fna"))
write_fasta([("PX473043_P_mirabilis_GC7137_16S_trimmed", iso_16s_trim)],
            os.path.join(DATA, "isolate_16S_trimmed.fna"))
write_fasta([("UreC_GC7137", iso_urec)], os.path.join(DATA, "isolate_ureC.faa"))
write_fasta([("TpsB_GC7137", iso_tpsb)], os.path.join(DATA, "isolate_tpsB.faa"))

# ------------------------------------------------- type-strain 16S rRNA set --
OUTGROUP_GENERA = ("Morganella", "Providencia", "Escherichia coli")
q_refseq = ('("Proteus"[Organism] OR "Morganella"[Organism] OR "Providencia"[Organism] '
            'OR "Escherichia coli"[Organism]) AND biomol_rrna[PROP] AND srcdb_refseq[PROP] '
            'AND 1300:1700[SLEN]')
q_type = ('("Proteus"[Organism] OR "Morganella"[Organism] OR "Providencia"[Organism]) '
          'AND "16S ribosomal RNA"[Title] AND sequence_from_type[filter] AND 1200:1700[SLEN]')
t_ref = read_fasta(cached("16S_refseq.fna", lambda: efetch("nuccore", esearch("nuccore", q_refseq))), True)
t_gb  = read_fasta(cached("16S_fromtype.fna", lambda: efetch("nuccore", esearch("nuccore", q_type))), True)


def species_of(desc):
    w = desc.split()
    return " ".join(w[1:3]).strip(".,")


pool = {}
for src, recs in (("refseq", t_ref), ("gb", t_gb)):
    for d, s in recs:
        pool.setdefault(species_of(d), []).append((src, d, s))
type16 = []
for sp, v in sorted(pool.items()):
    v.sort(key=lambda x: (x[0] != "refseq", -len(x[2])))
    src, d, s = v[0]
    type16.append(("%s_%s" % (sp.replace(" ", "_"), accession(d)), s))
write_fasta(type16, os.path.join(DATA, "16S_typestrains.fna"))

# ------------------------------------------------------- protein ortholog sets
q_urec = '"Proteus"[Organism] AND "urease subunit alpha"[Title]'
q_tpsb = '"Proteus"[Organism] AND hemolysin[Title] AND 480:560[SLEN]'
urec_all = read_fasta(cached("ureC_proteus.faa", lambda: efetch("protein", esearch("protein", q_urec))), True)
tpsb_all = read_fasta(cached("tpsB_proteus.faa", lambda: efetch("protein", esearch("protein", q_tpsb))), True)

TPSB_FAMILY = re.compile(r"ShlB|FhaC|HecB|HpmB|hemolysin (secretion|activat)", re.I)
urec = [(d, s) for d, s in urec_all if len(s) == 567]
tpsb = [(d, s) for d, s in tpsb_all
        if len(s) == 519 and TPSB_FAMILY.search(d) and "partial" not in d.lower()]

# outgroup orthologs for the protein trees
q_urec_out = ('("Morganella"[Organism] OR "Providencia"[Organism]) AND '
              '"urease subunit alpha"[Title] AND 560:575[SLEN]')
q_tpsb_out = ('("Morganella"[Organism] OR "Providencia"[Organism]) AND hemolysin[Title] '
              'AND 480:600[SLEN]')
urec_out = read_fasta(cached("ureC_outgroup.faa", lambda: efetch("protein", esearch("protein", q_urec_out)[:40])), True)
tpsb_out = read_fasta(cached("tpsB_outgroup.faa", lambda: efetch("protein", esearch("protein", q_tpsb_out)[:60])), True)
tpsb_out = [(d, s) for d, s in tpsb_out if TPSB_FAMILY.search(d) and "partial" not in d.lower()]

write_fasta([(d.split()[0], s) for d, s in urec], os.path.join(DATA, "ureC_orthologs.faa"))
write_fasta([(d.split()[0], s) for d, s in tpsb], os.path.join(DATA, "tpsB_orthologs.faa"))

# ------------------------------------- identical-protein-group genome counts --
def dereplicate(recs):
    uniq = OrderedDict()
    for d, s in recs:
        uniq.setdefault(s, []).append(accession(d))
    return uniq


def ipg_table(reps, tag, chunk=50):
    raw = cached("ipg_%s.tsv" % tag,
                 lambda: "".join(eget("efetch.fcgi", db="protein",
                                      id=",".join(reps[i:i + chunk]),
                                      rettype="ipg", retmode="text")
                                 for i in range(0, len(reps), chunk)))
    groups, hdr = {}, None
    for line in raw.splitlines():
        f = line.split("\t")
        if f and f[0] == "Id":
            hdr = f
            continue
        if not hdr or len(f) < 9:
            continue
        d = dict(zip(hdr, f))
        g = groups.setdefault(d["Id"], {"prots": set(), "asm": {}})
        g["prots"].add(d["Protein"])
        asm = d.get("Assembly") or d.get("Nucleotide Accession") or ""
        if asm:
            g["asm"][asm] = d.get("Organism", "")
    return groups


u_uniq, t_uniq = dereplicate(urec), dereplicate(tpsb)
ipg_u = ipg_table([v[0] for v in u_uniq.values()], "ureC")
ipg_t = ipg_table([v[0] for v in t_uniq.values()], "tpsB")


def acc_to_assemblies(groups):
    m = {}
    for g in groups.values():
        for p in g["prots"]:
            m[p] = g["asm"]
    return m


json_out = {
    "reference_genome": REF_GENOME,
    "isolate": {
        "PX473043": {"gene": "16S rRNA (partial)", "length_bp": len(iso_16s),
                     "length_bp_primer_trimmed": len(iso_16s_trim)},
        "PX561323": {"gene": "ureC", "length_bp": len(iso["PX561323"]), "protein_aa": len(iso_urec)},
        "PX561324": {"gene": "tpsB", "length_bp": len(iso["PX561324"]), "protein_aa": len(iso_tpsb)},
    },
    "n_type_strain_16S": len(type16),
    "n_proteus_type_strain_16S": sum(1 for n, _ in type16 if n.startswith("Proteus")),
    "proteus_species_with_type_16S": sorted(n.split("_")[1] for n, _ in type16 if n.startswith("Proteus")),
    "ureC": {"n_records_full_length": len(urec), "n_distinct_sequences": len(u_uniq),
             "n_assemblies": len({a for g in ipg_u.values() for a in g["asm"]
                                  if g["asm"][a].startswith("Proteus")})},
    "tpsB": {"n_records_full_length": len(tpsb), "n_distinct_sequences": len(t_uniq),
             "n_assemblies": len({a for g in ipg_t.values() for a in g["asm"]
                                  if g["asm"][a].startswith("Proteus")})},
    "n_outgroup_ureC": len(urec_out), "n_outgroup_tpsB": len(tpsb_out),
}
save_json(json_out, "s01_datasets.json")

with open(os.path.join(OUT, "tables", "tableS2_dataset_provenance.tsv"), "w",
          newline="", encoding="utf-8") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["dataset", "accession", "organism", "length", "description"])
    for acc, gene in ISOLATE.items():
        w.writerow(["isolate", acc, "Proteus mirabilis GC7137", len(iso[acc]), gene])
    for n, s in type16:
        w.writerow(["16S_type_strain", n.rsplit("_", 1)[-1], n.rsplit("_", 1)[0].replace("_", " "), len(s), "16S rRNA"])
    for d, s in urec:
        w.writerow(["ureC_ortholog", accession(d), organism(d), len(s), "urease subunit alpha"])
    for d, s in tpsb:
        w.writerow(["tpsB_ortholog", accession(d), organism(d), len(s), "ShlB/FhaC/HecB-family TpsB"])

# hand the dereplicated sets plus genome maps to later steps
with open(os.path.join(DATA, "derep.json"), "w", encoding="utf-8") as fh:
    json.dump({
        "ureC": {"uniq": {s: v for s, v in u_uniq.items()},
                 "acc2asm": {k: v for k, v in acc_to_assemblies(ipg_u).items()},
                 "org": {accession(d): organism(d) for d, _ in urec}},
        "tpsB": {"uniq": {s: v for s, v in t_uniq.items()},
                 "acc2asm": {k: v for k, v in acc_to_assemblies(ipg_t).items()},
                 "org": {accession(d): organism(d) for d, _ in tpsb}},
        "isolate": {"ureC": iso_urec, "tpsB": iso_tpsb,
                    "16S": iso_16s, "16S_trimmed": iso_16s_trim},
        "outgroups": {"ureC": urec_out, "tpsB": tpsb_out},
    }, fh)

print(json.dumps(json_out, indent=1))
