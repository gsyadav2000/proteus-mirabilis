"""Step 4 - functional interpretation of the substitutions that survived the
population scan.

Per position: Shannon entropy across the ortholog set, Grantham physicochemical
distance, ESM-2 masked-marginal variant-effect score, burial (CA neighbour
count) and distance to the nearest catalytic/metal-binding residue on the
AlphaFold model.

Writes results/tables/tableS4_variant_effects.csv, results/s04_variant_effects.json
and results/data/*.pdb
"""
import os, re, json, csv, math, urllib.request
from collections import Counter
from common import OUT, DATA, read_fasta, pairwise_identity, save_json

derep = json.load(open(os.path.join(DATA, "derep.json"), encoding="utf-8"))
iso = derep["isolate"]
s02 = json.load(open(os.path.join(OUT, "s02_identity.json"), encoding="utf-8"))

# Grantham (1974) physicochemical distances
_G = """A R N D C Q E G H I L K M F P S T W Y V
A 0 112 111 126 195 91 107 60 86 94 96 106 84 113 27 99 58 148 112 64
R 112 0 86 96 180 43 54 125 29 97 102 26 91 97 103 110 71 101 77 96
N 111 86 0 23 139 46 42 80 68 149 153 94 142 158 91 46 65 174 143 133
D 126 96 23 0 154 61 45 94 81 168 172 101 160 177 108 65 85 181 160 152
C 195 180 139 154 0 154 170 159 174 198 198 202 196 205 169 112 149 215 194 192
Q 91 43 46 61 154 0 29 87 24 109 113 53 101 116 76 68 42 130 99 96
E 107 54 42 45 170 29 0 98 40 134 138 56 126 140 93 80 65 152 122 121
G 60 125 80 94 159 87 98 0 98 135 138 127 127 153 42 56 59 184 147 109
H 86 29 68 81 174 24 40 98 0 94 99 32 87 100 77 89 47 115 83 84
I 94 97 149 168 198 109 134 135 94 0 5 102 10 21 95 142 89 61 33 29
L 96 102 153 172 198 113 138 138 99 5 0 107 15 22 98 145 92 61 36 32
K 106 26 94 101 202 53 56 127 32 102 107 0 95 102 103 121 78 110 85 97
M 84 91 142 160 196 101 126 127 87 10 15 95 0 28 87 135 81 67 36 21
F 113 97 158 177 205 116 140 153 100 21 22 102 28 0 114 155 103 40 22 50
P 27 103 91 108 169 76 93 42 77 95 98 103 87 114 0 74 38 147 110 68
S 99 110 46 65 112 68 80 56 89 142 145 121 135 155 74 0 58 177 144 124
T 58 71 65 85 149 42 65 59 47 89 92 78 81 103 38 58 0 128 92 69
W 148 101 174 181 215 130 152 184 115 61 61 110 67 40 147 177 128 0 37 88
Y 112 77 143 160 194 99 122 147 83 33 36 85 36 22 110 144 92 37 0 55
V 64 96 133 152 192 96 121 109 84 29 32 97 21 50 68 124 69 88 55 0"""
_lines = _G.strip().splitlines()
_cols = _lines[0].split()
GRANTHAM = {}
for ln in _lines[1:]:
    f = ln.split()
    for c, v in zip(_cols, f[1:]):
        GRANTHAM[(f[0], c)] = int(v)


def entropy(col):
    n = sum(col.values())
    return max(0.0, -sum((c / n) * math.log(c / n, 2) for c in col.values() if c))


# ------------------------------------------------------- AlphaFold structures
def afdb(acc, path):
    """AlphaFold DB model; the file-version suffix changes between releases, so
    ask the prediction API first and fall back over the known versions."""
    urls = []
    try:
        api = "https://alphafold.ebi.ac.uk/api/prediction/%s" % acc
        meta = json.loads(urllib.request.urlopen(api, timeout=90).read().decode())
        for m in meta:
            if m.get("pdbUrl"):
                urls.append(m["pdbUrl"])
    except Exception as exc:                                       # noqa: BLE001
        print("  AFDB API lookup failed for %s: %s" % (acc, exc))
    urls += ["https://alphafold.ebi.ac.uk/files/AF-%s-F1-model_v%d.pdb" % (acc, v)
             for v in (6, 5, 4, 3)]
    for u in urls:
        try:
            urllib.request.urlretrieve(u, path)
            if os.path.getsize(path) > 1000:
                print("  AFDB model for %s from %s" % (acc, u))
                return path
        except Exception:                                          # noqa: BLE001
            continue
    print("  AFDB fetch failed for %s" % acc)
    return None


def uniprot_json(url):
    return json.loads(urllib.request.urlopen(url, timeout=120).read().decode())


def find_uniprot(seq, query):
    """Best UniProt entry (by identity to seq) matching query, with an AFDB model."""
    u = ("https://rest.uniprot.org/uniprotkb/search?query=%s&fields=accession,sequence,"
         "xref_alphafolddb&format=json&size=25" % urllib.parse.quote(query))
    try:
        res = uniprot_json(u).get("results", [])
    except Exception as exc:                                       # noqa: BLE001
        print("  UniProt query failed:", exc)
        return None
    best = None
    for e in res:
        s = e["sequence"]["value"]
        has_af = any(x["database"] == "AlphaFoldDB" for x in e.get("uniProtKBCrossReferences", []))
        if not has_af:
            continue
        p, _, _ = pairwise_identity(seq, s, protein=True)
        if best is None or p > best[0]:
            best = (p, e["primaryAccession"], s)
    return best


import urllib.parse  # noqa: E402

STRUCT = {}
# UreC - Swiss-Prot P. mirabilis urease alpha subunit, 567 aa, same length as the isolate
STRUCT["ureC"] = {"uniprot": "P17086", "pct": None}
b = find_uniprot(iso["tpsB"], '(xref:pfam-PF03865) AND (taxonomy_id:584) AND (length:[500 TO 545])')
if b is None:
    b = find_uniprot(iso["tpsB"], '(xref:pfam-PF03865) AND (taxonomy_id:583) AND (length:[500 TO 545])')
STRUCT["tpsB"] = {"uniprot": b[1] if b else None, "pct": round(b[0], 1) if b else None,
                  "seq": b[2] if b else None}

ref_seq = {"ureC": None, "tpsB": STRUCT["tpsB"].get("seq")}
try:
    ref_seq["ureC"] = urllib.request.urlopen(
        "https://rest.uniprot.org/uniprotkb/P17086.fasta", timeout=60
    ).read().decode().split("\n", 1)[1].replace("\n", "")
    STRUCT["ureC"]["pct"] = round(pairwise_identity(iso["ureC"], ref_seq["ureC"], protein=True)[0], 1)
except Exception as exc:                                           # noqa: BLE001
    print("  UniProt P17086 fetch failed:", exc)

# functional-site annotation of UreC from UniProt
SITES = {"ureC": [], "tpsB": []}
try:
    e = uniprot_json("https://rest.uniprot.org/uniprotkb/P17086.json")
    for f in e["features"]:
        if f["type"] in ("Active site", "Binding site"):
            SITES["ureC"].append(dict(pos=f["location"]["start"]["value"], kind=f["type"],
                                      ligand=(f.get("ligand") or {}).get("name", ""),
                                      note=f.get("description", "")))
except Exception as exc:                                           # noqa: BLE001
    print("  UniProt feature fetch failed:", exc)

pdbs = {}
for key, meta in STRUCT.items():
    if meta.get("uniprot"):
        p = afdb(meta["uniprot"], os.path.join(DATA, "AF_%s_%s.pdb" % (key, meta["uniprot"])))
        if p:
            pdbs[key] = p


def ca_coords(pdb):
    out = {}
    plddt = {}
    for ln in open(pdb, encoding="utf-8"):
        if ln.startswith("ATOM") and ln[12:16].strip() == "CA":
            r = int(ln[22:26])
            out[r] = (float(ln[30:38]), float(ln[38:46]), float(ln[46:54]))
            plddt[r] = float(ln[60:66])
    return out, plddt


def dist(a, b):
    return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))


# -------------------------------------------------------------------- ESM-2 --
def esm_scores(seq, variants, model_name="esm2_t33_650M_UR50D"):
    """Masked-marginal log-odds: log P(mut|context) - log P(wt|context)."""
    try:
        import torch, esm
    except Exception as exc:                                       # noqa: BLE001
        print("  ESM-2 unavailable:", exc)
        return {}
    model, alphabet = getattr(esm.pretrained, model_name)()
    model.eval()
    dev = "cuda" if torch.cuda.is_available() else "cpu"
    model = model.to(dev)
    bc = alphabet.get_batch_converter()
    _, _, toks = bc([("p", seq)])
    toks = toks.to(dev)
    out = {}
    with torch.no_grad():
        for pos, wt, mut in variants:
            t = toks.clone()
            t[0, pos] = alphabet.mask_idx                # +1 offset for BOS
            logits = model(t)["logits"]
            lp = torch.log_softmax(logits[0, pos], dim=-1)
            out[pos] = float(lp[alphabet.get_idx(mut)] - lp[alphabet.get_idx(wt)])
    return out


# ------------------------------------------------------------------- assemble
rows = []
keep = [r for r in s02["substitutions"]
        if r["isolate_residue"] != r["majority_residue"]]
for key, label in (("ureC", "UreC"), ("tpsB", "TpsB")):
    d = derep[key]
    seqs = list(d["uniq"].keys())
    iso_seq = iso[key]
    sub = [r for r in keep if r["protein"] == label]
    variants = [(r["position"], r["majority_residue"], r["isolate_residue"]) for r in sub]
    esm = esm_scores(iso_seq, variants)
    coords, plddt = ca_coords(pdbs[key]) if key in pdbs else ({}, {})
    for r in sub:
        p, wt, mt = r["position"], r["majority_residue"], r["isolate_residue"]
        col = Counter(s[p - 1] for s in seqs)
        nb = sum(1 for q, c in coords.items() if q != p and p in coords and dist(coords[p], c) < 10.0)
        near = ""
        if key == "ureC" and coords and SITES["ureC"]:
            ds = sorted((dist(coords[p], coords[s["pos"]]), s) for s in SITES["ureC"] if s["pos"] in coords)
            if ds:
                d0, s0 = ds[0]
                near = "%s %d (%s) at %.1f A" % (s0["kind"], s0["pos"], s0["ligand"] or s0["note"], d0)
        rows.append(dict(protein=label, position=p, majority=wt, isolate=mt,
                         domain=r["domain"],
                         n_genomes=r["n_proteus_genomes"],
                         n_with_isolate_residue=r["n_with_isolate_residue"],
                         pct=r["pct_with_isolate_residue"],
                         shannon_entropy_bits=round(entropy(col), 3),
                         n_residue_types_observed=len(col),
                         grantham_distance=GRANTHAM.get((wt, mt), ""),
                         esm2_log_odds=round(esm[p], 3) if p in esm else "",
                         plddt=round(plddt.get(p, float("nan")), 1) if plddt else "",
                         ca_neighbours_10A=nb,
                         nearest_functional_site=near,
                         verdict=r["verdict"]))

with open(os.path.join(OUT, "tables", "tableS4_variant_effects.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

save_json({"variants": rows, "structures": {k: {kk: vv for kk, vv in v.items() if kk != "seq"}
                                            for k, v in STRUCT.items()},
           "ureC_functional_sites": SITES["ureC"],
           "pdb_files": {k: os.path.basename(v) for k, v in pdbs.items()}},
          "s04_variant_effects.json")
for r in rows:
    print(r["protein"], r["position"], r["majority"] + ">" + r["isolate"],
          "H=%.2f" % r["shannon_entropy_bits"], "G=%s" % r["grantham_distance"],
          "ESM=%s" % r["esm2_log_odds"], r["nearest_functional_site"])
