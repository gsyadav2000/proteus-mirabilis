"""Step 2 - species assignment by sequence identity, and a population-scale
scan for substitutions private to the ovine isolate.

Writes results/tables/table4_16S_identity.csv,
       results/tables/table5_multilocus_identity.csv,
       results/tables/table6_substitution_frequency.csv,
       results/s02_identity.json
"""
import os, json, csv
from collections import Counter, OrderedDict
from common import OUT, DATA, read_fasta, pairwise_identity, organism, accession, save_json

derep = json.load(open(os.path.join(DATA, "derep.json"), encoding="utf-8"))
iso = derep["isolate"]
type16 = read_fasta(os.path.join(DATA, "16S_typestrains.fna"))

# ------------------------------------------------- Table 4: 16S vs type strains
rows16 = []
for name, seq in type16:
    parts = name.split("_")
    sp = " ".join(parts[:2])
    acc = "_".join(parts[2:])
    pt, dt, lt = pairwise_identity(iso["16S_trimmed"], seq)
    pd_, dd, ld = pairwise_identity(iso["16S"], seq)
    rows16.append(dict(species=sp, accession=acc, aligned_bp=lt,
                       pct_identity_trimmed=round(pt, 2), differences_trimmed=dt,
                       pct_identity_as_deposited=round(pd_, 2),
                       genus="Proteus" if sp.startswith("Proteus") else "outgroup"))
rows16.sort(key=lambda r: -r["pct_identity_trimmed"])
with open(os.path.join(OUT, "tables", "table4_16S_identity.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows16[0]))
    w.writeheader()
    w.writerows(rows16)

prot_rows = [r for r in rows16 if r["genus"] == "Proteus"]
best16, next16 = prot_rows[0], prot_rows[1]

# ------------------------------------ Table 5: protein identity per species ---
def best_per_species(iso_seq, uniq, orgmap):
    out = {}
    for seq, accs in uniq.items():
        sp = orgmap.get(accs[0], "?")
        if not sp.startswith("Proteus"):
            continue
        sp = " ".join(sp.split()[:2])
        if sp.endswith(("sp.", "sp")) or len(sp.split()) < 2:
            continue
        p, _, _ = pairwise_identity(iso_seq, seq, protein=True)
        if p > out.get(sp, (0, ""))[0]:
            out[sp] = (p, accs[0])
    return out


bu = best_per_species(iso["ureC"], derep["ureC"]["uniq"], derep["ureC"]["org"])
bt = best_per_species(iso["tpsB"], derep["tpsB"]["uniq"], derep["tpsB"]["org"])
species = sorted(set(bu) | set(bt), key=lambda s: -bu.get(s, (0,))[0])
rows5 = []
for sp in species:
    m16 = next((r for r in rows16 if r["species"] == sp), None)
    rows5.append(dict(species=sp,
                      pct_16S=m16["pct_identity_trimmed"] if m16 else "",
                      pct_ureC=round(bu[sp][0], 2) if sp in bu else "",
                      ureC_accession=bu[sp][1] if sp in bu else "",
                      pct_tpsB=round(bt[sp][0], 2) if sp in bt else "",
                      tpsB_accession=bt[sp][1] if sp in bt else ""))
with open(os.path.join(OUT, "tables", "table5_multilocus_identity.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows5[0]))
    w.writeheader()
    w.writerows(rows5)

# ------------------------- Table 6: genome-level residue frequency per position
def genome_counts(protein_key, positions=None):
    d = derep[protein_key]
    uniq, acc2asm = d["uniq"], d["acc2asm"]
    iso_seq = iso[protein_key]
    L = len(iso_seq)
    positions = positions or range(1, L + 1)
    rep = {accs[0]: seq for seq, accs in uniq.items()}
    per_pos = {}
    for p in positions:
        cg, cm, seen = Counter(), Counter(), set()
        for acc, seq in rep.items():
            for asm, org_ in acc2asm.get(acc, {("NA_" + acc): "Proteus sp."}).items():
                if not org_.startswith("Proteus") or asm in seen:
                    continue
                seen.add(asm)
                cg[seq[p - 1]] += 1
                if org_.startswith("Proteus mirabilis"):
                    cm[seq[p - 1]] += 1
        per_pos[p] = (cg, cm)
    return per_pos, len(rep)


def verify_positions_by_alignment(protein_key, positions):
    """The ortholog sets are filtered to the isolate's exact length, so a raw
    sequence index is the same evolutionary position in every member *unless*
    some sequence carries compensating indels. That assumption is not safe by
    inspection, so it is tested: the set is aligned with MAFFT, each isolate
    position is mapped to its alignment column, and the assembly-weighted
    residue counts are recomputed from the column and compared with the
    raw-index counts. Any disagreement raises."""
    import subprocess, tempfile as _tf
    d = derep[protein_key]
    uniq, acc2asm, iso_seq = d["uniq"], d["acc2asm"], iso[protein_key]
    rep = {accs[0]: seq for seq, accs in uniq.items()}
    fa = _tf.NamedTemporaryFile("w", suffix=".faa", delete=False)
    fa.write(">ISOLATE\n%s\n" % iso_seq)
    for acc, seq in rep.items():
        fa.write(">%s\n%s\n" % (acc, seq))
    fa.close()
    mafft = os.path.join(os.environ.get("PHYLO_BIN", ""), "mafft-linsi")
    txt = subprocess.run([mafft, "--quiet", "--thread",
                          os.environ.get("THREADS", "4"), "--amino", fa.name],
                         capture_output=True, text=True, check=True).stdout
    os.unlink(fa.name)
    aln, name = {}, None
    for line in txt.splitlines():
        if line.startswith(">"):
            name = line[1:].strip(); aln[name] = []
        elif name:
            aln[name].append(line.strip())
    aln = {k: "".join(v) for k, v in aln.items()}
    col, n = {}, 0
    for c, ch in enumerate(aln["ISOLATE"]):
        if ch != "-":
            n += 1; col[n] = c
    checked = []
    for pos in positions:
        c = col[pos]
        raw, algn, sr, sa = Counter(), Counter(), set(), set()
        for acc, seq in rep.items():
            for asm, org in acc2asm.get(acc, {}).items():
                if not org.startswith("Proteus"):
                    continue
                if asm not in sr:
                    sr.add(asm); raw[seq[pos - 1]] += 1
                if asm not in sa:
                    sa.add(asm); algn[aln[acc][c]] += 1
        if raw != algn:
            raise SystemExit(
                "ERROR: %s position %d - raw-index counts %s disagree with "
                "alignment-column counts %s. The population frequencies are "
                "not safe; rebuild them from alignment columns."
                % (protein_key, pos, dict(raw), dict(algn)))
        checked.append(pos)
    return dict(protein=protein_key, n_sequences_aligned=len(rep),
                alignment_width=len(aln["ISOLATE"]),
                positions_verified=checked, agrees_with_raw_index=True)


CLAIMED = {"tpsB": [77, 125, 223, 297, 425], "ureC": [318]}
DOMAIN = {
    ("ureC", 318): "Amidohydro_1 (catalytic (beta/alpha)8 barrel)",
    ("ureC", 390): "Amidohydro_1",
    ("tpsB", 77): "POTRA_2", ("tpsB", 125): "POTRA_3",
    ("tpsB", 223): "ShlB beta-barrel", ("tpsB", 297): "ShlB beta-barrel",
    ("tpsB", 418): "ShlB beta-barrel", ("tpsB", 425): "ShlB beta-barrel",
}

scan, summary = {}, {}
for key in ("ureC", "tpsB"):
    per_pos, n_distinct = genome_counts(key)
    iso_seq = iso[key]
    rare = []
    for p, (cg, cm) in per_pos.items():
        n = sum(cg.values())
        k = cg.get(iso_seq[p - 1], 0)
        if n and k / n < 0.02:
            rare.append(p)
    scan[key] = dict(per_pos=per_pos, rare=rare, n_distinct=n_distinct,
                     n_genomes=sum(per_pos[1][0].values()),
                     n_genomes_pm=sum(per_pos[1][1].values()))
    summary[key] = dict(n_distinct=n_distinct, n_genomes=scan[key]["n_genomes"],
                        n_genomes_pm=scan[key]["n_genomes_pm"],
                        rare_positions=rare)

rows6 = []
for key in ("ureC", "tpsB"):
    iso_seq = iso[key]
    pos_set = sorted(set(scan[key]["rare"]) | set(CLAIMED[key]))
    for p in pos_set:
        cg, cm = scan[key]["per_pos"][p]
        n, npm = sum(cg.values()), sum(cm.values())
        res = iso_seq[p - 1]
        k, kpm = cg.get(res, 0), cm.get(res, 0)
        major, majn = cg.most_common(1)[0]
        pct = 100.0 * k / n
        if res == major:
            verdict = "isolate carries the majority residue - no substitution"
        elif k == 0:
            verdict = "private to GC7137 (0 of %d genomes)" % n
        elif pct < 0.1:
            verdict = "essentially private (%d of %d genomes)" % (k, n)
        elif pct < 2:
            verdict = "rare variant (%.2f%%) - not unique" % pct
        else:
            verdict = "common polymorphism (%.1f%%) - not a marker" % pct
        rows6.append(dict(protein={"ureC": "UreC", "tpsB": "TpsB"}[key], position=p,
                          majority_residue=major, isolate_residue=res,
                          domain=DOMAIN.get((key, p), ""),
                          n_proteus_genomes=n, n_with_isolate_residue=k,
                          pct_with_isolate_residue=round(pct, 3),
                          n_pmirabilis_genomes=npm, n_pm_with_isolate_residue=kpm,
                          majority_pct=round(100.0 * majn / n, 2),
                          residue_distribution="; ".join("%s:%d" % x for x in cg.most_common(5)),
                          claimed_in_original=p in CLAIMED[key], verdict=verdict))
with open(os.path.join(OUT, "tables", "table6_substitution_frequency.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows6[0]))
    w.writeheader()
    w.writerows(rows6)

# every reported position is re-counted from an explicit multiple alignment and
# must agree with the raw-index count; this raises if it does not
ALIGNMENT_CHECK = []
for _k in ("ureC", "tpsB"):
    _pos = sorted(set(r["position"] for r in rows6
                      if r["protein"] == {"ureC": "UreC", "tpsB": "TpsB"}[_k]))
    _res = verify_positions_by_alignment(_k, _pos)
    ALIGNMENT_CHECK.append(_res)
    print("  alignment check %-5s %d sequences, width %d, %d positions agree"
          % (_k, _res["n_sequences_aligned"], _res["alignment_width"],
             len(_res["positions_verified"])))

# closest single ortholog, for the "differs from the nearest relative only by" line
def closest(iso_seq, uniq):
    best = (0, None)
    for seq, accs in uniq.items():
        m = sum(a == b for a, b in zip(iso_seq, seq))
        if m > best[0]:
            best = (m, (accs[0], seq))
    acc, seq = best[1]
    diffs = [(i + 1, seq[i], iso_seq[i]) for i in range(len(iso_seq)) if seq[i] != iso_seq[i]]
    return dict(accession=acc, pct=round(100.0 * best[0] / len(iso_seq), 2), differences=diffs)


out = {
    "16S": {
        "best_species": best16["species"], "best_accession": best16["accession"],
        "best_pct_trimmed": best16["pct_identity_trimmed"],
        "best_pct_as_deposited": best16["pct_identity_as_deposited"],
        "best_differences_trimmed": best16["differences_trimmed"],
        "second_species": next16["species"], "second_pct": next16["pct_identity_trimmed"],
        "margin_pct_points": round(best16["pct_identity_trimmed"] - next16["pct_identity_trimmed"], 2),
        "n_proteus_species_above_98_7": sum(1 for r in prot_rows if r["pct_identity_trimmed"] >= 98.7),
        "n_proteus_species_compared": len(prot_rows),
        "min_proteus_identity": min(r["pct_identity_trimmed"] for r in prot_rows),
    },
    "ureC": {"best_species": max(bu, key=lambda s: bu[s][0]),
             "best_pct": round(max(v[0] for v in bu.values()), 2),
             "next_pct": round(sorted((v[0] for v in bu.values()), reverse=True)[1], 2),
             "closest_ortholog": closest(iso["ureC"], derep["ureC"]["uniq"])},
    "tpsB": {"best_species": max(bt, key=lambda s: bt[s][0]),
             "best_pct": round(max(v[0] for v in bt.values()), 2),
             "next_pct": round(sorted((v[0] for v in bt.values()), reverse=True)[1], 2),
             "closest_ortholog": closest(iso["tpsB"], derep["tpsB"]["uniq"])},
    "population": summary,
    "substitutions": rows6,
}
out["ureC"]["margin_pct_points"] = round(out["ureC"]["best_pct"] - out["ureC"]["next_pct"], 2)
out["tpsB"]["margin_pct_points"] = round(out["tpsB"]["best_pct"] - out["tpsB"]["next_pct"], 2)
out["alignment_verification"] = ALIGNMENT_CHECK
save_json(out, "s02_identity.json")

# per-position counts for the figure
with open(os.path.join(DATA, "position_counts.json"), "w", encoding="utf-8") as fh:
    json.dump({k: {str(p): {"genus": dict(v[0]), "pmirabilis": dict(v[1])}
                   for p, v in scan[k]["per_pos"].items()
                   if p in set(scan[k]["rare"]) | set(CLAIMED[k])} for k in scan}, fh)

print(json.dumps({k: v for k, v in out.items() if k != "substitutions"}, indent=1)[:2500])
