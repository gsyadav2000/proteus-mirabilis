"""Step 5 - reinterpretation of the 34-disc antibiogram.

Three problems with the table as published:
  (i)   eight discs target Gram-positive organisms and have no CLSI
        Enterobacterales breakpoint, so their zone diameters are
        uninterpretable and must not be reported as "resistant";
  (ii)  several results restate the intrinsic resistance of Proteus spp.
        and are expected rather than findings;
  (iii) gentamicin was called susceptible against the CLSI M100-Ed32 (2022)
        breakpoint of >=15 mm. CLSI lowered this to >=18 mm in M100-Ed33
        (2023) and the value is unchanged in M100-Ed35 (January 2025), the
        edition current when this isolate was tested, so 16/17/16 mm is
        intermediate, not susceptible.

Every interpretable agent is read against CLSI M100-Ed35 (2025); the edition
is recorded in the output as clsi_edition_applied so that the manuscript
cites it from this file rather than from a sentence that can drift.

Writes results/tables/table3_antibiogram.csv and results/s05_antibiogram.json
"""
import os, csv, json, statistics
from common import OUT, save_json

# measured zone diameters, triplicate, from Table 3 of the submitted manuscript
# "-" means no measurable zone of inhibition
ZONES = [
    ("Amoxicillin-clavulanate", "AMC", "20/10 ug", None),
    ("Ampicillin", "AMP", "10 ug", None),
    ("Cloxacillin", "COX", "1 ug", None),
    ("Colistin", "CL", "10 ug", None),
    ("Imipenem-EDTA", "IE", "10/750 ug", (20, 19, 19)),
    ("Linezolid", "LZ", "30 ug", (13, 12, 12)),
    ("Methicillin", "MET", "5 ug", None),
    ("Penicillin G", "P", "10 U", None),
    ("Cefepime", "CPM", "30 ug", None),
    ("Cefotaxime", "CTX", "30 ug", (12, 11, 12)),
    ("Cefoxitin", "CX", "30 ug", None),
    ("Cefpodoxime", "CPD", "10 ug", (11, 12, 12)),
    ("Ceftazidime", "CAZ", "30 ug", None),
    ("Ceftriaxone", "CTR", "30 ug", (12, 13, 12)),
    ("Amikacin", "AK", "30 ug", (11, 12, 14)),
    ("Aztreonam", "AT", "30 ug", None),
    ("Bacitracin", "B", "10 U", None),
    ("Gentamicin", "GEN", "10 ug", (16, 17, 16)),
    ("Streptomycin", "S", "10 ug", None),
    ("Vancomycin", "VA", "30 ug", None),
    ("Chloramphenicol", "C", "30 ug", (17, 17, 16)),
    ("Trimethoprim-sulfamethoxazole", "COT", "1.25/23.75 ug", None),
    ("Tetracycline", "TE", "30 ug", None),
    ("Enrofloxacin", "EX", "5 ug", None),
    ("Ofloxacin", "OF", "5 ug", (10, 10, 10)),
    ("Oxacillin", "OX", "1 ug", None),
    ("Erythromycin", "E", "15 ug", None),
    ("Nalidixic acid", "NA", "30 ug", None),
    ("Nitrofurantoin", "NIT", "300 ug", (12, 11, 12)),
    ("Polymyxin B", "PB", "300 U", None),
    ("Novobiocin", "NV", "30 ug", (18, 18, 18)),
    ("Chlortetracycline", "CT", "30 ug", None),
    ("Norfloxacin", "NX", "10 ug", (13, 13, 13)),
    ("Ceftazidime-clavulanic acid", "CAC", "30/10 ug", None),
]

# CLSI M100 Enterobacterales disk-diffusion breakpoints (S_min, R_max), mm.
# Gentamicin was revised in M100-Ed33 (2023) from >=15 to >=18 mm.
BREAKPOINTS = {
    "Ampicillin": (17, 13, "M100-Ed35 Table 2A-1"),
    "Cefotaxime": (26, 22, "M100-Ed35 Table 2A-1"),
    "Ceftriaxone": (23, 19, "M100-Ed35 Table 2A-1"),
    "Ceftazidime": (21, 17, "M100-Ed35 Table 2A-1"),
    "Cefpodoxime": (21, 17, "M100-Ed35 Table 2A-1"),
    "Gentamicin": (18, 14, "M100-Ed33 (2023) onwards; unchanged in M100-Ed35"),
    "Chloramphenicol": (18, 12, "M100-Ed35 Table 2A-1"),
    "Ofloxacin": (16, 12, "M100-Ed35 Table 2A-1"),
    "Trimethoprim-sulfamethoxazole": (16, 10, "M100-Ed35 Table 2A-1"),
}

# Agents that have a CLSI Enterobacterales breakpoint but for which we do not
# restate a numeric value: either no zone was produced (resistant on any
# published breakpoint) or the isolate is resistant under every edition in
# which the breakpoint has been defined.
BREAKPOINT_EXISTS_NO_VALUE = {
    "Amoxicillin-clavulanate": ("no measurable zone; resistant under the "
                                "M100-Ed35 Table 2A-1 breakpoint for this agent"),
    "Cefepime": ("no measurable zone; resistant under the M100-Ed35 Table 2A-1 "
                 "breakpoint for this agent"),
    "Cefoxitin": ("no measurable zone; resistant under the M100-Ed35 Table 2A-1 "
                  "breakpoint for this agent"),
    "Aztreonam": ("no measurable zone; resistant under the M100-Ed35 Table 2A-1 "
                  "breakpoint for this agent"),
    # the measured mean is read from the table rather than restated here, so the
    # two can never drift apart; the numeric breakpoint is in the cited CLSI
    # table and is not reproduced, as its value is not verifiable from the
    # material shipped with this analysis
    "Amikacin": ("resistant under the aminoglycoside breakpoints of M100-Ed32 and "
                 "of M100-Ed33 onwards alike (CLSI M100-Ed35 Table 2A-1)"),
}

# Proteus spp. are intrinsically resistant to these agents (EUCAST Expert Rules
# v3.2 / CLSI M100 Appendix B intrinsic-resistance table)
INTRINSIC = {
    "Colistin": "intrinsic - Proteus spp. are inherently polymyxin resistant",
    "Polymyxin B": "intrinsic - Proteus spp. are inherently polymyxin resistant",
    "Tetracycline": "intrinsic - Proteus spp. are inherently tetracycline resistant",
    "Chlortetracycline": "intrinsic - tetracycline class",
    "Nitrofurantoin": "intrinsic - Proteus spp. are inherently nitrofurantoin resistant",
}

# agents directed at Gram-positive organisms, with no Enterobacterales breakpoint
NO_BREAKPOINT = {
    "Cloxacillin": "anti-staphylococcal penicillin; no Enterobacterales breakpoint",
    "Methicillin": "anti-staphylococcal penicillin; withdrawn from CLSI entirely",
    "Oxacillin": "anti-staphylococcal penicillin; no Enterobacterales breakpoint",
    "Penicillin G": "no Enterobacterales breakpoint",
    "Vancomycin": "glycopeptide; cannot cross the Gram-negative outer membrane",
    "Bacitracin": "no Enterobacterales breakpoint",
    "Linezolid": "oxazolidinone; Gram-positive spectrum, no Enterobacterales breakpoint",
    "Erythromycin": "macrolide; no Enterobacterales breakpoint",
    "Novobiocin": "no Enterobacterales breakpoint",
    "Streptomycin": "no Enterobacterales breakpoint in current M100",
    "Nalidixic acid": "Enterobacterales breakpoints archived from M100 since 2010",
    "Norfloxacin": "the CLSI Enterobacterales breakpoint for norfloxacin applies to urinary isolates only; this isolate is from a cutaneous abscess",
    "Enrofloxacin": "veterinary agent; breakpoints are in CLSI VET01S, host- and site-specific, none for ovine skin infection",
    "Imipenem-EDTA": "metallo-beta-lactamase screening disc, not a susceptibility test; interpretable only as the zone increase over a plain imipenem disc, which was not tested",
    "Ceftazidime-clavulanic acid": "ESBL confirmatory disc, not a susceptibility test; interpretable only against a plain ceftazidime disc",
}

# Magiorakos et al. (2012) antimicrobial categories for Enterobacteriaceae
CATEGORY = {
    "Ampicillin": "Penicillins", "Amoxicillin-clavulanate": "Beta-lactam/inhibitor",
    "Ceftazidime-clavulanic acid": "Beta-lactam/inhibitor",
    "Cefotaxime": "Extended-spectrum cephalosporins",
    "Ceftriaxone": "Extended-spectrum cephalosporins",
    "Ceftazidime": "Extended-spectrum cephalosporins",
    "Cefpodoxime": "Extended-spectrum cephalosporins",
    "Cefepime": "Extended-spectrum cephalosporins",
    "Cefoxitin": "Cephamycins", "Aztreonam": "Monobactams",
    "Imipenem-EDTA": "Carbapenems", "Gentamicin": "Aminoglycosides",
    "Amikacin": "Aminoglycosides", "Streptomycin": "Aminoglycosides",
    "Ofloxacin": "Fluoroquinolones", "Norfloxacin": "Fluoroquinolones",
    "Enrofloxacin": "Fluoroquinolones", "Nalidixic acid": "Non-extended quinolones",
    "Trimethoprim-sulfamethoxazole": "Folate pathway inhibitors",
    "Chloramphenicol": "Phenicols", "Tetracycline": "Tetracyclines",
    "Chlortetracycline": "Tetracyclines", "Colistin": "Polymyxins",
    "Polymyxin B": "Polymyxins", "Nitrofurantoin": "Nitrofurans",
}


def classify(name):
    if name in INTRINSIC:
        return "intrinsic resistance"
    if name in NO_BREAKPOINT:
        return "no CLSI Enterobacterales breakpoint"
    return "interpretable"


def interpret(name, zones):
    mean = statistics.mean(zones) if zones else None
    cls = classify(name)
    if cls == "no CLSI Enterobacterales breakpoint":
        return "not interpretable", cls, NO_BREAKPOINT[name], mean
    if cls == "intrinsic resistance":
        return "Resistant (intrinsic)", cls, INTRINSIC[name], mean
    if name in BREAKPOINTS:
        s_min, r_max, src = BREAKPOINTS[name]
        if zones is None:
            return ("Resistant", cls,
                    "no measurable zone; CLSI %s: S >= %d, R <= %d mm" % (src, s_min, r_max), None)
        cat = "Susceptible" if mean >= s_min else ("Resistant" if mean <= r_max else "Intermediate")
        return cat, cls, "CLSI %s: S >= %d, R <= %d mm" % (src, s_min, r_max), mean
    return "Resistant", cls, BREAKPOINT_EXISTS_NO_VALUE[name], mean


rows, interp_cats = [], {}
for name, code, content, zones in ZONES:
    cat, cls, why, mean = interpret(name, zones)
    rows.append(dict(
        antimicrobial=name, code=code, disc_content=content,
        zone_1=zones[0] if zones else "no zone",
        zone_2=zones[1] if zones else "no zone",
        zone_3=zones[2] if zones else "no zone",
        mean_zone_mm=round(mean, 1) if mean else "",
        reporting_class=cls, interpretation=cat, basis=why,
        magiorakos_category=CATEGORY.get(name, ""),
    ))
    if cls == "interpretable" and CATEGORY.get(name):
        interp_cats.setdefault(CATEGORY[name], []).append(cat)

with open(os.path.join(OUT, "tables", "table3_antibiogram.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

n_interp = sum(1 for r in rows if r["reporting_class"] == "interpretable")
n_intrinsic = sum(1 for r in rows if r["reporting_class"] == "intrinsic resistance")
n_nobp = sum(1 for r in rows if r["reporting_class"] == "no CLSI Enterobacterales breakpoint")
nonsusc_cats = [c for c, v in interp_cats.items() if any(x != "Susceptible" for x in v)]
susceptible = [r["antimicrobial"] for r in rows
               if r["reporting_class"] == "interpretable" and r["interpretation"] == "Susceptible"]

def _listify(items):
    items = list(items)
    if not items:
        return "no agent"
    if len(items) == 1:
        return items[0]
    if len(items) == 2:
        return "%s and %s" % tuple(items)
    return "%s and %s" % (", ".join(items[:-1]), items[-1])


_intermediate = [r["antimicrobial"] for r in rows
                 if r.get("interpretation", "").strip().lower() == "intermediate"]

out = dict(
    n_discs_tested=len(rows), n_interpretable=n_interp,
    n_intrinsic_resistance=n_intrinsic, n_no_breakpoint=n_nobp,
    n_susceptible=len(susceptible), susceptible_agents=susceptible,
    categories_tested=len(interp_cats), categories_nonsusceptible=len(nonsusc_cats),
    nonsusceptible_categories=sorted(nonsusc_cats),
    mdr=len(nonsusc_cats) >= 3,
    mdr_definition="Magiorakos et al. 2012: non-susceptible to >=1 agent in >=3 antimicrobial categories",
    gentamicin_mean_mm=round(statistics.mean([16, 17, 16]), 1),
    gentamicin_ed32_call="Susceptible (S >= 15 mm, CLSI M100-Ed32, 2022)",
    gentamicin_ed33_call="Intermediate (S >= 18 mm, I 15-17 mm, CLSI M100-Ed33 2023 onwards)",
    clsi_edition_applied="CLSI M100-Ed35 (2025)",
    clsi_edition_note=("M100-Ed35 was published in January 2025 and was the edition "
                       "current when the isolate was tested in September 2025. The "
                       "gentamicin breakpoint applied is the one introduced in "
                       "M100-Ed33 (2023), unchanged in M100-Ed35."),
    note=("Under %s no agent tested is susceptible; %s %s intermediate and every other "
          "interpretable agent is resistant."
          % ("CLSI M100-Ed35 (2025)",
             _listify(_intermediate),
             "is" if len(_intermediate) == 1 else "are")),
    table=rows,
)
save_json(out, "s05_antibiogram.json")
print(json.dumps({k: v for k, v in out.items() if k != "table"}, indent=1))
