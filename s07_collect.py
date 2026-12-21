"""Step 7 - merge every stage into analysis_numbers.json, the single version of
record for all quantitative statements in the manuscript."""
import os, sys, json, glob, platform, subprocess, datetime
from common import OUT, DATA, sha256, save_json, SEED

parts = {}
for f in sorted(glob.glob(os.path.join(OUT, "s[0-9][0-9]_*.json"))):
    parts[os.path.basename(f)[:-5]] = json.load(open(f, encoding="utf-8"))


def version(mod):
    try:
        return __import__("importlib.metadata", fromlist=["version"]).version(mod)
    except Exception:                                              # noqa: BLE001
        return None


def tool_version(exe, flag="--version"):
    try:
        r = subprocess.run([exe, flag], capture_output=True, text=True, timeout=60)
        return (r.stdout + r.stderr).strip().splitlines()[0][:120]
    except Exception:                                              # noqa: BLE001
        return None


PHYLO_BIN = os.environ.get("PHYLO_BIN", "/home/ghanshyam/miniconda3/envs/phylo/bin")
prov = dict(
    generated_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
    host=platform.node(), platform=platform.platform(),
    python=sys.version.split()[0], seed=SEED,
    libraries={m: version(m) for m in ("biopython", "numpy", "matplotlib", "pandas",
                                       "torch", "fair-esm")},
    tools={"mafft": tool_version(os.path.join(PHYLO_BIN, "mafft")),
           "trimal": tool_version(os.path.join(PHYLO_BIN, "trimal"), "--version"),
           "iqtree": tool_version(os.path.join(PHYLO_BIN, "iqtree3"), "--version")
                     or tool_version(os.path.join(PHYLO_BIN, "iqtree"), "--version")},
    databases="NCBI Nucleotide / Protein / Identical Protein Groups, UniProtKB, "
              "AlphaFold DB, Pfam (via InterPro)",
)

figs = {}
for fc in glob.glob(os.path.join(OUT, "figure_checksums*.txt")):
    for ln in open(fc, encoding="utf-8"):
        fields = ln.split()
        if len(fields) == 2:
            figs[fields[1]] = fields[0]

numbers = {"provenance": prov, "figure_sha256": figs}
for k, v in parts.items():
    numbers[k] = v if isinstance(v, dict) else {"records": v}
save_json(numbers, "analysis_numbers.json")
print(json.dumps(prov, indent=1))
print("sections:", sorted(parts))
