"""Shared helpers for the Proteus mirabilis GC7137 sequence-analysis pipeline."""
import os, re, json, time, hashlib, subprocess, urllib.request, urllib.parse
from collections import Counter

PHYLO_BIN = os.environ.get("PHYLO_BIN", "/home/ghanshyam/miniconda3/envs/phylo/bin")
OUT       = os.environ.get("OUTDIR", "results")
DATA      = os.path.join(OUT, "data")
EB        = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
SEED      = 20260101

for d in (OUT, DATA, os.path.join(OUT, "trees"), os.path.join(OUT, "tables"),
          os.path.join(OUT, "figures"), os.path.join(OUT, "aln")):
    os.makedirs(d, exist_ok=True)


# ---------------------------------------------------------------- NCBI access
def eget(cgi, **kw):
    url = EB + cgi + "?" + urllib.parse.urlencode(kw)
    last = None
    for attempt in range(5):
        try:
            return urllib.request.urlopen(url, timeout=300).read().decode("utf-8", "replace")
        except Exception as exc:                                   # noqa: BLE001
            last = exc
            time.sleep(3 * (attempt + 1))
    raise RuntimeError("NCBI request failed after 5 attempts: %s" % last)


def esearch(db, term, retmax=5000):
    return re.findall(r"<Id>(\d+)</Id>", eget("esearch.fcgi", db=db, term=term, retmax=retmax))


def efetch(db, ids, rettype="fasta", chunk=200):
    out = []
    for i in range(0, len(ids), chunk):
        out.append(eget("efetch.fcgi", db=db, id=",".join(ids[i:i + chunk]),
                        rettype=rettype, retmode="text"))
        time.sleep(0.4)
    return "".join(out)


def cached(name, fn):
    """Fetch once, reuse on re-runs so the pipeline is re-executable offline."""
    path = os.path.join(DATA, name)
    if os.path.exists(path) and os.path.getsize(path) > 0:
        return open(path, encoding="utf-8").read()
    text = fn()
    open(path, "w", encoding="utf-8").write(text)
    return text


# -------------------------------------------------------------- FASTA parsing
def read_fasta(path_or_text, is_text=False):
    txt = path_or_text if is_text else open(path_or_text, encoding="utf-8").read()
    recs, name, buf = [], None, []
    for line in txt.splitlines():
        if line.startswith(">"):
            if name is not None:
                recs.append((name, "".join(buf)))
            name, buf = line[1:].strip(), []
        elif line.startswith((";", "#", "!")) and name is None:
            continue
        else:
            buf.append(line.strip())
    if name is not None:
        recs.append((name, "".join(buf)))
    return recs


def write_fasta(recs, path, width=60):
    with open(path, "w", encoding="utf-8") as fh:
        for name, seq in recs:
            fh.write(">%s\n" % name)
            for i in range(0, len(seq), width):
                fh.write(seq[i:i + width] + "\n")


def organism(desc):
    m = re.search(r"\[([^\]]+)\]", desc)
    return m.group(1) if m else "?"


def accession(desc):
    return desc.split()[0]


# ---------------------------------------------------------- pairwise identity
def pairwise_identity(a, b, protein=False):
    """Needleman-Wunsch with free end gaps; identity over the internal overlap.

    This is the convention used for 16S rRNA gene identity (EzBioCloud / Yarza
    et al. 2014) and is applied here to protein pairs on the same basis.
    """
    from Bio import Align
    al = Align.PairwiseAligner()
    al.mode = "global"
    if protein:
        from Bio.Align import substitution_matrices
        al.substitution_matrix = substitution_matrices.load("BLOSUM62")
        al.open_gap_score, al.extend_gap_score = -11, -1
    else:
        al.match_score, al.mismatch_score = 1, -1
        al.open_gap_score, al.extend_gap_score = -5, -1
    al.end_gap_score = 0
    aln = al.align(a, b)[0]
    s1, s2 = aln[0], aln[1]
    i, j = 0, len(s1)
    while i < j and (s1[i] == "-" or s2[i] == "-"):
        i += 1
    while j > i and (s1[j - 1] == "-" or s2[j - 1] == "-"):
        j -= 1
    x, y = s1[i:j], s2[i:j]
    ident = sum(p == q for p, q in zip(x, y))
    return 100.0 * ident / len(x), len(x) - ident, len(x)


# -------------------------------------------------------------- external tools
def run(cmd, **kw):
    print("  $ " + " ".join(cmd), flush=True)
    res = subprocess.run(cmd, capture_output=True, text=True, **kw)
    if res.returncode != 0:
        raise RuntimeError("%s failed (%d)\n%s\n%s" % (cmd[0], res.returncode,
                                                       res.stdout[-2000:], res.stderr[-2000:]))
    return res


def mafft(infile, outfile, protein=True, algorithm="linsi", threads=8):
    exe = os.path.join(PHYLO_BIN, "mafft-" + algorithm)
    if not os.path.exists(exe):
        exe = os.path.join(PHYLO_BIN, "mafft")
    args = [exe, "--quiet", "--thread", str(threads),
            "--amino" if protein else "--nuc", infile]
    res = run(args)
    open(outfile, "w", encoding="utf-8").write(res.stdout)
    return outfile


def trimal(infile, outfile, mode="gappyout"):
    run([os.path.join(PHYLO_BIN, "trimal"), "-in", infile, "-out", outfile, "-" + mode])
    return outfile


def iqtree(aln, prefix, seqtype, threads=8, bb=1000, alrt=1000, outgroup=None,
           partition=None):
    """partition: path to a NEXUS partition file. A concatenation of two
    different proteins should not be forced through one substitution model, so
    the concatenated analysis passes one and IQ-TREE selects a model per
    locus (edge-linked proportional rates)."""
    exe = os.path.join(PHYLO_BIN, "iqtree3")
    if not os.path.exists(exe):
        exe = os.path.join(PHYLO_BIN, "iqtree")
    cmd = [exe, "-s", aln, "--prefix", prefix, "-st", seqtype, "-m", "MFP",
           "-B", str(bb), "--alrt", str(alrt), "-T", str(threads),
           "--seed", str(SEED), "--quiet", "-redo"]
    if partition:
        if not os.path.exists(partition):
            raise SystemExit("ERROR: partition file %s is missing" % partition)
        cmd += ["-p", partition]
    if outgroup:
        cmd += ["-o", outgroup]
    run(cmd)
    return prefix + ".treefile"


# --------------------------------------------------------------- bookkeeping
def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def save_json(obj, name):
    path = os.path.join(OUT, name)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, indent=1, default=str)
    return path


def load_json(name):
    with open(os.path.join(OUT, name), encoding="utf-8") as fh:
        return json.load(fh)
