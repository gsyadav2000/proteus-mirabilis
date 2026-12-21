"""Step 8 - reconcile the deposited GenBank sequences against the primary
Sanger chromatograms.

Eight AB1 traces, two per clone:
  RK158  M13F / M13R    16S rRNA gene   -> PX473043
  RK189  T7F  / SP6R    ureC            -> PX561323
  RK190  T7F  / SP6R    tpsB clone 1    -> PX561324
  RK191  T7F  / SP6R    tpsB clone 2    -> PX561324

For each read: Mott quality trimming, vector/polylinker removal, orientation,
then alignment to the deposited sequence. Reports per-base read depth, the
quality supporting every deposited base, and every position where the traces
disagree with what was deposited.

Writes results/tables/tableS5_chromatogram_qc.csv,
       results/tables/tableS6_trace_discrepancies.csv,
       results/s08_chromatograms.json
and the per-read trimmed reads as results/data/reads_*.fasta
"""
import os, re, glob, json, csv
from collections import defaultdict
from Bio import SeqIO, Align
from common import OUT, DATA, cached, efetch, save_json

AB1_DIR = os.environ.get("AB1_DIR", "/scratch/ghanshyam/chromo")

LOCI = {
    "RK158": dict(accession="PX473043", gene="16S rRNA gene", clone="16S"),
    "RK189": dict(accession="PX561323", gene="ureC", clone="ureC"),
    "RK190": dict(accession="PX561324", gene="tpsB", clone="tpsB clone 1"),
    "RK191": dict(accession="PX561324", gene="tpsB", clone="tpsB clone 2"),
}

# pGEM-T Easy polylinker flanks, used to find where the insert starts
VECTOR_HINTS = ["GCCGCGGGAATTCGATT", "AATTCGATTGCATGCCTGCAGGTCGAC",
                "GCCATGGCCGCGGGAT", "TCACTAGTGAATTCGCGGCC", "GGGCGAATTGGGCCC",
                "CTCCCATATGGTCGACCTGCAGGCGGCCGC", "GCGGCCGCGAATTCACTAGTGA"]


# ------------------------------------------------------------- deposited ---
gb = cached("isolate_for_traces.gb",
            lambda: efetch("nuccore", ["PX473043", "PX561323", "PX561324"], rettype="gb"))
deposited = {}
for block in gb.split("//\n"):
    m = re.search(r"ACCESSION\s+(\S+)", block)
    if not m:
        continue
    seq = "".join(re.findall(r"^\s*\d+\s([acgtn ]+)$", block, re.M)).replace(" ", "").upper()
    deposited[m.group(1)] = seq
assert len(deposited) == 3, sorted(deposited)


# -------------------------------------------------------------- utilities --
def revcomp(s):
    return s.translate(str.maketrans("ACGTNRYKMSWBDHV", "TGCANYRMKSWVHDB"))[::-1]


def mott_trim(seq, qual, limit=0.01):
    """Mott's trimming algorithm, as used by phred/staden. limit=0.01 ~ Q20."""
    p = [10 ** (-q / 10.0) for q in qual]
    score = [limit - x for x in p]
    best, cur, best_s, best_e, cur_s = 0.0, 0.0, 0, 0, 0
    for i, s in enumerate(score):
        if cur + s > 0:
            if cur == 0:
                cur_s = i
            cur += s
            if cur > best:
                best, best_s, best_e = cur, cur_s, i + 1
        else:
            cur = 0.0
    return best_s, best_e


aligner = Align.PairwiseAligner()
aligner.mode = "local"
aligner.match_score, aligner.mismatch_score = 2, -3
aligner.open_gap_score, aligner.extend_gap_score = -7, -2


def map_read(read, ref):
    """Local-align a trimmed read to the deposited sequence.

    Returns (ref_start, ref_end, pairs) where pairs is a list of
    (ref_index0, read_index0 | None) over the aligned span.
    """
    aln = aligner.align(ref, read)[0]
    ref_blocks, read_blocks = aln.aligned
    pairs = []
    for (rs, re_), (qs, qe) in zip(ref_blocks, read_blocks):
        for k in range(re_ - rs):
            pairs.append((rs + k, qs + k))
    return ref_blocks[0][0], ref_blocks[-1][1], pairs, aln.score


# ----------------------------------------------------------------- reads ---
qc_rows, per_locus = [], defaultdict(list)
for path in sorted(glob.glob(os.path.join(AB1_DIR, "*.ab1"))):
    base = os.path.basename(path)
    m = re.search(r"(RK\d+)_([A-Za-z0-9]+)_", base)
    rk, primer = m.group(1), m.group(2)
    if rk not in LOCI:
        continue
    rec = SeqIO.read(path, "abi")
    seq = str(rec.seq).upper()
    qual = rec.letter_annotations["phred_quality"]
    s, e = mott_trim(seq, qual)
    tseq, tqual = seq[s:e], qual[s:e]

    # drop the vector/polylinker lead-in if one of the known flanks is present
    vcut = 0
    for h in VECTOR_HINTS:
        i = tseq.find(h)
        if 0 <= i < 400:
            vcut = max(vcut, i + len(h))
    tseq_v, tqual_v = tseq[vcut:], tqual[vcut:]

    ref = deposited[LOCI[rk]["accession"]]
    orient = "forward"
    cand = tseq_v
    _, _, _, sc_f = map_read(cand, ref)
    _, _, _, sc_r = map_read(revcomp(cand), ref)
    if sc_r > sc_f:
        orient = "reverse"
        cand, tqual_v = revcomp(cand), tqual_v[::-1]
    rs, re_, pairs, score = map_read(cand, ref)

    ident = sum(1 for ri, qi in pairs if ref[ri] == cand[qi])
    qc_rows.append(dict(
        file=base, clone=rk, locus=LOCI[rk]["gene"], primer=primer,
        accession=LOCI[rk]["accession"],
        raw_length=len(seq), raw_mean_q=round(sum(qual) / len(qual), 1),
        raw_q20_bases=sum(1 for q in qual if q >= 20),
        mott_trim_start=s, mott_trim_end=e, trimmed_length=len(tseq),
        vector_bases_removed=vcut, usable_length=len(cand),
        orientation_vs_deposited=orient,
        maps_to_deposited_from=rs + 1, maps_to_deposited_to=re_,
        aligned_bases=len(pairs),
        identity_to_deposited_pct=round(100.0 * ident / len(pairs), 3) if pairs else "",
        mismatches_to_deposited=len(pairs) - ident,
        mean_q_over_aligned=round(sum(tqual_v[qi] for _, qi in pairs) / len(pairs), 1) if pairs else "",
    ))
    per_locus[LOCI[rk]["accession"]].append(
        dict(clone=rk, primer=primer, orient=orient, seq=cand, qual=tqual_v, pairs=pairs,
             rs=rs, re=re_, file=base))

# ------------------------------------------------- depth / support / calls --
summary, disc_rows, depth_json = {}, [], {}
for acc, reads in sorted(per_locus.items()):
    ref = deposited[acc]
    L = len(ref)
    depth = [0] * L
    support = [[] for _ in range(L)]          # (base, q, clone, primer)
    for rd in reads:
        for ri, qi in rd["pairs"]:
            depth[ri] += 1
            support[ri].append((rd["seq"][qi], rd["qual"][qi], rd["clone"], rd["primer"]))
    covered = sum(1 for d in depth if d > 0)
    double = sum(1 for d in depth if d >= 2)
    uncovered = [i + 1 for i, d in enumerate(depth) if d == 0]

    def runs(idx):
        out, start, prev = [], None, None
        for i in idx:
            if start is None:
                start = prev = i
            elif i == prev + 1:
                prev = i
            else:
                out.append((start, prev)); start = prev = i
        if start is not None:
            out.append((start, prev))
        return out

    for i in range(L):
        if not support[i]:
            continue
        disagreeing = [(b, q, cl, pr) for b, q, cl, pr in support[i] if b != ref[i]]
        if not disagreeing:
            continue
        disc_rows.append(dict(
            accession=acc, position=i + 1, deposited_base=ref[i],
            read_depth=depth[i],
            trace_calls="; ".join("%s(Q%d,%s/%s)" % (b, q, cl, pr) for b, q, cl, pr in support[i]),
            n_disagreeing=len(disagreeing),
            max_q_disagreeing=max(q for _, q, _, _ in disagreeing),
            max_q_agreeing=max([q for b, q, _, _ in support[i] if b == ref[i]] or [0]),
            verdict=("deposited base unsupported - every read calls another base at Q>=20"
                     if len(disagreeing) == depth[i] and min(q for _, q, _, _ in disagreeing) >= 20
                     else "conflict between reads"
                     if len(disagreeing) < depth[i]
                     else "single low-quality disagreement"),
        ))
    summary[acc] = dict(
        length=L, n_reads=len(reads),
        reads=["%s/%s (%s, %d-%d)" % (r["clone"], r["primer"], r["orient"], r["rs"] + 1, r["re"])
               for r in reads],
        bases_covered=covered, pct_covered=round(100.0 * covered / L, 2),
        bases_double_covered=double, pct_double_covered=round(100.0 * double / L, 2),
        bases_uncovered=L - covered,
        uncovered_intervals=["%d-%d" % (a, b) for a, b in runs(uncovered)],
        n_positions_disagreeing=sum(1 for r in disc_rows if r["accession"] == acc),
    )
    depth_json[acc] = dict(
        depth=depth,
        mean_q=[round(sum(q for _, q, _, _ in support[i]) / len(support[i]), 1) if support[i] else 0
                for i in range(L)],
    )

with open(os.path.join(OUT, "tables", "tableS5_chromatogram_qc.csv"), "w",
          newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(qc_rows[0]))
    w.writeheader(); w.writerows(qc_rows)
if disc_rows:
    with open(os.path.join(OUT, "tables", "tableS6_trace_discrepancies.csv"), "w",
              newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(disc_rows[0]))
        w.writeheader(); w.writerows(disc_rows)

# tpsB was sequenced as two independent clones - do they agree?
clone_cmp = {}
t = [r for r in per_locus.get("PX561324", [])]
by_clone = defaultdict(dict)
for rd in t:
    for ri, qi in rd["pairs"]:
        by_clone[rd["clone"]].setdefault(ri, []).append((rd["seq"][qi], rd["qual"][qi]))
if len(by_clone) == 2:
    c1, c2 = sorted(by_clone)
    shared = sorted(set(by_clone[c1]) & set(by_clone[c2]))
    diff = []
    for ri in shared:
        b1 = max(by_clone[c1][ri], key=lambda x: x[1])
        b2 = max(by_clone[c2][ri], key=lambda x: x[1])
        if b1[0] != b2[0] and min(b1[1], b2[1]) >= 20:
            diff.append(dict(position=ri + 1, clone1=c1, base1=b1[0], q1=b1[1],
                             clone2=c2, base2=b2[0], q2=b2[1]))
    clone_cmp = dict(clone_a=c1, clone_b=c2, positions_compared=len(shared),
                     high_quality_disagreements=len(diff), detail=diff[:50])

with open(os.path.join(DATA, "trace_depth.json"), "w", encoding="utf-8") as fh:
    json.dump(depth_json, fh)
for acc, reads in per_locus.items():
    with open(os.path.join(DATA, "reads_%s.fasta" % acc), "w", encoding="utf-8") as fh:
        for r in reads:
            fh.write(">%s_%s_%s\n%s\n" % (r["clone"], r["primer"], r["orient"], r["seq"]))

out = dict(ab1_dir=AB1_DIR, n_traces=len(qc_rows), per_locus=summary,
           read_qc=qc_rows, discrepancies=disc_rows, tpsB_clone_comparison=clone_cmp,
           primer_note=sorted({(r["clone"], r["primer"]) for r in qc_rows}))
save_json(out, "s08_chromatograms.json")
print(json.dumps({k: v for k, v in out.items() if k not in ("read_qc", "discrepancies")},
                 indent=1, default=str)[:4000])
