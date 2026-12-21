#!/usr/bin/env bash
# Proteus mirabilis GC7137 - sequence analysis pipeline
# Run:  bash run_analysis.sh [outdir]
set -euo pipefail

# Environment. Nothing here is required: set CONDA_SH and CONDA_ENV to use a
# conda environment, or leave them unset and run with a python3 that already
# has the packages in requirements.txt. PHYLO_BIN and HMMER_BIN default to
# whatever is on PATH.
CONDA_SH="${CONDA_SH:-}"
CONDA_ENV="${CONDA_ENV:-}"
if [ -n "$CONDA_SH" ] && [ -f "$CONDA_SH" ]; then
  # shellcheck disable=SC1090
  source "$CONDA_SH"
  [ -n "$CONDA_ENV" ] && conda activate "$CONDA_ENV"
fi

export OUTDIR="${1:-results}"
export PHYLO_BIN="${PHYLO_BIN:-$(dirname "$(command -v mafft 2>/dev/null || echo /usr/bin/mafft)")}"
export HMMER_BIN="${HMMER_BIN:-$(dirname "$(command -v hmmsearch 2>/dev/null || echo /usr/bin/hmmsearch)")}"
export PYTHON="${PYTHON:-python3}"
export THREADS="${THREADS:-$( (nproc 2>/dev/null || echo 4) )}"
export MPLBACKEND=Agg
cd "$(dirname "$0")"

export AB1_DIR="${AB1_DIR:-$(pwd)/chromatograms}"

echo "=== host: $(hostname)  outdir: $OUTDIR  threads: $THREADS  ab1: $AB1_DIR"
echo "=== python: $($PYTHON -V 2>&1)  phylo_bin: $PHYLO_BIN  hmmer_bin: $HMMER_BIN"
for T in mafft trimal iqtree3 hmmsearch; do
  [ -x "$PHYLO_BIN/$T" ] || [ -x "$HMMER_BIN/$T" ] || command -v "$T" >/dev/null || {
    echo "MISSING TOOL: $T (set PHYLO_BIN / HMMER_BIN, or put it on PATH)"; exit 1; }
done
# s07_collect appears twice on purpose: it is a pure merge of every step
# json into analysis_numbers.json, and s13 reads that file, so the merge
# must run before s13 as well as after the last step that writes a json.
# s08 must precede s06: the substitution figure marks positions at which the two
# tpsB clones disagree, which s08 determines.
STEPS="s01_datasets s14_domains s02_identity s03_phylogeny s04_variant_effects s05_antibiogram"
if [ -d "$AB1_DIR" ]; then
  STEPS="$STEPS s08_chromatograms"
else
  echo "    (no chromatogram directory at $AB1_DIR - skipping s08/s09)"
fi
STEPS="$STEPS s06_figures"
if [ -d "$AB1_DIR" ]; then
  STEPS="$STEPS s09_trace_figures"
fi
STEPS="$STEPS s10_locus_context s11_variant_scan s12_extra_figures s07_collect s13_missing_tables s15_tables_docx s16_submission_set write_environment s07_collect"
# SKIP_STEPS lets a re-run leave finished steps alone, e.g. after fixing only
# the manuscript: SKIP_STEPS="s01_datasets s03_phylogeny" bash run_analysis.sh
SKIP_STEPS="${SKIP_STEPS:-}"
for s in $STEPS; do
  case " $SKIP_STEPS " in
    *" $s "*) echo "=== $s  SKIPPED by SKIP_STEPS"; continue ;;
  esac
  echo "=== $s  $(date -Is)"
  "$PYTHON" "$s.py"
done

# ------------------------------------------------- provenance and manifest
RUNINFO="$OUTDIR/RUNINFO.txt"
{
  echo "Proteus mirabilis GC7137 - sequence analysis run"
  echo "generated     : $(date -Is)"
  echo "host          : $(hostname)"
  echo "user          : $(whoami)"
  echo "working dir   : $(pwd)"
  echo "output dir    : $(cd "$OUTDIR" && pwd)"
  echo "chromatograms : $AB1_DIR"
  echo "threads       : $THREADS"
  echo "python        : $(python -c 'import sys;print(sys.version.split()[0])')"
  echo "conda env     : ${CONDA_DEFAULT_ENV:-unknown}"
  echo "mafft         : $("$PHYLO_BIN/mafft" --version 2>&1 | head -1)"
  echo "trimal        : $("$PHYLO_BIN/trimal" --version 2>&1 | head -1)"
  echo "iqtree        : $("$PHYLO_BIN/iqtree3" --version 2>&1 | head -1)"
  echo
  echo "Python packages:"
  "$PYTHON" - <<'PY'
import importlib.metadata as m
for p in ("biopython","numpy","scipy","matplotlib","pandas","torch","fair-esm"):
    try: print("  %-12s %s" % (p, m.version(p)))
    except Exception: print("  %-12s not installed" % p)
PY
} > "$RUNINFO"

MANIFEST="$OUTDIR/MANIFEST.sha256"
( cd "$OUTDIR" && find . -type f ! -name 'MANIFEST.sha256' -print0 \
    | sort -z | xargs -0 sha256sum ) > "$MANIFEST"
echo "=== manifest: $(wc -l < "$MANIFEST") files"

if [ -d ms ]; then
  echo "=== manuscript  $(date -Is)"
  for V in full blinded titlepage; do
    case "$V" in
      full)      NAME=Manuscript_Revised_v4 ;;
      blinded)   NAME=Manuscript_Revised_v4_blinded ;;
      titlepage) NAME=Title_page_v4 ;;
    esac
    "$PYTHON" ms/build_manuscript.py --numbers "$OUTDIR/analysis_numbers.json" \
        --refs ms/references_crossref.json --template ms/manuscript_template.md \
        --figdir "$OUTDIR/figures" --variant "$V" --out "$OUTDIR/$NAME" || exit 1
  done
fi

echo "=== done $(date -Is)"
echo "--- figures"; ls -la "$OUTDIR"/figures
echo "--- tables";  ls -la "$OUTDIR"/tables
