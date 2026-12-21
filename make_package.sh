#!/usr/bin/env bash
# Builds the reproducibility archive with a FLAT layout, so that the
# run_analysis.sh inside it works unchanged: it does cd "$(dirname "$0")"
# and then expects the step scripts beside it, with ms/ and chromatograms/
# below it.  Also ships the retrieved sequence inputs (results/data) and the
# alignments (results/aln), without which the pipeline cannot be re-run
# offline.
set -euo pipefail
cd "$(dirname "$0")"
STAGE="$(mktemp -d)"
trap 'rm -rf "$STAGE"' EXIT
PKG="$STAGE/proteus_pipeline"
mkdir -p "$PKG"

# step scripts and helpers, at the root, beside run_analysis.sh
cp run_analysis.sh make_package.sh common.py figstyle.py treeplot.py \
   write_environment.py "$PKG"/
cp s0*.py s1*.py "$PKG"/
cp -r ms "$PKG"/ms
[ -d chromatograms ] && cp -r chromatograms "$PKG"/chromatograms

# inputs needed to re-run: retrieved sequences and the alignments built from
# them.  Two sets of files are left out because of size and listed in
# OMITTED.sha256 instead: derep.json (the cached NCBI protein records, ~400 MB)
# and the twelve reference genomes (~50 MB), both of which step s01_datasets
# re-fetches from NCBI.
mkdir -p "$PKG/results/data"
( cd results/data && for f in *; do
    case "$f" in derep.json|genome_*.fna) continue ;; esac
    cp "$f" "$PKG/results/data/$f"
  done )
( cd results/data && sha256sum derep.json genome_*.fna 2>/dev/null ) \
  > "$PKG/results/data/OMITTED.sha256"
( cd results/data && du -b derep.json genome_*.fna 2>/dev/null ) \
  | awk '{printf "%-34s %12d bytes\n", $2, $1}' >> "$PKG/results/data/OMITTED.sha256"
[ -d results/aln ] && cp -r results/aln "$PKG/results/aln"

# outputs, and the archived HMMER models the domain table is built from
# figures_submission carries the journal-numbered copies; it is shipped so the
# audit can be re-run from the extracted archive and pass every check there
for d in tables figures figures_submission trees json hmm; do
  [ -d "results/$d" ] && cp -r "results/$d" "$PKG/results/$d"
done
# the merged numbers file every statement is interpolated from, each step's own
# json, the environment record and the deliverable documents
for f in results/*.json results/*.txt results/*.docx results/*.md; do
  [ -f "$f" ] && cp "$f" "$PKG/results/"
done
# The working copy's manifest lists derep.json and the reference genomes, which
# are deliberately not shipped, so `sha256sum -c` against it would fail here.
# Build the manifest from what the package actually contains instead.
( cd "$PKG/results" && find . -type f ! -name MANIFEST.sha256 -print0 | sort -z \
    | xargs -0 sha256sum > MANIFEST.sha256 )
( cd "$PKG/results" && sha256sum -c MANIFEST.sha256 --quiet ) \
  || { echo "manifest does not verify inside the package"; exit 1; }
echo "package manifest: $(wc -l < "$PKG/results/MANIFEST.sha256") files, verified"

cat > "$PKG/README.txt" <<'TXT'
Proteus mirabilis GC7137 - analysis pipeline
============================================

LAYOUT
  run_analysis.sh and the step scripts (s01..s15) sit in this directory.
  ms/              manuscript template, builder and resolved bibliography
  chromatograms/   the eight AB1 traces
  results/data     retrieved sequences and the isolate's own records
  results/aln      alignments and the concatenated-matrix partition file
  results/hmm      the Pfam HMMs used for the domain assignment, and the
                   hmmsearch output they produced
  results/tables   every table as CSV; results/figures  every figure as PNG
  results/trees    IQ-TREE output for all six trees
  results/*.json   each step's own output, plus analysis_numbers.json, the
                   merged file every number in the manuscript comes from

VERIFYING WHAT IS HERE
  cd results && sha256sum -c MANIFEST.sha256
  The manifest is generated from the contents of this archive, so it lists
  only files that are present and must verify with no missing-file errors.

TWO LARGE FILES ARE NOT SHIPPED
  results/data/derep.json      the cached NCBI protein records (about 400 MB)
  results/data/genome_*.fna    twelve reference genomes (about 50 MB)
  Their sizes and SHA-256 are recorded in results/data/OMITTED.sha256, and
  step s01_datasets re-fetches both from NCBI. They are inputs to the
  population scan, not results, and they are excluded from the manifest.

RE-RUNNING
  The pipeline needs no conda. Either run it with a python3 that satisfies
  results/requirements.txt, or point it at a conda environment:

    bash run_analysis.sh results
    CONDA_SH=/path/to/conda.sh CONDA_ENV=myenv bash run_analysis.sh results

  Optional environment variables: PYTHON, PHYLO_BIN (mafft, trimal, iqtree3),
  HMMER_BIN (hmmsearch), THREADS, AB1_DIR, NCBI_EMAIL. The script checks for
  the external tools before it starts and stops if one is missing.
  s01_datasets needs network access and NCBI_EMAIL; every later step runs
  offline from results/data.

  Rebuilding the manuscript alone, from the shipped numbers:
    python3 ms/build_manuscript.py --numbers results/analysis_numbers.json \
        --figdir results/figures --out /tmp/manuscript
  This reproduces results/Manuscript_Revised_v4.md byte for byte.

  s07_collect runs twice in the step list on purpose: it merges every step's
  json into analysis_numbers.json, and s13_missing_tables reads that file, so
  the merge has to happen before s13 as well as after the last step.

SOFTWARE VERSIONS
  results/environment.txt records the interpreter, the Python packages and the
  external tools, with the paths they were called at.
  results/requirements.txt holds pip-installable pins.

DOCUMENTS
  results/Manuscript_Revised_v4.docx          complete manuscript
  results/Manuscript_Revised_v4_blinded.docx  main text with no identifiers
  results/Title_page_v4.docx                  title page
  results/Tables.docx                         Tables 1-7
  results/Supplementary_tables.docx           Tables S1-S11
TXT

( cd "$STAGE" && tar -czf proteus_pipeline.tar.gz proteus_pipeline )
mv "$STAGE/proteus_pipeline.tar.gz" ./proteus_pipeline.tar.gz
echo "built: $(du -h proteus_pipeline.tar.gz | cut -f1)  $(sha256sum proteus_pipeline.tar.gz | cut -c1-16)..."

# verify the archive itself, not the working copy: extract and check the layout
V="$(mktemp -d)"; trap 'rm -rf "$STAGE" "$V"' EXIT
tar -xzf proteus_pipeline.tar.gz -C "$V"
for f in run_analysis.sh make_package.sh write_environment.py s01_datasets.py \
         s14_domains.py s15_tables_docx.py ms/build_manuscript.py \
         ms/manuscript_template.md ms/references_crossref.json \
         results/analysis_numbers.json results/environment.txt \
         results/requirements.txt results/hmm/PF03865.hmm \
         results/Manuscript_Revised_v4.docx results/Tables.docx; do
  [ -f "$V/proteus_pipeline/$f" ] || { echo "MISSING IN ARCHIVE: $f"; exit 1; }
done
grep -q 'cd "$(dirname "$0")"' "$V/proteus_pipeline/run_analysis.sh" || { echo "driver changed"; exit 1; }
echo "archive layout verified: run_analysis.sh and its steps are in the same directory"
