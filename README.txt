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
