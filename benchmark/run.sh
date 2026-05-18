#!/usr/bin/env bash
# IRIS Benchmark — interactive runner
# BLASTs the benchmark FASTA against the reference DB, then scores accuracy.

set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(dirname "$SCRIPT_DIR")"

DATA_DIR="${IRIS_DATA_DIR:-$REPO_DIR/data}"
TREE="${IRIS_TREE:-$DATA_DIR/phylo/test_tree_fasttree.nwk}"
DB="${IRIS_DB:-$DATA_DIR/ITS_RefSeq_Fungi/ITS_RefSeq_Fungi}"
MODELS_DIR="$REPO_DIR/models"
TAX_NOTES="$DATA_DIR/taxonomy_changes.my_taxids.txt"
CACHE="$DATA_DIR/accession_cache.txt"
THREADS="${IRIS_THREADS:-4}"

RED='\033[0;31m'; GREEN='\033[0;32m'; YELLOW='\033[1;33m'
CYAN='\033[0;36m'; BOLD='\033[1m'; RESET='\033[0m'

die()  { echo -e "${RED}ERROR: $*${RESET}" >&2; exit 1; }
info() { echo -e "${GREEN}▶ $*${RESET}"; }

check_deps() {
  command -v docker  >/dev/null 2>&1 || die "Docker not found."
  command -v python3 >/dev/null 2>&1 || die "Python 3 not found."
  [[ -f "$TREE" ]]   || die "Tree not found: $TREE"
}

echo -e "${CYAN}${BOLD}IRIS Benchmark Runner${RESET}"
echo ""
check_deps

# Prompt for benchmark FASTA
while true; do
  read -rp "$(echo -e "${BOLD}Benchmark FASTA (labeled, ITS2-trimmed):${RESET} ")" BENCH_FASTA
  [[ -f "$BENCH_FASTA" ]] && break
  echo -e "${YELLOW}File not found — try again.${RESET}"
done

BASENAME="$(basename "${BENCH_FASTA%.*}")"
WORKDIR="$(cd "$(dirname "$BENCH_FASTA")" && pwd)"
BLAST_XML="$WORKDIR/${BASENAME}_blast.xml"
RESULTS_CSV="$WORKDIR/${BASENAME}_benchmark_results.csv"
CHART_PNG="$WORKDIR/${BASENAME}_accuracy_chart.png"

# Run BLAST (skip if XML already exists)
if [[ -f "$BLAST_XML" ]]; then
  read -rp "$(echo -e "${BOLD}BLAST XML already exists. Re-run BLAST? [y/N]:${RESET} ")" RERUN
  if [[ "$RERUN" =~ ^[Yy]$ ]]; then
    (cd "$WORKDIR" && \
     docker run --rm -v "$WORKDIR":/workspace ncbi/blast blastn \
       -query  "/workspace/$(basename "$BENCH_FASTA")" \
       -db     "/workspace/${DB#$WORKDIR/}" \
       -word_size 8 -reward 1 -penalty -1 \
       -gapopen 0 -gapextend 2 \
       -dust yes -soft_masking true \
       -outfmt 5 \
       -max_target_seqs 20 \
       -num_threads "$THREADS" \
       -out "/workspace/$(basename "$BLAST_XML")")
  fi
else
  info "Running BLAST ..."
  (cd "$WORKDIR" && \
   docker run --rm -v "$WORKDIR":/workspace ncbi/blast blastn \
     -query  "/workspace/$(basename "$BENCH_FASTA")" \
     -db     "/workspace/${DB#$WORKDIR/}" \
     -word_size 8 -reward 1 -penalty -1 \
     -gapopen 0 -gapextend 2 \
     -dust yes -soft_masking true \
     -outfmt 5 \
     -max_target_seqs 20 \
     -num_threads "$THREADS" \
     -out "/workspace/$(basename "$BLAST_XML")")
fi

info "Running benchmark analysis ..."
python3 "$SCRIPT_DIR/benchmark.py" \
  --blast_xml      "$BLAST_XML" \
  --fasta          "$BENCH_FASTA" \
  --tree           "$TREE" \
  --models         "$MODELS_DIR" \
  --taxonomy_notes "$TAX_NOTES" \
  --cache          "$CACHE" \
  --output         "$RESULTS_CSV"

info "Scoring results ..."
python3 "$SCRIPT_DIR/evaluate.py" \
  --results "$RESULTS_CSV" \
  --chart   "$CHART_PNG"

echo ""
echo -e "${GREEN}${BOLD}Benchmark complete.${RESET}"
echo "  Results: $RESULTS_CSV"
echo "  Chart:   $CHART_PNG"
