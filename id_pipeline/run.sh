#!/usr/bin/env bash
# IRIS Fungal ID Pipeline — interactive runner
# Trims ITS2 region, runs BLAST, then analyses results with close-clade detection.

set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(dirname "$SCRIPT_DIR")"

# ── Defaults (override via environment or prompt) ──────────────────────────
DATA_DIR="${IRIS_DATA_DIR:-$REPO_DIR/data}"
TREE="${IRIS_TREE:-$DATA_DIR/phylo/test_tree_fasttree.nwk}"
DB="${IRIS_DB:-$DATA_DIR/ITS_RefSeq_Fungi/ITS_RefSeq_Fungi}"
MODELS_DIR="$REPO_DIR/models"
TAX_NOTES="$DATA_DIR/taxonomy_changes.my_taxids.txt"
CACHE="$DATA_DIR/accession_cache.txt"
THREADS="${IRIS_THREADS:-4}"

# Forward/reverse primers for ITS2 trimming
PRIMER_FWD="GCATCGATGAAGAACGCAGC"
PRIMER_REV="GCATATCAATAAGCGGAGGA"

# ── Colours ────────────────────────────────────────────────────────────────
RED='\033[0;31m'; GREEN='\033[0;32m'; YELLOW='\033[1;33m'
CYAN='\033[0;36m'; BOLD='\033[1m'; RESET='\033[0m'

banner() {
  echo -e "${CYAN}${BOLD}"
  echo "  ██╗██████╗ ██╗███████╗"
  echo "  ██║██╔══██╗██║██╔════╝"
  echo "  ██║██████╔╝██║███████╗"
  echo "  ██║██╔══██╗██║╚════██║"
  echo "  ██║██║  ██║██║███████║"
  echo "  ╚═╝╚═╝  ╚═╝╚═╝╚══════╝  Fungal ID Pipeline"
  echo -e "${RESET}"
}

die()  { echo -e "${RED}ERROR: $*${RESET}" >&2; exit 1; }
info() { echo -e "${GREEN}▶ $*${RESET}"; }
warn() { echo -e "${YELLOW}⚠ $*${RESET}"; }

# ── Dependency checks ──────────────────────────────────────────────────────
check_deps() {
  command -v docker >/dev/null 2>&1 || die "Docker is required but not found."
  command -v python3 >/dev/null 2>&1 || die "Python 3 is required but not found."
  [[ -f "$TREE" ]]      || die "Phylogenetic tree not found at $TREE\n  Set IRIS_TREE or run lib_prep first."
  [[ -d "$MODELS_DIR" ]] || die "Models directory not found: $MODELS_DIR"
}

# ── Step 1: trim ITS2 region ───────────────────────────────────────────────
trim_its2() {
  local input="$1" output="$2"
  info "Trimming ITS2 region from $(basename "$input") ..."
  docker run --rm -v "$PWD":/data \
    quay.io/biocontainers/cutadapt:5.2--py310h1fe012e_0 cutadapt \
    --revcomp \
    -g "${PRIMER_FWD}...${PRIMER_REV}" \
    --discard-untrimmed \
    -o "/data/$(basename "$output")" \
    "/data/$(basename "$input")" \
    || die "cutadapt trimming failed."
}

# ── Step 2: BLAST ──────────────────────────────────────────────────────────
run_blast() {
  local input="$1" output_xml="$2"
  info "Running BLASTn against ITS RefSeq database ..."
  docker run --rm -v "$PWD":/workspace ncbi/blast blastn \
    -query  "/workspace/$(basename "$input")" \
    -db     "/workspace/${DB#$PWD/}" \
    -word_size 8 -reward 1 -penalty -1 \
    -gapopen 0 -gapextend 2 \
    -dust yes -soft_masking true \
    -outfmt 5 \
    -max_target_seqs 20 \
    -num_threads "$THREADS" \
    -out "/workspace/$(basename "$output_xml")" \
    || die "BLAST failed."
}

# ── Step 3: analyse results ────────────────────────────────────────────────
run_analysis() {
  local blast_xml="$1" output_csv="$2"
  info "Running close-clade analysis and generating report ..."
  python3 "$SCRIPT_DIR/run.py" \
    --blast_xml      "$blast_xml" \
    --tree           "$TREE" \
    --models         "$MODELS_DIR" \
    --taxonomy_notes "$TAX_NOTES" \
    --cache          "$CACHE" \
    --output         "$output_csv"
}

# ── Main interactive flow ──────────────────────────────────────────────────
main() {
  banner
  check_deps

  # Prompt for input FASTA
  while true; do
    read -rp "$(echo -e "${BOLD}Input FASTA file path:${RESET} ")" INPUT_FASTA
    [[ -f "$INPUT_FASTA" ]] && break
    warn "File not found: $INPUT_FASTA — please try again."
  done

  # Derive output paths next to the input file
  BASENAME="$(basename "${INPUT_FASTA%.*}")"
  WORKDIR="$(cd "$(dirname "$INPUT_FASTA")" && pwd)"
  TRIMMED="$WORKDIR/${BASENAME}_trimmed.fasta"
  BLAST_XML="$WORKDIR/${BASENAME}_blast.xml"
  OUTPUT_CSV="$WORKDIR/${BASENAME}_iris_results.csv"

  # Ask whether to skip trimming (e.g. already trimmed)
  read -rp "$(echo -e "${BOLD}Skip ITS2 trimming? [y/N]:${RESET} ")" SKIP_TRIM
  if [[ "$SKIP_TRIM" =~ ^[Yy]$ ]]; then
    TRIMMED="$INPUT_FASTA"
    info "Skipping trim — using input directly."
  else
    (cd "$WORKDIR" && trim_its2 "$INPUT_FASTA" "$TRIMMED")
  fi

  (cd "$WORKDIR" && run_blast "$TRIMMED" "$BLAST_XML")
  run_analysis "$BLAST_XML" "$OUTPUT_CSV"

  echo ""
  echo -e "${GREEN}${BOLD}Done!${RESET} Results saved to:"
  echo "  $OUTPUT_CSV"
}

main "$@"
