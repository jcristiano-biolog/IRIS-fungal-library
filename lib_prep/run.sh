#!/usr/bin/env bash
# IRIS Library Preparation Pipeline
#
# Builds the reference library and close-clade model from scratch.
# Steps 1-4 run locally via Docker.
# Step 5 (multiple sequence alignment) must be run on a VPS — see instructions.
# Step 6 (FastTree) must also run on the VPS after alignment.
# Steps 7-8 (reciprocal BLAST + model training) run locally.

set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(dirname "$SCRIPT_DIR")"
DATA_DIR="${IRIS_DATA_DIR:-$REPO_DIR/data}"
THREADS="${IRIS_THREADS:-4}"

RED='\033[0;31m'; GREEN='\033[0;32m'; YELLOW='\033[1;33m'
CYAN='\033[0;36m'; BOLD='\033[1m'; RESET='\033[0m'

die()    { echo -e "${RED}ERROR: $*${RESET}" >&2; exit 1; }
info()   { echo -e "${GREEN}▶ $*${RESET}"; }
warn()   { echo -e "${YELLOW}⚠  $*${RESET}"; }
header() { echo -e "\n${CYAN}${BOLD}── $* ──${RESET}"; }

check_deps() {
  command -v docker  >/dev/null 2>&1 || die "Docker not found."
  command -v python3 >/dev/null 2>&1 || die "Python 3 not found."
}

# ── Step 1: compile databases ──────────────────────────────────────────────
step1_compile_dbs() {
  header "Step 1: Compile reference databases"

  REFSEQ_FASTA="${DATA_DIR}/refseq_ITS.fasta"
  UNITE_FASTA="${DATA_DIR}/sh_general_release_dynamic_19.02.2025_dev.fasta"
  COMBINED_FASTA="${DATA_DIR}/combined_ITS_reference.fasta"

  [[ -f "$REFSEQ_FASTA" ]] || die "ITS RefSeq FASTA not found: $REFSEQ_FASTA\n  Download with:\n  docker run --rm ncbi/blast update_blastdb.pl ITS_RefSeq_Fungi\n  Then: blastdbcmd -db ITS_RefSeq_Fungi -dbtype nucl -entry all -out ITS_RefSeq_Fungi.fasta"
  [[ -f "$UNITE_FASTA"  ]] || die "UNITE FASTA not found: $UNITE_FASTA\n  Download from https://unite.ut.ee/repository.php"

  info "Pass 1: normalizing RefSeq headers and building species index ..."
  info "Pass 2: appending novel UNITE sequences (skipping species already in RefSeq) ..."

  # Single awk pass over both files:
  #   RefSeq  → shorten header to ">ACC Genus species", populate lookup table
  #   UNITE   → parse ">Species_name|ACC|...", skip if genus+species already seen, else append
  awk '
  FILENAME == ARGV[1] {
    if (/^>/) {
      acc   = substr($1, 2)
      genus = ($2 != "" ? $2 : "Unknown")
      spp   = ($3 != "" ? $3 : "sp.")
      refseq[genus " " spp] = 1
      print ">" acc " " genus " " spp
    } else {
      print
    }
    next
  }
  /^>/ {
    # UNITE format: >Genus_species|ACC|SH...|refs|taxonomy
    n = split($0, p, "|")
    if (n < 2) { skip = 1; next }
    acc = p[2]
    raw = substr(p[1], 2)        # strip leading >
    gsub(/_/, " ", raw)
    split(raw, w, " ")
    genus = (w[1] != "" ? w[1] : "Unknown")
    spp   = (w[2] != "" ? w[2] : "sp.")
    key   = genus " " spp
    if (key in refseq) {
      skip = 1
      skipped++
    } else {
      skip = 0
      refseq[key] = 1
      added++
      print ">" acc " " genus " " spp
    }
    next
  }
  !skip { print }
  END {
    printf "  skipped: %d UNITE sequences (species already in RefSeq)\n", skipped   > "/dev/stderr"
    printf "  added:   %d novel UNITE sequences\n",                        added     > "/dev/stderr"
  }
  ' "$REFSEQ_FASTA" "$UNITE_FASTA" > "$COMBINED_FASTA"

  REFSEQ_N=$(grep -c '^>' "$REFSEQ_FASTA")
  TOTAL_N=$(grep -c  '^>' "$COMBINED_FASTA")
  info "RefSeq sequences (normalized): $REFSEQ_N"
  info "Combined total:                $TOTAL_N  ($(( TOTAL_N - REFSEQ_N )) from UNITE)"
}

# ── Step 2: trim ITS2 region ───────────────────────────────────────────────
step2_trim_its2() {
  header "Step 2: Trim ITS2 region (cutadapt)"

  COMBINED_FASTA="/data/combined_ITS_reference.fasta"
  TRIMMED_FASTA="/data/combined_ITS2_trimmed.fasta"
  FINAL_FASTA="/data/ITS2_biolog.fasta"
  PRIMER_FWD="GCATCGATGAAGAACGCAGC"
  PRIMER_REV="GCATATCAATAAGCGGAGGA"

  [[ -f "data/combined_ITS_reference.fasta" ]] || die "Run step 1 first."

  info "Trimming to ITS2 using forward primer ..."
  docker run --rm -v "${DATA_DIR}":/data \
    quay.io/biocontainers/cutadapt:5.2--py310h1fe012e_0 cutadapt \
    -g "$PRIMER_FWD" \
    --discard-untrimmed \
    -o "$TRIMMED_FASTA" \
    "$COMBINED_FASTA" \

### We should add a reverse primer trim too but remove the --discard-untrimmed
  docker run --rm -v "${DATA_DIR}":/data \
    quay.io/biocontainers/cutadapt:5.2--py310h1fe012e_0 cutadapt \
    -a "$PRIMER_REV" \
    -o "$FINAL_FASTA" \
    "$TRIMMED_FASTA"


  info "Trimmed: $(grep -c '^>' "data/ITS2_biolog.fasta") sequences"
}

# ── Step 3: build BLAST database ──────────────────────────────────────────
step3_build_blast_db() {
  header "Step 3: Build BLAST database"

  TRIMMED_FASTA="${DATA_DIR}/ITS2_biolog.fasta"
  DB_DIR="${DATA_DIR}/ITS2_combined_db"
  mkdir -p "$DB_DIR"

  [[ -f "$TRIMMED_FASTA" ]] || die "Run step 2 first."

  info "Running makeblastdb ..."
  docker run --rm -v "${DATA_DIR}":/data ncbi/blast makeblastdb \
    -in     "/data/ITS2_biolog.fasta" \
    -dbtype nucl \
    -out    "/data/ITS2_combined_db/ITS2_combined_db" \
    -title  "IRIS_ITS2_combined"

  info "BLAST database built at $DB_DIR"
}

# ── Step 4: reciprocal BLAST ───────────────────────────────────────────────
step4_reciprocal_blast() {
  header "Step 4: Reciprocal BLAST (reference DB vs itself)"

  TRIMMED_FASTA="${DATA_DIR}/ITS2_biolog.fasta"
  DB_PREFIX="${DATA_DIR}/ITS2_combined_db/ITS2_combined_db"
  OUTPUT_XML="${DATA_DIR}/reciprocal_blast.xml"

  [[ -f "${DB_PREFIX}.nsq" ]] || die "Run step 3 first."

  info "Running reciprocal BLAST (this may take a while) ..."
  docker run --rm -v "${DATA_DIR}":/data ncbi/blast blastn \
    -query  "/data/ITS2_biolog.fasta" \
    -db     "/data/ITS2_combined_db/ITS2_combined_db" \
    -word_size 8 -reward 1 -penalty -1 \
    -gapopen 0 -gapextend 2 \
    -dust yes -soft_masking true \
    -outfmt 5 \
    -max_target_seqs 20 \
    -num_threads "$THREADS" \
    -out "/data/reciprocal_blast.xml"

  info "Reciprocal BLAST complete: $OUTPUT_XML"
}

# ── Step 5 & 6: VPS alignment + tree (manual) ─────────────────────────────
step5_vps_instructions() {
  header "Steps 5 & 6: Multiple Sequence Alignment + Phylogenetic Tree (VPS)"

  warn "These steps are computationally expensive and must be run on a VPS."
  echo ""
  echo "  Transfer the trimmed FASTA to your VPS:"
  echo "    scp ${DATA_DIR}/combined_ITS2_trimmed.fasta user@your-vps:/path/"
  echo ""
  echo "  On the VPS, run MAFFT alignment:"
  echo "    mafft --thread \$NPROC --auto combined_ITS2_trimmed.fasta > combined_ITS2_aligned.fasta"
  echo ""
  echo "  Then build the FastTree:"
  echo "    FastTree -gtr -nt combined_ITS2_aligned.fasta > combined_ITS2_tree.nwk"
  echo ""
  echo "  Transfer the tree back:"
  echo "    scp user@your-vps:/path/combined_ITS2_tree.nwk ${DATA_DIR}/phylo/test_tree_fasttree.nwk"
  echo ""
  echo "  Then continue with step 7 (train model)."
}

# ── Step 7: train close-clade model ───────────────────────────────────────
step7_train_model() {
  header "Step 7: Train close-clade logistic regression model"

  RECIPROCAL_XML="${DATA_DIR}/reciprocal_blast.xml"
  TREE="${DATA_DIR}/phylo/combine_ITS2_tree.nwk"

  [[ -f "$RECIPROCAL_XML" ]] || die "Run step 4 first."
  [[ -f "$TREE" ]]           || die "Complete steps 5+6 on VPS first."

  info "Training model ..."
  python3 "$SCRIPT_DIR/train_model.py" \
    --blast_xml "$RECIPROCAL_XML" \
    --tree      "$TREE" \
    --models    "$REPO_DIR/models"
}

# ── Menu ───────────────────────────────────────────────────────────────────
main() {
  echo -e "${CYAN}${BOLD}IRIS Library Preparation Pipeline${RESET}"
  echo ""
  check_deps

  echo "Select step to run:"
  echo "  1) Compile reference databases"
  echo "  2) Trim ITS2 region"
  echo "  3) Build BLAST database"
  echo "  4) Reciprocal BLAST"
  echo "  5) VPS alignment + tree instructions"
  echo "  6) Train close-clade model (after VPS steps)"
  echo "  a) Run all automated steps (1-4, then 6)"
  echo ""
  read -rp "$(echo -e "${BOLD}Choice [1-6/a]:${RESET} ")" CHOICE

  case "$CHOICE" in
    1) step1_compile_dbs ;;
    2) step2_trim_its2 ;;
    3) step3_build_blast_db ;;
    4) step4_reciprocal_blast ;;
    5) step5_vps_instructions ;;
    6) step7_train_model ;;
    a|A)
      step1_compile_dbs
      step2_trim_its2
      step3_build_blast_db
      step4_reciprocal_blast
      echo ""
      warn "Steps 1-4 complete. Complete steps 5+6 on your VPS, then run option 6 to train the model."
      step5_vps_instructions
      ;;
    *) die "Invalid choice." ;;
  esac
}

main "$@"
