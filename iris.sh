#!/usr/bin/env bash
# IRIS Fungal Library — root TUI
# Launches the three sub-pipelines.

set -euo pipefail
REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

RED='\033[0;31m'; GREEN='\033[0;32m'; CYAN='\033[0;36m'; BOLD='\033[1m'; RESET='\033[0m'

clear
echo -e "${CYAN}${BOLD}"
cat << 'EOF'
  ██╗██████╗ ██╗███████╗    Fungal Identification System
  ██║██╔══██╗██║██╔════╝    ─────────────────────────────
  ██║██████╔╝██║███████╗    Biolog BLS East
  ██║██╔══██╗██║╚════██║    ITS2 · RefSeq + UNITE
  ██║██║  ██║██║███████║
  ╚═╝╚═╝  ╚═╝╚═╝╚══════╝
EOF
echo -e "${RESET}"

echo "  1)  Identify a sample         (id_pipeline)"
echo "  2)  Run accuracy benchmark    (benchmark)"
echo "  3)  Rebuild reference library (lib_prep)"
echo "  q)  Quit"
echo ""
read -rp "$(echo -e "${BOLD}Select [1/2/3/q]:${RESET} ")" CHOICE

case "$CHOICE" in
  1) bash "$REPO_DIR/id_pipeline/run.sh" ;;
  2) bash "$REPO_DIR/benchmark/run.sh" ;;
  3) bash "$REPO_DIR/lib_prep/run.sh" ;;
  q|Q) echo "Bye."; exit 0 ;;
  *) echo -e "${RED}Invalid choice.${RESET}"; exit 1 ;;
esac
