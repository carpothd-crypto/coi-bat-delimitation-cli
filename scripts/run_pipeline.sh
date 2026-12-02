#!/usr/bin/env bash
# run_pipeline.sh
# Master CLI orchestrator for coi-bat-delimitation-cli.
# Supports single-genus execution (--genus), batch execution (--lote 1|2|3),
# configuration listing (--list), and an offline end-to-end smoke test (--demo).
#
# Usage:
#   ./scripts/run_pipeline.sh --demo
#   ./scripts/run_pipeline.sh --list
#   ./scripts/run_pipeline.sh --genus Saccopteryx
#   ./scripts/run_pipeline.sh --lote 1 --threads 6
#   ./scripts/run_pipeline.sh --genus Artibeus --own-fasta work/consensos_curados.fas --threads 6

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
CONFIG_TSV="${REPO_ROOT}/config/generos_outgroups.tsv"

THREADS="${THREADS:-4}"
FORCE="${FORCE:-0}"
OUT_BASE="${REPO_ROOT}/work"
OWN_FASTA=""
SKIP_DOWNLOAD=0
ONLY_R=0
MODE=""
TARGET=""

usage() {
  cat << 'EOF'
coi-bat-delimitation-cli :: Master Pipeline Orchestrator

Usage:
  ./scripts/run_pipeline.sh --demo [options]
  ./scripts/run_pipeline.sh --list
  ./scripts/run_pipeline.sh --genus <GenusName> [options]
  ./scripts/run_pipeline.sh --lote <1|2|3|Piloto> [options]

Options:
  --demo                 Run offline end-to-end demo (Glyphonycteris + 58co, <2 min)
  --list                 Display configured genera, outgroups, and taxonomic exclusions
  --genus <name>         Run pipeline for one genus from config/generos_outgroups.tsv
  --lote <1|2|3|Piloto>  Run pipeline for all genera in a batch
  --own-fasta <path>     Optional FASTA of user-curated consensus sequences
  --out-dir <path>       Output base directory (default: ./work or ./demo_output)
  --threads <N>          CPU threads for MAFFT and IQ-TREE2 (default: 4)
  --skip-download        Skip GenBank download (use existing *_curado_raw.fas)
  --only-r               Run only step 06 (chronos + normalized KC + GMYC)
  --force                Re-run all steps even if output files already exist
  -h, --help             Show this help message
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --demo)          MODE="demo"; shift ;;
    --list)          MODE="list"; shift ;;
    --genus)         MODE="genus"; TARGET="${2:-}"; shift 2 ;;
    --lote)          MODE="lote"; TARGET="${2:-}"; shift 2 ;;
    --own-fasta)     OWN_FASTA="${2:-}"; shift 2 ;;
    --out-dir)       OUT_BASE="${2:-}"; shift 2 ;;
    --threads)       THREADS="${2:-}"; shift 2 ;;
    --skip-download) SKIP_DOWNLOAD=1; shift ;;
    --only-r)        ONLY_R=1; shift ;;
    --force)         FORCE=1; shift ;;
    -h|--help)       usage; exit 0 ;;
    *)               echo "Unknown option: $1" >&2; usage; exit 1 ;;
  esac
done

if [[ -z "$MODE" ]]; then
  usage
  exit 1
fi

if [[ "$MODE" == "list" ]]; then
  column -t -s $'\t' "$CONFIG_TSV" || cat "$CONFIG_TSV"
  exit 0
fi

# Verify required CLI tools
for cmd in python3 mafft iqtree2 mptp Rscript; do
  if ! command -v "$cmd" >/dev/null 2>&1; then
    echo "Error: required binary '$cmd' not found in PATH." >&2
    exit 1
  fi
done

# ==============================================================================
# DEMO MODE (Offline end-to-end validation on Glyphonycteris + 58co)
# ==============================================================================
if [[ "$MODE" == "demo" ]]; then
  DEMO_DIR="${REPO_ROOT}/demo_output/glyphonycteris"
  mkdir -p "$DEMO_DIR"
  echo "======================================================================"
  echo "coi-bat-delimitation-cli :: --demo mode (Glyphonycteris + 58co)"
  echo "======================================================================"
  cp "${REPO_ROOT}/demo_data/glyphonycteris_demo_raw.fas" "${DEMO_DIR}/glyphonycteris_curado_raw.fas"
  cp "${REPO_ROOT}/demo_data/glyphonycteris_demo_metadatos.csv" "${DEMO_DIR}/glyphonycteris_metadatos.csv"

  echo "[Demo 1/3] Vertebrate mitochondrial Table 2 translation & NUMT audit..."
  python3 "${SCRIPT_DIR}/02_auditoria_traduccion_numts.py" \
    --audit-fasta "${DEMO_DIR}/glyphonycteris_curado_raw.fas" \
    --out-csv "${DEMO_DIR}/glyphonycteris_audit_numts.csv"

  echo "[Demo 2/3] MAFFT -> Frame +1 trim & NN >15% filter -> IQ-TREE2 -> mPTP..."
  bash "${SCRIPT_DIR}/05_filogenia_ml_mptp.sh" \
    "${DEMO_DIR}/glyphonycteris_curado_raw.fas" \
    "$DEMO_DIR" "glyphonycteris" "$THREADS" 1

  OG_TIP=$(grep '^>OUTGROUP_' "${DEMO_DIR}/glyphonycteris_curado_raw.fas" | head -n 1 | sed 's/^>//')
  echo "[Demo 3/3] chronos (strict/correlated/relaxed) + normalized KC + GMYC..."
  Rscript "${SCRIPT_DIR}/06_chronos_kc_gmyc.R" \
    "${DEMO_DIR}/glyphonycteris_ml.treefile" \
    "$OG_TIP" "$DEMO_DIR" "glyphonycteris" "58co" "KX910802"

  echo ""
  echo "======================================================================"
  echo "DEMO COMPLETED SUCCESSFULLY! Outputs in: ${DEMO_DIR}"
  echo "Global demo summary: ${REPO_ROOT}/demo_output/resumen_global_actualizado.csv"
  echo "======================================================================"
  exit 0
fi

# ==============================================================================
# GENUS OR BATCH MODE (reads config/generos_outgroups.tsv)
# ==============================================================================
GENERA=()
if [[ "$MODE" == "genus" ]]; then
  GENERA=("$TARGET")
elif [[ "$MODE" == "lote" ]]; then
  LOTE_TAG="$TARGET"
  [[ "$LOTE_TAG" =~ ^[123]$ ]] && LOTE_TAG="Lote${LOTE_TAG}"
  mapfile -t GENERA < <(python3 -c "
import csv
with open('${CONFIG_TSV}', encoding='utf-8') as f:
    for r in csv.DictReader(f, delimiter='\t'):
        if r['lote'].lower() == '${LOTE_TAG}'.lower():
            print(r['genero'])
")
  if [[ ${#GENERA[@]} -eq 0 ]]; then
    echo "Error: no genera matched batch '${TARGET}' in ${CONFIG_TSV}" >&2
    exit 1
  fi
fi

for g_in in "${GENERA[@]}"; do
  IFS=$'\t' read -r GEN OG1 OG2 PROPIAS EXCL_SPP <<< "$(python3 -c "
import csv, sys
with open('${CONFIG_TSV}', encoding='utf-8') as f:
    for r in csv.DictReader(f, delimiter='\t'):
        if r['genero'].lower() == '${g_in}'.lower():
            print(f\"{r['genero']}\t{r['outgroup_aprobado']}\t{r['outgroup_respaldo']}\t{r['muestras_propias']}\t{r['sinonimias_excluidas']}\")
            sys.exit(0)
sys.exit(1)
")" || { echo "Error: genus '${g_in}' not found in ${CONFIG_TSV}" >&2; exit 1; }

  g_low="${GEN,,}"
  dir_g="${OUT_BASE}/${g_low}"
  mkdir -p "$dir_g"
  raw_fas="${dir_g}/${g_low}_curado_raw.fas"

  echo "======================================================================"
  echo "Processing: ${GEN} | Outgroup: ${OG1} | Threads: ${THREADS}"
  [[ -n "$EXCL_SPP" ]] && echo "Taxonomic exclusions: ${EXCL_SPP}"
  echo "======================================================================"

  if [[ "$SKIP_DOWNLOAD" != "1" && "$ONLY_R" != "1" ]]; then
    if [[ "$FORCE" == "1" || ! -s "$raw_fas" ]]; then
      CMD=(python3 "${SCRIPT_DIR}/03_descarga_curaduria_genbank.py" "$GEN" "$OG1" "$dir_g" --fallback-outgroup "$OG2")
      [[ -n "$EXCL_SPP" ]] && CMD+=(--excluir-especies "$EXCL_SPP")
      if [[ -n "$OWN_FASTA" && -n "$PROPIAS" ]]; then
        CMD+=(--own-fasta "$OWN_FASTA" --own-samples "$PROPIAS")
      fi
      "${CMD[@]}"
    else
      echo "[03] Download skipped (exists: ${raw_fas})"
    fi
  fi

  if [[ "$ONLY_R" != "1" ]]; then
    bash "${SCRIPT_DIR}/05_filogenia_ml_mptp.sh" "$raw_fas" "$dir_g" "$g_low" "$THREADS" "$FORCE"
  fi

  OG_TIP=$(grep '^>OUTGROUP_' "$raw_fas" | head -n 1 | sed 's/^>//')
  Rscript "${SCRIPT_DIR}/06_chronos_kc_gmyc.R" "${dir_g}/${g_low}_ml.treefile" "$OG_TIP" "$dir_g" "$g_low"
done

echo ""
echo "Summary updated in: ${OUT_BASE}/resumen_global_actualizado.csv"
