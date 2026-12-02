#!/usr/bin/env bash
# 05_filogenia_ml_mptp.sh
# Runs MAFFT alignment, Frame +1 COI trimming + >15% NN outlier filtering + haplotype
# collapse (via 02_auditoria_traduccion_numts.py), IQ-TREE2 ML inference on unique
# haplotypes, and clock-free mPTP --ml --multi species delimitation (outgroup cropped).
#
# Usage:
#   ./scripts/05_filogenia_ml_mptp.sh <raw_fasta> <out_dir> <prefix> [threads] [force]

set -euo pipefail

if [[ $# -lt 3 ]]; then
  echo "Usage: $0 <raw_fasta> <out_dir> <prefix> [threads=4] [force=0]" >&2
  exit 1
fi

RAW_FAS="$1"
OUT_DIR="$2"
PREFIX="$3"
THREADS="${4:-4}"
FORCE="${5:-0}"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
mkdir -p "$OUT_DIR"

OG_TIP=$(grep '^>OUTGROUP_' "$RAW_FAS" | head -n 1 | sed 's/^>//')
if [[ -z "$OG_TIP" ]]; then
  echo "Error: No >OUTGROUP_ sequence found in ${RAW_FAS}" >&2
  exit 1
fi

MAFFT_FAS="${OUT_DIR}/${PREFIX}_mafft.fas"
HAP_FAS="${OUT_DIR}/${PREFIX}_hap_con_og.fas"
IQ_PREF="${OUT_DIR}/${PREFIX}_ml"
TREEFILE="${IQ_PREF}.treefile"
MPTP_OUT="${OUT_DIR}/${PREFIX}_mptp_multi.txt"

# 1. Multiple sequence alignment (MAFFT)
if [[ "$FORCE" == "1" || ! -s "$MAFFT_FAS" ]]; then
  echo "[05 · 1/4] MAFFT --auto -> ${MAFFT_FAS}"
  mafft --auto --thread "$THREADS" "$RAW_FAS" > "$MAFFT_FAS" 2> "${OUT_DIR}/mafft.log"
else
  echo "[05 · 1/4] MAFFT skipped (exists: ${MAFFT_FAS})"
fi

# 2. Frame +1 COI block trimming, >15% NN outlier filter, haplotype collapse
if [[ "$FORCE" == "1" || ! -s "$HAP_FAS" ]]; then
  echo "[05 · 2/4] Frame +1 trim, >15% NN outlier filter & haplotype collapse -> ${HAP_FAS}"
  python3 "${SCRIPT_DIR}/02_auditoria_traduccion_numts.py" \
    --trim-alignment "$MAFFT_FAS" --prefix "${OUT_DIR}/${PREFIX}"
else
  echo "[05 · 2/4] Trimming skipped (exists: ${HAP_FAS})"
fi

# 3. Maximum Likelihood tree on unique haplotypes (IQ-TREE2)
if [[ "$FORCE" == "1" || ! -s "$TREEFILE" ]]; then
  echo "[05 · 3/4] IQ-TREE2 (-m MFP -B 1000 --alrt 1000) -> ${TREEFILE}"
  iqtree2 -s "$HAP_FAS" -m MFP -B 1000 --alrt 1000 -T AUTO --threads-max "$THREADS" \
    -o "$OG_TIP" --prefix "$IQ_PREF" -redo > "${OUT_DIR}/iqtree2.stdout.log" 2>&1
else
  echo "[05 · 3/4] IQ-TREE2 skipped (exists: ${TREEFILE})"
fi

# 4. Clock-free species delimitation with mPTP --ml --multi (outgroup cropped)
if [[ "$FORCE" == "1" || ! -s "$MPTP_OUT" ]]; then
  echo "[05 · 4/4] mPTP --ml --multi (outgroup cropped) -> ${MPTP_OUT}"
  mptp --minbr_auto "$HAP_FAS" --tree_file "$TREEFILE" --output_file "${OUT_DIR}/${PREFIX}_minbr" --quiet
  MINBR=$(awk '/should be set to/ {print $NF}' "${OUT_DIR}/${PREFIX}_minbr.txt" | tail -n 1)
  [[ -z "$MINBR" ]] && MINBR="0.0001"
  mptp --ml --multi  --minbr "$MINBR" --outgroup "$OG_TIP" --outgroup_crop \
    --tree_file "$TREEFILE" --output_file "${OUT_DIR}/${PREFIX}_mptp_multi" --quiet
  mptp --ml --single --minbr "$MINBR" --outgroup "$OG_TIP" --outgroup_crop \
    --tree_file "$TREEFILE" --output_file "${OUT_DIR}/${PREFIX}_mptp_single" --quiet
else
  echo "[05 · 4/4] mPTP skipped (exists: ${MPTP_OUT})"
fi

echo "[05] Done: ${TREEFILE} | ${MPTP_OUT}"
