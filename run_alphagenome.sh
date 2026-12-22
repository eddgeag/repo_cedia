#!/usr/bin/env bash
set -euo pipefail

DX="${1:?Uso: $0 DX029-26}"

REPO="$HOME/repo_cedia"
BASE="$HOME/NAS_NGS/2026/$DX/output_dir"

VCF="$BASE/variantCalling/${DX}.hardfiltered.all.vcf.gz"
CSV="$BASE/post_process_results/file_ready_analysis_optimized.csv"
OUT="$BASE/post_process_results/file_ready_analysis_optimized_alphagenome.csv"
CACHE="$BASE/post_process_results/.alphagenome_${DX}_cache.jsonl"
LOG="$REPO/logs/alphagenome_${DX}.log"

SCRIPT="$REPO/annotate_alphagenome.py"

# Comprobaciones
[[ -f "$SCRIPT" ]] || { echo "ERROR: No existe $SCRIPT"; exit 1; }
[[ -f "$VCF" ]]    || { echo "ERROR: No existe $VCF"; exit 1; }
[[ -f "$CSV" ]]    || { echo "ERROR: No existe $CSV"; exit 1; }

mkdir -p "$REPO/logs"

# Activar entorno si existe
if [[ -f "$REPO/.venv_alphagenome/bin/activate" ]]; then
    source "$REPO/.venv_alphagenome/bin/activate"
fi

echo "DX:     $DX"
echo "VCF:    $VCF"
echo "CSV:    $CSV"
echo "OUT:    $OUT"
echo "CACHE:  $CACHE"
echo "LOG:    $LOG"

nohup python "$SCRIPT" \
    --vcf "$VCF" \
    --csv "$CSV" \
    --output "$OUT" \
    --cache "$CACHE" \
    --batch-size 100 \
    --max-workers 10 \
    > "$LOG" 2>&1 &

PID=$!

echo
echo "AlphaGenome iniciado."
echo "PID: $PID"
echo "Ver progreso:"
echo "tail -f \"$LOG\""

