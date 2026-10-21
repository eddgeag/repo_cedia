#!/usr/bin/env bash
set -Eeuo pipefail
# Ejecutar desde cualquier directorio, en el servidor que contiene ambos CSV.
EXP_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$EXP_DIR/../.." && pwd)"
OUT="${MOFA_OUT_DIR:-$ROOT/RESULTADOS_INTERACCION_PAIRING}"
mkdir -p "$OUT"
for file in "$ROOT/RNA_df_filter.csv" "$ROOT/volatilomas_norm2.csv"; do
  if [[ ! -s "$file" ]]; then printf 'Falta entrada: %s\n' "$file" >&2; exit 2; fi
done
command -v Rscript >/dev/null || { echo 'No existe Rscript en PATH' >&2; exit 3; }
printf 'Repo: %s\nEntradas: %s\nSalida: %s\n' "$ROOT" "$ROOT" "$OUT"
Rscript "$EXP_DIR/reentrenar_mofa_pairing_factorial.R" \
  "$ROOT/RNA_df_filter.csv" \
  "$ROOT/volatilomas_norm2.csv" \
  "$EXP_DIR" \
  "$OUT"
