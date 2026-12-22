#!/usr/bin/env bash
# Lanzador secuencial de exomas + cobertura + AlphaGenome + resumen + ZIP.
# Ejemplo: ./lanzar.sh DX035-26 DX036-26
# Ejemplo (exomas ya procesados): ./lanzar.sh --postprocess-only DX035-26
# Ejemplo (recalcular todas las etapas posteriores): ./lanzar.sh --postprocess-only --force-post DX035-26
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
NAS_ROOT="${NAS_NGS_ROOT:-$HOME/NAS_NGS}"
LOG_DIR="$REPO/logs"
SELF="$REPO/lanzar.sh"
BED="$REPO/Twist2.hg38.sorted.merged.bed"
GFF3="$NAS_ROOT/datos_exomas/datos_gatk/gencode.v42.primary_assembly.annotation.gff3"
ANNOTATOR="$REPO/annotate_alphagenome.py"
mkdir -p "$LOG_DIR"

usage() {
    cat <<'EOF'
Uso:
  ./lanzar.sh DX035-26 [DX036-26 ...]
  ./lanzar.sh --postprocess-only DX035-26 [DX036-26 ...]
  ./lanzar.sh --postprocess-only --force-post DX035-26

Opciones:
  --postprocess-only  Omite run.sh: útil cuando el exoma ya está procesado.
  --force-post        Recalcula cobertura, AlphaGenome y resumen aunque existan.

Los exomas se ejecutan secuencialmente y el lote queda en segundo plano.
EOF
}

resolve_py_script() {
    local name="$1" path
    for path in "$REPO/${name}.py" "$REPO/${name}(1).py" "$REPO/${name}(2).py"; do
        if [[ -f "$path" ]]; then
            printf '%s\n' "$path"
            return 0
        fi
    done
    return 1
}

# La primera opción es de uso interno: la invoca nohup, no el usuario.
WORKER=0
if [[ "${1:-}" == "--worker" ]]; then
    WORKER=1
    shift
fi

POST_ONLY=0
FORCE_POST=0
MUESTRAS=()
for ARG in "$@"; do
    case "$ARG" in
        --postprocess-only) POST_ONLY=1 ;;
        --force-post) FORCE_POST=1 ;;
        -h|--help) usage; exit 0 ;;
        --*) printf 'Opción desconocida: %s\n' "$ARG" >&2; usage >&2; exit 2 ;;
        *)
            if [[ ! "$ARG" =~ ^DX[0-9]{3}-[0-9]{2}$ ]]; then
                printf 'ID no válido: %s (esperado: DX035-26)\n' "$ARG" >&2
                exit 2
            fi
            MUESTRAS+=("$ARG")
            ;;
    esac
done
if (( ${#MUESTRAS[@]} == 0 )); then
    usage >&2
    exit 2
fi

if (( !WORKER )); then
    # Una sola ejecución en segundo plano, incluso si son varias muestras.
    FECHA="$(date '+%Y-%m-%d %H:%M:%S %Z')"
    nohup bash "$SELF" --worker "$@" >> "$LOG_DIR/lotes.log" 2>&1 < /dev/null &
    PID=$!
    printf 'Lote iniciado en segundo plano. PID: %s\n' "$PID"
    printf 'Muestras: %s\n' "${MUESTRAS[*]}"
    printf 'Log general: %s/lotes.log\n' "$LOG_DIR"
    printf 'Logs del lanzador por exoma: %s/lanzar_DXxxx-yy.log\n' "$LOG_DIR"
    printf 'Logs de run.sh (pipeline R): %s/DXxxx-yy.log\n' "$LOG_DIR"
    exit 0
fi

cd "$REPO"

# Comprobaciones globales antes de iniciar la primera muestra.
for tool in python3 samtools zip unzip flock; do
    if ! command -v "$tool" >/dev/null 2>&1; then
        printf 'ERROR: falta el ejecutable %s en PATH\n' "$tool" >&2
        exit 1
    fi
done

COVERAGE_SCRIPT="$(resolve_py_script cobertura_exomas_generico)" || {
    echo 'ERROR: falta cobertura_exomas_generico.py en ~/repo_cedia/' >&2
    exit 1
}
SUMMARY_SCRIPT="$(resolve_py_script summarize_alphagenome_target)" || {
    echo 'ERROR: falta summarize_alphagenome_target.py en ~/repo_cedia/' >&2
    exit 1
}
for file in "$BED" "$GFF3" "$ANNOTATOR"; do
    if [[ ! -s "$file" ]]; then
        printf 'ERROR: no se encuentra o está vacío: %s\n' "$file" >&2
        exit 1
    fi
done
if (( !POST_ONLY )) && [[ ! -f "$REPO/run.sh" ]]; then
    echo 'ERROR: falta run.sh en ~/repo_cedia/' >&2
    exit 1
fi

# Prioriza el entorno virtual con las dependencias de AlphaGenome.
if [[ -x "$REPO/.venv_alphagenome/bin/python" ]]; then
    AG_PYTHON="$REPO/.venv_alphagenome/bin/python"
else
    AG_PYTHON="$(command -v python3)"
fi

# Mantener separado el log del lanzador del log que run.sh trunca y escribe.
log() {
    printf '[%s] [%s] %s\n' \
        "$(date '+%Y-%m-%d %H:%M:%S %Z')" "$DX" "$*" | tee -a "$SAMPLE_LOG"
}

run_step() {
    local label="$1" status
    shift
    log "INICIO: $label"
    if "$@" >> "$SAMPLE_LOG" 2>&1; then
        log "OK: $label"
    else
        status=$?
        log "ERROR: $label (código $status). Se detienen las etapas de esta muestra."
        return "$status"
    fi
}

# Un resultado solo se reutiliza si está completo, no vacío y es más nuevo
# que todos los archivos de los que depende.
current_output() {
    local output="$1" input
    shift
    [[ -s "$output" ]] || return 1
    for input in "$@"; do
        [[ -e "$input" && "$output" -nt "$input" ]] || return 1
    done
}

check_coverage() {
    local f
    for f in \
        "$COV_DIR/diseno_genes.csv" \
        "$COV_DIR/resumen_diseno.txt" \
        "$COV_DIR/$DX/resumen.txt" \
        "$COV_DIR/$DX/cobertura_por_gen.csv" \
        "$COV_DIR/$DX/genes_codificantes.csv" \
        "$COV_DIR/$DX/genes_codificantes_sin_bases_en_bed.csv"; do
        current_output "$f" "$BAM" "$BED" "$GFF3" "$COVERAGE_SCRIPT" || return 1
    done
}

check_packaging_inputs() {
    local path
    for path in \
        "$DX_DIR/cobertura_genes" \
        "$DX_DIR/output_dir/metrics" \
        "$DX_DIR/output_dir/QC" \
        "$DX_DIR/output_dir/post_process_results"; do
        if [[ ! -d "$path" || -z "$(ls -A "$path")" ]]; then
            log "ERROR: carpeta requerida ausente o vacía: $path"
            return 1
        fi
    done
    for path in \
        "$COV_DIR/$DX/resumen.txt" \
        "$COV_DIR/$DX/cobertura_por_gen.csv" \
        "$AG_OUT" \
        "$SUM_OUT"; do
        if [[ ! -s "$path" ]]; then
            log "ERROR: resultado requerido ausente o vacío: $path"
            return 1
        fi
    done
}

build_zip() {
    local tmp_zip="$DX_DIR/.${DX}_resultados.$$.${RANDOM}.tmp.zip"
    local final_zip="$DX_DIR/${DX}_resultados.zip"
    log "INICIO: empaquetado ZIP"
    # Trabajar dentro de la carpeta de la muestra conserva rutas relativas
    # y evita incluir BAM, FASTQ u otras carpetas no solicitadas.
    if (cd "$DX_DIR" && zip -q -r "$tmp_zip" \
        cobertura_genes \
        output_dir/metrics \
        output_dir/QC \
        output_dir/post_process_results) >> "$SAMPLE_LOG" 2>&1 \
        && unzip -tqq "$tmp_zip" >> "$SAMPLE_LOG" 2>&1 \
        && mv -f "$tmp_zip" "$final_zip"; then
        log "OK: ZIP verificado: $final_zip"
    else
        local status=$?
        rm -f -- "$tmp_zip"
        log "ERROR: no pudo crearse o verificarse el ZIP (código $status)"
        return "$status"
    fi
}

process_sample() {
    DX="$1"
    local year="20${DX##*-}"
    DX_DIR="$NAS_ROOT/$year/$DX"
    SAMPLE_LOG="$LOG_DIR/lanzar_${DX}.log"
    COV_DIR="$DX_DIR/cobertura_genes"
    local OUT_DIR="$DX_DIR/output_dir"
    local POST_DIR="$OUT_DIR/post_process_results"
    BAM="$OUT_DIR/mapping_output/${DX}.sorted.rg.mark_dup_bqsr.bam"
    local VCF="$OUT_DIR/variantCalling/${DX}.hardfiltered.all.vcf.gz"
    local SOURCE_CSV="$POST_DIR/file_ready_analysis_optimized.csv"
    AG_OUT="$POST_DIR/file_ready_analysis_optimized_alphagenome.csv"
    SUM_OUT="$POST_DIR/file_ready_analysis_optimized_alphagenome_summarised.csv"
    local CACHE="$POST_DIR/.alphagenome_${DX}_cache.jsonl"

    log "==============================================="
    log "MUESTRA: $DX | Año: $year | Postprocess-only: $POST_ONLY | Force-post: $FORCE_POST"

    if [[ ! -d "$DX_DIR" ]]; then
        log "ERROR: no existe la carpeta de muestra: $DX_DIR"
        return 1
    fi

    if (( !POST_ONLY )); then
        run_step 'run.sh (pipeline principal)' bash "$REPO/run.sh" "$DX" || return
    else
        log 'OMITIDO: run.sh (--postprocess-only)'
    fi

    # Una finalización correcta de run.sh no garantiza por sí sola la existencia
    # de todos los productos: comprobarlos antes de trabajar.
    local input
    for input in "$BAM" "$VCF" "$SOURCE_CSV"; do
        if [[ ! -s "$input" ]]; then
            log "ERROR: falta el archivo de entrada: $input"
            return 1
        fi
    done

    # Etapa 2: cobertura real del exoma. Sin --exclude-overlaps, como el
    # comando previo (BaseQ>=20, MapQ>=20, excluir solapamiento: False).
    if (( !FORCE_POST )) && check_coverage; then
        log 'OMITIDO: cobertura exómica ya actualizada'
    else
        run_step 'cobertura exómica por gen' \
            python3 -u "$COVERAGE_SCRIPT" \
            --bam "$BAM" \
            --bed "$BED" \
            --gff3 "$GFF3" \
            --out "$COV_DIR" \
            --sample "$DX" \
            --min-baseq 20 \
            --min-mapq 20 || return
        for input in \
            "$COV_DIR/$DX/resumen.txt" \
            "$COV_DIR/$DX/cobertura_por_gen.csv"; do
            if [[ ! -s "$input" ]]; then
                log "ERROR: cobertura no produjo $input"
                return 1
            fi
        done
    fi

    # Etapa 3: anotación AlphaGenome EN PRIMER PLANO dentro del worker.
    # No se llama a run_alphagenome.sh porque ese script crea otro nohup
    # y fija 2026; de otro modo no se podría esperar el resultado.
    if (( !FORCE_POST )) && current_output "$AG_OUT" "$SOURCE_CSV" "$VCF" "$ANNOTATOR"; then
        log 'OMITIDO: AlphaGenome ya actualizado'
    else
        run_step 'AlphaGenome (anotación completa)' \
            "$AG_PYTHON" -u "$ANNOTATOR" \
            --vcf "$VCF" \
            --csv "$SOURCE_CSV" \
            --output "$AG_OUT" \
            --cache "$CACHE" \
            --batch-size 100 \
            --max-workers 10 || return
        if [[ ! -s "$AG_OUT" ]]; then
            log "ERROR: AlphaGenome no produjo $AG_OUT"
            return 1
        fi
    fi

    # Etapa 4: conservar las columnas no-AG y añadir 10 AG_SUM_*.
    if (( !FORCE_POST )) && current_output "$SUM_OUT" "$AG_OUT" "$SUMMARY_SCRIPT"; then
        log 'OMITIDO: resumen de AlphaGenome ya actualizado'
    else
        run_step 'resumen AlphaGenome dirigido a GENES_AFFECTED' \
            "$AG_PYTHON" -u "$SUMMARY_SCRIPT" \
            --input "$AG_OUT" \
            --output "$SUM_OUT" || return
        if [[ ! -s "$SUM_OUT" ]]; then
            log "ERROR: el resumen no produjo $SUM_OUT"
            return 1
        fi
    fi

    # Etapa 5: paquete atómico. El ZIP anterior no se sustituye si falla.
    check_packaging_inputs || return
    build_zip || return
    log "FINALIZADO CORRECTAMENTE: $DX"
}

printf '===============================================\n'
printf 'INICIO LOTE: %s\n' "$(date '+%Y-%m-%d %H:%M:%S %Z')"
printf 'MUESTRAS: %s\n' "${MUESTRAS[*]}"
printf '===============================================\n'

OK=0
FAILED=0
for SAMPLE in "${MUESTRAS[@]}"; do
    # Impide dos ejecuciones simultáneas de la MISMA muestra (p. ej.,
    # dos lotes diferentes), sin bloquear muestras distintas.
    if (
        flock -n 9 || {
            DX="$SAMPLE"
            SAMPLE_LOG="$LOG_DIR/lanzar_${DX}.log"
            log 'ERROR: esta muestra ya se está ejecutando en otro lote'
            exit 75
        }
        process_sample "$SAMPLE"
    ) 9>"$LOG_DIR/.${SAMPLE}.lock"; then
        (( OK += 1 ))
    else
        (( FAILED += 1 ))
        printf 'AVISO: falló %s; se continúa con la siguiente muestra.\n' "$SAMPLE"
    fi
done

printf '===============================================\n'
printf 'FIN LOTE: %s | OK=%d | ERRORES=%d\n' \
    "$(date '+%Y-%m-%d %H:%M:%S %Z')" "$OK" "$FAILED"
printf '===============================================\n'
if (( FAILED > 0 )); then
    exit 1
fi
