#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Resume file_ready_analysis_optimized_alphagenome.csv en 10 columnas AlphaGenome,
priorizando el efecto ESPECÍFICO sobre los genes de GENES_AFFECTED.

No consulta AlphaGenome ni necesita API.

Entrada por defecto:
    file_ready_analysis_optimized_alphagenome.csv

Salida por defecto:
    file_ready_analysis_optimized_alphagenome_target_summary.csv

Por defecto:
    - elimina las cientos de columnas AG_* originales
    - conserva todas las columnas no-AG originales
    - añade 10 columnas resumen

Uso:
    python3 summarize_alphagenome_target.py

Con rutas:
    python3 summarize_alphagenome_target.py \
      --input /ruta/file_ready_analysis_optimized_alphagenome.csv \
      --output /ruta/file_ready_analysis_optimized_alphagenome_target_summary.csv

Para conservar también todas las columnas AG_* originales:
    python3 summarize_alphagenome_target.py --keep-all-ag

Dependencia:
    pip install pandas
"""

from __future__ import annotations

import argparse
import math
import re
from pathlib import Path
from typing import Any, Dict, List, Tuple

import pandas as pd


# ---------------------------------------------------------------------
# SCORERS DIFERENCIALES
# ---------------------------------------------------------------------
# *_ACTIVE NO se usan para mecanismo/dirección porque representan actividad
# absoluta del alelo más activo, no necesariamente ALT - REF.
#
# Los scorers con BEST_GENE pueden contribuir al resumen dirigido al gen.
SCORERS: List[Dict[str, Any]] = [
    {
        "name": "SPLICE_JUNCTIONS",
        "mechanism": "SPLICING",
        "signed": False,
        "label": "splice junctions",
    },
    {
        "name": "SPLICE_SITE_USAGE",
        "mechanism": "SPLICING",
        "signed": False,
        "label": "splice-site usage",
    },
    {
        "name": "SPLICE_SITES",
        "mechanism": "SPLICING",
        "signed": False,
        "label": "splice sites",
    },
    {
        "name": "RNA_SEQ",
        "mechanism": "EXPRESSION",
        "signed": True,
        "label": "RNA expression",
    },
    {
        "name": "POLYADENYLATION",
        "mechanism": "POLYADENYLATION",
        "signed": False,
        "label": "polyadenylation",
    },
    {
        "name": "CAGE",
        "mechanism": "REGULATORY",
        "signed": True,
        "label": "TSS activity (CAGE)",
    },
    {
        "name": "PROCAP",
        "mechanism": "REGULATORY",
        "signed": True,
        "label": "TSS activity (PRO-cap)",
    },
    {
        "name": "ATAC",
        "mechanism": "REGULATORY",
        "signed": True,
        "label": "chromatin accessibility (ATAC)",
    },
    {
        "name": "DNASE",
        "mechanism": "REGULATORY",
        "signed": True,
        "label": "chromatin accessibility (DNase)",
    },
    {
        "name": "CHIP_TF",
        "mechanism": "REGULATORY",
        "signed": True,
        "label": "TF binding",
    },
    {
        "name": "CHIP_HISTONE",
        "mechanism": "REGULATORY",
        "signed": True,
        "label": "histone modification",
    },
    {
        "name": "CONTACT_MAPS",
        "mechanism": "3D_CONTACT",
        "signed": False,
        "label": "3D contacts",
    },
]

SUMMARY_COLUMNS = [
    "AG_SUM_EVIDENCE",
    "AG_SUM_AVI_PHRED",
    "AG_SUM_IMPACT",
    "AG_SUM_TARGET_GENE",
    "AG_SUM_TARGET_MECHANISM",
    "AG_SUM_TARGET_DIRECTION",
    "AG_SUM_TARGET_CONTEXT",
    "AG_SUM_TARGET_Q",
    "AG_SUM_TARGET_DETAIL",
    "AG_SUM_GLOBAL_EFFECT",
]


# ---------------------------------------------------------------------
# UTILIDADES
# ---------------------------------------------------------------------
def is_blank(value: Any) -> bool:
    if value is None:
        return True
    try:
        if pd.isna(value):
            return True
    except Exception:
        pass
    return str(value).strip() in {"", ".", "NA", "NaN", "nan", "None", "<br>"}


def as_float(value: Any) -> float:
    try:
        if value is None or pd.isna(value):
            return float("nan")
        return float(value)
    except (TypeError, ValueError):
        return float("nan")


def fmt_num(value: Any, digits: int = 6) -> str:
    x = as_float(value)
    if not math.isfinite(x):
        return "NA"
    return f"{x:.{digits}g}"


def parse_genes(value: Any) -> set[str]:
    """GENES_AFFECTED puede venir separado por coma, ; o |."""
    if is_blank(value):
        return set()

    genes = {
        token.strip()
        for token in re.split(r"[,;|]", str(value))
        if token.strip()
    }
    return genes


def avi_to_phred(avi_quantile: Any) -> float:
    """
    q -> Phred = -10 log10(1-q)

    Ejemplo:
      q=0.99  -> 20
      q=0.999 -> 30
    """
    q = as_float(avi_quantile)
    if not math.isfinite(q):
        return float("nan")

    # AVI debería estar entre 0 y 1.
    q = min(max(q, 0.0), 1.0 - 1e-15)
    return -10.0 * math.log10(1.0 - q)


def classify_avi(phred: float) -> str:
    """
    Clasificación pragmática por extremidad AVI:
      VERY_HIGH >= 30 : top ~0.1%
      HIGH      >= 20 : top ~1%
      MODERATE  >= 15 : top ~3.2%
      LOW       >= 10 : top ~10%
      MINIMAL    < 10
      NO_AVI          : AVI no disponible
    """
    if not math.isfinite(phred):
        return "NO_AVI"
    if phred >= 30:
        return "VERY_HIGH"
    if phred >= 20:
        return "HIGH"
    if phred >= 15:
        return "MODERATE"
    if phred >= 10:
        return "LOW"
    return "MINIMAL"


def make_evidence(row: pd.Series) -> str:
    source = row.get("AG_SOURCE")
    status = row.get("AG_STATUS")

    source_s = "NA" if is_blank(source) else str(source).strip()
    status_s = "NA" if is_blank(status) else str(status).strip()

    if source_s == "NA" and status_s == "NA":
        return "NA"
    if source_s == "NA":
        return status_s
    if status_s == "NA":
        return source_s
    return f"{source_s}|{status_s}"


def scorer_value(row: pd.Series, scorer: str) -> Tuple[float, float, bool]:
    """
    Retorna:
      q firmado/no firmado,
      |q|,
      si conocemos el signo real.

    BEST_QUANTILE se prioriza.
    MAX_ABS_QUANTILE solo se usa como magnitud cuando BEST_QUANTILE falta.
    """
    best_q = as_float(row.get(f"AG_{scorer}_BEST_QUANTILE"))
    if math.isfinite(best_q):
        return best_q, abs(best_q), True

    max_abs_q = as_float(row.get(f"AG_{scorer}_MAX_ABS_QUANTILE"))
    if math.isfinite(max_abs_q):
        return max_abs_q, abs(max_abs_q), False

    return float("nan"), float("nan"), False


def direction_for(meta: Dict[str, Any], q: float, direction_known: bool) -> str:
    if not meta["signed"]:
        return "DISRUPTION"

    if not direction_known or not math.isfinite(q):
        return "UNKNOWN"

    if q > 0:
        return "INCREASE"
    if q < 0:
        return "DECREASE"
    return "NO_CHANGE"


def choose_context(row: pd.Series, scorer: str) -> str:
    """
    CONTEXT puede ser tejido, célula primaria, célula diferenciada o línea.
    """
    for suffix in ("BEST_BIOSAMPLE", "BEST_GTEX", "BEST_ONTOLOGY"):
        value = row.get(f"AG_{scorer}_{suffix}")
        if not is_blank(value):
            return str(value).strip()
    return "NA"


def get_best_gene(row: pd.Series, scorer: str) -> str:
    value = row.get(f"AG_{scorer}_BEST_GENE")
    if is_blank(value):
        return "NA"
    return str(value).strip()


def build_detail(
    row: pd.Series,
    meta: Dict[str, Any],
    q: float,
    context: str,
    gene: str,
) -> str:
    scorer = meta["name"]
    raw = as_float(row.get(f"AG_{scorer}_BEST_RAW"))
    track = row.get(f"AG_{scorer}_BEST_TRACK")
    tf = row.get(f"AG_{scorer}_BEST_TF")
    histone = row.get(f"AG_{scorer}_BEST_HISTONE")

    bits = [
        scorer,
        meta["label"],
        f"q={fmt_num(q)}",
    ]

    if math.isfinite(raw):
        bits.append(f"raw={fmt_num(raw)}")
    if gene != "NA":
        bits.append(f"gene={gene}")
    if context != "NA":
        bits.append(f"context={context}")
    if not is_blank(tf):
        bits.append(f"TF={str(tf).strip()}")
    if not is_blank(histone):
        bits.append(f"histone={str(histone).strip()}")
    if not is_blank(track):
        bits.append(f"track={str(track).strip()}")

    return "; ".join(bits)


# ---------------------------------------------------------------------
# SELECCIÓN GLOBAL
# ---------------------------------------------------------------------
def select_global_effect(
    row: pd.Series,
) -> Tuple[Dict[str, Any] | None, float, float, bool]:
    """
    Mejor efecto diferencial global entre scorers, por mayor |quantile|.
    """
    candidates = []

    for priority, meta in enumerate(SCORERS):
        q, magnitude, direction_known = scorer_value(row, meta["name"])
        if math.isfinite(magnitude):
            # -priority: en empate favorece el orden de SCORERS.
            candidates.append(
                (magnitude, -priority, meta, q, direction_known)
            )

    if not candidates:
        return None, float("nan"), float("nan"), False

    candidates.sort(reverse=True, key=lambda x: (x[0], x[1]))
    magnitude, _, meta, q, direction_known = candidates[0]
    return meta, q, magnitude, direction_known


def compact_global_effect(row: pd.Series) -> str:
    meta, q, magnitude, direction_known = select_global_effect(row)

    if meta is None:
        return "NA"

    scorer = meta["name"]
    gene = get_best_gene(row, scorer)
    context = choose_context(row, scorer)
    direction = direction_for(meta, q, direction_known)

    bits = [
        meta["mechanism"],
        direction,
        f"scorer={scorer}",
        f"|q|={fmt_num(magnitude)}",
    ]

    if gene != "NA":
        bits.append(f"gene={gene}")
    if context != "NA":
        bits.append(f"context={context}")

    return "; ".join(bits)


# ---------------------------------------------------------------------
# SELECCIÓN DIRIGIDA A GENES_AFFECTED
# ---------------------------------------------------------------------
def select_target_effect(
    row: pd.Series,
) -> Tuple[Dict[str, Any] | None, float, float, bool, str]:
    """
    Busca el mejor efecto entre scorers cuyo AG_<SCORER>_BEST_GENE coincide
    EXACTAMENTE con alguno de los genes de GENES_AFFECTED.

    Importante:
    El CSV amplio actual conserva el BEST_GENE de cada scorer, no todos los
    genes de todas las pistas. Por tanto, esto encuentra el mejor efecto
    gen-dirigido ENTRE LOS RESÚMENES POR SCORER DISPONIBLES.

    Si ningún BEST_GENE coincide con GENES_AFFECTED, no inventa asociación.
    """
    target_genes = parse_genes(row.get("GENES_AFFECTED"))

    if not target_genes:
        return None, float("nan"), float("nan"), False, "NA"

    candidates = []

    for priority, meta in enumerate(SCORERS):
        scorer = meta["name"]
        gene = get_best_gene(row, scorer)

        if gene == "NA":
            continue

        # Comparación exacta de símbolo/identificador.
        if gene not in target_genes:
            continue

        q, magnitude, direction_known = scorer_value(row, scorer)
        if not math.isfinite(magnitude):
            continue

        candidates.append(
            (
                magnitude,
                -priority,
                meta,
                q,
                direction_known,
                gene,
            )
        )

    if not candidates:
        return None, float("nan"), float("nan"), False, "NA"

    candidates.sort(reverse=True, key=lambda x: (x[0], x[1]))
    magnitude, _, meta, q, direction_known, gene = candidates[0]

    return meta, q, magnitude, direction_known, gene


def summarize_row(row: pd.Series) -> pd.Series:
    # Evidencia y score global AVI
    evidence = make_evidence(row)

    avi_phred = avi_to_phred(row.get("AG_AVI_QUANTILE"))
    impact = classify_avi(avi_phred)

    # Efecto específicamente alineado con GENES_AFFECTED
    meta, q, magnitude, direction_known, target_gene = select_target_effect(row)

    global_effect = compact_global_effect(row)

    if meta is None:
        affected = row.get("GENES_AFFECTED")
        affected_text = "NA" if is_blank(affected) else str(affected).strip()

        return pd.Series(
            {
                "AG_SUM_EVIDENCE": evidence,
                "AG_SUM_AVI_PHRED": (
                    round(avi_phred, 3)
                    if math.isfinite(avi_phred)
                    else pd.NA
                ),
                "AG_SUM_IMPACT": impact,
                "AG_SUM_TARGET_GENE": "NA",
                "AG_SUM_TARGET_MECHANISM": "NO_TARGET_GENE_SIGNAL",
                "AG_SUM_TARGET_DIRECTION": "NA",
                "AG_SUM_TARGET_CONTEXT": "NA",
                "AG_SUM_TARGET_Q": pd.NA,
                "AG_SUM_TARGET_DETAIL": (
                    "No BEST_GENE de los scorers diferenciales coincide con "
                    f"GENES_AFFECTED={affected_text}"
                ),
                "AG_SUM_GLOBAL_EFFECT": global_effect,
            }
        )

    scorer = meta["name"]
    direction = direction_for(meta, q, direction_known)
    context = choose_context(row, scorer)
    detail = build_detail(row, meta, q, context, target_gene)

    return pd.Series(
        {
            "AG_SUM_EVIDENCE": evidence,
            "AG_SUM_AVI_PHRED": (
                round(avi_phred, 3)
                if math.isfinite(avi_phred)
                else pd.NA
            ),
            "AG_SUM_IMPACT": impact,
            "AG_SUM_TARGET_GENE": target_gene,
            "AG_SUM_TARGET_MECHANISM": meta["mechanism"],
            "AG_SUM_TARGET_DIRECTION": direction,
            "AG_SUM_TARGET_CONTEXT": context,
            "AG_SUM_TARGET_Q": (
                round(magnitude, 6)
                if math.isfinite(magnitude)
                else pd.NA
            ),
            "AG_SUM_TARGET_DETAIL": detail,
            "AG_SUM_GLOBAL_EFFECT": global_effect,
        }
    )


# ---------------------------------------------------------------------
# VALIDACIÓN
# ---------------------------------------------------------------------
def validate_columns(columns: set[str]) -> None:
    required = {"GENES_AFFECTED", "AG_STATUS", "AG_SOURCE"}
    missing = sorted(required - columns)

    if missing:
        raise SystemExit(
            "ERROR: faltan columnas requeridas: " + ", ".join(missing)
        )

    if "AG_AVI_QUANTILE" not in columns:
        print(
            "[WARN] AG_AVI_QUANTILE no existe: "
            "AG_SUM_IMPACT quedará NO_AVI."
        )

    available = []
    gene_aware = []

    for meta in SCORERS:
        scorer = meta["name"]

        has_q = (
            f"AG_{scorer}_BEST_QUANTILE" in columns
            or f"AG_{scorer}_MAX_ABS_QUANTILE" in columns
        )

        if has_q:
            available.append(scorer)

        if has_q and f"AG_{scorer}_BEST_GENE" in columns:
            gene_aware.append(scorer)

    if not available:
        raise SystemExit(
            "ERROR: no se encontró ningún scorer diferencial esperado."
        )

    if not gene_aware:
        raise SystemExit(
            "ERROR: existen scorers pero ninguno tiene BEST_GENE; "
            "no se puede construir el resumen dirigido al gen."
        )

    print(
        "Scorers diferenciales disponibles: "
        + ", ".join(available)
    )
    print(
        "Scorers con BEST_GENE disponibles: "
        + ", ".join(gene_aware)
    )


# ---------------------------------------------------------------------
# ARGUMENTOS
# ---------------------------------------------------------------------
def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Resume AlphaGenome priorizando el efecto sobre "
            "GENES_AFFECTED."
        )
    )

    parser.add_argument(
        "--input",
        default="file_ready_analysis_optimized_alphagenome.csv",
        help="CSV amplio de entrada.",
    )

    parser.add_argument(
        "--output",
        default=None,
        help=(
            "CSV de salida. Si se omite se crea "
            "<input>_target_summary.csv."
        ),
    )

    parser.add_argument(
        "--keep-all-ag",
        action="store_true",
        help=(
            "Conserva todas las columnas AG_* originales además "
            "de las 10 columnas resumen."
        ),
    )

    return parser.parse_args()


# ---------------------------------------------------------------------
# MAIN
# ---------------------------------------------------------------------
def main() -> None:
    args = parse_args()

    input_path = Path(args.input).expanduser().resolve()

    if not input_path.exists():
        raise SystemExit(
            f"ERROR: no existe el archivo de entrada: {input_path}"
        )

    if args.output:
        output_path = Path(args.output).expanduser().resolve()
    else:
        if input_path.name.endswith(".csv"):
            output_name = (
                input_path.name[:-4]
                + "_target_summary.csv"
            )
        else:
            output_name = (
                input_path.name
                + "_target_summary.csv"
            )

        output_path = input_path.with_name(output_name)

    output_path.parent.mkdir(parents=True, exist_ok=True)

    print(f"Entrada: {input_path}")
    print(f"Salida:  {output_path}")
    print("Leyendo CSV...")

    df = pd.read_csv(input_path, low_memory=False)

    print(f"Filas: {len(df):,}")
    print(f"Columnas de entrada: {len(df.columns):,}")

    validate_columns(set(df.columns))

    print(
        "Calculando resumen AlphaGenome dirigido a GENES_AFFECTED..."
    )

    summary = df.apply(summarize_row, axis=1)

    # Si se ejecuta sobre archivo previamente resumido, eliminar resúmenes
    # antiguos antes de añadir los nuevos.
    old_summary_cols = [
        c
        for c in df.columns
        if c.startswith("AG_SUM_")
    ]

    df = df.drop(
        columns=old_summary_cols,
        errors="ignore",
    )

    if args.keep_all_ag:
        base = df
    else:
        # Elimina AG_* crudas y conserva todas las columnas clínicas/
        # bioinformáticas originales.
        base_cols = [
            c
            for c in df.columns
            if not c.startswith("AG_")
        ]
        base = df[base_cols].copy()

    out = pd.concat(
        [
            base.reset_index(drop=True),
            summary.reset_index(drop=True),
        ],
        axis=1,
    )

    out.to_csv(output_path, index=False)

    print("\nTerminado.")
    print(f"Columnas de salida: {len(out.columns):,}")
    print(f"Archivo: {output_path}")

    print("\nAG_SUM_IMPACT:")
    print(
        summary["AG_SUM_IMPACT"]
        .value_counts(dropna=False)
        .to_string()
    )

    print("\nAG_SUM_TARGET_MECHANISM:")
    print(
        summary["AG_SUM_TARGET_MECHANISM"]
        .value_counts(dropna=False)
        .to_string()
    )

    matched = (
        summary["AG_SUM_TARGET_MECHANISM"]
        != "NO_TARGET_GENE_SIGNAL"
    ).sum()

    print(
        "\nFilas con señal AlphaGenome dirigida a "
        f"GENES_AFFECTED: {matched:,}/{len(summary):,}"
    )

    print("\nNotas:")
    print(
        "- AG_SUM_IMPACT usa AVI Phred cuando AVI está disponible."
    )
    print(
        "- El mecanismo TARGET solo usa scorers cuyo BEST_GENE "
        "coincide con GENES_AFFECTED."
    )
    print(
        "- Si no existe coincidencia, se informa "
        "NO_TARGET_GENE_SIGNAL."
    )
    print(
        "- AG_SUM_GLOBAL_EFFECT conserva de forma compacta el "
        "efecto diferencial más extremo de la región."
    )
    print(
        "- *_ACTIVE no se usan para mecanismo ni dirección."
    )
    print(
        "- DISRUPTION se usa para splicing/contactos y otros "
        "scorers sin dirección interpretable."
    )


if __name__ == "__main__":
    main()
