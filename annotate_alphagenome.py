#!/usr/bin/env python3
"""
Annotate file_ready_analysis_optimized.csv with AlphaGenome Atlas first,
then fall back to on-demand AlphaGenome scoring when Atlas cannot be used.

Designed for tens of thousands of variants:
  * all Atlas scorers are discovered dynamically with scorer_metadata()
  * SNVs are queried from Atlas in parallel batches
  * indels / Atlas misses are optionally scored with the model API
  * only one summarized row per LOCUS is retained (no gigantic long table)
  * progress is checkpointed as JSONL and can be resumed safely
  * final merge is exactly by LOCUS and preserves original rows/order

Human reference expected: GRCh38/hg38.
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
import os
import re
import sys
from importlib import metadata as importlib_metadata
from pathlib import Path
from typing import Any, Mapping, Sequence

import numpy as np
import pandas as pd
from tqdm import tqdm

from alphagenome.atlas import atlas
from alphagenome.data import genome
from alphagenome.models import dna_client
from alphagenome.models import variant_scorers


DEFAULT_INPUT_NAME = "file_ready_analysis_optimized.csv"
DEFAULT_OUTPUT_NAME = "file_ready_analysis_optimized_alphagenome.csv"
DEFAULT_CACHE_NAME = ".alphagenome_atlas_cache.jsonl"
DEFAULT_BATCH_SIZE = 100
DEFAULT_MAX_WORKERS = 10
DEFAULT_TOP_EFFECTS = 10
MAX_MODEL_SCORERS_PER_REQUEST = 20

# GRCh38 primary assembly chromosome lengths.
GRCH38_CHROM_SIZES = {
    "chr1": 248956422, "chr2": 242193529, "chr3": 198295559,
    "chr4": 190214555, "chr5": 181538259, "chr6": 170805979,
    "chr7": 159345973, "chr8": 145138636, "chr9": 138394717,
    "chr10": 133797422, "chr11": 135086622, "chr12": 133275309,
    "chr13": 114364328, "chr14": 107043718, "chr15": 101991189,
    "chr16": 90338345, "chr17": 83257441, "chr18": 80373285,
    "chr19": 58617616, "chr20": 64444167, "chr21": 46709983,
    "chr22": 50818468, "chrX": 156040895, "chrY": 57227415,
    "chrM": 16569,
}

REQUIRED_COLUMNS = ["LOCUS", "CHROM", "START", "END", "REF", "ALT"]
TERMINAL_STATUSES = {
    "OK_ATLAS",
    "OK_MODEL_FALLBACK",
    "SKIPPED_UNSUPPORTED_CONTIG",
    "SKIPPED_BAD_POSITION",
    "SKIPPED_UNSUPPORTED_ALLELE",
    "SKIPPED_SHORT_CONTIG",
    "ATLAS_MISS_NO_FALLBACK",
}


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=(
            "Annotate file_ready_analysis_optimized.csv using AlphaGenome Atlas "
            "in batches, with optional model fallback, and merge by LOCUS."
        )
    )
    p.add_argument(
        "--csv", "--input", dest="input", default=None,
        help="Ruta al CSV procesado (file_ready_analysis_optimized.csv). --input se mantiene como alias."
    )
    p.add_argument(
        "--vcf", default=None,
        help="Ruta al VCF/VCF.GZ original. Se usa para validar CHROM:POS:REF>ALT contra el CSV."
    )
    p.add_argument(
        "--strict-vcf", action="store_true",
        help="Abortar si alguna variante del CSV no se encuentra en el VCF indicado."
    )
    p.add_argument("--output", default=None, help=f"Ruta del CSV de salida; por defecto {DEFAULT_OUTPUT_NAME} junto al CSV de entrada.")
    p.add_argument("--batch-size", type=int, default=DEFAULT_BATCH_SIZE, help="SNVs per Atlas batch (default: 100).")
    p.add_argument("--max-workers", type=int, default=DEFAULT_MAX_WORKERS, help="Parallel Atlas workers (default: 10).")
    p.add_argument("--top-effects", type=int, default=DEFAULT_TOP_EFFECTS, help="Top scorer-level effects stored in AG_TOP_EFFECTS.")
    p.add_argument("--timeout", type=float, default=60.0, help="Atlas client connection timeout in seconds.")
    p.add_argument("--no-fallback", action="store_true", help="Do not use on-demand model scoring for indels/Atlas misses.")
    p.add_argument(
        "--fallback-limit",
        type=int,
        default=0,
        help="Maximum number of variants to send to model fallback; 0 = unlimited.",
    )
    p.add_argument("--cache", default=None, help=f"Checkpoint JSONL; default {DEFAULT_CACHE_NAME} beside input.")
    p.add_argument("--rebuild-cache", action="store_true", help="Ignore/remove existing checkpoint and start again.")
    return p.parse_args()


def resolve_input(path_arg: str | None) -> Path:
    if path_arg:
        p = Path(path_arg).expanduser().resolve()
        if not p.exists():
            raise FileNotFoundError(f"No existe el archivo de entrada: {p}")
        return p

    candidates = [
        Path.cwd() / DEFAULT_INPUT_NAME,
        Path.cwd() / "post_process_results" / DEFAULT_INPUT_NAME,
    ]
    for p in candidates:
        if p.exists():
            return p.resolve()
    raise FileNotFoundError(
        "No encontré file_ready_analysis_optimized.csv ni en el directorio actual "
        "ni en post_process_results/. Usa --input RUTA."
    )

def resolve_optional_file(path_arg: str | None, label: str) -> Path | None:
    if not path_arg:
        return None
    p = Path(path_arg).expanduser().resolve()
    if not p.exists():
        raise FileNotFoundError(f"No existe {label}: {p}")
    if not p.is_file():
        raise FileNotFoundError(f"{label} no es un archivo: {p}")
    return p


def open_text_auto(path: Path):
    """Open plain text or gzip-compressed text by filename suffix."""
    if path.name.lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("rt", encoding="utf-8", errors="replace")


def load_vcf_variant_keys(path: Path) -> tuple[set[str], str]:
    """
    Read VCF/VCF.GZ and return canonical chr:pos:REF>ALT keys.
    Multi-allelic records are split into one key per ALT. Symbolic alleles are ignored.
    Also returns the ##reference header value when available.
    """
    keys: set[str] = set()
    reference = ""
    with open_text_auto(path) as fh:
        for line in fh:
            if line.startswith("##reference="):
                reference = line.strip().split("=", 1)[1]
                continue
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                continue
            chrom, pos_s, _id, ref, alt_field = parts[:5]
            try:
                pos = int(pos_s)
            except ValueError:
                continue
            chrom = normalize_chrom(chrom)
            ref = ref.upper().strip()
            for alt in alt_field.split(","):
                alt = alt.upper().strip()
                if alt in {".", "*", "<NON_REF>"} or alt.startswith("<"):
                    continue
                if valid_allele(ref) and valid_allele(alt):
                    keys.add(make_variant_key(chrom, pos, ref, alt))
    return keys, reference


def normalize_chrom(chrom: str) -> str:
    c = str(chrom).strip()
    if not c:
        return c
    if not c.lower().startswith("chr"):
        c = "chr" + c
    suffix = c[3:]
    mapping = {
        "23": "X", "24": "Y", "25": "M", "MT": "M", "Mt": "M", "mt": "M",
        "x": "X", "y": "Y", "m": "M",
    }
    suffix = mapping.get(suffix, suffix)
    return "chr" + suffix


def parse_position(value: str) -> int:
    s = str(value).strip()
    if not s:
        raise ValueError("START vacío")
    try:
        return int(s)
    except ValueError:
        f = float(s)
        if not f.is_integer():
            raise ValueError(f"START no entero: {value}")
        return int(f)


def valid_allele(allele: str) -> bool:
    return bool(re.fullmatch(r"[ACGT]+", str(allele).upper()))


def is_snv(ref: str, alt: str) -> bool:
    return len(ref) == 1 and len(alt) == 1 and valid_allele(ref) and valid_allele(alt)


def make_variant_key(chrom: str, pos: int, ref: str, alt: str) -> str:
    return f"{chrom}:{pos}:{ref}>{alt}"


def variant_obj_key(v: Any) -> str:
    """Canonicalize AlphaGenome Variant object or string to chr:pos:REF>ALT."""
    try:
        return make_variant_key(
            normalize_chrom(v.chromosome),
            int(v.position),
            str(v.reference_bases).upper(),
            str(v.alternate_bases).upper(),
        )
    except Exception:
        s = str(v).strip()
        # AlphaGenome's standard str is normally chrN:pos:REF>ALT.
        m = re.fullmatch(r"([^:]+):(\d+):([^>]+)>(.+)", s)
        if m:
            return make_variant_key(
                normalize_chrom(m.group(1)), int(m.group(2)), m.group(3).upper(), m.group(4).upper()
            )
        return s


def safe_name(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", str(name)).strip("_").upper()


def to_builtin(value: Any) -> Any:
    if value is None:
        return None
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        value = float(value)
    if isinstance(value, float) and (math.isnan(value) or math.isinf(value)):
        return None
    if isinstance(value, (np.bool_,)):
        return bool(value)
    if pd.isna(value) if not isinstance(value, (list, tuple, dict, set)) else False:
        return None
    return value


def text_value(row: Mapping[str, Any] | pd.Series | None, *keys: str) -> str:
    if row is None:
        return ""
    for k in keys:
        try:
            if k in row:
                v = row[k]
                if v is not None and not pd.isna(v):
                    s = str(v).strip()
                    if s and s.lower() != "nan":
                        return s
        except Exception:
            pass
    return ""


def float_or_none(x: Any) -> float | None:
    try:
        v = float(x)
    except Exception:
        return None
    return v if math.isfinite(v) else None


def make_interval(chrom: str, pos_1based: int, ref: str) -> genome.Interval:
    seq_len = int(dna_client.SEQUENCE_LENGTH_1MB)
    chrom_len = GRCH38_CHROM_SIZES.get(chrom)
    if chrom_len is None:
        raise ValueError(f"Contig no soportado: {chrom}")
    if chrom_len < seq_len:
        raise ValueError(f"{chrom} es menor que la ventana AlphaGenome de 1 Mb")
    variant_start0 = pos_1based - 1
    center0 = variant_start0 + max(len(ref) - 1, 0) // 2
    start = center0 - seq_len // 2
    start = max(0, min(start, chrom_len - seq_len))
    return genome.Interval(chromosome=chrom, start=start, end=start + seq_len)


def chunks(seq: Sequence[Any], n: int):
    for i in range(0, len(seq), n):
        yield seq[i:i + n]


def package_version_tuple() -> tuple[int, ...]:
    try:
        version = importlib_metadata.version("alphagenome")
        nums = re.findall(r"\d+", version)
        return tuple(int(x) for x in nums[:3])
    except Exception:
        return (0, 0, 0)


def load_cache(path: Path) -> dict[str, dict[str, Any]]:
    cache: dict[str, dict[str, Any]] = {}
    if not path.exists():
        return cache
    with path.open("r", encoding="utf-8") as fh:
        for line_no, line in enumerate(fh, start=1):
            line = line.strip()
            if not line:
                continue
            try:
                rec = json.loads(line)
                locus = str(rec.get("LOCUS", ""))
                if locus:
                    cache[locus] = rec  # latest record wins
            except Exception as e:
                print(f"[WARN] Cache línea {line_no} ilegible: {e}", file=sys.stderr)
    return cache


def append_cache(path: Path, records: Sequence[dict[str, Any]]) -> None:
    if not records:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a", encoding="utf-8") as fh:
        for rec in records:
            clean = {k: to_builtin(v) for k, v in rec.items()}
            fh.write(json.dumps(clean, ensure_ascii=False, default=str) + "\n")
        fh.flush()
        os.fsync(fh.fileno())


def base_summary(rec: Mapping[str, Any]) -> dict[str, Any]:
    return {
        "LOCUS": str(rec["LOCUS"]),
        "AG_VARIANT_KEY": str(rec["AG_VARIANT_KEY"]),
        "AG_CHROM": str(rec["AG_CHROM"]),
        "AG_POS": int(rec["AG_POS"]),
        "AG_REF": str(rec["AG_REF"]),
        "AG_ALT": str(rec["AG_ALT"]),
    }


def validate_variant_record(rec: Mapping[str, Any]) -> dict[str, Any] | None:
    out = base_summary(rec)
    chrom = out["AG_CHROM"]
    pos = out["AG_POS"]
    ref = out["AG_REF"]
    alt = out["AG_ALT"]

    if chrom not in GRCH38_CHROM_SIZES:
        out.update(AG_STATUS="SKIPPED_UNSUPPORTED_CONTIG", AG_SOURCE="NONE", AG_ERROR=f"Contig no soportado: {chrom}")
        return out
    if pos < 1 or pos > GRCH38_CHROM_SIZES[chrom]:
        out.update(AG_STATUS="SKIPPED_BAD_POSITION", AG_SOURCE="NONE", AG_ERROR=f"Posición fuera de rango: {chrom}:{pos}")
        return out
    if "," in alt or not valid_allele(ref) or not valid_allele(alt):
        out.update(AG_STATUS="SKIPPED_UNSUPPORTED_ALLELE", AG_SOURCE="NONE", AG_ERROR=f"REF/ALT no simples: REF={ref}, ALT={alt}")
        return out
    return None


def array_or_none(x: Any) -> np.ndarray | None:
    if x is None:
        return None
    arr = np.asarray(x)
    if arr.size == 0:
        return None
    return arr.astype(float, copy=False)


def best_cell(raw: np.ndarray, quant: np.ndarray | None, row_idx: np.ndarray) -> tuple[int, int, str, float] | None:
    """Return absolute obs index, track index, basis, rank magnitude."""
    if row_idx.size == 0:
        return None
    if quant is not None:
        q = quant[row_idx, :]
        finite = np.isfinite(q)
        if finite.any():
            ranked = np.where(finite, np.abs(q), -np.inf)
            local_flat = int(np.argmax(ranked))
            local_r, col = np.unravel_index(local_flat, ranked.shape)
            return int(row_idx[local_r]), int(col), "quantile", float(ranked[local_r, col])
    r = raw[row_idx, :]
    finite = np.isfinite(r)
    if finite.any():
        ranked = np.where(finite, np.abs(r), -np.inf)
        local_flat = int(np.argmax(ranked))
        local_r, col = np.unravel_index(local_flat, ranked.shape)
        return int(row_idx[local_r]), int(col), "raw", float(ranked[local_r, col])
    return None


def max_abs(arr: np.ndarray | None, row_idx: np.ndarray) -> float | None:
    if arr is None or row_idx.size == 0:
        return None
    x = arr[row_idx, :]
    finite = np.isfinite(x)
    if not finite.any():
        return None
    return float(np.max(np.abs(x[finite])))


def put_best_metadata(
    out: dict[str, Any],
    prefix: str,
    obs_row: pd.Series,
    var_row: pd.Series,
    raw_value: float | None,
    quant_value: float | None,
    basis: str,
    is_signed: bool | None,
) -> None:
    out[f"{prefix}_BEST_BASIS"] = basis
    out[f"{prefix}_BEST_RAW"] = raw_value
    out[f"{prefix}_BEST_QUANTILE"] = quant_value
    if is_signed is not None:
        out[f"{prefix}_SIGNED"] = bool(is_signed)
    out[f"{prefix}_BEST_GENE"] = text_value(obs_row, "gene_name", "name")
    out[f"{prefix}_BEST_GENE_ID"] = text_value(obs_row, "gene_id")
    out[f"{prefix}_BEST_GENE_STRAND"] = text_value(obs_row, "strand", "gene_strand")
    out[f"{prefix}_BEST_TRACK"] = text_value(var_row, "name", "track_name")
    out[f"{prefix}_BEST_TRACK_STRAND"] = text_value(var_row, "strand", "track_strand")
    out[f"{prefix}_BEST_ONTOLOGY"] = text_value(var_row, "ontology_curie")
    out[f"{prefix}_BEST_BIOSAMPLE"] = text_value(var_row, "biosample_name")
    out[f"{prefix}_BEST_BIOSAMPLE_TYPE"] = text_value(var_row, "biosample_type")
    out[f"{prefix}_BEST_GTEX"] = text_value(var_row, "gtex_tissue")
    out[f"{prefix}_BEST_TF"] = text_value(var_row, "transcription_factor")
    out[f"{prefix}_BEST_HISTONE"] = text_value(var_row, "histone_mark")
    out[f"{prefix}_BEST_ASSAY"] = text_value(var_row, "Assay title", "assay_title")


def compact_candidate(c: Mapping[str, Any]) -> str:
    parts = [str(c.get("scorer", ""))]
    if c.get("quantile") is not None:
        parts.append(f"q={c['quantile']:.6g}")
    if c.get("raw") is not None:
        parts.append(f"raw={c['raw']:.6g}")
    for key, label in [
        ("gene", "gene"), ("track", "track"), ("biosample", "biosample"),
        ("gtex", "gtex"), ("tf", "TF"), ("histone", "histone"),
    ]:
        value = str(c.get(key, "") or "").replace(";", ",")
        if value:
            parts.append(f"{label}={value}")
    return "|".join(parts)


def summarize_atlas_batch(
    records: Sequence[dict[str, Any]],
    scores_by_scorer: Mapping[str, Any],
    scorer_metadata: Mapping[str, Any],
    top_n: int,
) -> list[dict[str, Any]]:
    """Summarize Atlas AnnData results without materializing a huge long table."""
    rec_by_key = {str(r["AG_VARIANT_KEY"]): r for r in records}
    summaries: dict[str, dict[str, Any]] = {}
    candidates: dict[str, list[dict[str, Any]]] = {}
    returned: dict[str, list[str]] = {}

    for key, rec in rec_by_key.items():
        s = base_summary(rec)
        s.update(AG_STATUS="OK_ATLAS", AG_SOURCE="ATLAS", AG_ERROR="")
        summaries[key] = s
        candidates[key] = []
        returned[key] = []

    for scorer_name, adata in scores_by_scorer.items():
        if adata is None or adata.n_obs == 0 or adata.n_vars == 0:
            continue
        raw = array_or_none(adata.X)
        if raw is None:
            continue
        quant = None
        try:
            if "quantiles" in adata.layers:
                quant = array_or_none(adata.layers["quantiles"])
        except Exception:
            quant = None

        obs = adata.obs.copy()
        var = adata.var.copy()
        if "variant" not in obs.columns:
            continue
        obs_keys = np.array([variant_obj_key(v) for v in obs["variant"].tolist()], dtype=object)
        meta = scorer_metadata.get(scorer_name)
        signed = getattr(meta, "is_signed", None) if meta is not None else None
        prefix = "AG_" + safe_name(scorer_name)

        for vkey in np.unique(obs_keys):
            if vkey not in summaries:
                continue
            idxs = np.flatnonzero(obs_keys == vkey)
            if idxs.size == 0:
                continue
            returned[vkey].append(str(scorer_name))
            out = summaries[vkey]
            out[f"{prefix}_N_VALUES"] = int(idxs.size * raw.shape[1])
            qmax = max_abs(quant, idxs)
            rmax = max_abs(raw, idxs)
            if qmax is not None:
                out[f"{prefix}_MAX_ABS_QUANTILE"] = qmax
            if rmax is not None:
                out[f"{prefix}_MAX_ABS_RAW"] = rmax

            best = best_cell(raw, quant, idxs)
            if best is None:
                continue
            obs_i, var_i, basis, rank = best
            raw_value = float_or_none(raw[obs_i, var_i])
            quant_value = float_or_none(quant[obs_i, var_i]) if quant is not None else None
            obs_row = obs.iloc[obs_i]
            var_row = var.iloc[var_i]
            put_best_metadata(out, prefix, obs_row, var_row, raw_value, quant_value, basis, signed)

            # Convenient explicit AVI columns.
            if str(scorer_name) == "AVI_SCORE":
                out["AG_AVI_SCORE"] = raw_value
                out["AG_AVI_QUANTILE"] = quant_value

            candidate = {
                "scorer": str(scorer_name),
                "rank": rank,
                "basis": basis,
                "raw": raw_value,
                "quantile": quant_value,
                "signed": signed,
                "gene": text_value(obs_row, "gene_name", "name"),
                "track": text_value(var_row, "name", "track_name"),
                "biosample": text_value(var_row, "biosample_name"),
                "gtex": text_value(var_row, "gtex_tissue"),
                "tf": text_value(var_row, "transcription_factor"),
                "histone": text_value(var_row, "histone_mark"),
            }
            candidates[vkey].append(candidate)

    for vkey, out in summaries.items():
        scorers = sorted(set(returned[vkey]))
        out["AG_SCORERS_RETURNED"] = "|".join(scorers)
        out["AG_N_SCORERS_RETURNED"] = len(scorers)
        cands = sorted(candidates[vkey], key=lambda x: x.get("rank", -math.inf), reverse=True)
        if cands:
            out["AG_TOP_EFFECTS"] = ";".join(compact_candidate(c) for c in cands[:max(top_n, 0)])
            # Overall best: exclude feature-importance decomposition and active-only scorers.
            overall = [
                c for c in cands
                if c["scorer"] != "AVI_SCORE_FEATURE_IMPORTANCE"
                and not c["scorer"].endswith("_ACTIVE")
            ]
            if overall:
                b = overall[0]
                out["AG_BEST_SCORER"] = b["scorer"]
                out["AG_BEST_BASIS"] = b["basis"]
                out["AG_BEST_RAW"] = b["raw"]
                out["AG_BEST_QUANTILE"] = b["quantile"]
                out["AG_BEST_GENE"] = b["gene"]
                out["AG_BEST_TRACK"] = b["track"]
                out["AG_BEST_BIOSAMPLE"] = b["biosample"]
    return list(summaries.values())


def query_atlas_safe(
    client: Any,
    records: Sequence[dict[str, Any]],
    requested_scorers: Sequence[str],
    scorer_metadata: Mapping[str, Any],
    top_n: int,
    max_workers: int,
) -> tuple[list[dict[str, Any]], list[tuple[dict[str, Any], str]]]:
    """Query a batch; recursively bisect if one bad variant poisons the batch."""
    if not records:
        return [], []
    variants = [
        genome.Variant(
            chromosome=str(r["AG_CHROM"]),
            position=int(r["AG_POS"]),
            reference_bases=str(r["AG_REF"]),
            alternate_bases=str(r["AG_ALT"]),
        )
        for r in records
    ]
    try:
        result = client.query_variants(
            variants,
            requested_scorers=list(requested_scorers),
            progress_bar=False,
            max_workers=max_workers,
        )
        return summarize_atlas_batch(records, result, scorer_metadata, top_n), []
    except PermissionError:
        # Authentication/terms problem is global; do not turn 27k variants into fallbacks.
        raise
    except KeyboardInterrupt:
        raise
    except Exception as e:
        if len(records) == 1:
            return [], [(records[0], f"{type(e).__name__}: {e}")]
        mid = len(records) // 2
        s1, f1 = query_atlas_safe(client, records[:mid], requested_scorers, scorer_metadata, top_n, max_workers)
        s2, f2 = query_atlas_safe(client, records[mid:], requested_scorers, scorer_metadata, top_n, max_workers)
        return s1 + s2, f1 + f2


def model_long_for_variant(
    model: Any,
    rec: Mapping[str, Any],
    scorer_items: Sequence[tuple[str, Any]],
) -> pd.DataFrame:
    chrom = str(rec["AG_CHROM"])
    pos = int(rec["AG_POS"])
    ref = str(rec["AG_REF"])
    alt = str(rec["AG_ALT"])
    locus = str(rec["LOCUS"])
    vkey = str(rec["AG_VARIANT_KEY"])

    if GRCH38_CHROM_SIZES[chrom] < int(dna_client.SEQUENCE_LENGTH_1MB):
        raise ValueError(f"{chrom} es menor que la ventana de 1 Mb")

    var = genome.Variant(
        chromosome=chrom,
        position=pos,
        reference_bases=ref,
        alternate_bases=alt,
    )
    interval = make_interval(chrom, pos, ref)
    frames: list[pd.DataFrame] = []

    for scorer_chunk in chunks(list(scorer_items), MAX_MODEL_SCORERS_PER_REQUEST):
        score_objects = model.score_variant(
            interval=interval,
            variant=var,
            variant_scorers=[s for _, s in scorer_chunk],
            organism=dna_client.Organism.HOMO_SAPIENS,
            merge_stranded_gene_tracks=True,
        )
        for (scorer_key, scorer), adata in zip(scorer_chunk, score_objects):
            tidy = variant_scorers.tidy_anndata(
                adata,
                match_gene_strand=True,
                include_extended_metadata=True,
            )
            if tidy is None or tidy.empty:
                continue
            tidy.insert(0, "AG_SCORER_SIGNED", bool(scorer.is_signed))
            tidy.insert(0, "AG_SCORER_KEY", scorer_key)
            tidy.insert(0, "AG_VARIANT_KEY", vkey)
            tidy.insert(0, "LOCUS", locus)
            frames.append(tidy)

    if not frames:
        return pd.DataFrame()
    return pd.concat(frames, ignore_index=True, sort=False)


def summarize_model_long(long_df: pd.DataFrame, rec: Mapping[str, Any], top_n: int) -> dict[str, Any]:
    out = base_summary(rec)
    out.update(AG_STATUS="OK_MODEL_FALLBACK", AG_SOURCE="MODEL_FALLBACK", AG_ERROR="")
    if long_df.empty:
        out["AG_STATUS"] = "OK_MODEL_FALLBACK_NO_SCORES"
        return out

    candidates: list[dict[str, Any]] = []
    returned: list[str] = []
    genes_all: set[str] = set()

    for scorer_key, g in long_df.groupby("AG_SCORER_KEY", sort=False):
        scorer_key = str(scorer_key)
        returned.append(scorer_key)
        prefix = "AG_" + safe_name(scorer_key)
        raw = pd.to_numeric(g.get("raw_score"), errors="coerce")
        quant = pd.to_numeric(g.get("quantile_score"), errors="coerce") if "quantile_score" in g.columns else pd.Series(np.nan, index=g.index)
        if quant.notna().any():
            idx = quant.abs().idxmax()
            basis = "quantile"
            rank = float(abs(quant.loc[idx]))
        elif raw.notna().any():
            idx = raw.abs().idxmax()
            basis = "raw"
            rank = float(abs(raw.loc[idx]))
        else:
            continue
        row = g.loc[idx]
        raw_value = float_or_none(raw.loc[idx])
        quant_value = float_or_none(quant.loc[idx])
        out[f"{prefix}_N_VALUES"] = int(len(g))
        if quant.notna().any():
            out[f"{prefix}_MAX_ABS_QUANTILE"] = float(quant.abs().max())
        if raw.notna().any():
            out[f"{prefix}_MAX_ABS_RAW"] = float(raw.abs().max())

        obs_like = pd.Series({
            "gene_name": row.get("gene_name", ""),
            "gene_id": row.get("gene_id", ""),
            "strand": row.get("gene_strand", ""),
        })
        var_like = pd.Series({
            "name": row.get("track_name", ""),
            "strand": row.get("track_strand", ""),
            "ontology_curie": row.get("ontology_curie", ""),
            "biosample_name": row.get("biosample_name", ""),
            "biosample_type": row.get("biosample_type", ""),
            "gtex_tissue": row.get("gtex_tissue", ""),
            "transcription_factor": row.get("transcription_factor", ""),
            "histone_mark": row.get("histone_mark", ""),
            "Assay title": row.get("Assay title", ""),
        })
        signed = bool(row.get("AG_SCORER_SIGNED")) if "AG_SCORER_SIGNED" in row.index else None
        put_best_metadata(out, prefix, obs_like, var_like, raw_value, quant_value, basis, signed)

        gene = text_value(obs_like, "gene_name")
        if gene:
            genes_all.add(gene)
        candidates.append({
            "scorer": scorer_key,
            "rank": rank,
            "basis": basis,
            "raw": raw_value,
            "quantile": quant_value,
            "signed": signed,
            "gene": gene,
            "track": text_value(var_like, "name"),
            "biosample": text_value(var_like, "biosample_name"),
            "gtex": text_value(var_like, "gtex_tissue"),
            "tf": text_value(var_like, "transcription_factor"),
            "histone": text_value(var_like, "histone_mark"),
        })

    out["AG_SCORERS_RETURNED"] = "|".join(sorted(set(returned)))
    out["AG_N_SCORERS_RETURNED"] = len(set(returned))
    out["AG_GENES_ALL"] = "|".join(sorted(genes_all))
    cands = sorted(candidates, key=lambda x: x["rank"], reverse=True)
    if cands:
        out["AG_TOP_EFFECTS"] = ";".join(compact_candidate(c) for c in cands[:max(top_n, 0)])
        overall = [c for c in cands if not c["scorer"].endswith("_ACTIVE")]
        if overall:
            b = overall[0]
            out["AG_BEST_SCORER"] = b["scorer"]
            out["AG_BEST_BASIS"] = b["basis"]
            out["AG_BEST_RAW"] = b["raw"]
            out["AG_BEST_QUANTILE"] = b["quantile"]
            out["AG_BEST_GENE"] = b["gene"]
            out["AG_BEST_TRACK"] = b["track"]
            out["AG_BEST_BIOSAMPLE"] = b["biosample"]
    return out


def main() -> None:
    args = parse_args()
    if args.batch_size < 1:
        raise SystemExit("--batch-size debe ser >= 1")
    if args.max_workers < 1:
        raise SystemExit("--max-workers debe ser >= 1")

    version_tuple = package_version_tuple()
    if version_tuple < (0, 9, 0):
        raise SystemExit(
            "Este script requiere alphagenome >= 0.9.0 para Atlas. Actualiza con:\n"
            "  pip install -U 'alphagenome>=0.9.0'"
        )

    input_path = resolve_input(args.input)
    vcf_path = resolve_optional_file(args.vcf, "el VCF")
    output_path = Path(args.output).expanduser().resolve() if args.output else input_path.with_name(DEFAULT_OUTPUT_NAME)
    cache_path = Path(args.cache).expanduser().resolve() if args.cache else input_path.with_name(DEFAULT_CACHE_NAME)

    api_key = os.environ.get("ALPHAGENOME_API_KEY", "").strip()
    if not api_key:
        raise SystemExit(
            "Falta ALPHAGENOME_API_KEY. Define, por ejemplo:\n"
            "  export ALPHAGENOME_API_KEY='TU_API_KEY'"
        )

    if args.rebuild_cache and cache_path.exists():
        cache_path.unlink()

    df = pd.read_csv(input_path, dtype=str, keep_default_na=False, low_memory=False)
    missing = [c for c in REQUIRED_COLUMNS if c not in df.columns]
    if missing:
        raise SystemExit(f"Faltan columnas obligatorias: {missing}. Se esperan {REQUIRED_COLUMNS}")

    # Merge safety: each LOCUS must represent exactly one CHROM/START/END/REF/ALT identity.
    identity = df[REQUIRED_COLUMNS].drop_duplicates()
    n_per_locus = identity.groupby("LOCUS", dropna=False).size()
    ambiguous = n_per_locus[n_per_locus > 1]
    if not ambiguous.empty:
        examples = ", ".join(map(str, ambiguous.index[:10]))
        raise SystemExit(
            "Hay LOCUS asociados a más de una combinación CHROM/START/END/REF/ALT; "
            f"merge por LOCUS sería ambiguo. Ejemplos: {examples}"
        )

    variants = identity.drop_duplicates(subset=["LOCUS"]).copy()
    variants["AG_CHROM"] = variants["CHROM"].map(normalize_chrom)
    variants["AG_POS"] = variants["START"].map(parse_position)
    variants["AG_REF"] = variants["REF"].str.upper().str.strip()
    variants["AG_ALT"] = variants["ALT"].str.upper().str.strip()
    variants["AG_VARIANT_KEY"] = variants.apply(
        lambda r: make_variant_key(str(r["AG_CHROM"]), int(r["AG_POS"]), str(r["AG_REF"]), str(r["AG_ALT"])),
        axis=1,
    )
    records = variants.to_dict(orient="records")

    # Optional but recommended: validate CSV variant identities against the original VCF.
    if vcf_path is not None:
        print(f"Leyendo VCF para validación: {vcf_path}")
        vcf_keys, vcf_reference = load_vcf_variant_keys(vcf_path)
        csv_keys = {str(r["AG_VARIANT_KEY"]) for r in records}
        missing_in_vcf = sorted(csv_keys - vcf_keys)
        print(f"Variantes válidas indexadas desde VCF: {len(vcf_keys):,}")
        if vcf_reference:
            print(f"Referencia declarada en VCF: {vcf_reference}")
        print(f"Variantes del CSV encontradas en VCF: {len(csv_keys) - len(missing_in_vcf):,}/{len(csv_keys):,}")
        if missing_in_vcf:
            examples = ", ".join(missing_in_vcf[:10])
            msg = (
                f"{len(missing_in_vcf):,} variantes del CSV no se encontraron exactamente en el VCF "
                f"por CHROM:POS:REF>ALT. Ejemplos: {examples}"
            )
            if args.strict_vcf:
                raise SystemExit(msg)
            print(f"[WARN] {msg}", file=sys.stderr)

    cache = load_cache(cache_path)
    completed = {locus for locus, rec in cache.items() if rec.get("AG_STATUS") in TERMINAL_STATUSES or str(rec.get("AG_STATUS", "")).startswith("OK_")}

    print(f"AlphaGenome SDK: {importlib_metadata.version('alphagenome')}")
    print(f"CSV de entrada: {input_path}")
    if vcf_path is not None:
        print(f"VCF de validación: {vcf_path}")
    print(f"Salida prevista: {output_path}")
    print(f"Checkpoint: {cache_path}")
    print(f"Filas originales: {len(df):,}")
    print(f"LOCUS únicos: {len(records):,}")
    print(f"Checkpoint previo reutilizable: {len(completed):,}")
    print("Referencia asumida: GRCh38/hg38")

    # Validate obvious unsupported records first and checkpoint them.
    newly_terminal: list[dict[str, Any]] = []
    valid_records: list[dict[str, Any]] = []
    for rec in records:
        locus = str(rec["LOCUS"])
        if locus in completed:
            continue
        invalid = validate_variant_record(rec)
        if invalid is not None:
            cache[locus] = invalid
            newly_terminal.append(invalid)
        else:
            valid_records.append(rec)
    append_cache(cache_path, newly_terminal)

    # Atlas client and all currently available Atlas scorers.
    print("Conectando con AlphaGenome Atlas y leyendo catálogo de scorers...")
    atlas_client = atlas.create(api_key=api_key, timeout=args.timeout)
    atlas_metadata = atlas_client.scorer_metadata()
    atlas_scorers = list(atlas_metadata.keys())
    if not atlas_scorers:
        raise SystemExit("Atlas no devolvió scorers disponibles.")
    print(f"Scorers Atlas disponibles: {len(atlas_scorers)}")
    print("  " + ", ".join(atlas_scorers))

    snv_records = [r for r in valid_records if is_snv(str(r["AG_REF"]), str(r["AG_ALT"]))]
    non_snv_records = [r for r in valid_records if not is_snv(str(r["AG_REF"]), str(r["AG_ALT"]))]
    print(f"SNV pendientes para Atlas: {len(snv_records):,}")
    print(f"No-SNV pendientes para fallback: {len(non_snv_records):,}")

    atlas_failures: list[tuple[dict[str, Any], str]] = []
    n_batches = math.ceil(len(snv_records) / args.batch_size) if snv_records else 0
    with tqdm(total=n_batches, desc="Atlas batches", unit="batch") as pbar:
        for batch in chunks(snv_records, args.batch_size):
            try:
                summaries, failures = query_atlas_safe(
                    atlas_client,
                    batch,
                    requested_scorers=atlas_scorers,
                    scorer_metadata=atlas_metadata,
                    top_n=args.top_effects,
                    max_workers=args.max_workers,
                )
            except KeyboardInterrupt:
                print("\nInterrumpido. El checkpoint ya escrito queda disponible para reanudar.", file=sys.stderr)
                raise
            except PermissionError as e:
                raise SystemExit(
                    "Atlas rechazó la autenticación/permisos. No se hará fallback masivo. "
                    f"Revisa API key/términos. Detalle: {e}"
                ) from e

            append_cache(cache_path, summaries)
            for s in summaries:
                cache[str(s["LOCUS"])] = s
            atlas_failures.extend(failures)
            pbar.update(1)
            pbar.set_postfix(ok=len(summaries), failed=len(failures))

    # Prepare fallback list: all non-SNVs + Atlas failures.
    fallback_records: list[tuple[dict[str, Any], str]] = [(r, "NON_SNV_NOT_IN_ATLAS_BATCH") for r in non_snv_records]
    fallback_records.extend(atlas_failures)

    if args.no_fallback:
        nofb = []
        for rec, reason in fallback_records:
            s = base_summary(rec)
            s.update(AG_STATUS="ATLAS_MISS_NO_FALLBACK", AG_SOURCE="NONE", AG_ERROR=reason)
            nofb.append(s)
            cache[str(rec["LOCUS"])] = s
        append_cache(cache_path, nofb)
    elif fallback_records:
        if args.fallback_limit > 0 and len(fallback_records) > args.fallback_limit:
            print(
                f"[WARN] Hay {len(fallback_records):,} variantes para fallback; "
                f"se limitará a {args.fallback_limit:,} por --fallback-limit.",
                file=sys.stderr,
            )
            to_score = fallback_records[:args.fallback_limit]
            not_scored = fallback_records[args.fallback_limit:]
        else:
            to_score = fallback_records
            not_scored = []

        model_scorers = list(variant_scorers.RECOMMENDED_VARIANT_SCORERS.items())
        print(f"Fallback model: {len(to_score):,} variantes; {len(model_scorers)} scorers recomendados.")
        model = dna_client.create(api_key=api_key)

        for rec, atlas_reason in tqdm(to_score, desc="Model fallback", unit="variant"):
            locus = str(rec["LOCUS"])
            chrom = str(rec["AG_CHROM"])
            if GRCH38_CHROM_SIZES.get(chrom, 0) < int(dna_client.SEQUENCE_LENGTH_1MB):
                s = base_summary(rec)
                s.update(
                    AG_STATUS="SKIPPED_SHORT_CONTIG",
                    AG_SOURCE="NONE",
                    AG_ERROR=f"{chrom} menor que 1 Mb; Atlas/model fallback no utilizable. Atlas: {atlas_reason}",
                )
                cache[locus] = s
                append_cache(cache_path, [s])
                continue
            try:
                long_df = model_long_for_variant(model, rec, model_scorers)
                s = summarize_model_long(long_df, rec, args.top_effects)
                s["AG_ATLAS_FALLBACK_REASON"] = atlas_reason
            except KeyboardInterrupt:
                print("\nInterrumpido. El checkpoint ya escrito queda disponible para reanudar.", file=sys.stderr)
                raise
            except Exception as e:
                s = base_summary(rec)
                s.update(
                    AG_STATUS="ERROR_MODEL_FALLBACK",
                    AG_SOURCE="MODEL_FALLBACK",
                    AG_ERROR=f"{type(e).__name__}: {e}",
                    AG_ATLAS_FALLBACK_REASON=atlas_reason,
                )
                print(f"[ERROR] {rec['AG_VARIANT_KEY']}: {s['AG_ERROR']}", file=sys.stderr)
            cache[locus] = s
            append_cache(cache_path, [s])

        if not_scored:
            limited = []
            for rec, reason in not_scored:
                s = base_summary(rec)
                s.update(
                    AG_STATUS="ATLAS_MISS_NO_FALLBACK",
                    AG_SOURCE="NONE",
                    AG_ERROR=f"Fallback omitido por --fallback-limit. Motivo Atlas: {reason}",
                )
                limited.append(s)
                cache[str(rec["LOCUS"])] = s
            append_cache(cache_path, limited)

    # Build final summary in original LOCUS order.
    final_rows: list[dict[str, Any]] = []
    for rec in records:
        locus = str(rec["LOCUS"])
        if locus in cache:
            final_rows.append(cache[locus])
        else:
            s = base_summary(rec)
            s.update(AG_STATUS="NOT_PROCESSED", AG_SOURCE="NONE", AG_ERROR="Sin registro en checkpoint")
            final_rows.append(s)
    summary_df = pd.DataFrame(final_rows)

    # If rerunning over an already annotated CSV, replace old AG_* columns cleanly.
    previous_ag = [c for c in df.columns if c.startswith("AG_")]
    if previous_ag:
        df = df.drop(columns=previous_ag)

    merged = df.merge(summary_df, on="LOCUS", how="left", sort=False, validate="m:1")
    if len(merged) != len(df):
        raise RuntimeError("El merge cambió el número de filas; se aborta para no alterar la tabla original.")

    output_path.parent.mkdir(parents=True, exist_ok=True)
    merged.to_csv(output_path, index=False)

    status_counts = summary_df["AG_STATUS"].value_counts(dropna=False)
    source_counts = summary_df["AG_SOURCE"].value_counts(dropna=False) if "AG_SOURCE" in summary_df.columns else pd.Series(dtype=int)
    print("\nTerminado.")
    print(f"Salida: {output_path}")
    print(f"Checkpoint reanudable: {cache_path}")
    print("Estados:")
    for status, n in status_counts.items():
        print(f"  {status}: {n:,}")
    if not source_counts.empty:
        print("Fuentes:")
        for source, n in source_counts.items():
            print(f"  {source}: {n:,}")


if __name__ == "__main__":
    main()
