#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Cobertura exómica genérica: diseño (BED + GENCODE GFF3) y cobertura real BAM.

Uso en el servidor (un exoma):
    python3 -u cobertura_exomas_generico.py \
      --bam ~/NAS_NGS/2026/DX030-26/output_dir/mapping_output/DX030-26.sorted.rg.mark_dup_bqsr.bam \
      --bed ~/repo_cedia/Twist2.hg38.sorted.merged.bed \
      --gff3 ~/NAS_NGS/datos_exomas/datos_gatk/gencode.v42.primary_assembly.annotation.gff3 \
      --out ~/NAS_NGS/2026/cobertura_exomas

Para varios exomas, indicar --bam-dir y opcionalmente --pattern.
Para analizar solamente el diseño, usar --design-only (sin BAM ni samtools).

Interpretación:
- % diseño: bp de la UNIÓN de exones de todos los transcritos del gen contenidos en el BED.
- % cobertura sobre BED: bp exónicos del diseño con profundidad >= umbral / bp exónicos en diseño.
- % cobertura sobre todos los exones: bp exónicos del diseño con profundidad >= umbral / todos los bp exónicos.
  Esta última métrica es conservadora: no mide lecturas fuera del BED.
- Una intersección exónica no implica cobertura clínica adecuada de todos los transcritos.

Python >= 3.9; samtools necesario para BAM; GFF3 de GENCODE (GRCh38 para el BED indicado).
"""

import argparse
import csv
import re
import shutil
import subprocess
import sys
import tempfile
from bisect import bisect_right
from collections import defaultdict
from pathlib import Path
from urllib.parse import unquote


def normalizar_chr(chrom):
    chrom = chrom.removeprefix('chr')
    return 'MT' if chrom == 'M' else chrom


def unir_intervalos(intervalos):
    if not intervalos:
        return []
    ordenados = sorted(intervalos)
    resultado = []
    inicio, fin = ordenados[0]
    for a, b in ordenados[1:]:
        if a <= fin:
            fin = max(fin, b)
        else:
            resultado.append((inicio, fin))
            inicio, fin = a, b
    resultado.append((inicio, fin))
    return resultado


def leer_bed(ruta):
    intervalos = defaultdict(list)
    originales = {}
    with ruta.open(encoding='utf-8') as entrada:
        for n, linea in enumerate(entrada, 1):
            if not linea.strip() or linea.startswith(('#', 'track', 'browser')):
                continue
            partes = linea.split()
            if len(partes) < 3:
                raise ValueError(f'{ruta}:{n}: se requieren >=3 columnas')
            nombre = partes[0]
            chrom = normalizar_chr(nombre)
            inicio, fin = int(partes[1]), int(partes[2])
            if inicio < 0 or fin <= inicio:
                raise ValueError(f'{ruta}:{n}: intervalo inválido')
            if chrom in originales and originales[chrom] != nombre:
                raise ValueError(f'BED mezcla nombres equivalentes: {originales[chrom]} y {nombre}')
            originales[chrom] = nombre
            intervalos[chrom].append((inicio, fin))
    intervalos = {c: unir_intervalos(v) for c, v in intervalos.items()}
    n_bases = sum(fin - inicio for v in intervalos.values() for inicio, fin in v)
    if n_bases == 0:
        raise ValueError('BED vacío o sin intervalos válidos')
    return intervalos, originales, n_bases


def atributos_gff3(cadena):
    resultado = {}
    for elemento in cadena.split(';'):
        if '=' in elemento:
            clave, valor = elemento.split('=', 1)
            resultado[clave] = unquote(valor)
    return resultado


def leer_anotacion(ruta):
    genes = {}
    exones = defaultdict(lambda: defaultdict(list))
    print(f'Leyendo anotación: {ruta}', file=sys.stderr, flush=True)
    for linea in ruta.open(encoding='utf-8'):
        if linea.startswith('#'):
            continue
        partes = linea.rstrip('\n').split('\t')
        if len(partes) < 9 or partes[2] not in {'gene', 'exon'}:
            continue
        a = atributos_gff3(partes[8])
        gene_id = a.get('gene_id')
        if not gene_id:
            continue
        registro = genes.setdefault(gene_id, {
            'GENE_ID': gene_id,
            'GENE_NAME': a.get('gene_name', gene_id),
            'GENE_TYPE': a.get('gene_type', a.get('gene_biotype', 'unknown'))
        })
        if partes[2] == 'gene':
            registro['GENE_NAME'] = a.get('gene_name', registro['GENE_NAME'])
            registro['GENE_TYPE'] = a.get('gene_type', a.get('gene_biotype', registro['GENE_TYPE']))
        else:
            exones[gene_id][normalizar_chr(partes[0])].append((int(partes[3]) - 1, int(partes[4])))
    if not exones:
        raise ValueError('No se encontraron exones en el GFF3. Utilizar GENCODE GFF3 con gene_id.')
    return genes, exones


def indexar(intervalos):
    return {c: (lista, [e for _, e in lista]) for c, lista in intervalos.items()}


def intersecciones(intervalos, indice):
    if indice is None:
        return []
    regiones, finales = indice
    resultado = []
    for inicio, fin in intervalos:
        j = bisect_right(finales, inicio)
        while j < len(regiones) and regiones[j][0] < fin:
            a = max(inicio, regiones[j][0])
            b = min(fin, regiones[j][1])
            if a < b:
                resultado.append((a, b))
            j += 1
    return resultado


def contar_interseccion(intervalos, indice):
    if indice is None:
        return 0
    regiones, finales = indice
    total = 0
    for inicio, fin in intervalos:
        j = bisect_right(finales, inicio)
        while j < len(regiones) and regiones[j][0] < fin:
            total += max(0, min(fin, regiones[j][1]) - max(inicio, regiones[j][0]))
            j += 1
    return total


def porcentaje(n, d):
    return round(100 * n / d, 4) if d else 0.0


def guardar_csv(ruta, filas, campos):
    with ruta.open('w', newline='', encoding='utf-8') as f:
        escritor = csv.DictWriter(f, fieldnames=campos)
        escritor.writeheader()
        escritor.writerows(filas)


def preparar_diseno(genes, exones, bed):
    indice_bed = indexar(bed)
    diseno = []
    print('Calculando genes y exones del diseño...', file=sys.stderr, flush=True)
    for gene_id, cromosomas in exones.items():
        exones_unidos = {}
        exones_bed = {}
        n_total = n_bed = 0
        for c, lista in cromosomas.items():
            unidos = unir_intervalos(lista)
            objetivo = intersecciones(unidos, indice_bed.get(c))
            exones_unidos[c] = unidos
            exones_bed[c] = objetivo
            n_total += sum(b-a for a, b in unidos)
            n_bed += sum(b-a for a, b in objetivo)
        if n_total == 0:
            continue
        registro = dict(genes[gene_id])
        registro.update({
            'EXON_BP': n_total,
            'EXON_BP_EN_BED': n_bed,
            'DISENO_EXON_PCT': porcentaje(n_bed, n_total),
        })
        diseno.append((registro, exones_bed))
    diseno.sort(key=lambda x: (x[0]['GENE_TYPE'], x[0]['GENE_NAME'], x[0]['GENE_ID']))
    return diseno


def id_muestra(ruta):
    nombre = ruta.name
    for sufijo in ('.sorted.rg.mark_dup_bqsr.bam', '.markdup.bam', '.sorted.bam', '.bam'):
        if nombre.endswith(sufijo):
            return nombre[:-len(sufijo)]
    return ruta.stem


def contigs_bam(ruta):
    r = subprocess.run(['samtools', 'view', '-H', str(ruta)], capture_output=True, text=True, check=True)
    contigs = []
    for linea in r.stdout.splitlines():
        if linea.startswith('@SQ'):
            m = re.search(r'(?:^|\t)SN:([^\t]+)', linea)
            if m:
                contigs.append(m.group(1))
    return contigs


def correr_profundidad(bam, bed, intervalos_bed, originales, min_baseq, min_mapq, excluir_solapamiento, total_bp):
    if not shutil.which('samtools'):
        raise RuntimeError('samtools no está instalado o no aparece en PATH')
    subprocess.run(['samtools', 'quickcheck', '-v', str(bam)], check=True)
    nombres = contigs_bam(bam)
    no_en_bam = sorted(set(originales.values()) - set(nombres))
    if no_en_bam:
        raise ValueError(f'Los contigs del BED no coinciden con el BAM (ej.: {no_en_bam[:8]}). '
                         'Revisar hg38/GRCh38 y prefijos chr antes de continuar.')
    # Unir y ordenar intervalos; así funciona también con BEDs sin preprocesar.
    # El archivo temporal respeta el orden de contigs del encabezado BAM.
    contig_order = {c: i for i, c in enumerate(nombres)}
    with tempfile.NamedTemporaryFile(mode='w', suffix='.bed', prefix='targets_merged_',
                                     delete=False, encoding='utf-8') as tmp:
        merged_bed = Path(tmp.name)
        for chrom in sorted(intervalos_bed, key=lambda c: contig_order.get(originales[c], 10**10)):
            for inicio, fin in intervalos_bed[chrom]:
                tmp.write(f'{originales[chrom]}\t{inicio}\t{fin}\n')
    cmd = ['samtools', 'depth', '-a', '-b', str(merged_bed),
           '-q', str(min_baseq), '-Q', str(min_mapq)]
    if excluir_solapamiento:
        cmd.append('-s')
    cmd.append(str(bam))
    print('Ejecutando:', ' '.join(cmd), file=sys.stderr, flush=True)
    tramos = {20: defaultdict(list), 30: defaultdict(list)}
    activos = {20: None, 30: None}
    n = suma = 0
    cuenta = {20: 0, 30: 0}

    def cerrar(umbral):
        if activos[umbral] is not None:
            c, a, b = activos[umbral]
            tramos[umbral][c].append((a, b))
            activos[umbral] = None

    with tempfile.TemporaryFile(mode='w+t', encoding='utf-8') as errores:
        p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=errores, text=True, bufsize=1024*1024)
        try:
            for linea in p.stdout:
                cols = linea.split()
                if len(cols) < 3:
                    continue
                c = normalizar_chr(cols[0])
                pos = int(cols[1]) - 1
                dp = int(cols[2])
                n += 1
                suma += dp
                for umbral in (20, 30):
                    if dp < umbral:
                        cerrar(umbral)
                        continue
                    cuenta[umbral] += 1
                    actual = activos[umbral]
                    if actual and actual[0] == c and actual[2] == pos:
                        activos[umbral] = (c, actual[1], pos + 1)
                    else:
                        cerrar(umbral)
                        activos[umbral] = (c, pos, pos + 1)
                if n % 5_000_000 == 0:
                    print(f'  {n:,}/{total_bp:,} bases procesadas', file=sys.stderr, flush=True)
        finally:
            p.stdout.close()
        estado = p.wait()
        merged_bed.unlink(missing_ok=True)
        errores.seek(0)
        mensaje = errores.read()
    if estado:
        raise RuntimeError(f'samtools depth falló ({estado}): {mensaje}')
    for umbral in (20, 30):
        cerrar(umbral)
    if n != total_bp:
        raise RuntimeError(f'Error de denominador: samtools emitió {n:,} posiciones, '
                           f'pero BED contiene {total_bp:,} bp. Verificar BED solapado, '
                           'contigs y versión de samtools. No se guardan métricas incorrectas.')
    return {t: indexar(dict(v)) for t, v in tramos.items()}, cuenta, suma


def guardar_diseno(diseno, destino, bases_bed, bed, gff3):
    destino.mkdir(parents=True, exist_ok=True)
    filas = [r for r, _ in diseno]
    campos = ['GENE_ID', 'GENE_NAME', 'GENE_TYPE', 'EXON_BP', 'EXON_BP_EN_BED', 'DISENO_EXON_PCT']
    guardar_csv(destino/'diseno_genes.csv', filas, campos)
    prot = [x for x in filas if x['GENE_TYPE'] == 'protein_coding']
    total = len(prot)
    n = lambda pred: sum(1 for x in prot if pred(x))
    texto = '\n'.join([
        'DISEÑO DE CAPTURA (NO ES COBERTURA REAL)',
        f'BED: {bed}', f'GFF3: {gff3}',
        f'Bases únicas del BED: {bases_bed:,} ({bases_bed/1e6:.3f} Mb)',
        f'Genes protein_coding (GENCODE): {total:,}',
        f'Genes protein_coding con >=1 bp exónico en BED: {n(lambda x:x["EXON_BP_EN_BED"]>0):,}',
        f'Genes protein_coding con >=90% de exones incluidos: {n(lambda x:x["DISENO_EXON_PCT"]>=90):,}',
        f'Genes protein_coding con el 100% de exones incluidos: {n(lambda x:x["EXON_BP_EN_BED"]==x["EXON_BP"]):,}',
        f'Genes protein_coding sin bases exónicas en BED: {n(lambda x:x["EXON_BP_EN_BED"]==0):,}',
        f'Todos los biotipos con >=1 bp exónico en BED: {sum(x["EXON_BP_EN_BED"]>0 for x in filas):,}',
        'Definición de exón: unión de exones de todos los transcritos del gen.',
    ]) + '\n'
    (destino/'resumen_diseno.txt').write_text(texto, encoding='utf-8')
    print('\n' + texto, flush=True)


def analizar_muestra(bam, etiqueta, diseno, bed, intervalos_bed, originales, bases_bed, out, min_baseq, min_mapq, excluir_solapamiento):
    print(f'\n>>> EXOMA {etiqueta}: {bam}', file=sys.stderr, flush=True)
    indice_dp, cuenta, suma = correr_profundidad(bam, bed, intervalos_bed, originales, min_baseq, min_mapq,
                                                excluir_solapamiento, bases_bed)
    filas = []
    for gene, exones_bed in diseno:
        r = dict(gene)
        dp20 = dp30 = 0
        for chrom, iv in exones_bed.items():
            dp20 += contar_interseccion(iv, indice_dp[20].get(chrom))
            dp30 += contar_interseccion(iv, indice_dp[30].get(chrom))
        r.update({
            'EXON_BP_20X': dp20,
            'EXON_BP_30X': dp30,
            '20X_SOBRE_BED_PCT': porcentaje(dp20, r['EXON_BP_EN_BED']),
            '30X_SOBRE_BED_PCT': porcentaje(dp30, r['EXON_BP_EN_BED']),
            '20X_SOBRE_EXONES_PCT': porcentaje(dp20, r['EXON_BP']),
            '30X_SOBRE_EXONES_PCT': porcentaje(dp30, r['EXON_BP']),
        })
        filas.append(r)
    prot = [x for x in filas if x['GENE_TYPE'] == 'protein_coding']
    n = lambda pred: sum(1 for x in prot if pred(x))
    texto = '\n'.join([
        f'COBERTURA REAL EXOMA: {etiqueta}',
        f'BAM: {bam}', f'BED: {bed}',
        f'BaseQ >= {min_baseq}; MapQ >= {min_mapq}; descontar solapamiento de pares: {excluir_solapamiento}',
        f'Bases en BED: {bases_bed:,}',
        f'Profundidad media en BED: {suma/bases_bed:.2f}x',
        f'Bases BED >=20x: {cuenta[20]:,} ({porcentaje(cuenta[20], bases_bed):.2f}%)',
        f'Bases BED >=30x: {cuenta[30]:,} ({porcentaje(cuenta[30], bases_bed):.2f}%)',
        f'Genes codificantes con >=1 bp exónico en BED: {n(lambda x:x["EXON_BP_EN_BED"]>0):,}',
        f'Genes codificantes con >=90% de exones *dentro del BED* a 20x: {n(lambda x:x["EXON_BP_EN_BED"]>0 and x["20X_SOBRE_BED_PCT"]>=90):,}',
        f'Genes codificantes con >=90% de exones *dentro del BED* a 30x: {n(lambda x:x["EXON_BP_EN_BED"]>0 and x["30X_SOBRE_BED_PCT"]>=90):,}',
        f'Genes codificantes con >=90% de TODOS los exones a 20x (solo en BED): {n(lambda x:x["20X_SOBRE_EXONES_PCT"]>=90):,}',
        f'Genes codificantes con >=90% de TODOS los exones a 30x (solo en BED): {n(lambda x:x["30X_SOBRE_EXONES_PCT"]>=90):,}',
        'AVISO: La última métrica considera no cubiertas las bases fuera del BED.',
        'La cobertura real fuera del BED no se ha evaluado.',
    ]) + '\n'
    carpeta = out/etiqueta
    carpeta.mkdir(parents=True, exist_ok=True)
    (carpeta/'resumen.txt').write_text(texto, encoding='utf-8')
    campos = list(filas[0]) if filas else ['GENE_ID', 'GENE_NAME', 'GENE_TYPE']
    guardar_csv(carpeta/'cobertura_por_gen.csv', filas, campos)
    guardar_csv(carpeta/'genes_codificantes.csv', prot, campos)
    guardar_csv(carpeta/'genes_codificantes_sin_bases_en_bed.csv',
                [x for x in prot if x['EXON_BP_EN_BED'] == 0], campos)
    print('\n' + texto, flush=True)
    print(f'Resultados: {carpeta}', file=sys.stderr, flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    origen = p.add_mutually_exclusive_group()
    origen.add_argument('--bam', type=Path, help='BAM de un solo exoma')
    origen.add_argument('--bam-dir', type=Path, help='Carpeta con BAMs: se procesan uno por uno')
    p.add_argument('--bed', type=Path, default=Path('~/repo_cedia/Twist2.hg38.sorted.merged.bed'),
                   help='BED de captura hg38 (por defecto: Twist2 del servidor)')
    p.add_argument('--gff3', type=Path, default=Path('~/NAS_NGS/datos_exomas/datos_gatk/gencode.v42.primary_assembly.annotation.gff3'),
                   help='Anotación GENCODE correspondiente a la versión del genoma')
    p.add_argument('--out', type=Path, default=Path('~/NAS_NGS/2026/cobertura_exomas'))
    p.add_argument('--sample', help='ID de muestra si se usa --bam (por defecto: inferido del nombre)')
    p.add_argument('--pattern', default='*.bam', help='Patrón de nombres al usar --bam-dir (por defecto: *.bam)')
    p.add_argument('--recursive', action='store_true', help='Buscar BAMs en subdirectorios (--bam-dir)')
    p.add_argument('--design-only', action='store_true', help='Solo número de genes teóricos, sin necesidad de BAM')
    p.add_argument('--min-baseq', type=int, default=20)
    p.add_argument('--min-mapq', type=int, default=20)
    p.add_argument('--exclude-overlaps', action='store_true',
                   help='Evita contar dos veces el solapamiento de lecturas pareadas (samtools depth -s)')
    args = p.parse_args()
    args.bed = args.bed.expanduser()
    args.gff3 = args.gff3.expanduser()
    args.out = args.out.expanduser()
    if args.bam:
        args.bam = args.bam.expanduser()
    if args.bam_dir:
        args.bam_dir = args.bam_dir.expanduser()
    for ruta in (args.bed, args.gff3):
        if not ruta.is_file():
            p.error(f'Archivo no encontrado: {ruta}')
    if args.min_baseq < 0 or args.min_mapq < 0:
        p.error('Calidades mínimas deben ser >=0')
    if not args.design_only and not (args.bam or args.bam_dir):
        p.error('Indica --bam o --bam-dir, o utiliza --design-only')
    if args.sample and not args.bam:
        p.error('--sample solo se utiliza con --bam')

    bams = []
    if not args.design_only:
        if args.bam:
            bams = [args.bam]
        else:
            if not args.bam_dir.is_dir():
                p.error(f'Directorio inexistente: {args.bam_dir}')
            bams = sorted(args.bam_dir.rglob(args.pattern) if args.recursive
                          else args.bam_dir.glob(args.pattern))
            bams = [x for x in bams if x.is_file()]
        if not bams:
            p.error('No hay BAMs para analizar')
        faltantes = [str(x) for x in bams if not x.is_file()]
        if faltantes:
            p.error(f'BAMs no encontrados: {faltantes}')
        muestras = [(x, args.sample or id_muestra(x)) for x in bams]
        nombres = [nombre for _, nombre in muestras]
        if len(nombres) != len(set(nombres)):
            p.error('Hay IDs de muestra duplicados entre BAMs; ejecutar individualmente con --sample')
    else:
        muestras = []

    args.out.mkdir(parents=True, exist_ok=True)
    bed, originales, bases_bed = leer_bed(args.bed)
    genes, exones = leer_anotacion(args.gff3)
    diseno = preparar_diseno(genes, exones, bed)
    guardar_diseno(diseno, args.out, bases_bed, args.bed, args.gff3)

    for bam, nombre in muestras:
        analizar_muestra(bam, nombre, diseno, args.bed, bed, originales, bases_bed, args.out,
                        args.min_baseq, args.min_mapq, args.exclude_overlaps)
    print('FINALIZADO', file=sys.stderr, flush=True)


if __name__ == '__main__':
    main()
