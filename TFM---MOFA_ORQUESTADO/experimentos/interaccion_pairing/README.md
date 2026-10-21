# Experimento independiente: interacción condición × tiempo y disponibilidad RNA

Esta carpeta NO reemplaza los scripts originales `(2) MOFA CORR.R`,
`MOFA2_seleccion_multiobjetivo_v2.R` ni `ejecutar_pipeline.sh` del repositorio.
Se ejecuta sobre las matrices ya preparadas presentes en la raíz del servidor.

## Objetivo

Determinar si el modelo original conserva mejor la interacción Condition × Duration
por la selección RNA (1000/3000 genes), por la selección VOC (200/2343 compuestos)
o por la disponibilidad de RNA. Factorial **2 × 2 × 2**:
2 conjuntos de genes × 2 conjuntos VOC × volatiloma sin corrección (RAW) o con
corrección aditiva de `PairingType` (CORR). Los 8 brazos usan las mismas muestras,
semillas y K inicial. El RNA no se corrige por PairingType porque solo existe
para las muestras Paired.

En CORR se ajusta, por VOC, `y ~ Condition * Duration + PairingIndicator`
y se elimina `gamma_Pairing * PairingIndicator`. Esto controla desplazamiento
medio técnico, **no** garantiza eliminar efectos de disponibilidad no lineales.
El script registra VOC que no admiten el ajuste.

## Ejecutar desde el servidor

```bash
cd ~/TFM---MOFA_ORQUESTADO
# Prueba de 8 configuraciones x 2 semillas x K=5
MOFA_K_GRID=5 MOFA_N_SEEDS=2 MOFA_MAXITER=250 \
  bash experimentos/interaccion_pairing/ejecutar_interaccion_pairing.sh

# Ejecución de cribado (8 x 5 = 40 entrenamientos; potencialmente costosa)
MOFA_K_GRID=5 MOFA_N_SEEDS=5 MOFA_MAXITER=1500 \
  bash experimentos/interaccion_pairing/ejecutar_interaccion_pairing.sh
```

Por defecto las salidas se escriben en `RESULTADOS_INTERACCION_PAIRING/`
**fuera** de la carpeta versionada del experimento. No hacer `git add .`.

### VST

**Preferido:** reutilizar EXACTAMENTE la matriz RNA `rna_vst` empleada en los
modelos originales. Si está disponible, indicarla con:

```bash
RNA_VST_RDS=/ruta/absoluta/rna_vst_original.rds \
  MOFA_K_GRID=5 MOFA_N_SEEDS=5 MOFA_MAXITER=1500 \
  bash experimentos/interaccion_pairing/ejecutar_interaccion_pairing.sh
```

Si no se indica, reconstruye VST de los counts `RNA_df_filter.csv` usando
DESeq2, la guarda en la salida y documenta el origen. El resultado puede diferir
del VST del pipeline previo si las opciones o versiones originales diferían.

## Salidas

- `00_coeficientes_pairing_VOC.csv`: gamma por VOC y errores/NA.
- `00_procedencia_entrada.txt`: hashes de entradas y configuración.
- `01_resumen_entrenamientos.csv`: métricas por entrenamiento; no elegir el máximo R² aislado.
- `RNA_*_VOC_*_{RAW,CORR}_K*_seed*.hdf5`: modelos individuales y marcas de reanudación con firmas verificadas.
- `*_factors.csv`: factores por muestra, para comparaciones posteriores.

## Evidencias previas incluidas

`evidencias/`: tablas post hoc generadas previamente sobre ambos modelos definitivos
originales; no son resultados de los reentrenamientos de este repositorio.

## Límites metodológicos

- Datos de las mismas 120 muestras; resultados **exploratorios/in-sample**.
- Selección de features existente proviene de esas muestras (en nuevo modelo usa FDR),
  por lo que las comparaciones no validan generalización predictiva.
- Las réplicas R01... no se asumen sujetos longitudinales.
- PairingType indica disponibilidad de RNA, no es tratamiento biológico. Su
  asociación con VOC puede ser técnica o reflejar la selección de submuestras;
  reportar ambos análisis.
- El script NO ejecuta MEFISTO y NO altera el pipeline original.
- Dependencias: R, MOFA2, DESeq2, cluster, el motor Python MOFA2 disponible en el servidor.
- Cada `.hdf5` se reanuda solo si se conserva la firma de los parámetros, datos,
  script y versión de MOFA2; cambiar el origen de VST obliga al reentrenamiento.

## Publicación en Git

Desde raíz del repositorio:

```bash
git remote -v
git status --short
git add experimentos/interaccion_pairing/
git diff --cached --stat
git commit -m "Add pairing-adjusted MOFA factorial experiment"
git push -u origin "$(git branch --show-current)"
```

Para ignorar salidas de entrenamiento en el repositorio sin tocar su `.gitignore`
versionado, ejecutar una sola vez:

```bash
grep -qxF '/RESULTADOS_INTERACCION_PAIRING/' .git/info/exclude 2>/dev/null || \
  echo '/RESULTADOS_INTERACCION_PAIRING/' >> .git/info/exclude
```
