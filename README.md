
# repo_cedia | Whole-Exome Sequencing Analysis Pipeline

**WES processing, variant annotation, coverage assessment and downstream interpretation support**

**Original developer and project maintainer:** Edmond Géraud-Aguilar ([@eddgeag](https://github.com/eddgeag))  
**Languages:** R · Bash · Python  
**Reference genome:** GRCh38 / hg38  
**Status:** Operational, environment-specific research/laboratory workflow  
**Current repository license:** GNU GPL v3; see [LICENSE](LICENSE) and [Licensing and authorship](#licensing-and-authorship).

> **Important:** This repository documents a workflow used in a laboratory environment. It is not a turnkey, independently validated clinical diagnostic device. All results require appropriate quality control, orthogonal confirmation where indicated, and expert clinical interpretation.

## Overview

`repo_cedia` is a Linux-oriented whole-exome sequencing (WES) workflow that integrates raw-read processing, short-read alignment, variant calling, variant annotation, case-specific coverage analyses, and tabular output for subsequent review. The codebase combines R orchestration and curation modules with Bash launchers and supplementary Python utilities.

The workflow was initiated and developed by Edmond Géraud-Aguilar and has evolved through iterative laboratory use and subsequent technical improvements. The repository is maintained as a practical operational implementation; it is not presented as a fully portable Nextflow/Snakemake package.

## Workflow

```text
Paired-end FASTQ
    |
    v
Read QC (FastQC)
    |
    v
Alignment / BAM processing (BWA, samtools, Picard/GATK)
    |
    v
Variant calling / filtering (GATK) --> compressed VCF
    |
    v
R-based annotation and curation --> case-level CSV tables
    |
    +--> Exome coverage assessment (BAM + capture BED + GENCODE GFF3)
    |
    +--> AlphaGenome Atlas / optional model fallback
             |
             v
        Gene-targeted AlphaGenome summary
             |
             v
        Consolidated results and verified ZIP package
```

The precise commands, filtering rules, and available stages depend on the scripts and resources configured in the deployment environment.

## Repository layout

| File or directory | Responsibility |
| --- | --- |
| `lanzar.sh` | High-level launcher; sequential cases, background execution, postprocessing, checks and ZIP packaging. |
| `run.sh` | Runs `main.R` sequentially for one or more sample IDs and records logs. |
| `main.R` | Coordinates processing, curation, coverage and report generation; includes an automatic cleanup policy. |
| `pipeline_lab.R` | WES QC, mapping and variant-calling workflow. |
| `process_vcf_function.R` | VCF processing, curation and case-level variant tables. |
| `curacion_bioinfo.R` | Additional bioinformatics curation logic. |
| `computar_coverage.sh` | Coverage calculations used by the R orchestration path. |
| `cobertura_exomas_generico.py` | Gene-level capture-design and observed-coverage reporting. |
| `annotate_alphagenome.py` | AlphaGenome Atlas annotation, with optional model fallback and resumable checkpoints. |
| `summarize_alphagenome_target.py` | Gene-targeted summary of AlphaGenome annotations. |
| `generate_exome_report.R` | Summarizes exome and coverage results. |
| `stats.R` | Auxiliary statistics utilities. |
| `old_Scripts/` | Legacy and historical scripts; **not** the recommended execution entrypoint. |

## System requirements

- Linux with Bash, R / `Rscript`, Python 3, and sufficient memory and storage for WES processing.
- Executables used by individual stages, including **FastQC, BWA, samtools, Picard, GATK, `zip`, `unzip` and `flock`**, available as required by the scripts.
- R packages used by the workflow, including `data.table`, `dplyr`, `tidyr`, `ggplot2`, `stringr`, `xtable`, `VariantAnnotation`, `GenomicRanges`, `S4Vectors`, `tibble`, and `ggpubr`; check script sources for further dependencies.
- Python packages for the optional modules, including `pandas`, `numpy`, `tqdm` and the appropriate AlphaGenome client libraries.
- Authorized, compatible GRCh38 reference files; capture-kit BED; GENCODE GFF3; annotation databases; HPO resources; and laboratory-specific lookup files.
- AlphaGenome access/credentials where its remote services are used, subject to third-party terms.

**Important:** This repository does **not** bundle every reference, lookup table or production dependency. A fresh clone is not sufficient to execute the complete pipeline without setting up the external resources described below.

## Environment and inputs

The current implementation assumes a NAS mounted under `~/NAS_NGS` by default, with annual directories and case IDs like `DX035-26`:

```text
~/NAS_NGS/
├── 2025/
│   └── DX043-25/
└── 2026/
    └── DX035-26/
        └── output_dir/
```

The high-level launcher supports the `NAS_NGS_ROOT` environment variable to override the default NAS base path. **Not all R modules use this override:** `main.R` currently hardcodes `~/NAS_NGS`. Keep the paths consistent or adapt them before execution.

The code references locally managed resources, including:

- `Twist2.hg38.sorted.merged.bed` (capture design; required by current launchers);
- a GRCh38 FASTA and associated indices;
- `gencode.v42.primary_assembly.annotation.gff3`;
- `genes_ACMG_HORIZON.csv`, `bd.rds`, and `genes_to_phenotype.txt`.

Resource versions and case-specific configurations must be recorded independently to ensure reproducibility. Do not commit patient data, credentials, sensitive reference files, or laboratory-only resources without authorization.

## Running the workflow

Clone the repository and enter its root directory:

```bash
git clone https://github.com/eddgeag/repo_cedia.git
cd repo_cedia
```

Configure the necessary dependencies and external data **before** running any cases. The following commands illustrate the existing interfaces; they do not replace installation and preflight validation.

### Complete execution

```bash
bash lanzar.sh DX035-26
```

Multiple cases can be provided. `lanzar.sh` launches a background worker and processes cases sequentially. A successful launcher start indicates that the worker was started, **not** that the analyses have completed successfully.

### Postprocessing of an existing case

```bash
bash lanzar.sh --postprocess-only DX035-26
```

Force regeneration of later results:

```bash
bash lanzar.sh --postprocess-only --force-post DX035-26
```

### Main R workflow without AlphaGenome wrapper

```bash
bash run.sh DX035-26 DX036-26
```

This invokes `main.R` sequentially and saves logs under `logs/`.

### Execution logs

```bash
tail -f logs/lotes.log
tail -f logs/lanzar_DX035-26.log
```

Individual `run.sh` case logs are stored as `logs/DX035-26.log`.

## Expected outputs

Depending on the selected workflow and available inputs, outputs include:

- FASTQ quality-control reports (`output_dir/QC/`).
- Processed BAM and its index (`output_dir/mapping_output/`).
- Filtered or annotated compressed VCF files (`output_dir/variantCalling/`, `output_dir/anotation/`).
- Case-level annotated variant tables (`output_dir/post_process_results/`).
- Coverage statistics and reports (`output_dir/metrics/`, `cobertura_genes/`).
- AlphaGenome-annotated and gene-targeted summary CSV files.
- Verified case-level results archive (`<CASE>_resultados.zip`).

**Operational caution — destructive cleanup:** `main.R` calls `cleanup_output_dir()` at the end of its workflow and deletes output files/directories outside a defined retention whitelist. Inspect that function and back up any intermediate files you need **before executing**. A pipeline run may also incur substantial storage and compute costs.

## Interpretation and limitations

- The pipeline supports **research and expert-assisted laboratory analysis**; it does not establish pathogenicity or clinical diagnoses on its own.
- SNV/indel calls, capture-based coverage and AlphaGenome predictions require separate interpretation and quality checks. AlphaGenome scores are computational evidence, not a substitute for clinical or functional validation.
- Reproducibility depends on versions of reference assemblies, annotation databases, dependencies and capture design, which should be recorded for each production run.
- The code is environment-specific and has not been packaged as an installation-ready workflow with a comprehensive automated test suite.
- Confirm sample identity, integrity, consent, access controls and institutional data-governance obligations before handling real clinical sequencing data.

## Authorship and development history

**Original developer / maintainer:** Edmond Géraud-Aguilar — [@eddgeag](https://github.com/eddgeag).

This project evolved from an independently initiated bioinformatics development effort and has since been adapted and expanded for laboratory workflows. Git commit history documents successive public-repository revisions; earlier local development, if any, requires separate contemporaneous records to establish dates and scope. Authorship attribution should not be interpreted as a determination of exclusive economic copyright ownership over every component or later contribution.

The laboratory context is acknowledged for operational implementation and requirements, without implying that GitHub account ownership resolves legal title to the software.

## Licensing and authorship

**Current status:** The root [`LICENSE`](LICENSE) file contains the **GNU General Public License, version 3**. Read its terms before copying, adapting or redistributing this software. GPL rights previously granted over covered versions cannot be unilaterally withdrawn from recipients.

The identification of Edmond Géraud-Aguilar as original developer and maintainer does not independently settle ownership of all economic rights. Any future relicensing, permission requirements, proprietary distribution or institutional-use arrangement is subject to verification of the chain of title, contributor rights, employment/contractual obligations and third-party license terms.

For permissions and licensing inquiries, open a GitHub issue or contact the repository maintainer through the public GitHub profile. **No proprietary replacement license is asserted by this README.**

## Security and responsible use

Do not publish patient-level FASTQ, BAM, VCF, case reports, personally identifiable metadata, API credentials, tokens, or private laboratory lookup tables in this repository. Verify institutional authorization and any applicable research-ethics and data-protection requirements.

## Citation

If you use or discuss this implementation in a publication, reference the repository URL, the relevant Git commit/version and the developer attribution above. A DOI-backed software release may be added later for persistent citation.

## Maintenance

The emphasis is on traceable, conservative changes that preserve existing laboratory behavior. Prior to refactoring or changing filtering rules, benchmark against representative cases and retain a reproducible record of any differences in output.
---
