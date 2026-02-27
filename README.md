# nf-core/contaminantfinder

[![Nextflow](https://img.shields.io/badge/nextflow%20DSL2-%E2%89%A523.04.0-23aa62.svg)](https://www.nextflow.io/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed.svg?labelColor=000000)](https://www.docker.com/)
[![nf-core](https://img.shields.io/badge/nf--core-compliant-41B883.svg)](https://nf-co.re/)

## Introduction

**nf-core/contaminantfinder** is a bioinformatics pipeline for detecting contaminating organisms in paired-end RNA-Seq FASTQ files. It classifies reads taxonomically to identify bacteria, fungi, archaea, viruses and other eukaryotes that may be present alongside the intended biological sample.

The pipeline takes a CSV samplesheet of paired-end FASTQ files as input, performs quality control and adapter trimming, classifies all reads with **Kraken2**, re-estimates species-level abundances with **Bracken**, and optionally aligns unclassified reads against the NCBI NT database with **BLAST**. All results are aggregated into an interactive **HTML report** with Plotly charts and a **MultiQC** quality report.

```
samplesheet.csv
    └── INPUT_CHECK
         ├── FASTQC (raw reads)
         ├── FASTP (adapter trimming + QC)
         │    └── FASTQC (trimmed reads)
         └── KRAKEN2 (taxonomic classification)
              ├── BRACKEN (species-level abundance re-estimation)
              ├── SEQTK_SAMPLE + BLASTN (unclassified reads → NT database)
              ├── MULTIQC (aggregated QC report)
              └── GENERATE_REPORT (interactive HTML contamination report)
```

## Pipeline summary

1. Validate and parse the input samplesheet ([`check_samplesheet.py`](bin/check_samplesheet.py))
2. Raw read quality control ([FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/))
3. Adapter trimming and quality filtering ([fastp](https://github.com/OpenGene/fastp))
4. Trimmed read quality control ([FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/))
5. Taxonomic classification ([Kraken2](https://ccb.jhu.edu/software/kraken2/))
6. Species-level abundance re-estimation ([Bracken](https://ccb.jhu.edu/software/bracken/)) _(optional, `--skip_bracken`)_
7. Subsample unclassified reads ([seqtk](https://github.com/lh3/seqtk))
8. BLAST alignment of unclassified reads against NCBI NT ([BLAST+](https://blast.ncbi.nlm.nih.gov/Blast.cgi)) _(optional, `--skip_blast`)_
9. Aggregate QC metrics ([MultiQC](http://multiqc.info/))
10. Generate interactive HTML contamination report ([generate_report.py](bin/generate_report.py))

## Quick Start

### 1. Install Nextflow and Singularity

```bash
# Nextflow (requires Java 11+)
curl -s https://get.nextflow.io | bash
mv nextflow ~/bin/

# Singularity — on Ubuntu
sudo apt-get install singularity-container
```

### 2. Download a Kraken2 database

> The **PlusPFP** database is recommended for comprehensive contamination screening as it covers bacteria, archaea, viruses, fungi, protozoa and plant.

```bash
# PlusPFP — full database (~159 GB archive, ~215 GB extracted)
wget https://genome-idx.s3.amazonaws.com/kraken/k2_pluspfp_20251015.tar.gz
mkdir -p /data/kraken2db && tar -xzf k2_pluspfp_20251015.tar.gz -C /data/kraken2db/

# Standard-8 — smaller option for testing (~5.5 GB archive, 8 GB index cap)
wget https://genome-idx.s3.amazonaws.com/kraken/k2_standard_08_GB_20251015.tar.gz
mkdir -p /data/kraken2db && tar -xzf k2_standard_08_GB_20251015.tar.gz -C /data/kraken2db/
```

> All pre-built databases already include Bracken datasets for read lengths 50, 75, 100, 150, 200, 250 and 300 bp — no separate Bracken DB build step is needed.

### 3. Prepare a samplesheet

Create a CSV file with the following columns:

```csv
sample,fastq_1,fastq_2
sample1,/path/to/sample1_R1.fastq.gz,/path/to/sample1_R2.fastq.gz
sample2,/path/to/sample2_R1.fastq.gz,/path/to/sample2_R2.fastq.gz
```

Or use the helper script to generate one automatically from a folder of FASTQ files:

```bash
python bin/make_samplesheet.py /path/to/fastq/dir -o samplesheet.csv
```

### 4. Run the pipeline

```bash
nextflow run main.nf \
    --input samplesheet.csv \
    --kraken2_db /data/kraken2db \
    --outdir results \
    --skip_blast \
    -profile singularity
```

## Parameters

### Input / output

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--input` | Path to samplesheet CSV | _required_ |
| `--outdir` | Output directory | `./results` |
| `--multiqc_title` | Title for the MultiQC report | `null` |

### Kraken2 / Bracken

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--kraken2_db` | Path to Kraken2 database directory | _required_ |
| `--skip_bracken` | Skip Bracken abundance re-estimation | `false` |
| `--bracken_readlen` | Read length for Bracken (must match DB build) | `150` |
| `--bracken_level` | Taxonomic level: `S` `G` `F` `O` `C` `P` `D` | `S` |

### BLAST

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--skip_blast` | Skip BLAST step | `false` |
| `--blast_db` | Path to BLAST NT database directory | `null` |
| `--blast_db_name` | Name of the BLAST database | `nt` |
| `--blast_max_reads` | Max unclassified reads to BLAST per sample | `2000` |
| `--blast_evalue` | E-value threshold for BLAST hits | `1e-5` |

### Read trimming

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--fastp_min_length` | Minimum read length after trimming | `50` |
| `--fastp_qualified_quality` | Phred quality score threshold | `15` |

### Resource limits

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--max_cpus` | Maximum CPUs per job | `16` |
| `--max_memory` | Maximum memory per job | `60.GB` |
| `--max_time` | Maximum walltime per job | `240.h` |

## Profiles

| Profile | Description |
|---------|-------------|
| `singularity` | Run with Singularity containers _(recommended on HPC/workstations)_ |
| `docker` | Run with Docker containers |
| `conda` | Run with Conda environments |
| `test` | Run with minimal resources and skip BLAST |
| `local` | Set executor to local (no scheduler) |

Profiles can be combined:

```bash
-profile singularity,local
```

## Outputs

```
results/
├── fastqc/
│   ├── raw/                    # FastQC reports for raw reads
│   └── trimmed/                # FastQC reports for trimmed reads
├── fastp/                      # fastp HTML + JSON reports
├── kraken2/                    # Kraken2 classification reports
├── bracken/                    # Bracken abundance estimates
├── blast/                      # BLAST tabular output
├── multiqc/
│   └── multiqc_report.html     # Aggregated QC report
├── report/
│   └── contamination_report.html  # Interactive contamination report ⭐
└── pipeline_info/              # Nextflow execution timeline, trace and DAG
```

### HTML contamination report

The interactive report (`contamination_report.html`) includes:

- **Summary cards** — total samples, read counts, average classification rate, top contaminant
- **QC table** — per-sample fastp metrics (reads, Q30 rate, adapter trimming, duplication)
- **Q30 before/after chart** — grouped bar chart
- **Classification overview** — stacked bar of classified vs unclassified reads per sample
- **Kingdom distribution** — donut charts (Bacteria / Archaea / Eukaryota / Viruses / Unclassified)
- **Top organisms** — horizontal bar charts of Bracken top-25 species per sample
- **Cross-sample heatmap** — log₁₀ abundance matrix when >1 sample is run
- **BLAST kingdom pie** — kingdom distribution of BLAST hits on unclassified reads
- **Detailed tables** — sortable Kraken2 report, Bracken abundance table, searchable BLAST results
- **Methods section** — tool descriptions and database download links

## Samplesheet helper

`bin/make_samplesheet.py` automatically pairs FASTQ files from a directory and generates a valid samplesheet. Supported naming conventions:

| Convention | Example |
|-----------|---------|
| `_R1_001` / `_R2_001` | `sample_R1_001.fastq.gz` |
| `_R1` / `_R2` | `sample_R1.fastq.gz` |
| `.R1` / `.R2` | `sample.R1.fastq.gz` |
| `_1` / `_2` | `sample_1.fastq.gz` |

```bash
# Basic
python bin/make_samplesheet.py /path/to/fastq/

# Recursive search
python bin/make_samplesheet.py /path/to/fastq/ --recursive

# Custom output path
python bin/make_samplesheet.py /path/to/fastq/ -o my_sheet.csv

# Sanitise sample names (replace special characters with _)
python bin/make_samplesheet.py /path/to/fastq/ --sanitise
```

## Resource requirements

| Process | CPUs | Memory | Notes |
|---------|------|--------|-------|
| FastQC | 4 | 8 GB | |
| fastp | 8 | 16 GB | |
| Kraken2 | 8 | 58 GB | Database is memory-mapped; large DB = more RAM |
| Bracken | 4 | 8 GB | |
| BLAST | 12 | 16 GB | Can be slow with large NT database |
| MultiQC | 2 | 8 GB | |

Override any resource limit on the command line:

```bash
nextflow run main.nf ... --max_memory 60.GB --max_cpus 16
```

## Containers

All containers are pulled from [quay.io/biocontainers](https://quay.io/organization/biocontainers) via Singularity's Docker pull mode (`singularity_pull_docker_container = true` is set by default in `conf/singularity.config`).

| Tool | Version | Container |
|------|---------|-----------|
| FastQC | 0.12.1 | `quay.io/biocontainers/fastqc:0.12.1--hdfd78af_0` |
| fastp | 0.23.4 | `quay.io/biocontainers/fastp:0.23.4--h5f740d0_0` |
| Kraken2 | 2.1.7.1 | `quay.io/biocontainers/kraken2:2.1.7.1--pl5321h077b44d_0` |
| Bracken | 3.1 | `quay.io/biocontainers/bracken:3.1--h9948957_0` |
| seqtk | 1.5 | `quay.io/biocontainers/seqtk:1.5--h577a1d6_1` |
| BLAST+ | 2.15.0 | `quay.io/biocontainers/blast:2.15.0--pl5321h6f7f691_1` |
| MultiQC | 1.21 | `quay.io/biocontainers/multiqc:1.21--pyhdfd78af_0` |
| Python | 3.11 | `docker.io/python:3.11-slim` |

## Credits

**nf-core/contaminantfinder** was developed by [Biocentric](https://github.com/Biocentric).

The pipeline follows the [nf-core](https://nf-co.re) best-practice guidelines for DSL2 Nextflow pipelines.

## Citations

If you use this pipeline, please cite the following tools:

- **Nextflow**: Di Tommaso P, et al. *Nat Biotechnol* (2017). https://doi.org/10.1038/nbt.3820
- **nf-core**: Ewels PA, et al. *Nat Methods* (2020). https://doi.org/10.1038/s41592-020-0736-1
- **FastQC**: Andrews S. https://www.bioinformatics.babraham.ac.uk/projects/fastqc/
- **fastp**: Chen S, et al. *Bioinformatics* (2018). https://doi.org/10.1093/bioinformatics/bty560
- **Kraken2**: Wood DE, et al. *Genome Biol* (2019). https://doi.org/10.1186/s13059-019-1891-0
- **Bracken**: Lu J, et al. *PeerJ Comput Sci* (2017). https://doi.org/10.7717/peerj-cs.104
- **BLAST+**: Camacho C, et al. *BMC Bioinformatics* (2009). https://doi.org/10.1186/1471-2105-10-421
- **MultiQC**: Ewels P, et al. *Bioinformatics* (2016). https://doi.org/10.1093/bioinformatics/btw354
- **seqtk**: Li H. https://github.com/lh3/seqtk

## Support

For questions or issues, please open a [GitHub Issue](https://github.com/Biocentric/contaminantfinder/issues).
