# `mca_qc_ppln.sh` Dependency Tree

## Purpose

`mca_qc_ppln.sh` is an interactive quality-control and exploratory DADA2 launcher for paired-end amplicon data. It is intended for an initial review of a FASTQ delivery before the full microbial-community analysis is configured.

The launcher:

1. discovers a BaseSpace-style `merged/` FASTQ directory;
2. generates a temporary sample sheet;
3. asks the user to select a primer-removal strategy;
4. runs per-sample FastQC and Cutadapt processing;
5. estimates forward and reverse truncation lengths from post-trimming FastQC profiles; and
6. launches a taxonomy-free DADA2 run for read filtering, merging, ASV-length and chimera assessment.

## Complete dependency tree

```text
mca_qc_ppln.sh
│
├── fastq_dir_to_samplesheet.py
│   └── Third-party utility from nf-core/viralrecon
│       └── MIT License notice must be retained
│
├── primer_ask.sh
│   └── primers.txt
│       └── Tab-separated primer-name, read-1-primer and read-2-primer data
│
├── fqc_trim_fqc.sh
│   ├── FastQC 0.11.9
│   └── Cutadapt 4.1
│
├── run_fastqc_to_hardtrim_len.sh
│   ├── Singularity 3.8.5 or the corresponding Apptainer executable
│   ├── louievdl_rstudio_450l.sif
│   └── fastqc_to_hardtrim_len.R
│       ├── R
│       ├── fastqcr
│       └── R4.5s external library
│
└── dada2_analysis.sh
    ├── Singularity 4.1.0 or the corresponding Apptainer executable
    ├── louievdl_rstudio_450l.sif
    ├── R4.5s external library
    └── dada2_analysis.Rmd
        ├── DADA2
        ├── ggplot2
        └── ggpubr
```

## Execution sequence

The main computational stages run in this order:

```text
Generate metadata.csv
        │
        ▼
Select primer or clipping mode interactively
        │
        ▼
fqc_trim_fqc.sh Slurm array
        │
        │ afterok
        ▼
run_fastqc_to_hardtrim_len.sh
        │
        ├── fastqc_to_hardtrim_len.R
        │
        ▼
Read fwd_rev_hardtrim_lens.txt
        │
        │ afterok
        ▼
dada2_analysis.sh
        │
        └── dada2_analysis.Rmd
```

The launcher waits for the truncation-estimation job to leave the Slurm queue because its two inferred lengths must be passed as positional arguments to `dada2_analysis.sh`.

## 1. `mca_qc_ppln.sh`

### Inputs

```bash
mca_qc_ppln.sh FASTQ_DIRECTORY
```

Two additional output-directory arguments are accepted for historical compatibility, but the refactored launcher uses directories adjacent to the resolved FASTQ folder.

The FASTQ input may be:

- a directory named `merged`;
- a parent directory containing `merged/`;
- an absolute path;
- a relative path; or
- a path beginning with `~`.

### FASTQ convention

The launcher counts forward reads matching:

```text
*_R1.fq.gz
```

The paired read convention used when generating the sample sheet is:

```text
read 1: _R1.fq.gz
read 2: _R2.fq.gz
```

### Output layout

For an input directory such as:

```text
BASE/merged/
```

the launcher creates:

```text
BASE/
├── auto_qc/
│   ├── raw/
│   │   ├── fwd/
│   │   └── rev/
│   ├── trim/
│   │   ├── fwd/
│   │   └── rev/
│   └── dada2/
├── data/
│   └── trimmed/
└── merged/
    └── metadata.csv
```

### Slurm stages

The trimming stage is submitted as an array:

```text
array range:       1-N samples
maximum concurrent tasks: 20
```

The automatic truncation estimator requests:

```text
partition:         spot-compute
CPUs per task:     1
memory:            5 GB
minimum quality:   Q30
```

The exploratory DADA2 stage requests:

```text
partition:         spot-compute
CPUs per task:     6
```

Its memory request follows the retained empirical rule:

```text
(3000 + 50 × N + 2000 × N^0.7 × threads^0.5) / 2 MB
```

where `N` is the number of samples.

## 2. `fastq_dir_to_samplesheet.py`

This utility generates:

```text
merged/metadata.csv
```

with the columns:

```text
sample,fastq_1,fastq_2
```

It is an upstream third-party component from `nf-core/viralrecon`, distributed under the MIT License. If included in this repository, retain the upstream copyright and permission notice in the source file and document it in `THIRD_PARTY_NOTICES.md`.

Recommended provenance records include:

- the exact upstream commit or release tag;
- the original repository and file path;
- the retrieval date; and
- any local modifications.

## 3. `primer_ask.sh`

`primer_ask.sh` is sourced by the launcher and presents an interactive menu assembled from `primers.txt`.

It defines the variables required by `fqc_trim_fqc.sh`:

```bash
TRIM_N
CLIP5_R1
CLIP5_R2
R1_ADAP_PRIM_5P
R1_ADAP_PRIM_3P
R2_ADAP_PRIM_5P
R2_ADAP_PRIM_3P
```

### Available modes

#### Primer pair from `primers.txt`

The helper combines the selected read primers with the Nextera adapter sequences and derives the corresponding 3′ reverse-complement patterns. It sets:

```bash
CLIP5_R1=-1
CLIP5_R2=-1
TRIM_N="--trim-n"
```

#### Custom primer pair

The user supplies read-1 and read-2 primers interactively. Sequences are validated against IUPAC DNA symbols.

#### No trimming

The helper sets:

```bash
CLIP5_R1=0
CLIP5_R2=0
TRIM_N=""
```

#### Fixed 5′ hard clipping

The user supplies a non-negative number of bases to remove from each read.

### `primers.txt`

The primer table is expected to contain three tab-separated fields:

```text
primer type    read-1 primer    read-2 primer
```

Primer sequences are factual scientific data, but each pair should be accompanied by a citation to its publication, protocol or manufacturer documentation where possible. If the parser must remain three-column, store citations separately in `primers_sources.md`.

## 4. `fqc_trim_fqc.sh`

This script runs as one Slurm array task per sample.

### HPC settings

```text
partition: spot-compute
memory:    8192 MB
```

### Modules

```text
FastQC 0.11.9
Cutadapt 4.1
```

### Processing per sample

1. Read the forward and reverse FASTQ paths from metadata columns 2 and 3.
2. Run FastQC on both original reads.
3. Apply one of three processing modes:
   - copy without trimming;
   - fixed 5′ clipping with Cutadapt `-u` and `-U`; or
   - sequence-based adapter and primer removal with `-g`, `-a`, `-G` and `-A`.
4. Require a minimum retained read length of 20 bases.
5. Validate both compressed outputs with `gzip -t`.
6. Run FastQC on the processed reads.

### Main outputs

```text
auto_qc/raw/fwd/
auto_qc/raw/rev/
auto_qc/trim/fwd/
auto_qc/trim/rev/
data/trimmed/*_val_1.fq.gz
data/trimmed/*_val_2.fq.gz
```

## 5. `run_fastqc_to_hardtrim_len.sh`

This wrapper launches `fastqc_to_hardtrim_len.R` inside the established container.

### HPC and container details

```text
module: singularity/3.8.5
image:  ../../images/louievdl_rstudio_450l.sif
```

The wrapper accepts `apptainer` if that is the executable exposed by the same module.

### Arguments

```text
1  pipeline script directory
2  automatic-QC output directory
3  minimum acceptable quality
```

The current launcher supplies:

```text
minimum mean Phred quality = 30
```

### Required output

```text
auto_qc/fwd_rev_hardtrim_lens.txt
```

The file must contain exactly two non-negative integers:

```text
FORWARD_TRUNCATION_LENGTH REVERSE_TRUNCATION_LENGTH
```

## 6. `fastqc_to_hardtrim_len.R`

This script reads post-trimming FastQC ZIP archives from:

```text
auto_qc/trim/fwd/*_fastqc.zip
auto_qc/trim/rev/*_fastqc.zip
```

It uses `fastqcr::qc_read_collection()` to extract the `Per base sequence quality` module.

### Estimation procedure

For each sample and read direction:

1. convert FastQC base labels to coordinates;
2. retain coordinates whose mean Phred quality is at least the threshold;
3. select the final passing coordinate;
4. omit samples with no passing coordinate, with a warning; and
5. take the floor of the median final coordinate across usable samples.

For collapsed FastQC ranges such as `10-14`, the estimator uses the upper endpoint, `14`, because it represents the furthest base covered by that row.

### Outputs

Primary machine-readable interface:

```text
fwd_rev_hardtrim_lens.txt
```

Additional audit table:

```text
fwd_rev_hardtrim_lens_summary.tsv
```

The audit table contains:

```text
direction
quality_threshold
recommended_length
usable_samples
total_samples
```

### Limitation

The estimator finds the final position whose mean score passes the threshold. It does not require every earlier position to pass. If quality falls below Q30 and later rises, the recommendation can extend beyond the first low-quality region.

A stricter future strategy could require a contiguous high-quality region or use a rolling lower quantile, but that would change the current method.

## 7. `dada2_analysis.sh`

The wrapper launches `dada2_analysis.Rmd` in the established R container.

### Container details

```text
module: singularity/4.1.0
image:  /uoa/scratch/shared/cgebm/cgebm_pipelines/louievdl_rstudio_450l.sif
R library: /uoa/scratch/shared/cgebm/cgebm_pipelines/R4.5s
```

The wrapper passes the automatically estimated forward and reverse truncation lengths to the R Markdown analysis.

### QC-mode parameters

The exploratory launcher configures:

```text
data source:                 trimmed
truncQ, read 1:              2
truncQ, read 2:              2
maximum expected errors R1:  2
maximum expected errors R2:  2
minimum amplicon length:     100
maximum amplicon length:     600
positive control:            none
genus taxonomy database:     empty
species taxonomy database:   empty
```

Blank taxonomy database paths deliberately turn this into a read-processing and ASV-QC run rather than a final taxonomic analysis.

## 8. `dada2_analysis.Rmd`

The R Markdown analysis performs:

1. metadata loading and FASTQ matching;
2. aggregate read-quality plotting;
3. DADA2 filtering and truncation;
4. forward and reverse error-model learning;
5. dereplication;
6. ASV inference;
7. paired-read merging;
8. ASV-length assessment and filtering;
9. consensus chimera removal;
10. read-retention tracking; and
11. optional taxonomy and positive-control analysis when databases and controls are supplied.

### Core packages

```text
DADA2
ggplot2
ggpubr
```

### Important outputs

```text
auto_qc/dada2/dada2_analysis.html
auto_qc/dada2/1_quality_profiles.pdf
auto_qc/dada2/2_filtered_strict/filtered_trimmed.rds
auto_qc/dada2/3_error_model/error_models.rda
auto_qc/dada2/3_error_model/error_rates.pdf
auto_qc/dada2/4_derep_merge/derep_merge.rda
auto_qc/dada2/5_reads_per_seqlen.pdf
auto_qc/dada2/6_seqtab_strict.rds
auto_qc/dada2/6_seqtab_nochim_raw.rds
auto_qc/dada2/6_seqtab_nochim_t.txt
auto_qc/dada2/7_tracking_table.tsv
auto_qc/dada2/dada2_analysis.rda
```

Because taxonomy databases are blank in this QC invocation, `9_taxa.txt` is not expected to contain final taxonomic assignments.

## External software and runtime resources

The complete branch depends on:

```text
Slurm
Python 3
FastQC 0.11.9
Cutadapt 4.1
Singularity 3.8.5
Singularity 4.1.0
Apptainer, where exposed by the module
R
fastqcr
DADA2
ggplot2
ggpubr
```

It also depends on the pipeline resources:

```text
images/louievdl_rstudio_450l.sif
R4.5s
```

## Restart and failure behaviour

- The launcher validates expected files after sample-sheet generation and truncation estimation.
- Slurm dependencies use `afterok`, so DADA2 should not start after a failed upstream job.
- The launcher checks whether `auto_qc/dada2/dada2_analysis.html` already exists and is non-empty before submitting DADA2 again.
- `fqc_trim_fqc.sh` writes temporary FASTQ files first and installs final outputs only after gzip validation.
- `fastqc_to_hardtrim_len.R` writes its primary output atomically.
- If truncation estimation fails, inspect the corresponding Slurm job rather than repeatedly waiting for an absent result file.

## Provenance and reproducibility

Archive the following with each QC run:

- the FASTQ directory or immutable source reference;
- generated `metadata.csv`;
- the selected primer pair or clipping lengths;
- `primers.txt` and its source citations;
- the minimum quality threshold used for truncation estimation;
- `fwd_rev_hardtrim_lens.txt`;
- `fwd_rev_hardtrim_lens_summary.tsv`;
- Slurm logs and job IDs;
- the pipeline Git commit;
- the exact `nf-core/viralrecon` revision of `fastq_dir_to_samplesheet.py`; and
- container and external R-library versions.
