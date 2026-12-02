# MCA Snakemake Workflow and Dependency Tree

## Scope

`mca_ppln_snake.py` is the legacy Snakemake implementation of the microbial-community analysis pipeline. It preserves the YAML configuration interface and established project/output layout while delegating the two analytical reports to the maintained Bash wrappers used by the current pipeline.

For new analyses, the Bash launcher remains preferable because its DADA2 and downstream community-analysis stages are more easily reused independently. The Snakemake workflow is primarily retained for reproducibility, comparison with historical runs, and support for projects already configured through YAML.

## Dependency tree

```text
mca_ppln_snake.py
│
├── YAML project configuration
│   ├── project and path settings
│   ├── metadata location
│   ├── primer/adaptor settings
│   ├── DADA2 filtering settings
│   ├── taxonomy database settings
│   └── diversity/differential-abundance settings
│
├── sample metadata CSV/TSV
│   ├── sample
│   ├── fastq_1
│   └── fastq_2
│
├── Cutadapt 4.1
│   └── primer/adaptor removal or fixed 5′ clipping
│
├── FastQC 0.11.9
│   └── quality assessment of processed read pairs
│
├── MultiQC 1.12
│   └── separate forward- and reverse-read summaries
│
├── dada2_analysis.sh
│   ├── Singularity 4.1.0 or corresponding Apptainer executable
│   ├── louievdl_rstudio_450l.sif
│   ├── R4.5s external library
│   └── dada2_analysis.Rmd
│       ├── DADA2 filtering and error learning
│       ├── ASV inference
│       ├── paired-read merging
│       ├── amplicon-length filtering
│       ├── chimera removal
│       ├── read-retention tracking
│       ├── taxonomy assignment
│       └── optional positive-control summary
│
└── diversity_diffabund.sh
    ├── Singularity 4.1.0 or corresponding Apptainer executable
    ├── louievdl_rstudio_450l.sif
    ├── R4.5s external library
    └── diversity_diffabund.Rmd
        ├── rel_abund_plot_child.Rmd
        ├── alpha_div_plot_child.Rmd
        ├── beta_div_plot_child.Rmd
        ├── da_analysis_fcns_child.Rmd
        └── direct_contrast_plot_child.Rmd
```

## Rule graph

The refactored Snakefile defines the following active rules:

```text
all
│
├── trim_reads
│   └── one job per sample
│
├── fastqc_trimmed
│   └── one job per sample
│
├── multiqc_trimmed
│   └── one aggregate job
│
├── dada2_analysis
│   └── one project-level job
│
└── diversity_diffabund
    └── one analysis-level job
```

For `data_to_analyse: trimmed`, the effective dependency chain is:

```text
raw paired FASTQ files
        │
        ▼
trim_reads
        │
        ▼
processed paired FASTQ files
        │
        ├───────────────┐
        ▼               ▼
fastqc_trimmed      dada2_analysis
        │               │
        ▼               ▼
multiqc_trimmed     DADA2 HTML and ASV outputs
                        │
                        ▼
                diversity_diffabund
                        │
                        ▼
             community-analysis HTML and outputs
```

`rule all` selects final targets according to `data_to_analyse`:

- `trimmed`: processed FASTQs, post-trimming FastQC ZIPs, MultiQC HTML files, DADA2 report, and diversity/differential-abundance report;
- `raw` or `pretrimmed`: DADA2 and downstream reports, with read discovery handled by `dada2_analysis.Rmd`;
- `none`: no DADA2 or diversity target.

## Configuration and project layout

### Project directory

The workflow resolves the project root from:

```yaml
project_dir: "/absolute/or/relative/path"
```

Where `project_dir` is absent, it falls back to:

```text
../projects/<project>
```

Relative paths are interpreted from the directory in which Snakemake is launched.

### Recommended layout

```text
PROJECT/
├── data/
│   ├── sample_R1.fastq.gz
│   ├── sample_R2.fastq.gz
│   ├── metadata.csv
│   └── trimmed/
├── results/
│   ├── dada2/
│   └── diversity_diffabund<SUFFIX>/
└── scripts/
    └── project.yml
```

### Metadata requirements

The metadata file may be comma- or tab-delimited but must contain:

```text
sample
fastq_1
fastq_2
```

Requirements:

- sample identifiers must be unique and non-empty;
- every FASTQ path must exist;
- `fastq_1` and `fastq_2` must identify paired reads for the same sample;
- relative FASTQ paths are resolved from the Snakemake launch directory.

Both configuration keys are accepted:

```yaml
sample_metadata_csvfile: "metadata.csv"
```

or the legacy alias:

```yaml
sample_metadata_tsvfile: "metadata.tsv"
```

## Input provenance

At workflow initialisation, the Snakefile creates the project data/results directories and archives:

- the YAML configuration supplied to Snakemake, where its path is available through the workflow object; and
- the metadata file used for the run.

The configured `analysis_suffix` is appended to archived filenames and the downstream community-analysis output directory.

For example:

```yaml
analysis_suffix: "_test"
```

produces:

```text
results/diversity_diffabund_test/
```

## Primer and adaptor handling

The workflow combines configured adaptor and primer sequences:

```yaml
adapter_r1: "..."
adapter_r2: "..."
primer_r1: "..."
primer_r2: "..."
```

It also derives cross-read 3′ reverse-complement patterns using the full IUPAC DNA alphabet.

### Trimming modes

#### No trimming

```yaml
clip5_r1: 0
clip5_r2: 0
```

The FASTQ files are copied to the processed-read output names.

#### Fixed 5′ hard clipping

```yaml
clip5_r1: 20
clip5_r2: 18
```

Cutadapt is called with:

```text
-u 20 -U 18
```

#### Sequence-based removal

```yaml
clip5_r1: -1
clip5_r2: -1
```

The workflow passes configured 5′ and 3′ adaptor/primer patterns through:

```text
-g
-a
-G
-A
```

and retains:

```text
--times 2
--minimum-length 20
-q 0
```

`trim_n` may contain `--trim-n` or an empty string.

## Rule details

## `trim_reads`

### Inputs

The raw paired FASTQ paths supplied in metadata.

### Outputs

```text
data/trimmed/<sample>_val_1.fq.gz
data/trimmed/<sample>_val_2.fq.gz
data/trimmed/<sample>.trimming_report.txt
```

### Resources

```text
partition: spot-compute
threads:   1
memory:    8192 MB
```

### External command

```text
Cutadapt 4.1
```

The rule uses Python argument lists rather than interpolated shell fragments for adaptor and primer options.

## `fastqc_trimmed`

### Inputs

```text
data/trimmed/<sample>_val_1.fq.gz
data/trimmed/<sample>_val_2.fq.gz
```

### Outputs

```text
data/trimmed/qc/<sample>_val_1_fastqc.zip
data/trimmed/qc/<sample>_val_2_fastqc.zip
```

### Resources

```text
partition: spot-compute
threads:   1
memory:    500 MB
```

### Module

```text
FastQC 0.11.9
```

## `multiqc_trimmed`

### Inputs

All post-trimming FastQC ZIP files.

### Outputs

```text
data/trimmed/qc/multiqc_report_1.html
data/trimmed/qc/multiqc_report_2.html
```

Forward and reverse summaries are generated separately by excluding the opposite mate's FastQC files.

### Resources

```text
partition: spot-compute
threads:   1
memory:    10240 MB
```

### Module

```text
MultiQC 1.12
```

## `dada2_analysis`

The rule delegates execution to:

```text
dada2_analysis.sh
```

This avoids duplicating the container and R Markdown render logic inside the Snakefile.

### Output

```text
results/dada2/dada2_analysis.html
```

### Resources

```text
partition: uoa-compute-priority
threads:   6
```

The memory request follows:

```text
3000 + 50 × N + 2000 × N^0.7 × threads^0.5 MB
```

where `N` is the number of metadata samples.

### Parameters passed to the wrapper

```text
output HTML
author
thread count
trimming-method statement
archived metadata
data source
forward/reverse truncation lengths
forward/reverse truncQ values
forward/reverse maximum expected errors
minimum/maximum amplicon lengths
positive-control sample names
genus/species taxonomy databases
taxonomic levels
R Markdown directory
```

### Downstream R Markdown dependency

```text
dada2_analysis.Rmd
```

The report performs read filtering, error learning, ASV inference, merging, length filtering, chimera removal, tracking, taxonomy assignment, and optional positive-control extraction.

## `diversity_diffabund`

The rule depends on:

```text
results/dada2/dada2_analysis.html
```

and delegates execution to:

```text
diversity_diffabund.sh
```

### Output

```text
results/diversity_diffabund<SUFFIX>/diversity_diffabund.html
```

### Resources

```text
partition: uoa-compute-priority
threads:   1
memory:    16384 MB
```

### Parameters passed to the wrapper

```text
analysis suffix
metadata
primary factor and levels
secondary factor and levels
subject variable
technical-replicate variable
sample exclusions
ASV depth/prevalence thresholds
subject-adjustment threshold
minimum cleaned sample count
top genera
FDR threshold
taxon-filter specification
taxonomic levels
alpha-diversity measures
outlier-display flag
differential-abundance flag
R Markdown directory
```

### Downstream report tree

```text
diversity_diffabund.Rmd
├── rel_abund_plot_child.Rmd
├── alpha_div_plot_child.Rmd
├── beta_div_plot_child.Rmd
├── da_analysis_fcns_child.Rmd
└── direct_contrast_plot_child.Rmd
```

## Principal YAML keys

### Project and metadata

```yaml
project: "PROJECT"
project_dir: "~/PROJECT"
analysis_suffix: ""
sample_metadata_csvfile: "metadata.csv"
```

### FASTQ naming compatibility

The refactored workflow uses FASTQ paths from metadata directly. Historical keys such as:

```yaml
fastq_name_match1: "R"
fastq_name_match2: ""
```

may remain in legacy configuration files but are not required for metadata-driven input discovery.

### Primer removal

```yaml
adapter_r1: "..."
adapter_r2: "..."
primer_r1: "..."
primer_r2: "..."
clip5_r1: -1
clip5_r2: -1
trim_n: "--trim-n"
```

### DADA2

```yaml
data_to_analyse: "trimmed"
read1_trunc_len: 250
read2_trunc_len: 250
trunc_q_read1: 2
trunc_q_read2: 2
max_exp_errors_per_read1: 2
max_exp_errors_per_read2: 2
min_amplicon_length: 250
max_amplicon_length: 500
```

### Taxonomy

```yaml
genus_db: "/path/to/training.fa.gz"
species_db: "/path/to/species.fa.gz"
taxon_levels: "Kingdom,Phylum,Class,Order,Family,Genus,Species"
```

### Experimental design

```yaml
var1: "main_var"
var1_levels:
  - "Control"
  - "Treatment"

var2: "second_var"
var2_levels:
  - "Low"
  - "High"

varsubj: "subject"
varbiolrep: "subject"
```

### Community filtering and modelling

```yaml
sample_remove: []
asv_min_depth: 20
asv_min_frac_samples: 0.5
subj_thresh: 0.25
clean_sample_mincount: 500
top_n_genera: 30
fdr_thresh: 0.25
taxon_filter_string: "Kingdom_IS_Bacteria,Archaea;Phylum_NOT_Cyanobacteria/Chloroplast;Class_NOT_Chloroplast;Family_NOT_Mitochondria"
alpha_div_measures:
  - "Observed"
  - "Shannon"
  - "InvSimpson"
plot_outlier_corr: "false"
do_diff_abund: "true"
```

## Runtime dependencies

```text
Snakemake 7.8.5 legacy environment
Slurm
Python 3
Cutadapt 4.1
FastQC 0.11.9
MultiQC 1.12
Singularity 4.1.0 or corresponding Apptainer executable
R
DADA2
phyloseq
vegan
DESeq2
ANCOM-BC2
Plotly
```

Container and R-library resources:

```text
images/louievdl_rstudio_450l.sif
R4.5s
```

## Running the workflow

### Dry run

```bash
conda activate /uoa/scratch/shared/cgebm/louie_conda_envs/snake

snakemake \
  --dry-run \
  --printshellcmds \
  -s mca_ppln_snake.py \
  --configfile PROJECT.yml
```

### Slurm execution

```bash
snakemake \
  --cluster "sbatch --partition={resources.queue} --cpus-per-task={resources.threads} --mem={resources.mem_mb}" \
  --jobs 6 \
  --printshellcmds \
  --rerun-incomplete \
  -s mca_ppln_snake.py \
  --configfile PROJECT.yml
```

`--jobs 6` limits the number of submitted or running workflow jobs. Adjust this only where appropriate for the cluster and project.

## Restart and rerun behaviour

Snakemake determines whether to rerun a rule from its declared inputs and outputs. However, the DADA2 output path is shared across analysis suffixes:

```text
results/dada2/dada2_analysis.html
```

while downstream community-analysis outputs are suffix-specific:

```text
results/diversity_diffabund<SUFFIX>/
```

When launching several downstream variants:

- preserve the completed DADA2 directory;
- use distinct `analysis_suffix` values;
- inspect the dry-run DAG before submission;
- do not change DADA2 configuration if the existing ASV result is meant to be reused; and
- use `--rerun-incomplete` after interrupted jobs.

The Bash implementation remains more convenient for repeated stage-3 analyses because it explicitly separates the DADA2 and community-analysis launch stages.

## Reproducibility records

Archive:

- the exact YAML configuration;
- sample metadata;
- FASTQ source paths or immutable data references;
- the pipeline Git commit;
- Snakemake and Conda environment versions;
- container and external R-library versions;
- Cutadapt, FastQC and MultiQC versions;
- primer and adaptor sequences;
- SILVA or other taxonomy database releases;
- Slurm submission logs; and
- all manually excluded samples and analysis suffixes.

## Copyright-oriented restructuring

The refactored workflow retains factual and compatibility-critical elements:

- configuration keys;
- output paths;
- standard Snakemake syntax;
- external command names;
- Slurm resource interfaces; and
- previously refactored wrapper/report filenames.

The implementation is independently organised around typed configuration helpers, metadata-driven FASTQ paths, `pathlib` path handling, validated provenance copies, explicit IUPAC reverse complementation, compact active rules, and reuse of the maintained Bash/R Markdown wrappers.
