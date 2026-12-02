## Pipeline Dependency Tree

The current microbial-community analysis workflow begins with `mca_ppln.sh`. It coordinates preprocessing, DADA2 ASV inference, diversity analysis, and differential-abundance analysis through a combination of Slurm-submitted Bash scripts and parameterised R Markdown documents.

```text
mca_ppln.sh
│
├── fqc_trim_fqc.sh
│   ├── FastQC 0.11.9
│   └── Cutadapt 4.1
│
├── mqc.sh
│   └── MultiQC 1.12
│
├── dada2_analysis.sh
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
    └── diversity_diffabund.Rmd
        │
        ├── rel_abund_plot_child.Rmd
        │   ├── interactive relative-abundance plots
        │   └── relative-abundance heatmaps
        │
        ├── alpha_div_plot_child.Rmd
        │   └── alpha-diversity plot panels
        │
        ├── beta_div_plot_child.Rmd
        │   ├── interactive ordination plots
        │   └── static PERMANOVA/adonis summaries
        │
        ├── da_analysis_fcns_child.Rmd
        │   ├── DESeq2 model fitting
        │   ├── ANCOM-BC2 model fitting
        │   ├── prevalence and variance filtering
        │   ├── main-effect and interaction analysis
        │   ├── within-subgroup contrasts
        │   ├── p-value distribution checks
        │   └── differential-abundance plot export
        │
        └── direct_contrast_plot_child.Rmd
            ├── interactive volcano-plot grids
            ├── leading normalised-count plots
            └── taxonomic-level status messages
```

### Execution order

`mca_ppln.sh` submits the main stages to Slurm in the following dependency order:

```text
fqc_trim_fqc.sh
        │
        │ afterok
        ▼
     mqc.sh
        │
        │ afterok
        ▼
dada2_analysis.sh
        │
        │ afterok
        ▼
diversity_diffabund.sh
```

A downstream job is therefore submitted with an `afterok` dependency on the preceding stage. If an upstream job fails, its dependent job will not run.

### Stage 1: trimming and read-quality assessment

`fqc_trim_fqc.sh` is submitted as a Slurm array with one task per sample and a default concurrency limit of 20 tasks.

For each paired sample, it:

1. reads the forward and reverse FASTQ paths from the metadata;
2. runs FastQC on the original reads;
3. either:
   - copies the reads without trimming;
   - hard-clips a configured number of 5′ bases; or
   - uses Cutadapt to remove adapter and primer sequences;
4. validates the resulting compressed FASTQ files; and
5. runs FastQC on the processed reads.

The stage uses:

```text
FastQC 0.11.9
Cutadapt 4.1
```

Its principal outputs are:

```text
results/qc/raw/fwd/
results/qc/raw/rev/
results/qc/trim/fwd/
results/qc/trim/rev/
data/trimmed/
```

### Stage 2: aggregate read-quality reporting

`mqc.sh` runs MultiQC 1.12 after every trimming-array task has completed successfully.

It creates four independent HTML reports:

```text
results/qc/multiqc_raw_fwd.html
results/qc/multiqc_raw_rev.html
results/qc/multiqc_trim_fwd.html
results/qc/multiqc_trim_rev.html
```

These reports permit direct comparison of forward and reverse read quality before and after trimming.

### Stage 3: DADA2 ASV inference

`dada2_analysis.sh` launches `dada2_analysis.Rmd` inside the configured Singularity or Apptainer image.

The R Markdown analysis performs:

1. FASTQ discovery and sample matching;
2. read-quality profile plotting;
3. read filtering and truncation;
4. forward and reverse error-model learning;
5. dereplication;
6. ASV inference;
7. paired-read merging;
8. amplicon-length filtering;
9. consensus chimera removal;
10. read-retention tracking;
11. taxonomy assignment; and
12. optional positive-control extraction.

Important outputs include:

```text
results/dada2/6_seqtab_nochim_raw.rds
results/dada2/6_seqtab_nochim_t.txt
results/dada2/7_tracking_table.tsv
results/dada2/9_asvs.txt
results/dada2/9_taxa.txt
results/dada2/dada2_analysis.html
results/dada2/dada2_analysis.rda
```

The non-chimeric ASV table and taxonomy table form the input to the downstream community analysis.

### Stage 4: community and differential-abundance analysis

`diversity_diffabund.sh` launches `diversity_diffabund.Rmd` after successful completion of the DADA2 stage.

The analysis:

1. loads ASV counts and taxonomy;
2. aligns count-table samples with metadata;
3. creates a `phyloseq` object;
4. evaluates sequencing depth;
5. applies configured sample and taxon exclusions;
6. applies ASV depth and prevalence filters;
7. merges configured technical replicates;
8. produces taxonomic-composition summaries;
9. calculates alpha diversity;
10. calculates beta diversity;
11. performs PERMANOVA with `vegan::adonis2()`;
12. optionally runs differential-abundance models; and
13. writes report, workbook, table, and PDF outputs.

The output directory includes the configured analysis suffix:

```text
results/diversity_diffabund<ANALYSIS_SUFFIX>/
```

This permits several downstream analyses to reuse one completed DADA2 result without rerunning read processing or ASV inference.

### Relative-abundance child

`rel_abund_plot_child.Rmd` displays:

- interactive taxon-composition plots through Plotly; and
- the corresponding static relative-abundance heatmaps.

It uses the relative-abundance plot and heatmap collections constructed by the parent report.

### Alpha-diversity child

`alpha_div_plot_child.Rmd` arranges the plots for each configured alpha-diversity measure, such as:

```text
Observed
Shannon
InvSimpson
```

The child produces labelled multipanel figures and points users to the supplementary PDF and alpha-diversity table.

### Beta-diversity child

`beta_div_plot_child.Rmd` displays:

- interactive ordination figures through Plotly; and
- static PERMANOVA/adonis result summaries.

Its behaviour depends on whether the selected result is a graphical ordination or an adonis summary object.

### Differential-abundance function child

`da_analysis_fcns_child.Rmd` defines the reusable functions used by the parent analysis for differential abundance.

The retained modelling framework includes:

- DESeq2 with `sfType = "poscounts"`;
- Cook’s-distance outlier handling;
- ANCOM-BC2;
- zero-variance taxon removal;
- subject- and sample-prevalence filters;
- main effects;
- interactions;
- subgroup contrasts;
- volcano plots;
- normalised-count plots; and
- p-value distribution diagnostics.

### Direct-contrast plot child

`direct_contrast_plot_child.Rmd` presents the differential-abundance findings separately for each taxonomic level.

It creates:

- four-column interactive volcano-plot grids;
- up to 20 leading count plots;
- references to complete supplementary files; and
- method warnings or failure messages recorded during model fitting.

### External software and runtime resources

The workflow relies on:

```text
Slurm
FastQC 0.11.9
Cutadapt 4.1
MultiQC 1.12
Singularity or Apptainer
R
DADA2
phyloseq
vegan
DESeq2
ANCOM-BC2
Plotly
```

The main and downstream wrappers use the established container image and external R library:

```text
images/louievdl_rstudio_450l.sif
R4.5s
```

### Restart behaviour

The launcher treats the final HTML output of a stage as evidence that the stage is complete:

```text
results/qc/multiqc_trim_rev.html
results/dada2/dada2_analysis.html
results/diversity_diffabund<ANALYSIS_SUFFIX>/diversity_diffabund.html
```

If the relevant output exists, that stage is skipped. Before rerunning after a partial or failed analysis, inspect the Slurm logs and remove or relocate only outputs that are incomplete.
