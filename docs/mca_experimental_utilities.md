# Experimental and Post-hoc MCA Utilities

## Scope

This document describes three optional utilities associated with the microbial-community analysis (MCA) codebase. They are not required by the main Bash or Snakemake pipelines and should be treated as experimental or post-hoc tools rather than production workflow stages.

The utilities are:

1. **Cumulative expected-error prefix trimming**
   - `qual_trim_n_bad_array.sh`
   - `qual_trim_n_bad.pl`
2. **Sliding-window quality trimming**
   - `windowed_trim.pl`
3. **Post-hoc longitudinal alpha-diversity modelling**
   - `post_hoc_diversity_lm_analysis.R`

The first utility consists of a Slurm-array wrapper and its companion Perl program. The other two are standalone scripts.

---

## 1. Cumulative expected-error prefix trimming

### Files

```text
qual_trim_n_bad_array.sh
└── qual_trim_n_bad.pl
```

### Purpose

This experimental utility trims each paired read to the longest 5′ prefix whose cumulative expected error does not exceed a supplied threshold. It then retains the read pair only when the two trimmed read lengths exceed a configured minimum combined length.

The approach is related to DADA2's expected-error filtering, but differs because it creates a variable truncation length for every read rather than applying a fixed `truncLen` to all reads.

### When it may be useful

The utility may be useful for:

- exploratory comparison with fixed-length DADA2 filtering;
- assessing how much usable sequence remains when reads have heterogeneous quality decay;
- examining whether a fixed truncation point is overly conservative for some samples; and
- reproducing analyses performed with an early pipeline prototype.

It is not recommended as the default preprocessing route for paired-end DADA2 analysis because variable read lengths make overlap and merge success less predictable.

### Slurm-array wrapper

`qual_trim_n_bad_array.sh` selects one metadata row using `SLURM_ARRAY_TASK_ID` and invokes `qual_trim_n_bad.pl` for that sample.

#### Usage

```bash
sbatch \
  --array=1-N%20 \
  qual_trim_n_bad_array.sh \
  metadata.csv \
  output_directory \
  expected_error_threshold \
  minimum_combined_length
```

The metadata file must be comma-delimited with a header. The wrapper reads:

```text
column 1  sample identifier
column 2  read-1 FASTQ path
column 3  read-2 FASTQ path
```

The simple shell parser does not support commas embedded inside quoted fields.

#### Wrapper arguments

```text
1  metadata file
2  output directory
3  non-negative cumulative expected-error threshold
4  non-negative minimum combined retained length
```

#### Array indexing

The wrapper uses one-based Slurm array IDs:

```text
array task 1 → first metadata row after the header
array task 2 → second metadata row after the header
```

### Perl trimmer

#### Direct usage

```bash
perl qual_trim_n_bad.pl \
  sample_R1.fastq.gz \
  sample_R2.fastq.gz \
  2 \
  300 \
  trimmed_output
```

#### Arguments

```text
1  compressed read-1 FASTQ
2  compressed read-2 FASTQ
3  expected-error threshold, applied separately to each read
4  minimum combined retained length
5  output directory
```

#### Algorithm

For each base with Phred score `Q`, the error probability is:

```text
p(error) = 10^(-Q/10)
```

For each read, the script proceeds from the 5′ end and retains bases while:

```text
cumulative expected error + next-base error
    <= threshold
```

The read pair is written only if:

```text
retained read-1 length + retained read-2 length
    > minimum combined length
```

The strict `>` comparison is intentional. A pair whose combined retained length equals the threshold is not retained.

#### Outputs

Outputs are uncompressed FASTQ files whose basenames match the inputs with the terminal `.gz` suffix removed.

Example:

```text
sample_R1.fastq.gz → output/sample_R1.fastq
sample_R2.fastq.gz → output/sample_R2.fastq
```

The implementation first writes PID-specific partial files and installs the final outputs only after both input streams have been processed successfully.

#### Validation

The script checks:

- existence of both gzip-compressed FASTQ files;
- complete four-line FASTQ records;
- valid `@` headers and `+` separator lines;
- equal sequence and quality lengths;
- valid Phred+33 quality characters;
- matching paired-read identifiers; and
- equal record counts in the two input files.

#### Completion summary

The program reports:

```text
processed paired records
retained paired records
pair-retention percentage
output paths
mean retained read-1 length
mean retained read-2 length
```

### Methodological limitations

Variable-length trimming can cause:

- variable forward/reverse overlap across pairs;
- unpredictable DADA2 merging efficiency;
- retention of very short prefixes from poor reads;
- interactions between trimming and biological amplicon-length variation; and
- more difficult interpretation of filtering and merging losses.

For production DADA2 analysis, the preferred approach is normally to choose fixed forward and reverse truncation lengths from aggregate quality profiles and then use:

```r
filterAndTrim(
  truncLen = c(forward_length, reverse_length),
  maxEE = c(forward_max_ee, reverse_max_ee),
  truncQ = 2,
  rm.phix = TRUE
)
```

---

## 2. Sliding-window quality trimming

### File

```text
windowed_trim.pl
```

### Purpose

This standalone experimental utility trims each read immediately before the first full sliding window whose mean Phred score falls below a configured threshold. It additionally applies per-read maximum lengths, overall mean-quality criteria and a minimum combined retained length.

It produces variable-length paired reads and a detailed per-pair diagnostic table.

### When it may be useful

The utility may be useful for:

- sensitivity analysis against fixed DADA2 truncation lengths;
- investigating localised quality collapse near read ends;
- quantifying expected errors and worst-base error probabilities per read;
- reproducing experimental moving-window trimming; and
- exploring whether a single fixed truncation point discards many high-quality read prefixes.

It should not normally replace fixed-length DADA2 preprocessing in the production pipeline.

### Usage

```bash
perl windowed_trim.pl \
  MIN_MEAN_QUALITY \
  WINDOW_SIZE \
  WINDOW_MEAN_QUALITY \
  MIN_COMBINED_LENGTH \
  READ1.fastq.gz \
  READ2.fastq.gz \
  READ1_MAX_LENGTH \
  READ2_MAX_LENGTH \
  READ1_OUTPUT.fastq \
  READ2_OUTPUT.fastq \
  NUM_LINES \
  > trimming_statistics.tsv
```

The diagnostic table can be compressed during execution:

```bash
perl windowed_trim.pl ... |
  gzip > trimming_statistics.tsv.gz
```

### Arguments

```text
1   minimum overall mean quality for read 1 and read 2
2   sliding-window size in bases
3   minimum mean quality within a full window
4   minimum combined retained read length
5   compressed read-1 FASTQ
6   compressed read-2 FASTQ
7   maximum read-1 length to evaluate
8   maximum read-2 length to evaluate
9   uncompressed read-1 output
10  uncompressed read-2 output
11  declared FASTQ line count
```

`NUM_LINES` must be a non-negative multiple of four. A value of zero disables the final declared-count comparison while retaining validation of the actual streams.

### Algorithm

For each read:

1. decode Phred+33 quality scores;
2. restrict evaluation to the configured maximum length;
3. maintain an incremental sliding-window quality sum;
4. evaluate the first complete window when exactly `WINDOW_SIZE` bases are available;
5. stop at the first window whose mean quality is below `WINDOW_MEAN_QUALITY`;
6. retain the sequence before that failing endpoint; and
7. calculate overall quality and expected-error diagnostics.

A paired record is written only if:

```text
read-1 mean quality > MIN_MEAN_QUALITY
and
read-2 mean quality > MIN_MEAN_QUALITY
and
read-1 retained length + read-2 retained length
    > MIN_COMBINED_LENGTH
```

The strict `>` comparisons preserve the historical interface.

### Diagnostic output

Standard output is a tab-separated table containing:

```text
read1_mean_quality
read1_retained_length
read1_expected_errors
read1_max_error
read1_max_error_position
read2_mean_quality
read2_retained_length
read2_expected_errors
read2_max_error
read2_max_error_position
read_id
retained
```

The expected-error fields use:

```text
p(error) = 10^(-Q/10)
```

### FASTQ outputs

The two output paths are supplied explicitly. Outputs are uncompressed FASTQ files and are written through PID-specific partial files before being renamed into place.

### Validation

The script checks:

- argument types and ranges;
- both compressed FASTQ inputs;
- complete four-line records;
- valid FASTQ marker lines;
- equal sequence and quality lengths;
- valid Phred+33 characters;
- matching paired-read identifiers;
- equal record counts; and
- agreement with `NUM_LINES`, where nonzero.

### Methodological limitations

The utility still generates variable read lengths. In paired-end amplicon analysis this can make overlap and merging behaviour difficult to predict, especially when biological amplicon lengths also vary.

The current algorithm uses the first failing full window. This is more conventional than searching for the final isolated passing position, but the result remains sensitive to:

- window size;
- mean-quality threshold;
- short local quality troughs;
- chosen maximum lengths; and
- strict pair-retention conditions.

For routine DADA2 processing, aggregate quality profiles plus fixed `truncLen`, `maxEE` and `truncQ` settings remain easier to audit and reproduce.

---

## 3. Post-hoc longitudinal alpha-diversity modelling

### File

```text
post_hoc_diversity_lm_analysis.R
```

### Purpose

This utility performs post-hoc longitudinal modelling of Shannon and Inverse Simpson alpha-diversity measures saved by the MCA diversity analysis.

It is designed for experiments in which multiple observations are available from the same subject and the primary scientific interest is the interaction between:

- a primary experimental factor, `var1`; and
- a second factor or visit variable, `var2`.

The script uses mixed-effects models rather than treating repeated observations from the same subject as independent.

### Required workspace objects

The input `.rda` workspace must contain:

```r
ps2.rich
params
```

The `params` list must provide:

```r
params$var1
params$var2
params$varsubj
params$var1_levels
params$var2_levels
```

`ps2.rich` must contain:

```text
the configured primary-factor column
the configured secondary-factor column
the configured subject column
InvSimpson
Shannon
```

If the workspace also contains `out_path`, it is used as the default output directory.

### Usage

```bash
Rscript post_hoc_diversity_lm_analysis.R \
  results/diversity_diffabund/tmp.rda
```

An explicit output directory may be supplied:

```bash
Rscript post_hoc_diversity_lm_analysis.R \
  results/diversity_diffabund/tmp.rda \
  results/diversity_longitudinal
```

### Packages

```text
ggplot2
dplyr
lme4
lmerTest
emmeans
openxlsx
```

Packages are checked but are not installed during execution.

### Data preparation

The script:

1. loads the workspace into an isolated environment;
2. validates required objects, parameters and columns;
3. applies configured factor orders;
4. treats subject as a factor;
5. creates a plotting-time coordinate from numeric visit labels where possible, otherwise from configured level order; and
6. orders observations by subject and visit.

### Subject-normalised visualisations

For exploratory plotting, it calculates:

```text
InvSimpson_subject_ratio = InvSimpson / subject mean InvSimpson
Shannon_subject_ratio    = Shannon / subject mean Shannon
```

These ratios are used only for plots. The inferential models use the original diversity measures.

### Model

For each measure, the script fits:

```text
measure ~ var1 * var2 + (1 | subject)
```

using:

```r
lmerTest::lmer(..., REML = TRUE)
```

The fitted responses are:

```text
InvSimpson
Shannon
```

`var2` is modelled as a factor, so the analysis does not silently assume a linear visit trend.

### Inference

For each diversity measure, the utility exports:

- a type-III mixed-model ANOVA table;
- estimated marginal means for `var1` at each `var2` level;
- treatment-versus-control contrasts at each `var2` level; and
- Benjamini-Hochberg-adjusted contrast p-values.

The first configured `var1` level is used as the reference/control level.

### Plots

The multi-page PDF contains:

1. raw Inverse Simpson subject trajectories;
2. subject-normalised Inverse Simpson trajectories;
3. Inverse Simpson ratio distributions by group and visit;
4. raw Shannon subject trajectories;
5. subject-normalised Shannon trajectories;
6. Shannon ratio distributions by group and visit; and
7. Shannon ratio versus Inverse Simpson ratio.

### Outputs

```text
6_alpha_diversity_longitudinal_models.pdf
6_alpha_diversity_longitudinal_models.xlsx
6_alpha_diversity_longitudinal_data.tsv
6_alpha_diversity_longitudinal_models.rds
```

The workbook includes sheets such as:

```text
InvSimpson_anova
InvSimpson_emmeans
InvSimpson_contrasts
Shannon_anova
Shannon_emmeans
Shannon_contrasts
```

### Methodological cautions

#### Model assumptions

Shannon and Inverse Simpson measures are bounded and may have skewed or heteroscedastic residuals. Inspect fitted-model diagnostics, for example:

```r
plot(model)
qqnorm(residuals(model))
qqline(residuals(model))
```

Where assumptions are poor, consider transformations, robust mixed models, bootstrap intervals or permutation-based longitudinal methods.

#### Random slopes

The model uses:

```r
(1 | subject)
```

With enough subjects and repeated visits, a random slope may be scientifically appropriate:

```r
(1 + time | subject)
```

However, random-slope models can become singular with limited subjects or visits.

#### Factor versus numeric time

The script models `var2` as a factor. This is appropriate for visit-specific contrasts and does not impose a linear trajectory.

If the scientific question concerns rate of change, create and validate a numeric time variable explicitly rather than using factor codes.

#### Post-hoc analysis

The utility is exploratory/post-hoc. Interpret results in light of the number of measures, model terms and contrasts examined. The exported estimated-marginal-means contrasts use BH adjustment within each contrast family.

---

## Choosing among the utilities

| Utility | Primary purpose | Recommended status |
|---|---|---|
| `qual_trim_n_bad_array.sh` + `qual_trim_n_bad.pl` | Variable prefix trimming by cumulative expected error | Experimental or legacy reproduction |
| `windowed_trim.pl` | Variable trimming at first low-quality sliding window | Experimental sensitivity analysis |
| `post_hoc_diversity_lm_analysis.R` | Repeated-measures modelling of alpha diversity | Optional post-hoc analysis |

## Relationship to the main MCA pipeline

None of these utilities is required by:

```text
mca_ppln.sh
mca_qc_ppln.sh
mca_ppln_snake.py
```

The two trimming utilities were experimental alternatives to the maintained approach of:

1. primer/adaptor removal with Cutadapt;
2. inspection of aggregate read quality;
3. fixed forward and reverse DADA2 truncation lengths; and
4. `filterAndTrim()` filtering using `maxEE`, `truncQ` and `rm.phix`.

The longitudinal modelling script consumes saved output from the diversity-analysis stage and does not modify the main pipeline results.

## Reproducibility guidance

For any use of an experimental trimmer, record:

- input FASTQ checksums;
- exact script commit;
- all thresholds;
- output filenames;
- pair-retention rate;
- retained-length distributions;
- downstream DADA2 merge rate; and
- comparison with the standard fixed-length workflow.

For the longitudinal diversity model, preserve:

- the input workspace;
- factor and subject definitions;
- configured factor-level order;
- model RDS file;
- exported model tables;
- package versions; and
- residual and singular-fit diagnostics.

## Copyright-oriented restructuring

These utilities retain only compatibility-critical interfaces and standard analytical concepts, including expected-error calculations, sliding-window quality means, paired FASTQ processing and mixed-effects modelling.

Their implementations were independently reorganised around explicit command-line contracts, validation, streaming gzip input, atomic output handling, auditable summaries, metadata-driven modelling and removal of project-specific exploratory decisions.
