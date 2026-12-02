# mca_pipeline
Microbial Community Analysis pipeline

This software is a refactored version of a functioning pipeline implemented at the [Centre for Genome-Enabled Biology and Medicine](https://www.abdn.ac.uk/genomics). It has not yet undergone complete testing and validation.

This pipeline uses _dada2_ (Callahan et al., Nature Methods 2016, [PMID: 27214047](https://pubmed.ncbi.nlm.nih.gov/27214047/) ) in R for initial amplicon analysis and  _phyloseq_ (McMurdie and Holmes, PLoS ONE v8:e61217, 2013 [PMID: 23630581](https://pubmed.ncbi.nlm.nih.gov/23630581/) ) and _vegan_ (Oksanen et al., [GitHub](https://github.com/vegandevs/vegan) and [DOI](https://doi.org/10.32614/CRAN.package.vegan) ) for diversity analysis.

Differenial expression analysis is done using  _DESeq2_ (Love et al., Genome Biology v15:550 2014 [PMID: 25516281](https://pubmed.ncbi.nlm.nih.gov/25516281/) ) and _ANCOMBC_ (Lin and Peddada, Nature Methods v21:83-91 2024 [PMID: 38158428](https://pubmed.ncbi.nlm.nih.gov/38158428/) ) packages in R.

# Microbial Community Analysis Pipeline

This repository contains two implementations of an amplicon-based microbial-community analysis workflow:

- a **current Bash pipeline**, launched through `mca_ppln.sh`; and
- a **legacy Snakemake workflow**, retained for reproducing or extending analyses created with the earlier implementation.

For new analyses, use the Bash implementation unless an existing project specifically depends on the Snakemake workflow.

## Workflow overview

Both implementations run the same three broad stages:

1. **Read quality control and primer removal**  
   Raw reads are inspected, and configured adapters and primers are removed. General quality trimming is not performed at this stage because read filtering and truncation are handled by DADA2.

2. **DADA2 amplicon processing**  
   DADA2 filters reads, learns error models, infers amplicon sequence variants (ASVs), merges paired reads where applicable, removes chimeras, and assigns taxonomy using the configured reference databases.

3. **Community analysis**  
   The downstream analysis filters ASVs and samples, calculates alpha and beta diversity, generates taxonomic-composition summaries, and optionally performs differential-abundance analysis.

Each stage depends on successful completion of the preceding stage.

## Choosing an implementation

### Bash pipeline

The Bash workflow uses a shell configuration file whose variables are sourced by:

```bash
mca_ppln.sh
```

This is the preferred implementation for current work. Its downstream-analysis stage is separated cleanly from DADA2 processing. After a successful DADA2 run, several community-analysis variants can therefore be launched from the same ASV outputs, provided that each uses a distinct `ANALYSIS_SUFFIX`.

For example, the same DADA2 result could support separate analyses with:

```bash
ANALYSIS_SUFFIX="_all_samples"
```

and:

```bash
ANALYSIS_SUFFIX="_treatment_subset"
```

Distinct suffixes prevent output collisions and avoid repeating the computationally expensive DADA2 stage.

### Legacy Snakemake workflow

The Snakemake implementation uses a YAML configuration file. Commented examples are available in the repository's Snakemake configuration directory.

This workflow should mainly be used to reproduce earlier analyses. In the legacy dependency graph, changing the analysis suffix can cause Snakemake to rerun the DADA2 stage as well as the downstream community analysis. Consequently, it is not well suited to launching several stage-3 variants concurrently from one completed DADA2 result.

See the legacy rerun instructions for the required directory structure, Snakemake 7.8.5 environment, and Slurm launch command.

## Inputs

Each analysis requires:

1. a pipeline configuration file;
2. sample metadata in CSV or TSV form; and
3. the corresponding FASTQ files.

The configuration format depends on the selected implementation:

| Implementation | Configuration format |
|---|---|
| Bash | Shell assignments, for example `config.sh` |
| Snakemake | YAML, for example `config.yml` |

Use the commented example configurations as templates. Preserve variable names exactly, because the launchers and downstream reports expect those established interfaces.

## Preparing sample metadata

An initial sample sheet can be generated with the `fastq_dir_to_samplesheet.py` helper distributed with nf-core/Nextflow workflows. Review the generated table, add the experimental variables required by the pipeline configuration, and save it as CSV or TSV without changing the sample identifiers.

Spreadsheet software can introduce carriage-return characters (`\r`) or alter identifiers, dates, and numeric-looking labels. Before launching the pipeline:

- confirm that sample IDs still match the FASTQ filename prefixes;
- preserve leading zeros where they are meaningful;
- ensure that factor levels match the configuration exactly;
- remove carriage returns; and
- inspect the final text file rather than relying only on its spreadsheet display.

A safe carriage-return cleanup is:

```bash
tr -d '\r' < metadata.csv > metadata.clean.csv
```

Alternatively, modify the file in place after creating a backup:

```bash
cp metadata.csv metadata.csv.bak
sed -i 's/\r$//' metadata.csv
```

## Recommended project layout

A typical project should keep raw data, configuration, metadata, logs, and outputs separate:

```text
PROJECT/
├── data/
│   ├── sample_R1.fastq.gz
│   ├── sample_R2.fastq.gz
│   └── metadata.csv
├── scripts/
│   └── config.sh
├── run_outputs/
└── results/
```

The legacy Snakemake workflow requires its documented fixed project layout. The Bash workflow is less restrictive, but consistent project organisation improves auditability and rerunning.

## Configuration guidance

The configuration controls, among other settings:

- primer and adapter sequences or fixed 5′ clipping;
- DADA2 truncation lengths and expected-error thresholds;
- minimum and maximum amplicon length;
- SILVA or other taxonomy databases;
- sequential taxon filters;
- primary and secondary experimental factors;
- subject or blocking identifiers;
- technical-replicate merging;
- sample exclusions and positive controls;
- ASV prevalence and depth filters;
- minimum retained sample library size;
- alpha-diversity measures;
- FDR threshold; and
- whether differential-abundance analysis is run.

Do not assume that the Bash and historical YAML examples contain identical active values. In particular, check primer handling, amplicon-length bounds, taxon filters, excluded samples, and experimental factor definitions before reusing a configuration.

## Rerunning downstream analyses

With the Bash implementation, retain the completed DADA2 outputs and change only the downstream-analysis settings that are intended to differ. Assign a unique `ANALYSIS_SUFFIX` to each variant.

Before rerunning any stage:

- move or rename outputs that must be preserved;
- confirm that the new suffix does not identify an existing results directory;
- retain the configuration and metadata used for each run;
- review Slurm logs for incomplete or failed jobs; and
- avoid changing upstream filtering parameters unless DADA2 is intentionally being rerun.

## Reproducibility

For each analysis, preserve:

- the exact configuration file;
- the final metadata file;
- the pipeline revision or Git commit;
- taxonomy database names and releases;
- primer sequences and clipping settings;
- software, Conda environment, module, or container versions;
- Slurm submission logs; and
- a record of manually excluded samples.

Configuration and metadata files should be copied into the results area or otherwise archived with the generated reports.

## Legacy status

The Snakemake implementation remains available for reproducibility, but it should be treated as legacy software. Its dependency structure can rerun DADA2 when only downstream analysis settings have changed. The Bash implementation avoids that coupling and is therefore preferable for iterative community-analysis work.

## Disclaimer of testing and warranty

As mentioned above, the software in this repository has been refactored/reorganised from a functioning pipeline implemented at the [Centre for Genome-Enabled Biology and Medicine](https://www.abdn.ac.uk/genomics) and has not undergone full testing. It is supplied “as is”, without representations or warranties of any kind, whether express or implied.

In particular, no assurance is provided that the software:

* reproduces the outputs of an earlier implementation;
* functions correctly in a particular HPC, container, Conda, R, Python, Perl, Slurm, Snakemake, Singularity, or Apptainer environment;
* is compatible with current versions of its dependencies;
* handles every valid or malformed input correctly;
* implements every statistical or bioinformatic procedure appropriately for a particular dataset; or
* is suitable for clinical, diagnostic, regulatory, publication, or production use.

Any syntax checks, parsing checks, or limited structural inspections reported during refactoring should not be interpreted as evidence that the full workflow has been tested.

Users are responsible for reviewing and validating the software, its parameters, intermediate files, results, and scientific assumptions before relying on its outputs. To the fullest extent permitted by applicable law, the authors and contributors accept no liability for loss, damage, erroneous results, data loss, interrupted analysis, or other consequences arising from use of the software.

