# Microbial-community pipeline example configuration (Bash format)
#
# This file is sourced by the Bash launcher. Keep assignments as plain shell
# variables. Unless otherwise stated, paths may be absolute, relative to the
# launch directory, or begin with ~. Active values match the supplied example.

# --- Project and provenance ---------------------------------------------------
PROJECT_DIR="~/PROJECTNAME_bash_cln" # Project root; data/ and results/ are created below it. data/ will contain trimmed/, which will contain adapter-trimmed reads. results/ will contain tagged copies of metadata and config file as well as dada2/ and diversity_diffabund{tag}/ subdirs. Tilde ok.
PROJECT="PROJECTNAME" # Display name used in generated HTML reports.
ANALYSIS_SUFFIX="_test" # Tag added to copied metadata/config files and analysis result directories; may be empty string.
METADATA_PATH="~/metadata.csv" # CSV or TSV sample metadata.

# --- Primer and adapter removal ----------------------------------------------
# Non-negative CLIP5 values hard-clip that many bases from each 5' end and take
# precedence over ADAPTER_*, PRIMER_* and TRIM_N. Set both to -1 to use
# Cutadapt sequence matching instead.
CLIP5_R1=20 # V1V2 primer sizes, if doing hard-clipping of primers
CLIP5_R2=18
#CLIP5_R1=17 # V3V4 primer size
#CLIP5_R2=21
#CLIP5_R1=15 # archaea primer size
#CLIP5_R2=20
#CLIP5_R1=22 # fungal ITS primer size
#CLIP5_R2=20

# Nextera transposase adapter sequences
ADAPTER_R1="TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG"
ADAPTER_R2="GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG"

# V1-V2 primers
PRIMER_R1="AGMGTTYGATYMTGGCTCAG"
PRIMER_R2="GCTGCCTCCCGTAGGAGT"
# V3V4 primers
#PRIMER_R1="CCTACGGGNGGCWGCAG"
#PRIMER_R2="GACTACHVGGGTATCTAATCC"
# V4 primers, same as R1 primer for archaea
#PRIMER_R1="CAGCMGCCGCGGTAA"
#PRIMER_R2="GACTACHVGGGTATCTAATCC" # same as V3V4 primer_r2
# primers for archaea, note in second nested round of PCR, same adapter_r1,2 as above are used
#PRIMER_R1="CAGCMGCCGCGGTAA"
#PRIMER_R2="GGACTACVSGGGTATCTAAT"
# fungal ITS primers
#PRIMER_R1="CTTGGTCATTTAGAGGAAGTAA"
#PRIMER_R2="GCTGCGTTCTTCATCGATGC"
TRIM_N="--trim-n" # Either --trim-n or an empty string. Removes N from either end of reads.

# --- DADA2 filtering ----------------------------------------------------------
DATA_TO_ANALYSE="trimmed" # One of raw, pretrimmed, trimmed, or none (QC only).
READ1_TRUNC_LEN=250 # length at which ave Q drops below 30, set R1 and R2 separately
READ2_TRUNC_LEN=250
MAX_EXP_ERRORS_PER_READ1=2 # default Inf
MAX_EXP_ERRORS_PER_READ2=2
MIN_AMPLICON_LENGTH=0 # default 0-600, only set this if necessary after one round with no filtering
MAX_AMPLICON_LENGTH=600
TRUNC_Q_READ1=2 # rarely used: clip at first occurrence of this quality (default 2)
TRUNC_Q_READ2=2

# --- Taxonomic assignment ----------------------------------------------------
# Active database: SILVA release 138 for bacterial/archaeal 16S data.
GENUS_DB="/silva_db/silva_nr_v138_train_set.fa.gz"
SPECIES_DB="/silva_db/silva_species_assignment_v138.fa.gz"
TAXON_LEVELS="Kingdom,Phylum,Class,Order,Family,Genus,Species"

#GENUS_DB="/pr2_euk_db/pr2_version_5.0.0_SSU_dada2.fasta.gz" # v5.0.0 updated to 20230515, has Diversispora(ceae)
#SPECIES_DB=""
#TAXON_LEVELS="Domain,Supergroup,Division,Subdivision,Class,Order,Family,Genus,Species"
# from online post by PR2, see https://pr2-database.org/documentation/pr2-taxonomy-9-levels/
# ascertained for fungi from searches of individual taxa names, TAXON_LEVELS="Superkingdom,Clade1,Clade2,Kingdom,Phylum,Subphylum,Class,Genus,Species"

# for fungal ITS sequences
#GENUS_DB="/unite_fungi_db/unite_04.04.2024_dev_dada2.fasta.gz"
#SPECIES_DB=""
#TAXON_LEVELS="Kingdom,Phylum,Class,Order,Family,Genus,Species"

# for eukaryote 12s mitochondrial DNA
#GENUS_DB="/midori_euk_db/MIDORI2_UNIQ_NUC_GB268_srRNA_DADA2.fasta.gz"
#SPECIES_DB=""
#TAXON_LEVELS="Kingdom,Phylum,Class,Order,Family,Genus,Species"

# Taxon criteria are applied from left to right. Separate criteria with ';',
# ranks and actions with _IS_ or _NOT_, and multiple accepted taxa with ','.
TAXON_FILTER_STRING="Kingdom_IS_Bacteria,Archaea;Phylum_NOT_Cyanobacteria/Chloroplast;Class_NOT_Chloroplast;Family_NOT_Mitochondria"

# --- Experimental design -----------------------------------------------------
# Syntax: metadata_column:reference_level,comparison_level,...
VAR1="main_var:Control,Test"
VAR2="other_var:low,high" # Use an empty string when no second variable is fitted. Do not use plain colon.
# if VAR2 != "", all levels must be present more than once
VARSUBJ="subject" # Subject identifier; include if subjects are to be fitted in the alpha diversity and DA analyses, regressed out of corrected counts, and plotted in different colours. empty means samples are independent. do not include levels here.
SUBJ_THRESH=0.25 # Minimum fraction of subjects spanning all main-variable levels before subject is fitted. if VARSUBJ is "", SUBJ_THRESH will have no effect.
VARBIOLREP="subject" # Samples sharing this value are technical replicates and are merged; empty disables merging.

# Comma-separated sample identifiers to exclude. These correspond to the first
# metadata column and the sample-name prefix in the FASTQ filenames.
SAMPLE_REMOVE="H2O-16S,MSC1003-16S"
POS_CONTROL_NAME="" # At most one bacterial Zymo/ATCC 16S mock-community sample; otherwise empty.

# --- Diversity and differential abundance -----------------------------------
ALPHA_DIV_MEASURES="Observed,Shannon,InvSimpson" # Passed to phyloseq::estimate_richness(). Observed: a straightforward count of taxa with 1+ counts. Shannon: same as entropy, maximised when all taxa in a sample have equal counts. InvSimpson: an estimate of how many main, equally-abundant taxa are in a sample
ASV_MIN_DEPTH=20 # Minimum ASV count/depth criterion used by the downstream filter.
ASV_MIN_FRAC_SAMPLES=0.5 # Minimum fraction of retained samples in which an ASV must satisfy the depth criterion.
CLEAN_SAMPLE_MINCOUNT=500 # Minimum post-filter library size for retaining a sample.
TOP_N_GENERA=30 # Number of leading genera shown in composition summaries.
FDR_THRESH=0.25
PLOT_OUTLIER_CORR="false" # true also plots counts before DESeq2 outlier replacement/correction.
DO_DIFF_ABUND="true" # false stops after beta-diversity analysis.
