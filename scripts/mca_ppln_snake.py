"""Legacy Snakemake implementation of the microbial-community pipeline.

This Snakefile preserves the YAML configuration interface and output layout of
snake_16s.py while delegating the analysis stages to the maintained Bash/Rmd
wrappers used by the current pipeline.
"""

from pathlib import Path
import csv
import os
import re
import shutil
import subprocess

CALLING_DIR = Path.cwd().resolve()
SCRIPT_DIR = Path(workflow.snakefile).resolve().parent


def expand_path(value, base=CALLING_DIR):
    p = Path(os.path.expanduser(str(value)))
    return (p if p.is_absolute() else base / p).resolve()


def require_config(name, default=None):
    if name in config:
        return config[name]
    if default is not None:
        return default
    raise ValueError(f"Missing required configuration key: {name}")


def as_bool_string(value, name):
    text = str(value).lower()
    if text not in {"true", "false"}:
        raise ValueError(f"{name} must be true or false, received {value!r}")
    return text


def csv_text(values):
    if values is None:
        return ""
    if isinstance(values, str):
        return values
    return ",".join(str(value) for value in values)


def factor_spec(name, levels):
    if not name:
        return ""
    if not levels or len(levels) < 2:
        raise ValueError(f"Factor {name!r} requires at least two levels")
    return f"{name}:{csv_text(levels)}"


project_name = require_config("project")
project_dir = expand_path(config.get("project_dir", f"../projects/{project_name}"))
analysis_suffix = str(config.get("analysis_suffix", ""))
data_dir = project_dir / "data"
results_dir = project_dir / "results"
trimmed_dir = data_dir / "trimmed"
qc_dir = results_dir / "qc"
dada2_dir = results_dir / "dada2"
diversity_dir = results_dir / f"diversity_diffabund{analysis_suffix}"
for directory in (data_dir, results_dir, trimmed_dir, qc_dir, dada2_dir, diversity_dir):
    directory.mkdir(parents=True, exist_ok=True)

metadata_setting = config.get("sample_metadata_csvfile", config.get("sample_metadata_tsvfile"))
if not metadata_setting:
    raise ValueError("Set sample_metadata_csvfile (or legacy sample_metadata_tsvfile)")
metadata_path = expand_path(
    data_dir / metadata_setting if "project_dir" not in config else metadata_setting
)
if not metadata_path.is_file():
    raise FileNotFoundError(f"Metadata file not found: {metadata_path}")

# Archive exact inputs used for this analysis.
config_sources = list(getattr(workflow, "configfiles", []))
if config_sources:
    config_source = Path(config_sources[-1]).resolve()
    suffix = config_source.suffix or ".yml"
    shutil.copy2(
        config_source,
        results_dir / f"{config_source.stem}{analysis_suffix}{suffix}",
    )
metadata_suffix = metadata_path.suffix or ".csv"
metadata_archive = results_dir / f"{metadata_path.stem}{analysis_suffix}{metadata_suffix}"
if metadata_path.resolve() != metadata_archive.resolve():
    shutil.copy2(metadata_path, metadata_archive)

with metadata_path.open(newline="", encoding="utf-8-sig") as handle:
    dialect = csv.Sniffer().sniff(handle.read(4096), delimiters=",\t")
    handle.seek(0)
    rows = list(csv.DictReader(handle, dialect=dialect))
if not rows:
    raise ValueError(f"Metadata contains no sample rows: {metadata_path}")
required_metadata = {"sample", "fastq_1", "fastq_2"}
missing_metadata = required_metadata.difference(rows[0])
if missing_metadata:
    raise ValueError(f"Metadata missing columns: {', '.join(sorted(missing_metadata))}")
if len({row["sample"] for row in rows}) != len(rows):
    raise ValueError("Metadata sample identifiers must be unique")

samples = [row["sample"] for row in rows]
raw_r1 = {row["sample"]: str(expand_path(row["fastq_1"])) for row in rows}
raw_r2 = {row["sample"]: str(expand_path(row["fastq_2"])) for row in rows}
for sample in samples:
    for path in (raw_r1[sample], raw_r2[sample]):
        if not Path(path).is_file():
            raise FileNotFoundError(f"FASTQ not found for {sample}: {path}")


def trimmed_name(path, mate):
    name = Path(path).name
    name = re.sub(r"\.(fastq|fq)\.gz$", "", name, flags=re.I)
    name = re.sub(r"_(R?[12])(?:_001)?$", "", name)
    return str(trimmed_dir / f"{name}_val_{mate}.fq.gz")


trim_r1 = {sample: str(trimmed_dir / f"{sample}_val_1.fq.gz") for sample in samples}
trim_r2 = {sample: str(trimmed_dir / f"{sample}_val_2.fq.gz") for sample in samples}

adapter_r1 = str(config.get("adapter_r1", ""))
adapter_r2 = str(config.get("adapter_r2", ""))
primer_r1 = str(config.get("primer_r1", ""))
primer_r2 = str(config.get("primer_r2", ""))
clip5_r1 = int(config.get("clip5_r1", -1))
clip5_r2 = int(config.get("clip5_r2", -1))
trim_n = str(config.get("trim_n", ""))

_iupac = str.maketrans(
    "ACGTRYSWKMBDHVNacgtryswkmbdhvn",
    "TGCAYRSWMKVHDBNtgcayrswmkvhdbn",
)


def reverse_complement(sequence):
    return sequence.translate(_iupac)[::-1]


r1_5p = adapter_r1 + primer_r1
r2_5p = adapter_r2 + primer_r2
r1_3p = reverse_complement(r2_5p)
r2_3p = reverse_complement(r1_5p)
data_to_analyse = str(require_config("data_to_analyse"))
if data_to_analyse not in {"raw", "pretrimmed", "trimmed", "none"}:
    raise ValueError("data_to_analyse must be raw, pretrimmed, trimmed, or none")

# Current maintained wrappers and reports.
dada2_wrapper = SCRIPT_DIR / "dada2_analysis.sh"
diversity_wrapper = SCRIPT_DIR / "diversity_diffabund.sh"
for helper in (dada2_wrapper, diversity_wrapper):
    if not helper.is_file():
        raise FileNotFoundError(f"Required helper not found: {helper}")


def author_details():
    try:
        gecos = subprocess.run(
            ["getent", "passwd", os.environ.get("USER", "")],
            check=True,
            capture_output=True,
            text=True,
        ).stdout.split(":")[4]
        pieces = re.split(r"[, ]+", gecos.strip())
        return gecos if not pieces else gecos
    except Exception:
        return os.environ.get("USER", "Unknown user")


def trim_statement():
    if data_to_analyse != "trimmed":
        return ""
    if clip5_r1 == 0:
        return "No primer trimming was done.<br><br>"
    if clip5_r1 > 0:
        return (
            f"Cutadapt hard-trimmed read 1 and read 2 by {clip5_r1} and "
            f"{clip5_r2} bases from their 5-prime ends.<br><br>"
        )
    text = "Cutadapt removed configured adapter sequences"
    if primer_r1 and primer_r2:
        text += f" and primers (read 1: {primer_r1}; read 2: {primer_r2})"
    if trim_n:
        text += " and terminal ambiguous bases"
    return text + ".<br><br>"


AUTHOR = author_details()
DADA_THREADS = 6
DADA_MEMORY = int(3000 + 50 * len(samples) + 2000 * len(samples) ** 0.7 * DADA_THREADS ** 0.5)

raw_fastqc_r1 = [str(qc_dir / "raw" / "fwd" / f"{Path(raw_r1[s]).name.removesuffix('.gz').removesuffix('.fastq')}_fastqc.zip") for s in samples]
raw_fastqc_r2 = [str(qc_dir / "raw" / "rev" / f"{Path(raw_r2[s]).name.removesuffix('.gz').removesuffix('.fastq')}_fastqc.zip") for s in samples]
trim_fastqc_r1 = [str(trimmed_dir / "qc" / f"{Path(trim_r1[s]).name.removesuffix('.fq.gz')}_fastqc.zip") for s in samples]
trim_fastqc_r2 = [str(trimmed_dir / "qc" / f"{Path(trim_r2[s]).name.removesuffix('.fq.gz')}_fastqc.zip") for s in samples]

final_targets = []
if data_to_analyse == "trimmed":
    final_targets += list(trim_r1.values()) + list(trim_r2.values())
    final_targets += trim_fastqc_r1 + trim_fastqc_r2
    final_targets += [
        str(trimmed_dir / "qc" / "multiqc_report_1.html"),
        str(trimmed_dir / "qc" / "multiqc_report_2.html"),
    ]
if data_to_analyse != "none":
    final_targets += [
        str(dada2_dir / "dada2_analysis.html"),
        str(diversity_dir / "diversity_diffabund.html"),
    ]


rule all:
    input:
        final_targets


rule trim_reads:
    input:
        r1=lambda wildcards: raw_r1[wildcards.sample],
        r2=lambda wildcards: raw_r2[wildcards.sample]
    output:
        r1=str(trimmed_dir / "{sample}_val_1.fq.gz"),
        r2=str(trimmed_dir / "{sample}_val_2.fq.gz"),
        report=str(trimmed_dir / "{sample}.trimming_report.txt")
    resources:
        queue="spot-compute",
        threads=1,
        mem_mb=8192
    params:
        clip1=clip5_r1,
        clip2=clip5_r2,
        trim_n=trim_n,
        r1_5=r1_5p,
        r1_3=r1_3p,
        r2_5=r2_5p,
        r2_3=r2_3p
    run:
        Path(output.r1).parent.mkdir(parents=True, exist_ok=True)
        if params.clip1 == 0:
            shutil.copy2(input.r1, output.r1)
            shutil.copy2(input.r2, output.r2)
            Path(output.report).write_text("No trimming was requested.\n")
        else:
            arguments = ["cutadapt", "--minimum-length", "20"]
            if params.clip1 < 0:
                arguments += ["--times", "2", "-q", "0"]
                if params.trim_n:
                    arguments.append(params.trim_n)
                for option, value in (("-g", params.r1_5), ("-a", params.r1_3), ("-G", params.r2_5), ("-A", params.r2_3)):
                    if value:
                        arguments += [option, value]
            else:
                arguments += ["-u", str(params.clip1), "-U", str(params.clip2)]
            arguments += ["-o", output.r1, "-p", output.r2, input.r1, input.r2]
            with open(output.report, "w") as report:
                subprocess.run(arguments, check=True, stdout=report)


rule fastqc_trimmed:
    input:
        r1=lambda wildcards: trim_r1[wildcards.sample],
        r2=lambda wildcards: trim_r2[wildcards.sample]
    output:
        r1=str(trimmed_dir / "qc" / "{sample}_val_1_fastqc.zip"),
        r2=str(trimmed_dir / "qc" / "{sample}_val_2_fastqc.zip")
    resources:
        queue="spot-compute",
        threads=1,
        mem_mb=500
    shell:
        """
        module load fastqc/0.11.9
        mkdir -p $(dirname {output.r1})
        fastqc --outdir $(dirname {output.r1}) {input.r1:q}
        fastqc --outdir $(dirname {output.r2}) {input.r2:q}
        """


rule multiqc_trimmed:
    input:
        r1=trim_fastqc_r1,
        r2=trim_fastqc_r2
    output:
        r1=str(trimmed_dir / "qc" / "multiqc_report_1.html"),
        r2=str(trimmed_dir / "qc" / "multiqc_report_2.html")
    resources:
        queue="spot-compute",
        threads=1,
        mem_mb=10240
    shell:
        """
        module load multiqc/1.12
        export LC_ALL=en_US.utf8
        multiqc $(dirname {output.r1:q}) --filename {output.r1:q} --force --ignore '*_val_2_fastqc.zip'
        multiqc $(dirname {output.r2:q}) --filename {output.r2:q} --force --ignore '*_val_1_fastqc.zip'
        """


rule dada2_analysis:
    input:
        lambda wildcards: (
            list(trim_r1.values()) + list(trim_r2.values())
            if data_to_analyse == "trimmed"
            else []
        )
    output:
        str(dada2_dir / "dada2_analysis.html")
    resources:
        queue="uoa-compute-priority",
        threads=DADA_THREADS,
        mem_mb=DADA_MEMORY
    params:
        wrapper=str(dada2_wrapper),
        author=AUTHOR,
        trim_text=trim_statement(),
        metadata=str(metadata_archive),
        data_mode=data_to_analyse,
        trunc1=int(require_config("read1_trunc_len")),
        trunc2=int(require_config("read2_trunc_len")),
        truncq1=int(require_config("trunc_q_read1")),
        truncq2=int(require_config("trunc_q_read2")),
        maxee1=float(require_config("max_exp_errors_per_read1")),
        maxee2=float(require_config("max_exp_errors_per_read2")),
        minlen=int(require_config("min_amplicon_length")),
        maxlen=int(require_config("max_amplicon_length")),
        positive=csv_text(config.get("pos_control_names", [])),
        genus=str(config.get("genus_db", "/uoa/scratch/shared/cgebm/silva_db/silva_nr_v138_train_set.fa.gz")),
        species=str(config.get("species_db", "/uoa/scratch/shared/cgebm/silva_db/silva_species_assignment_v138.fa.gz")),
        levels=str(config.get("taxon_levels", "Kingdom,Phylum,Class,Order,Family,Genus,Species")),
        rmd_dir=str(SCRIPT_DIR)
    shell:
        """
        {params.wrapper:q} {output:q} {params.author:q} {resources.threads} \
          {params.trim_text:q} {params.metadata:q} {params.data_mode:q} \
          {params.trunc1} {params.trunc2} {params.truncq1} {params.truncq2} \
          {params.maxee1} {params.maxee2} {params.minlen} {params.maxlen} \
          {params.positive:q} {params.genus:q} {params.species:q} \
          {params.levels:q} {params.rmd_dir:q}
        """


rule diversity_diffabund:
    input:
        str(dada2_dir / "dada2_analysis.html")
    output:
        str(diversity_dir / "diversity_diffabund.html")
    resources:
        queue="uoa-compute-priority",
        threads=1,
        mem_mb=16384
    params:
        wrapper=str(diversity_wrapper),
        author=AUTHOR,
        suffix=analysis_suffix,
        metadata=str(metadata_archive),
        var1=factor_spec(require_config("var1"), require_config("var1_levels")),
        var2=factor_spec(str(config.get("var2", "")), config.get("var2_levels", [])),
        subject=str(config.get("varsubj", "")),
        biolrep=str(config.get("varbiolrep", "")),
        remove=csv_text(config.get("sample_remove", [])),
        min_depth=float(require_config("asv_min_depth")),
        min_fraction=float(require_config("asv_min_frac_samples")),
        subject_threshold=float(config.get("subj_thresh", 0.8)),
        min_sample=float(require_config("clean_sample_mincount")),
        top_genera=int(require_config("top_n_genera")),
        fdr=float(require_config("fdr_thresh")),
        filters=str(config.get("taxon_filter_string", "Kingdom_IS_Bacteria,Archaea;Phylum_NOT_Cyanobacteria/Chloroplast;Class_NOT_Chloroplast;Family_NOT_Mitochondria")),
        levels=str(config.get("taxon_levels", "Kingdom,Phylum,Class,Order,Family,Genus,Species")),
        alpha=csv_text(config.get("alpha_div_measures", ["Observed", "Shannon", "InvSimpson"])),
        outlier=as_bool_string(config.get("plot_outlier_corr", "false"), "plot_outlier_corr"),
        differential=as_bool_string(config.get("do_diff_abund", "true"), "do_diff_abund"),
        rmd_dir=str(SCRIPT_DIR)
    shell:
        """
        {params.wrapper:q} {output:q} {params.author:q} {resources.threads} \
          {params.suffix:q} {params.metadata:q} {params.var1:q} {params.var2:q} \
          {params.subject:q} {params.biolrep:q} {params.remove:q} \
          {params.min_depth} {params.min_fraction} {params.subject_threshold} \
          {params.min_sample} {params.top_genera} {params.fdr} \
          {params.filters:q} {params.levels:q} {params.alpha:q} \
          {params.outlier:q} {params.differential:q} {params.rmd_dir:q}
        """
