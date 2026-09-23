#Snakefile for STAR RNA-seq pipeline
#CCR-SF IFX
#2020/07/23 schaughencypm: Version 2. See previous version for previous notes. Cleaned up the snakefile. Updated Kraken to Kraken2.
#2020/08/07 schaughencypm: Added strandedness to RSEM rules.
#2020/08/14 shent2: disabled scpbiowulf and stopped generating tarfiles
#2020/08/17 chenv3: added laneBarcode to the copy script
#2020/08/26 shent2: modified to keep sample.bam.sorted.markdup.bam for data delivery
#2020/09/10 shent2: modified the way to retrive the NAS ID in the project name. The NAS ID will be CS000000 if it's not included in the project name.
#2021/03/24 shent2: added rules to genreate MultiQC reports including/excluding the Kraken module
#2021/04/13 shent2: modified the name of the csafe log file
#2021/05/20 shent2: 1. add projectName_flowcell_multiqc_kraken.html, RunParameters.xml and RunInfo.xml to the copy rule
#                   2. raise an exception when RunParameters.xml and RunInfo.xml don't exist
#2021/08/26 shent2: assgined the project name in rule wreport so that the NAS ID is parsed from the current project name instead of the one on LIMS
#2022/10/14 shent2: copied Sample_{sample}/{sample}_rsem.isoforms.results and Sample_{sample}/{sample}_rsem.plots.pdf to the RSEM folder for data delivery
#06/08/2023 birajs2: Modified the pipeline from is2 to Qmulo storage area
#03/27/2025 buttyn: Added a new rule bamtobigwig using deeptools to create bigwig coverage files.
#09/23/2026 chenv3: Added configurable R2 UMI extraction, optional UMI-derived
#                   R1 read-through trimming, paired UMI-tools deduplication,
#                   and final STAR realignment of deduplicated read pairs.

shell.executable("/bin/bash")
shell.prefix("source /etc/profile.d/modules.sh; ")

import config
import program
import reference
from snakemake.utils import R
import glob
import json
import os, re, shlex, sys
from os import listdir
from os.path import isfile, isdir, join
import os.path as path
from xml.dom import minidom

pipeline_root = os.path.dirname(os.path.abspath(workflow.snakefile))
analysis = os.path.abspath(config.analysis.rstrip("/"))
unaligned = config.unaligned.rstrip("/")
copydir = "/mnt/ccrsf-ifx/Report_archive/report_archive_illumina"
makefilebase = analysis + "/fastq/"
project_name = os.path.basename(analysis)
searchterms = project_name.split("_")
date = searchterms[-1]
pi_name = searchterms[0]
csas = '00000'
for searchterm in searchterms:
    if searchterm.startswith("CS0"):
        csas = searchterm[-5:]

unalignedfolder = "/" + "/".join(unaligned.split("/")[1:len(unaligned.split("/")) - 1])
one_up = path.abspath(path.join(analysis, "../"))
include: program.runParametersImport
run_name = analysis.split('/')[-2]
flowcell = getattr(config, "flowcell", "").strip() or run_name[-9:]
xmlRunParametersPath = "Unknown"
xmlRunInfoPath = "Unknown"
if getattr(config, "enable_delivery", False):
    try:
        (RTAVersion, flowcell, workFlowType, flowcellMode, chemistry, chemistryVersion, xmlRunParametersPath, xmlRunInfoPath) = runParametersXmlPath(run_name)
    except IOError as error:
        sys.stdout.write("\n\n\nExecution failed: " + str(error) +"\n")
        sys.stdout.write("No RunParameters.xml and RunInfo.xml will be archived and the flowcell ID is generated from the analysis folder\n\n\n")
    except Exception as error:
        sys.stdout.write("Unexpected error:" + str(error) +"\n")
report_result = one_up + "/" + project_name + "_" + flowcell + ".xlsx"
wreport_result = one_up + "/" + project_name + "_" + flowcell + ".docx"
copy_result = one_up + "/" + project_name + "_" + flowcell + "_copy.txt"
bamTarFile = one_up + "/" + project_name + "_" + flowcell + ".analysis.tar"
fastqTarFile = one_up + "/" + project_name + "_" + flowcell + ".fastq.tar"

forcestrand = getattr(config, "forcestrand", "")

if config.paired != "2":
    raise ValueError("RNASeq-UMI-pipeline currently supports paired-end data only (config.paired must be '2')")
if not getattr(config, "umi_layout_confirmed", False):
    raise ValueError(
        "UMI layout is not confirmed. Review the library chemistry, then set "
        "config.umi_layout_confirmed=True (or RNASEQ_UMI_LAYOUT_CONFIRMED=true)."
    )
if getattr(config, "umi_source_read", "") != "R2":
    raise ValueError("This release supports an inline UMI at the 5-prime end of R2 only")
if getattr(config, "umi_extract_method", "") != "string":
    raise ValueError("This release requires config.umi_extract_method='string'")
if len(config.umi_bc_pattern2) != config.umi_full_length or set(config.umi_bc_pattern2) != {"N"}:
    raise ValueError("umi_bc_pattern2 must contain exactly umi_full_length N characters")
if not 0 < config.umi_dedup_length <= config.umi_full_length:
    raise ValueError("umi_dedup_length must be between 1 and umi_full_length")
if len(config.umi_separator) != 1:
    raise ValueError("umi_separator must be one character")
if config.umi_min_length <= 0:
    raise ValueError("umi_min_length must be positive")
if not 0 < config.umi_readthrough_min_overlap <= config.umi_full_length:
    raise ValueError("umi_readthrough_min_overlap must be between 1 and umi_full_length")
if not 0 <= config.umi_readthrough_error_rate <= 1:
    raise ValueError("umi_readthrough_error_rate must be between 0 and 1")
motif_end = config.umi_expected_motif_start - 1 + len(config.umi_expected_motif)
if config.umi_expected_motif and (
    config.umi_expected_motif_start < 1 or motif_end > config.umi_full_length
):
    raise ValueError("Expected UMI motif coordinates fall outside the full extracted tag")

umi_prepare_script = os.path.join(pipeline_root, "scripts", "trim_umi_readthrough.py")
if not os.path.isfile(umi_prepare_script):
    raise ValueError("Missing UMI preparation helper: " + umi_prepare_script)
missing_umi_programs = [
    executable for executable in (program.umi_tools, program.umi_python)
    if not os.path.isfile(executable) or not os.access(executable, os.X_OK)
]
if missing_umi_programs:
    raise ValueError(
        "Missing executable(s) from the pinned UMI environment: "
        + ", ".join(missing_umi_programs)
    )

umi_readthrough_option = "--trim-readthrough" if config.umi_trim_readthrough else ""
umi_spliced_option = "--spliced-is-unique" if config.umi_spliced_is_unique else ""
umi_dedup_options = " ".join([
    "--paired",
    "--extract-umi-method=read_id",
    "--umi-separator=" + shlex.quote(config.umi_separator),
    "--method=" + shlex.quote(config.umi_dedup_method),
    "--edit-distance-threshold=" + str(config.umi_edit_distance_threshold),
    umi_spliced_option,
    "--multimapping-detection-method=" + shlex.quote(config.umi_multimapping_detection_method),
    "--random-seed=" + str(config.umi_random_seed),
    "--unmapped-reads=" + shlex.quote(config.umi_unmapped_reads),
    "--chimeric-pairs=" + shlex.quote(config.umi_chimeric_pairs),
    "--unpaired-reads=" + shlex.quote(config.umi_unpaired_reads),
])

#archtar = "/is2/projects/CCR-SF/archive/illumina/" + run_name + "_" + project_name + ".tar.gz"
metalog = one_up + "/csafe_" + project_name + ".log"
scperr = one_up + "/" + project_name + "_scp.err"
log2 = one_up + "/csafe_" + project_name + "_2.log"

raw_r1_files = glob.glob(makefilebase + "*_R1_001.fastq.gz")
sample_fastqs = {}
for r1_file in sorted(raw_r1_files):
    basename = os.path.basename(r1_file)
    input_prefix = basename.rsplit("_R1_001.fastq.gz", 1)[0]
    sample = input_prefix[len("Sample_"):] if input_prefix.startswith("Sample_") else input_prefix
    r2_file = os.path.join(os.path.dirname(r1_file), input_prefix + "_R2_001.fastq.gz")
    if sample in sample_fastqs:
        raise ValueError("Duplicate FASTQ basename after Sample_ normalization: " + sample)
    sample_fastqs[sample] = {"R1": r1_file, "R2": r2_file}
samples = sorted(sample_fastqs)
if not sample_fastqs:
    raise ValueError("No *_R1_001.fastq.gz inputs were found under " + makefilebase)
missing_r2 = [sample for sample in samples if not os.path.isfile(sample_fastqs[sample]["R2"])]
if missing_r2:
    raise ValueError("Missing R2 FASTQ for samples: " + ", ".join(missing_r2))
empty_fastqs = [
    fastq
    for sample in samples
    for fastq in (sample_fastqs[sample]["R1"], sample_fastqs[sample]["R2"])
    if not os.path.isfile(fastq) or os.path.getsize(fastq) == 0
]
if empty_fastqs:
    raise ValueError("Missing or empty FASTQ input(s): " + ", ".join(empty_fastqs))
raw_r1_inputs = [sample_fastqs[sample]["R1"] for sample in samples]

def sample_r1(wildcards):
    return sample_fastqs[wildcards.sample]["R1"]

def sample_r2(wildcards):
    return sample_fastqs[wildcards.sample]["R2"]

cluster_config_path = os.path.join(analysis, "cluster.json")
if not os.path.isfile(cluster_config_path):
    cluster_config_path = os.path.join(pipeline_root, "cluster.json")
with open(cluster_config_path) as file:
    clusterConfig = json.load(file)

core_targets = (
    expand("Sample_{sample}/logs/{sample}_umi_extract.log", sample=samples)
    + expand("Sample_{sample}/logs/{sample}_cutadapt.log", sample=samples)
    + expand("Sample_{sample}/logs/{sample}_umi_readthrough.summary.tsv", sample=samples)
    + expand("Sample_{sample}/logs/{sample}_umi_dedup.log", sample=samples)
    + expand("Sample_{sample}/logs/{sample}_dedup_fastq.log", sample=samples)
    + expand("Sample_{sample}/{sample}_trimmed_R1.sub_screen.png", sample=samples)
    + expand("Sample_{sample}/{sample}_trimmed_R1_fastqc.html", sample=samples)
    + expand("Sample_{sample}/{sample}_R1_001_fastqc.html", sample=samples)
    + expand("Sample_{sample}/{sample}.bw", sample=samples)
    + expand("Sample_{sample}/{sample}_RnaSeqMetrics.txt", sample=samples)
    + ["RSEM/MainPcaPlot.html"]
    + expand("RSEM/{sample}_rsem.genes.results", sample=samples)
    + expand("Sample_{sample}/{sample}_infer_experiment.out", sample=samples)
    + expand("Sample_{sample}/{sample}_read_distribution.out", sample=samples)
    + expand("Sample_{sample}/{sample}.kraken.krona.html", sample=samples)
    + expand("Sample_{sample}/{sample}.inner_distance_plot.pdf", sample=samples)
    + expand("Sample_{sample}/{sample}.GC_plot.pdf", sample=samples)
    + [project_name + "_" + flowcell + "_multiqc.html"]
    + [project_name + "_" + flowcell + "_multiqc_kraken.html"]
    + expand("Sample_{sample}/{sample}_1p_Log.final.out", sample=samples)
    + expand("Sample_{sample}/{sample}_Log.final.out", sample=samples)
    + expand("Sample_{sample}/{sample}_MARKEDUPmetrics.txt", sample=samples)
)
delivery_targets = []
if getattr(config, "enable_delivery", False):
    delivery_targets = [
        report_result,
        wreport_result,
        copy_result,
        one_up + "/meta2json_complete.txt",
    ]

if config.paired == "2":
    rule all:
        input: core_targets + delivery_targets

    rule umi_extract:
        input:
            R1 = sample_r1,
            R2 = sample_r2
        output:
            R1 = temp("Sample_{sample}/{sample}_umi_extracted_R1.fastq.gz"),
            R2 = temp("Sample_{sample}/{sample}_umi_extracted_R2.fastq.gz"),
            logname = "Sample_{sample}/logs/{sample}_umi_extract.log"
        params:
            batch = "-l nodes=1:ppn=4,mem=32g",
            pattern = config.umi_bc_pattern2,
            separator = config.umi_separator
        shell:
            "{program.umi_tools} extract --extract-method=string --read2-only "
            "--bc-pattern2='{params.pattern}' --stdin={input.R1} --read2-in={input.R2} "
            "--stdout={output.R1} --read2-out={output.R2} "
            "--umi-separator='{params.separator}' --log={output.logname}"

    rule cutadapt:
        input: R1 = "Sample_{sample}/{sample}_umi_extracted_R1.fastq.gz", R2 = "Sample_{sample}/{sample}_umi_extracted_R2.fastq.gz"
        output: R1 = temp("Sample_{sample}/{sample}_adapter_trimmed_R1.fastq.gz"), R2 = temp("Sample_{sample}/{sample}_adapter_trimmed_R2.fastq.gz"), logname = "Sample_{sample}/logs/{sample}_cutadapt.log"
        params: batch = "-l nodes=1:ppn=16,mem=64g", prefix = "Sample_{sample}/logs/"
        shell: "{program.cutadapt} -j {clusterConfig[cutadapt][threads]} -b file:{program.adapters} -B file:{program.adapters} --nextseq-trim=2 --trim-n -n 5 -O 5 -q 10,10 -m 35:35 -o {output.R1} -p {output.R2} {input.R1} {input.R2} 1> {output.logname}"

    rule umi_readthrough:
        input:
            R1 = "Sample_{sample}/{sample}_adapter_trimmed_R1.fastq.gz",
            R2 = "Sample_{sample}/{sample}_adapter_trimmed_R2.fastq.gz"
        output:
            R1 = "Sample_{sample}/{sample}_trimmed_R1.fastq.gz",
            R2 = "Sample_{sample}/{sample}_trimmed_R2.fastq.gz",
            summary = "Sample_{sample}/logs/{sample}_umi_readthrough.summary.tsv"
        params:
            batch = "-l nodes=1:ppn=2,mem=16g",
            script = umi_prepare_script,
            trim_option = umi_readthrough_option,
            full_length = config.umi_full_length,
            dedup_length = config.umi_dedup_length,
            separator = config.umi_separator,
            min_overlap = config.umi_readthrough_min_overlap,
            error_rate = config.umi_readthrough_error_rate,
            min_length = config.umi_min_length,
            motif = config.umi_expected_motif,
            motif_start = config.umi_expected_motif_start
        shell:
            "{program.umi_python} {params.script} --input-r1 {input.R1} --input-r2 {input.R2} "
            "--output-r1 {output.R1} --output-r2 {output.R2} --summary {output.summary} "
            "--full-length {params.full_length} --dedup-length {params.dedup_length} "
            "--separator '{params.separator}' {params.trim_option} "
            "--min-overlap {params.min_overlap} --error-rate {params.error_rate} "
            "--min-length {params.min_length} --motif '{params.motif}' "
            "--motif-start {params.motif_start}"

    rule fastqc:
        input:  R1 = "Sample_{sample}/{sample}_trimmed_R1.fastq.gz", R2 = "Sample_{sample}/{sample}_trimmed_R2.fastq.gz"
        output: forward = "Sample_{sample}/{sample}_trimmed_R1_fastqc.html", reverse = "Sample_{sample}/{sample}_trimmed_R2_fastqc.html", logname = "Sample_{sample}/{sample}_run_fastqc.err"
        params: batch = "-l nodes=1:ppn=8,mem=32g", prefix = "Sample_{sample}/"
        shell:  "{program.fastQC} -o {params.prefix} --noextract --adapters {program.adaptersFastQC} -k 5 -t {clusterConfig[fastqc][threads]} -f fastq {input.R1} {input.R2} 2>{output.logname}"

    rule fastqc1:
        input: R1 = sample_r1, R2 = sample_r2
        output: forward = "Sample_{sample}/{sample}_R1_001_fastqc.html", reverse = "Sample_{sample}/{sample}_R2_001_fastqc.html", logname = "Sample_{sample}/{sample}_run_raw_fastqc.err"
        params: batch = "-l nodes=1:ppn=8,mem=32g", prefix = "Sample_{sample}/"
        shell: "{program.fastQC} -o {params.prefix} --noextract --adapters {program.adaptersFastQC} -k 5 -t {clusterConfig[fastqc1][threads]} -f fastq {input.R1} {input.R2} 2>{output.logname}"

    rule seqtk:
        input: R1 = "Sample_{sample}/{sample}_trimmed_R1.fastq.gz", R2 = "Sample_{sample}/{sample}_trimmed_R2.fastq.gz"
        output: R1 = temp("Sample_{sample}/{sample}_trimmed_R1.sub.fastq"), R2 = temp("Sample_{sample}/{sample}_trimmed_R2.sub.fastq")
        params: batch = "-l nodes=1:ppn=8,mem=32g"
        shell: "{program.seqtk} sample -s100 {input.R1} 5000000 >{output.R1} && {program.seqtk} sample -s100 {input.R2} 5000000 >{output.R2}"

    rule fastqscreen:
        input: R1 = "Sample_{sample}/{sample}_trimmed_R1.sub.fastq", R2 = "Sample_{sample}/{sample}_trimmed_R2.sub.fastq"
        output: one = "Sample_{sample}/{sample}_trimmed_R1.sub_screen.png", two = "Sample_{sample}/{sample}_trimmed_R2.sub_screen.png", logname = "Sample_{sample}/{sample}_fastq_screen.err"
        params: batch = "-l nodes=1:ppn=8,mem=32g", prefix = "Sample_{sample}/"
        shell: "{program.fastq_screen} --force --outdir {params.prefix} --threads {clusterConfig[fastqscreen][threads]} --subset 0 --nohits --conf {program.conf} --aligner bowtie2 {input.R1} {input.R2} 2>{output.logname}"

    rule kraken:
        input: R1 = "Sample_{sample}/{sample}_trimmed_R1.sub.fastq", R2 = "Sample_{sample}/{sample}_trimmed_R2.sub.fastq",
        output: err = "Sample_{sample}/kraken.err", result = temp("Sample_{sample}/{sample}.kraken"), krona = temp("Sample_{sample}/{sample}.kraken.krona"), report = "Sample_{sample}/{sample}.kraken.report.txt"
        params: batch = "-l nodes=1:ppn=8,mem=32g", prefix = "Sample_{sample}/{sample}.kraken"
	shell: "{program.kraken2} --threads {clusterConfig[kraken][threads]} --db {program.kraken2db} --output {params.prefix} --report {output.report} --paired {input.R1} {input.R2} 2> {output.err} && cut -f2,3 {output.result} > {output.krona}"

    rule star:
        input: R1 = "Sample_{sample}/{sample}_trimmed_R1.fastq.gz", R2 = "Sample_{sample}/{sample}_trimmed_R2.fastq.gz"
        output: file = temp("Sample_{sample}/{sample}_1p_Aligned.out.bam"),  other = temp("Sample_{sample}/{sample}_1p_Aligned.toTranscriptome.out.bam"), final = "Sample_{sample}/{sample}_1p_Log.final.out", sj = "Sample_{sample}/{sample}_1p_SJ.out.tab"
        params: batch = "-l nodes=1:ppn=16,mem=96g", prefix="Sample_{sample}/{sample}_1p_"
        shell: "{program.star} --genomeDir {reference.star_genome} --outSAMunmapped Within --outFilterType BySJout --outFilterMultimapNmax 20 --outFilterMismatchNmax 999  --outFilterMismatchNoverLmax 0.04  --alignIntronMin 20  --alignIntronMax 1000000  --alignMatesGapMax 1000000  --alignSJoverhangMin 8  --alignSJDBoverhangMin 1  --sjdbScore 1 --readFilesCommand zcat --readFilesIn {input.R1} {input.R2} --outFileNamePrefix {params.prefix} --runThreadN {clusterConfig[star][threads]} --outFilterMatchNminOverLread 0.66 --outSAMtype BAM Unsorted --quantMode TranscriptomeSAM --peOverlapNbasesMin 10 --alignEndsProtrude 10 ConcordantPair"

    rule star2p:
        input: R1 = "Sample_{sample}/{sample}_trimmed_R1.fastq.gz", R2 = "Sample_{sample}/{sample}_trimmed_R2.fastq.gz", sj = "Sample_{sample}/{sample}_1p_SJ.out.tab"
        output: file = temp("Sample_{sample}/{sample}_preumi_Aligned.out.bam"), other = temp("Sample_{sample}/{sample}_preumi_Aligned.toTranscriptome.out.bam"), final = temp("Sample_{sample}/{sample}_preumi_Log.final.out")
        params: batch = "-l nodes=1:ppn=16,mem=96g", prefix="Sample_{sample}/{sample}_preumi_"
        shell: "{program.star} --genomeDir {reference.star_genome} --outSAMunmapped Within --outFilterType BySJout --outFilterMultimapNmax 20 --outFilterMismatchNmax 999  --outFilterMismatchNoverLmax 0.04  --alignIntronMin 20  --alignIntronMax 1000000  --alignMatesGapMax 1000000  --alignSJoverhangMin 8 --limitSjdbInsertNsj 2500000 --sjdbFileChrStartEnd {input.sj} --alignSJDBoverhangMin 1  --sjdbScore 1 --readFilesCommand zcat --readFilesIn {input.R1} {input.R2} --outFileNamePrefix {params.prefix} --runThreadN {clusterConfig[star2p][threads]}  --outFilterMatchNminOverLread 0.66 --outSAMtype BAM Unsorted --quantMode TranscriptomeSAM --peOverlapNbasesMin 10 --alignEndsProtrude 10 ConcordantPair"

    rule umi_sort:
        input: "Sample_{sample}/{sample}_preumi_Aligned.out.bam"
        output:
            bam = temp("Sample_{sample}/{sample}_preumi_Aligned.sortedByCoord.out.bam"),
            logname = "Sample_{sample}/logs/{sample}_preumi_sort.log"
        params: batch = "-l nodes=1:ppn=8,mem=64g"
        shell:
            "{program.samtools} sort -@ {clusterConfig[umi_sort][threads]} "
            "-o {output.bam} {input} 2>{output.logname}"

    rule umi_index:
        input: "Sample_{sample}/{sample}_preumi_Aligned.sortedByCoord.out.bam"
        output:
            bai = temp("Sample_{sample}/{sample}_preumi_Aligned.sortedByCoord.out.bam.bai"),
            logname = "Sample_{sample}/logs/{sample}_preumi_index.log"
        params: batch = "-l nodes=1:ppn=4,mem=32g"
        shell: "{program.samtools} index -@ {clusterConfig[umi_index][threads]} {input} 2>{output.logname}"

    rule umi_dedup:
        input:
            bam = "Sample_{sample}/{sample}_preumi_Aligned.sortedByCoord.out.bam",
            bai = "Sample_{sample}/{sample}_preumi_Aligned.sortedByCoord.out.bam.bai"
        output:
            bam = temp("Sample_{sample}/{sample}_umi_dedup.bam"),
            logname = "Sample_{sample}/logs/{sample}_umi_dedup.log"
        params:
            batch = "-l nodes=1:ppn=8,mem=128g",
            options = umi_dedup_options,
            tmpdir = "Sample_{sample}/tmp/umi_tools"
        shell:
            "mkdir -p {params.tmpdir} && "
            "{program.umi_tools} dedup -I {input.bam} -S {output.bam} "
            "{params.options} --temp-dir={params.tmpdir} --log={output.logname}"

    rule dedup_bam_to_fastq:
        input: bam = "Sample_{sample}/{sample}_umi_dedup.bam"
        output:
            R1 = temp("Sample_{sample}/{sample}_umi_dedup_R1.fastq.gz"),
            R2 = temp("Sample_{sample}/{sample}_umi_dedup_R2.fastq.gz"),
            singleton = temp("Sample_{sample}/{sample}_umi_dedup_singletons.fastq.gz"),
            other = temp("Sample_{sample}/{sample}_umi_dedup_other.fastq.gz"),
            logname = "Sample_{sample}/logs/{sample}_dedup_fastq.log"
        params:
            batch = "-l nodes=1:ppn=8,mem=64g",
            collate_threads = 3,
            fastq_threads = 3
        shell:
            r"""
            set -euo pipefail
            {program.samtools} collate -@ {params.collate_threads} -O -u {input.bam} |
                {program.samtools} fastq -@ {params.fastq_threads} -n -F 0x900 \
                -1 {output.R1} -2 {output.R2} -s {output.singleton} -0 {output.other} - \
                2>{output.logname}
            r1_count=$(gzip -cd {output.R1} | awk 'END {{print NR/4}}')
            r2_count=$(gzip -cd {output.R2} | awk 'END {{print NR/4}}')
            singleton_count=$(gzip -cd {output.singleton} | awk 'END {{print NR/4}}')
            other_count=$(gzip -cd {output.other} | awk 'END {{print NR/4}}')
            printf 'paired_r1\t%s\npaired_r2\t%s\nsingletons\t%s\nother\t%s\n' \
                "$r1_count" "$r2_count" "$singleton_count" "$other_count" >> {output.logname}
            test "$r1_count" -eq "$r2_count"
            test "$singleton_count" -eq 0
            test "$other_count" -eq 0
            """

    rule star_final:
        input:
            R1 = "Sample_{sample}/{sample}_umi_dedup_R1.fastq.gz",
            R2 = "Sample_{sample}/{sample}_umi_dedup_R2.fastq.gz",
            sj = "Sample_{sample}/{sample}_1p_SJ.out.tab"
        output:
            file = "Sample_{sample}/{sample}_Aligned.out.bam",
            other = "Sample_{sample}/{sample}_Aligned.toTranscriptome.out.bam",
            final = "Sample_{sample}/{sample}_Log.final.out"
        params: batch = "-l nodes=1:ppn=16,mem=96g", prefix="Sample_{sample}/{sample}_"
        shell: "{program.star} --genomeDir {reference.star_genome} --outSAMunmapped Within --outFilterType BySJout --outFilterMultimapNmax 20 --outFilterMismatchNmax 999  --outFilterMismatchNoverLmax 0.04  --alignIntronMin 20  --alignIntronMax 1000000  --alignMatesGapMax 1000000  --alignSJoverhangMin 8 --limitSjdbInsertNsj 2500000 --sjdbFileChrStartEnd {input.sj} --alignSJDBoverhangMin 1  --sjdbScore 1 --readFilesCommand zcat --readFilesIn {input.R1} {input.R2} --outFileNamePrefix {params.prefix} --runThreadN {clusterConfig[star_final][threads]}  --outFilterMatchNminOverLread 0.66 --outSAMtype BAM Unsorted --quantMode TranscriptomeSAM --peOverlapNbasesMin 10 --alignEndsProtrude 10 ConcordantPair"

    rule rsem:
        input: bam = "Sample_{sample}/{sample}_Aligned.toTranscriptome.out.bam", picard = "Sample_{sample}/{sample}_RnaSeqMetrics.txt"
        output: result = "Sample_{sample}/{sample}_rsem.isoforms.results", log = "Sample_{sample}/{sample}.rsem.log", err = "Sample_{sample}/{sample}.rsem.err", plots = "Sample_{sample}/{sample}_rsem.plots.pdf", genes = "Sample_{sample}/{sample}_rsem.genes.results", counts = "RSEM/{sample}_rsem.genes.results", strand = "Sample_{sample}/{sample}_strand.txt"
        params: batch = "-l nodes=1:ppn=8,mem=64g", prefix = "Sample_{sample}/{sample}_rsem"
        shell:"""STRAND=`awk -F '\\t' 'FNR == 8 {{if ($23 >= 0.75) print \"reverse\"; else if ($23 <= 0.10) print \"forward\"; else print \"none\"}}' {input.picard}`; if [ -z \"{forcestrand}\" ]; then :; else STRAND={forcestrand}; fi; echo $STRAND > {output.strand}; {program.rsem} --strandedness $STRAND --no-bam-output --bam --paired-end -p {clusterConfig[rsem][threads]} --estimate-rspd --append-names {input.bam} {reference.rsem_transcriptome} {params.prefix} 2>{output.log} 1>{output.err} && {program.rsemplotmodel} {params.prefix} {output.plots} && cp {output.genes} RSEM/ && cp {output.result} RSEM/ && cp {output.plots} RSEM/"""

    rule innerdistance:
        input: bam = "Sample_{sample}/{sample}_star.genome.sorted.bam"
        output: plot = "Sample_{sample}/{sample}.inner_distance_plot.pdf", err = "Sample_{sample}/{sample}_inner_distance.err"
        params: batch = "-l nodes=1:ppn=8,mem=32g", prefix = "Sample_{sample}/{sample}"
        shell: "set +u; {program.rseqcVenv}; {program.innerdistanceVenv} -r {reference.rseqc_file} -i {input.bam} -o {params.prefix} 2>{output.err}"

elif config.paired == "1":
    rule all:
        input: expand("Sample_{sample}/logs/{sample}_cutadapt.log", sample=samples), expand("Sample_{sample}/{sample}_trimmed_R1.sub_screen.png", sample=samples), expand("Sample_{sample}/{sample}_trimmed_R1_fastqc.html", sample=samples), expand("Sample_{sample}/{sample}_trimmed_R1_fastqc.html", sample=samples), expand("Sample_{sample}/{sample}_R1_001_fastqc.html", sample=samples), expand("Sample_{sample}/{sample}_R1_001_fastqc.html", sample=samples), expand("Sample_{sample}/{sample}_RnaSeqMetrics.txt", sample=samples), "RSEM/MainPcaPlot.html", expand("RSEM/{sample}_rsem.genes.results", sample=samples), expand("Sample_{sample}/{sample}_infer_experiment.out", sample=samples), expand("Sample_{sample}/{sample}_read_distribution.out", sample=samples), expand("Sample_{sample}/{sample}.kraken.krona.html", sample=samples), expand("Sample_{sample}/{sample}.GC_plot.pdf", sample=samples), report_result, project_name + "_" + flowcell + "_multiqc.html", project_name + "_" + flowcell + "_multiqc_kraken.html", expand("Sample_{sample}/{sample}_1p_Log.final.out", sample=samples), expand("Sample_{sample}/{sample}_Log.final.out", sample=samples), expand("Sample_{sample}/{sample}_MARKEDUPmetrics.txt", sample=samples), wreport_result ,copy_result, one_up+"/meta2json_complete.txt" #, bamTarFile, fastqTarFile, scperr

    rule cutadapt:
        input: R1 = makefilebase + "{sample}_R1_001.fastq.gz"
        output: R1 = "Sample_{sample}/{sample}_trimmed_R1.fastq.gz", logname = "Sample_{sample}/logs/{sample}_cutadapt.log"
        params: batch = "-l nodes=1:ppn=16,mem=64g", prefix = "Sample_{sample}/logs/"
        shell: "{program.cutadapt} -j {clusterConfig[cutadapt][threads]} -b file:{program.adapters} --nextseq-trim=2 --trim-n -n 5 -O 5 -q 10,10 -m 35 -o {output.R1} {input.R1} 1> {output.logname}"

    rule fastqc:
        input:  R1 = "Sample_{sample}/{sample}_trimmed_R1.fastq.gz"
        output: forward = "Sample_{sample}/{sample}_trimmed_R1_fastqc.html", logname = "Sample_{sample}/{sample}_run_fastqc.err"
        params: batch = "-l nodes=1:ppn=8,mem=32g", prefix = "Sample_{sample}/"
        shell:  "{program.fastQC} -o {params.prefix} --noextract --adapters {program.adaptersFastQC} -k 5 -t {clusterConfig[fastqc][threads]} -f fastq {input.R1} 2>{output.logname}"

    rule fastqc1:
        input: R1 = makefilebase + "{sample}_R1_001.fastq.gz"
        output: forward = "Sample_{sample}/{sample}_R1_001_fastqc.html", logname = "Sample_{sample}/{sample}_run_raw_fastqc.err"
        params: batch = "-l nodes=1:ppn=8,mem=32g", prefix = "Sample_{sample}/"
        shell: "{program.fastQC} -o {params.prefix} --noextract --adapters {program.adaptersFastQC} -k 5 -t {clusterConfig[fastqc1][threads]} -f fastq {input.R1} 2>{output.logname}"

    rule seqtk:
        input: R1 = "Sample_{sample}/{sample}_trimmed_R1.fastq.gz"
        output: R1 = temp("Sample_{sample}/{sample}_trimmed_R1.sub.fastq")
        params: batch = "-l nodes=1:ppn=8,mem=32g"
        shell: "{program.seqtk} sample -s100 {input.R1} 5000000 >{output.R1}"

    rule fastqscreen:
        input: R1 = "Sample_{sample}/{sample}_trimmed_R1.sub.fastq"
        output: one = "Sample_{sample}/{sample}_trimmed_R1.sub_screen.png", logname = "Sample_{sample}/{sample}_fastq_screen.err"
        params: batch = "-l nodes=1:ppn=8,mem=32g", prefix = "Sample_{sample}/"
        shell: "{program.fastq_screen} --force --outdir {params.prefix} --threads {clusterConfig[fastqscreen][threads]} --subset 0 --nohits --conf {program.conf} --aligner bowtie2 {input.R1} 2>{output.logname}"

    rule kraken:
        input: R1 = "Sample_{sample}/{sample}_trimmed_R1.sub.fastq"
        output: err = "Sample_{sample}/kraken.err", result = temp("Sample_{sample}/{sample}.kraken"), krona = temp("Sample_{sample}/{sample}.kraken.krona"), report = "Sample_{sample}/{sample}.kraken.report.txt"
        params: batch = "-l nodes=1:ppn=8,mem=32g", prefix = "Sample_{sample}/{sample}.kraken"
        shell: "{program.kraken2}  --threads {clusterConfig[kraken][threads]} --db {program.kraken2db} --output {params.prefix} --report {output.report}  {input.R1} 2> {output.err} && cut -f2,3 {output.result} > {output.krona}"

    rule star:
        input: R1 = "Sample_{sample}/{sample}_trimmed_R1.fastq.gz"
        output: file = temp("Sample_{sample}/{sample}_1p_Aligned.out.bam"),  other = temp("Sample_{sample}/{sample}_1p_Aligned.toTranscriptome.out.bam"), final = "Sample_{sample}/{sample}_1p_Log.final.out", sj = "Sample_{sample}/{sample}_1p_SJ.out.tab"
        params: batch = "-l nodes=1:ppn=16,mem=96g", prefix="Sample_{sample}/{sample}_1p_"
        shell: "{program.star} --genomeDir {reference.star_genome} --outSAMunmapped Within --outFilterType BySJout --outFilterMultimapNmax 20 --outFilterMismatchNmax 999  --outFilterMismatchNoverLmax 0.04  --alignIntronMin 20  --alignIntronMax 1000000  --alignMatesGapMax 1000000  --alignSJoverhangMin 8  --alignSJDBoverhangMin 1  --sjdbScore 1 --readFilesCommand zcat --readFilesIn {input.R1} --outFileNamePrefix {params.prefix} --runThreadN {clusterConfig[star][threads]} --outFilterMatchNminOverLread 0.66 --outSAMtype BAM Unsorted --quantMode TranscriptomeSAM --peOverlapNbasesMin 10 --alignEndsProtrude 10 ConcordantPair"

    rule star2p:
        input: R1 = "Sample_{sample}/{sample}_trimmed_R1.fastq.gz", sj = "Sample_{sample}/{sample}_1p_SJ.out.tab"
        output: file = temp("Sample_{sample}/{sample}_Aligned.out.bam"),  other = "Sample_{sample}/{sample}_Aligned.toTranscriptome.out.bam", final = "Sample_{sample}/{sample}_Log.final.out"
        params: batch = "-l nodes=1:ppn=16,mem=96g", prefix="Sample_{sample}/{sample}_"
        shell: "{program.star} --genomeDir {reference.star_genome} --outSAMunmapped Within --outFilterType BySJout --outFilterMultimapNmax 20 --outFilterMismatchNmax 999  --outFilterMismatchNoverLmax 0.04  --alignIntronMin 20  --alignIntronMax 1000000  --alignMatesGapMax 1000000  --alignSJoverhangMin 8 --limitSjdbInsertNsj 2500000 --sjdbFileChrStartEnd {input.sj} --alignSJDBoverhangMin 1  --sjdbScore 1 --readFilesCommand zcat --readFilesIn {input.R1} --outFileNamePrefix {params.prefix} --runThreadN {clusterConfig[star2p][threads]}  --outFilterMatchNminOverLread 0.66 --outSAMtype BAM Unsorted --quantMode TranscriptomeSAM --peOverlapNbasesMin 10 --alignEndsProtrude 10 ConcordantPair"

    rule readLenStat:
        input: "Sample_{sample}/{sample}_Aligned.toTranscriptome.out.bam"
        output: "Sample_{sample}/readLenStatExport.txt"
        params: batch = "-l nodes=1:ppn=4,mem=16g", prefix = "Sample_{sample}"
        shell: "{program.samtools} view {input} | awk '{{print length($10)}}' > {params.prefix}/read_length.txt; python {program.readLenStat} -i {params.prefix}/read_length.txt -o {params.prefix}/readLenStatExport.txt"

    rule rsem:
        input: bam = "Sample_{sample}/{sample}_Aligned.toTranscriptome.out.bam", stat = "Sample_{sample}/readLenStatExport.txt", picard = "Sample_{sample}/{sample}_RnaSeqMetrics.txt"
        output: result = "Sample_{sample}/{sample}_rsem.isoforms.results",  plots = "Sample_{sample}/{sample}_rsem.plots.pdf", genes = "Sample_{sample}/{sample}_rsem.genes.results", counts = "RSEM/{sample}_rsem.genes.results", strand = "Sample_{sample}/{sample}_strand.txt"
        log: log = "Sample_{sample}/{sample}.rsem.log", err = "Sample_{sample}/{sample}.rsem.err"
        params: batch = "-l nodes=1:ppn=8,mem=64g", prefix = "Sample_{sample}/{sample}_rsem"
        run:
            with open(input.stat) as f:
                line = f.readline()
                mean = line.strip().split('\t')[1]
                line = f.readline()
                stdev = line.strip().split('\t')[1]
            print(mean, stdev)
	    shell("STRAND=`awk -F '\\t' 'FNR == 8 {{if ($23 >= 0.75) print \"reverse\"; else if ($23 <= 0.10) print \"forward\"; else print \"none\"}}' {input.picard}`; if [ -z \"{forcestrand}\" ]; then :; else STRAND={forcestrand}; fi; echo $STRAND > {output.strand}; {program.rsem} --bam --strandedness $STRAND --fragment-length-mean {mean} --fragment-length-sd {stdev} -p 8 --estimate-rspd --append-names {input.bam} {reference.rsem_transcriptome} {params.prefix} 2>{log.log} 1>{log.err} && {program.rsemplotmodel} {params.prefix} {output.plots} && cp {output.genes} RSEM/ && cp {output.result} RSEM/ && cp {output.plots} RSEM/")

# common rules for SE and PE
rule krona:
    input: "Sample_{sample}/{sample}.kraken.krona"
    output: out = "Sample_{sample}/{sample}.kraken.krona.html"
    params: batch = "-l nodes=1:ppn=8,mem=32g"
    shell: "{program.krona} {input} -c -o {output.out}"

rule sort:
    input: "Sample_{sample}/{sample}_Aligned.out.bam"
    output: sort = temp("Sample_{sample}/{sample}_star.genome.sorted.bam"), log = "Sample_{sample}/{sample}.samtools_sort.log"
    params: batch = "-l nodes=1:ppn=8,mem=32gb"
    shell: "{program.samtools} sort -@ 3 {input} -o {output.sort} 2>{output.log}"

rule index:
    input: "Sample_{sample}/{sample}_star.genome.sorted.bam"
    output: temp("Sample_{sample}/{sample}_star.genome.sorted.bam.bai"), log = "Sample_{sample}/{sample}.samtools_index.log"
    params: batch = "-l nodes=1:ppn=8,mem=32gb"
    shell: "{program.samtools} index -@ {clusterConfig[index][threads]} {input} 2>{output.log}"

rule markdup:
    input: "Sample_{sample}/{sample}_star.genome.sorted.bam"
    output: out = "Sample_{sample}/{sample}.bam.sorted.markdup.bam", metric = "Sample_{sample}/{sample}_MARKEDUPmetrics.txt", log = "Sample_{sample}/Markedup.log", err = "Sample_{sample}/Markdup.err"
    params: batch = "-l nodes=1:ppn=8,mem=64g"
    shell: "{program.picardJava} -Xmx{clusterConfig[markdup][mem]} -jar {program.markdup} INPUT={input} OUTPUT={output.out} METRICS_FILE={output.metric} ASSUME_SORTED=true CREATE_INDEX=true MAX_FILE_HANDLES_FOR_READ_ENDS_MAP=1000 VALIDATION_STRINGENCY=LENIENT TMP_DIR=./ 2>{output.log} 1>{output.err}"

rule bamtobigwig:
    input: bam = "Sample_{sample}/{sample}.bam.sorted.markdup.bam"
    output: bw = "Sample_{sample}/{sample}.bw"
    params: batch = "-l nodes=1:ppn=8,mem=32g"
    shell: "module load samtools && module load deeptools && bamCoverage -b {input.bam} -o {output.bw} --binSize 10 --normalizeUsing RPKM"

rule rnametrics:
    input: "Sample_{sample}/{sample}_star.genome.sorted.bam"
    output: txt = "Sample_{sample}/{sample}_RnaSeqMetrics.txt", chart = "Sample_{sample}/{sample}_nor_pos_vs_coverage.pdf", log = "Sample_{sample}/logs/RnaSeqMetrics.log"
    params: batch = "-l nodes=1:ppn=8,mem=64g"
    shell: "{program.picardJava} -Xmx{clusterConfig[rnametrics][mem]} -jar {program.rnastat} REF_FLAT={reference.refflat_file} INPUT={input} OUTPUT={output.txt} RIBOSOMAL_INTERVALS={reference.rRNA_interval} STRAND_SPECIFICITY=SECOND_READ_TRANSCRIPTION_STRAND VALIDATION_STRINGENCY=LENIENT CHART_OUTPUT={output.chart} TMP_DIR=./ 2>{output.log}"

rule rsemcount:
    input: files = expand("RSEM/{sample}_rsem.genes.results", sample=samples)
    output: out = "RSEM/MainPcaPlot.html"
    params: batch = "-l nodes=1:ppn=8,mem=32g", ffile = expand("{sample}_rsem.genes.results", sample=samples)
    shell: "export R_LIBS={program.r_libs}; {program.rscript} {program.rsemcounts} '{input.files}'"

rule inferexperiment:
    input: bam = "Sample_{sample}/{sample}_star.genome.sorted.bam"
    output: out = "Sample_{sample}/{sample}_infer_experiment.out", err = "Sample_{sample}/{sample}_infer_experiment.err"
    params: batch = "-l nodes=1:ppn=8,mem=32g", prefix = "Sample_{sample}/{sample}"
    shell: "set +u; {program.rseqcVenv}; {program.inferexperimentVenv} -r {reference.rseqc_file} -i {input.bam} -s 10000000 >{output.out} 2>{output.err}"

rule readgc:
    input: bam = "Sample_{sample}/{sample}_star.genome.sorted.bam"
    output: plot = "Sample_{sample}/{sample}.GC_plot.pdf", err = "Sample_{sample}/{sample}_GC_content.err"
    params: batch = "-l nodes=1:ppn=8,mem=32g", prefix = "Sample_{sample}/{sample}"
    shell: "set +u; {program.rseqcVenv}; {program.readgcVenv} -i {input.bam} -o {params.prefix} 2>{output.err}"

rule readdistribution:
    input: bam = "Sample_{sample}/{sample}_star.genome.sorted.bam"
    output: out = "Sample_{sample}/{sample}_read_distribution.out", err = "Sample_{sample}/{sample}_read_distribution.err"
    params: batch = "-l nodes=1:ppn=8,mem=32g", prefix = "Sample_{sample}/{sample}"
    shell: "set +u; {program.rseqcVenv}; {program.readdistributionVenv} -r {reference.rseqc_file} -i {input.bam} >{output.out} 2>{output.err}"

rule junctionsaturation:
    input: "Sample_{sample}/{sample}_star.genome.sorted.bam"
    output: plot = "Sample_{sample}/{sample}.junctionSaturation_plot.r", err = "Sample_{sample}/{sample}_junction_saturation.err"
    params: batch = "-l nodes=1:ppn=8,mem=32g", prefix = "Sample_{sample}/{sample}"
    shell: "set +u; {program.rseqcVenv}; {program.junctionsaturationVenv} -i {input} -r {reference.rseqc_file} -o {params.prefix} 2>{output.err}"

rule multiqc:
    input: expand("Sample_{sample}/{sample}_read_distribution.out", sample=samples), expand("Sample_{sample}/{sample}_RnaSeqMetrics.txt", sample=samples), expand("Sample_{sample}/{sample}_trimmed_R1.sub_screen.png", sample=samples), expand("Sample_{sample}/{sample}.bam.sorted.markdup.bam", sample=samples), expand("Sample_{sample}/{sample}.kraken.report.txt", sample=samples), "RSEM/MainPcaPlot.html"
    output: project_name + "_" + flowcell + "_multiqc.html"
    params: batch = "-l nodes=1:ppn=4,mem=16g"
    shell: "{program.multiqc} -f -c {program.multiqc_conf} -e kraken -n {output} ./"

rule multiqc_kraken:
    input: expand("Sample_{sample}/{sample}_read_distribution.out", sample=samples), expand("Sample_{sample}/{sample}_RnaSeqMetrics.txt", sample=samples), expand("Sample_{sample}/{sample}_trimmed_R1.sub_screen.png", sample=samples), expand("Sample_{sample}/{sample}.bam.sorted.markdup.bam", sample=samples), expand("Sample_{sample}/{sample}.kraken.report.txt", sample=samples), "RSEM/MainPcaPlot.html"
    output: project_name + "_" + flowcell + "_multiqc_kraken.html"
    params: batch = "-l nodes=1:ppn=4,mem=16g"
    shell: "{program.multiqc} -f -c {program.multiqc_conf} -n {output} ./"

if getattr(config, "enable_delivery", False):
    rule report:
        input: expand("Sample_{sample}/{sample}.GC_plot.pdf", sample=samples), expand("Sample_{sample}/{sample}_read_distribution.out", sample=samples), expand("Sample_{sample}/{sample}_RnaSeqMetrics.txt", sample=samples), expand("Sample_{sample}/{sample}_trimmed_R1.sub_screen.png", sample=samples), expand("Sample_{sample}/{sample}_MARKEDUPmetrics.txt", sample=samples)
        output: report_result
        params: batch = "-l nodes=1:ppn=2,mem=8g"
        shell: "cd {one_up}; perl /mnt/ccrsf-ifx/Software/scripts/bin/run_GenerateAllReports.pl -flowcell {flowcell} -p {pi_name}+{date}+{csas} -s 2 -u {unaligned} -f {run_name} -d {analysis} -r 5 -e {config.paired} -m 1"

    rule wreport:
        input: report_result
        output: wreport_result
        params: batch = "-l nodes=1:ppn=2,mem=8g"
        shell: "cd {one_up}; {program.wordreport} -i {input} -r {run_name} -p {project_name}"

    rule deliverbam:
        input: expand("Sample_{sample}/{sample}_star.genome.sorted.bam", sample=samples), expand("Sample_{sample}/{sample}_star.genome.sorted.bam.bai", sample=samples), expand("RSEM/{sample}_rsem.genes.results", sample=samples)
        output: bamTarFile
        params: batch = "-l nodes=1:ppn=2,mem=8g"
        shell: "tar -cvf {output} {input} 1>{output}.log; md5sum {output} > {output}.md5"

    rule deliverfastq:
        input: raw_r1_inputs
        output: fastqTarFile
        params: batch = "-l nodes=1:ppn=2,mem=8g"
        shell: "tar -cvf {output} -C {unaligned} . 1>{output}.log; md5sum {output} > {output}.md5"

    rule copy:
        input: report_result, wreport_result, project_name + "_" + flowcell + "_multiqc.html", project_name + "_" + flowcell + "_multiqc_kraken.html"
        output: copy_result
        params: batch = "-l nodes=1:ppn=2,mem=8g"
        shell: "mkdir -p {copydir}/{run_name}/{project_name}; cp -v {input[2]} {copydir}/{run_name}/{project_name} >> {output}; cp -v {input[3]} {copydir}/{run_name}/{project_name} >> {output}; cp -v -r RSEM {copydir}/{run_name}/{project_name} >> {output}; cd {one_up}; cp -v *.docx {copydir}/{run_name}/{project_name} >> {output}; cp -v *.xlsx {copydir}/{run_name}/{project_name} >> {output}; cp -v {unalignedfolder}/Reports/html/{flowcell}/all/all/all/laneBarcode.html {copydir}/{run_name}/{project_name}/laneBarcode_{flowcell}.html >> {output}; cp -v {xmlRunParametersPath} {copydir}/{run_name}/{project_name}/RunParameters_{flowcell}.xml >> {output}; cp -v {xmlRunInfoPath} {copydir}/{run_name}/{project_name}/RunInfo_{flowcell}.xml >> {output}"

    rule meta2json:
        input: expand("Sample_{sample}/{sample}_MARKEDUPmetrics.txt", sample=samples), raw_r1_inputs, report_result, "RSEM/MainPcaPlot.html", project_name + "_" + flowcell + "_multiqc.html"
        output: one_up + "/meta2json_complete.txt"
        params: batch = "-l nodes=1:ppn=4,mem=8g", prefix = project_name + "_" + flowcell + "_Metadata.txt"
        run:
            import os, re, sys
            command = f'cd {one_up}; python /mnt/ccrsf-ifx/Software/scripts/bin/run_meta2json.py -m {params.prefix} -uf {unalignedfolder} -r {run_name} -af {project_name}'
            shell(f'{command}')
            command = f'cd {one_up}; echo meta2json is complete > meta2json_complete.txt'
            with open(f'{one_up}/csafe_{project_name}_{run_name}_fastqFileList.log', 'r') as LOG:
                for line in LOG:
                    if 'Status: FAILED' in line:
                        command = f'cd {one_up}; false'
            shell(f'{command}')

#rule scpbiowulf:
#    input: bamTarFile, fastqTarFile
#    output: scperr
#    params: batch = "-l nodes=1:ppn=2,mem=8g"
#    shell: "cd {one_up}; python /is2/projects/CCR-SF/active/Software/scripts/bin/scpbiowulf.py {project_name}_{flowcell} 2>{output}"

onsuccess:
    if getattr(config, "send_notifications", False):
        success = "Yes"
        al = analysis
        shell(r'''python /mnt/ccrsf-ifx/Software/scripts/bin/sendmail.py {success} {al}''')
    else:
        print("Workflow succeeded; notification email is disabled by configuration.")

onerror:
    if getattr(config, "send_notifications", False):
        success = "No"
        al = analysis
        shell(r'''python /mnt/ccrsf-ifx/Software/scripts/bin/sendmail.py {success} {al}''')
    else:
        print("Workflow failed; notification email is disabled by configuration.")
