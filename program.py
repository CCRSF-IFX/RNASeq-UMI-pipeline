#2019/11/01 shent2: modified star version to 2.7.0f from 2.6.1d
#2019/12/11 chenv3: modified krakendb to point to active area as temporary workaround for node error
#2020/02/07 chenv3: added kraken2db, phantomjs, and phantomjs rasterize.js
#2020/03/06 chenv3: added fastq screen config file for QC pipeline
#2020/03/26 choudharis2: changed the multiQC version
#2020/07/07 shent2: added hmftools
#07/23/2020 schaughencypm: changed multiQC version
#2020/08/06 shent2: added circos; added VerifyBamID for ancestry analysis
#2020/08/18 chenv3: changed multiQC installation while error is getting resolved
#2023/07/04 birajs2: changed the programs to OEL8 environment
#2026/09/23 chenv3: added a pinned project-local UMI-tools environment

import os

python2 = "/mnt/nasapps/development/python/2.7.5/bin"
python3 = "/mnt/nasapps/development/python/3.7.1/bin"
pipeline_root = os.path.dirname(os.path.abspath(__file__))
umi_env = os.environ.get(
    "RNASEQ_UMI_ENV",
    os.path.join(pipeline_root, ".conda", "umi-tools-1.1.6"),
)
umi_tools = os.environ.get("UMI_TOOLS_BIN", os.path.join(umi_env, "bin", "umi_tools"))
umi_python = os.environ.get("UMI_PYTHON_BIN", os.path.join(umi_env, "bin", "python"))
#program path
fastQC = "/mnt/nasapps/production/fastqc/0.11.9/bin/fastqc"
adapters = "/mnt/ccrsf-ifx/RefGenomes/illumina_adapters/TruSeq_and_nextera_adapters.fa"
adaptersFastQC = "/mnt/ccrsf-ifx/RefGenomes/illumina_adapters/TruSeq_and_nextera_adaptersFastQC.txt"
dragenAdapterR1 = "/mnt/ccrsf-ifx/RefGenomes/illumina_adapters/TruSeq_and_nextera_adapters_R1.fa"
dragenAdapterR2 = "/mnt/ccrsf-ifx/RefGenomes/illumina_adapters/TruSeq_and_nextera_adapters_R2.fa"
addreadgroup = "/mnt/nasapps/production/picard/2.18.26/bin/picard.jar AddOrReplaceReadGroups"
#bbtools = "export PATH=/mnt/nasapps/production/sambamba/0.6.9/bin:/mnt/nasapps/production/samtools/1.8/bin:$PATH; /mnt/ccrsf-ifx/Software/tools/BBMap/bbmap/reformat.sh"
bbtools = "export PATH=/mnt/nasapps/development/sambamba/0.8.1/bin:/mnt/nasapps/production/samtools/1.16.1/bin:$PATH; /mnt/ccrsf-ifx/Software/tools/BBMap/bbmap/reformat.sh"
split_reads = "export PATH=/mnt/nasapps/development/sambamba/0.8.1/bin:/mnt/nasapps/production/samtools/1.16.1/bin:$PATH; /mnt/ccrsf-ifx/Software/tools/Damage-estimator/split_mapped_reads1.pl"
split_reads2 = "export PATH=/mnt/nasapps/development/sambamba/0.8.1/bin:/mnt/nasapps/production/samtools/1.16.1/bin:$PATH; /mnt/ccrsf-ifx/Software/tools/Damage-estimator/split_mapped_reads2.pl"
conf = "/mnt/ccrsf-ifx/RefGenomes/univec/fastq_screen_slurm.conf"
conf_chip = "/mnt/ccrsf-ifx/RefGenomes/univec/fastq_screen_chip_slurm.conf"
conf_qc = "/mnt/ccrsf-ifx/RefGenomes/univec/fastq_screen_qc_slurm.conf"
#fastq_screen = "/mnt/nasapps/production/fastq_screen/0.11.4/bin/fastq_screen"
fastq_screen = "/mnt/nasapps/development/fastq_screen/0.15.3/bin/fastq_screen"
IlluQC = "/mnt/ccrsf-ifx/Software/tools/NGSQCToolkit/2.3/QC/IlluQC_PRLL.pl"
#kallisto = "/opt/nasapps/development/kallisto/0.42.4/bin/kallisto"
#kraken2 = "/mnt/nasapps/production/kraken2/2.0.7/bin/kraken2"
kraken2 = "/mnt/nasapps/development/kraken2/2.1.3/bin/kraken2"
kraken = "/mnt/nasapps/production/kraken/1.0/bin/kraken"
#krakendb = "/SeqIdx/krakendb/minikraken_20141208"
krakendb = "/mnt/ccrsf-ifx/RefGenomes/krakendb/minikraken_20141208"
kraken2db = "/mnt/ccrsf-ifx/RefGenomes/Kraken2/k2_pluspfp_20260226"
krona = "/mnt/ccrsf-ifx/Software/tools/Krona/v2.7/bin/ktImportTaxonomy"
#markedup = "/mnt/nasapps/production/picard/2.18.26/bin/picard.jar MarkDuplicates"
#markdup = "/mnt/nasapps/production/picard/2.18.26/bin/picard.jar MarkDuplicates"
markedup = "/mnt/nasapps/production/picard/3.0.0/bin/picard.jar MarkDuplicates"
markdup = "/mnt/nasapps/production/picard/3.0.0/bin/picard.jar MarkDuplicates"
picardJava = "/usr/lib/jvm/java-17/bin/java"
#markdup = "module load picard/3.0.0; picard MarkDuplicates"
#multiqc = "export PYTHONPATH=/mnt/nasapps/development/multiqc/1.9/lib/python3.6/site-packages/; export PATH=/mnt/nasapps/development/multiqc/1.9/bin:$PATH; multiqc"
#multiqc = "source /mnt/ccrsf-ifx/Software/tools/Anaconda/3.11/etc/profile.d/conda.sh; conda activate multiqc_122; multiqc"
multiqc = "source /mnt/ccrsf-ifx/Software/tools/Anaconda/3.11/etc/profile.d/conda.sh; conda activate /home/ccrsfifx/.conda/envs/multiqc; multiqc"
multiqc_conf = "/mnt/ccrsf-ifx/Software/tools/MultiQC/config_multiQC.yaml"
NGSQC_ADAPTER = "/mnt/ccrsf-ifx/RefGenomes/illumina_adapters/TruSeq_and_nextera_adapters.ngsqc.temp"
#ontarget = "module load bamtools/2.5.1; /mnt/ccrsf-ifx/Software/scripts/bin/cal_coverage.pl --slurm"
ontarget = "/mnt/nasapps/development/bamtools/2.5.2/bin/bamtools; /mnt/ccrsf-ifx/Software/scripts/bin/cal_coverage.pl --slurm"
qualimap = "unset DISPLAY; /mnt/nasapps/development/qualimap/2.3/bin/qualimap"
#rnastat = "/mnt/nasapps/production/picard/2.18.26/bin/picard.jar CollectRnaSeqMetrics"
rnastat = "/mnt/nasapps/production/picard/3.0.0/bin/picard.jar CollectRnaSeqMetrics"
rsem = "/mnt/nasapps/development/rsem/1.3.3/bin/rsem-calculate-expression"
#rsemplotmodel = "/mnt/nasapps/production/RSEM/1.3.1/bin/rsem-plot-model"
rsemplotmodel = "/mnt/nasapps/development/rsem/1.3.3/bin/rsem-plot-model"
rsemcounts = os.environ.get(
    "RNASEQ_RSEMCOUNTS",
    os.path.join(pipeline_root, "rsemcounts.R"),
)
salmon = "/mnt/nasapps/development/salmon/0.12.0/bin/salmon"
#sambamba = "/mnt/nasapps/production/sambamba/0.6.9/bin/sambamba"
sambamba = "/mnt/nasapps/development/sambamba/0.8.1/bin/sambamba"
star = "/mnt/nasapps/development/STAR/2.7.0f/bin/STAR"
#star = "/mnt/nasapps/production/STAR/2.7.6a/bin/STAR"
trimmomatic = "/mnt/nasapps/development/trimmomatic/0.38/bin/trimmomatic"
#cutadapt = "/mnt/ccrsf-ifx/Software/tools/Anaconda/3.6/install/bin/cutadapt"
cutadapt = "/mnt/nasapps/development/python/3.7.1/bin/cutadapt"
wkthtmltopdf = "/mnt/ccrsf-ifx/Software/tools/wkhtmltopdf-amd64"
#seqtk = "/mnt/nasapps/production/seqtk/1.2/bin/seqtk"
seqtk = "/mnt/nasapps/development/seqtk/1.2-r94/bin/seqtk"
#samtools = "/mnt/nasapps/production/samtools/1.15.1/bin/samtools"
samtools = "/mnt/nasapps/production/samtools/1.16.1/bin/samtools"
#bowtie2 = "/mnt/nasapps/production/bowtie2/2.3.4.1/bin/bowtie2"
bowtie2 = "/mnt/nasapps/production/bowtie2/2.5.1/bin/bowtie2"
bowtie = '/mnt/nasapps/production/bowtie/1.3.1/bin/bowtie'
#bamtools = "module load bamtools/2.5.1; bamtools"
bamtools = "/mnt/nasapps/development/bamtools/2.5.2/bin/bamtools"
#bcftools = "/mnt/nasapps/production/bcftools/1.8/bin/bcftools"
bcftools = "/mnt/nasapps/production/bcftools/1.16/bin/bcftools"
bwa = "/mnt/nasapps/production/bwa/0.7.17/bin/bwa"
#r_libs = "/mnt/nasapps/development/R/r_libs/3.5.0"
#r_libs = "/mnt/nasapps/development/R/r_libs/4.1.1"
r_libs = "/mnt/nasapps/development/R/r_libs/4.2.2"
#rscript = "export PATH=/mnt/nasapps/development/pandoc/2.8.0.1/bin:$PATH; /mnt/nasapps/development/R/3.5.0/bin/Rscript"
rscript = "export PATH=/mnt/nasapps/development/pandoc/3.1.4/bin:$PATH; /mnt/nasapps/development/R/4.2.2/bin/Rscript"
readLenStat = "/mnt/ccrsf-ifx/Software/scripts/bin/readLenStat.py"
#conpair_path = "/mnt/ccrsf-ifx/Software/tools/Conpair"
conpair_path = "/mnt/nasapps/production/conpair/0.2"
gatk = "/mnt/nasapps/development/gatk/3.8-1/GenomeAnalysisTK.jar"
vep = "module load vep; vep --offline --force_overwrite --everything --hgvs --hgvsg --check_existing --fork 4 --cache --cache_version 98 --dir_cache /mnt/ccrsf-ifx/RefGenomes/Variant_annotation/VEP"
cravat = "/mnt/ccrsf-ifx/Software/tools/Anaconda/3.6/install/bin/cravat"
hmftools_r_libs = "export PATH=/mnt/nasapps/development/R/4.2.2/bin:$PATH; export R_LIBS=/mnt/nasapps/development/R/r_libs/4.2.2:$R_LIBS"
hmftools_purple_r_libs = "export R_LIBS=/mnt/nasapps/development/R/r_libs/4.2.2/:$R_LIBS; export PERL5LIB=/mnt/ccrsf-ifx/Software/tools/circos/circos-0.69-9/lib/perl5:$PERL5LIB; export PATH=/mnt/nasapps/development/R/4.2.2/bin:/mnt/ccrsf-ifx/Software/tools/circos/circos-0.69-9/:/mnt/ccrsf-ifx/Software/tools/circos/circos-0.69-9/bin:$PATH"
hmftools_amber = "/mnt/ccrsf-ifx/Software/tools/hmftools/amber-3.5.jar"
hmftools_cobalt = "/mnt/ccrsf-ifx/Software/tools/hmftools/cobalt-1.11.jar"
#hmftools_purple = "/mnt/ccrsf-ifx/Software/tools/hmftools/purple-2.52.jar"
#hmftools_purple_driver_catalog = "-driver_catalog -driver_gene_panel /mnt/ccrsf-ifx/Software/tools/hmftools/DriverGenePanel.hg38.tsv -somatic_hotspots /mnt/ccrsf-ifx/Software/tools/hmftools/KnownHotspots.hg38.vcf.gz"
hmftools_purple = "/mnt/ccrsf-ifx/Software/tools/hmftools/purple_v3.2.jar"
purple2gistic = "export R_LIBS=/mnt/nasapps/development/R/r_libs/4.2.2:$R_LIBS; /mnt/nasapps/development/R/4.2.2/bin/Rscript /mnt/ccrsf-ifx/Software/scripts/bin/purple2gistic.R"
gistic2 = "unset DISPLAY && export LD_LIBRARY_PATH=/mnt/ccrsf-ifx/Software/tools/gistic/MCR_Installer/v83/runtime/glnxa64:$LD_LIBRARY_PATH; /mnt/ccrsf-ifx/Software/tools/gistic/gistic2"
runSequenzaWrapper = "/mnt/ccrsf-ifx/Software/scripts/bin/run_sequenza.no_freec.sh"
sequenza = "module load singularity; singularity exec --cleanenv --bind /mnt/ccrsf-ifx,/scratch /mnt/ccrsf-ifx/Software/tools/sequenza/sequenza_latest.sif Rscript /mnt/ccrsf-ifx/Software/scripts/bin/run_sequenza.R"
sequenza2gistic = "export R_LIBS=/mnt/nasapps/development/R/r_libs/4.2.2; /mnt/nasapps/development/R/4.2.2/bin/Rscript /mnt/ccrsf-ifx/Software/scripts/bin/sequenza2gistic.R"
#generate_freec_config = "/is2/projects/CCR-SF/scratch/illumina/Processing/ANALYSIS/talsaniaks/temp/Illumina_SV/freec/dog/generate_freec_config.dog.sh"
freec = "/mnt/ccrsf-ifx/Software/tools/FREEC/FREEC-11.6/src/freec"
run_maftools_cnv = "/mnt/nasapps/development/R/4.2.2/bin/Rscript /mnt/ccrsf-ifx/Software/scripts/bin/run_maftools_cnv.R"
vcf2maf = "/mnt/ccrsf-ifx/Software/tools/vcf2maf/v1.6.18/vcf2maf.pl"
circos = "/mnt/ccrsf-ifx/Software/tools/circos/circos-0.69-9/bin/circos"
#ancestry = "/mnt/nasapps/development/verifybamid2/2.0.1/bin/VerifyBamID"
ancestry = "/mnt/nasapps/production/verifybamid/2.0.1/bin/verifybamid2"
ancestry_rlibs = "export R_LIBS=/mnt/nasapps/development/R/r_libs/4.2.2; export PATH=/mnt/nasapps/development/pandoc/3.1.4/bin:$PATH; /mnt/nasapps/development/R/4.2.2/bin/R"
ancestry_rmd = "/mnt/ccrsf-ifx/Software/scripts/bin/Ancestry_script.Rmd"
sigprofiler_path = "export LD_LIBRARY_PATH=/mnt/ccrsf-ifx/Software/tools/Anaconda/3.7/lib:$LD_LIBRARY_PATH; /mnt/ccrsf-ifx/Software/tools/Anaconda/3.7/bin"
sigprofiler = "/mnt/ccrsf-ifx/Software/scripts/bin/currentsnake/dragen/scripts/python_scripts/sigprofiler.py"
sclust = "/mnt/ccrsf-ifx/Software/tools/Sclust/Sclust/bin/Sclust"
sclust_vcf = "/mnt/ccrsf-ifx/Software/scripts/bin/currentsnake/dragen/scripts/format_mutect2vcf_for_sclust_index.py"
#oviraptor = "export PATH=/mnt/nasapps/development/python/anaconda3/bin:$PATH && oviraptor"
oviraptor = "source /mnt/nasapps/development/python/anaconda3/3.9.13/bin/activate oviraptor && oviraptor"
parsePurityPloidy = "/mnt/ccrsf-ifx/Software/scripts/bin/currentsnake/dragen/scripts/python_scripts/parsePurityPloidy.py"
#parsePurityPloidyOutput = "/is2/projects/CCR-SF/archive/report_archive/purityPloidyMaster.csv"
superfreq = "module load samtools; module load htslib; module load bedtools; export PATH=$PATH:/mnt/ccrsf-ifx/Software/scripts/bin; export R_LIBS=/mnt/ccrsf-ifx/Software/tools/r_3.6_batch/ && R --file=/mnt/ccrsf-ifx/Software/scripts/bin/currentsnake/dragen/scripts/R_scripts/RunSuperFreqOnIndividual.R"
superfreq_split = "/mnt/ccrsf-ifx/Software/scripts/bin/currentsnake/dragen/scripts/python_scripts/SuperFreqBatches.py"
superfreq_summary = "module load samtools; module load htslib; module load bedtools; export PATH=$PATH:/mnt/ccrsf-ifx/Software/scripts/bin; export R_LIBS=/mnt/ccrsf-ifx/Software/tools/r_3.6_batch/ && R --file=/mnt/ccrsf-ifx/Software/scripts/bin/currentsnake/dragen/scripts/R_scripts/RunSuperFreqSummary.R"
#ATAC
genrich = "export PATH=/mnt/nasapps/development/genrich/0.6.1/bin:$PATH; Genrich"
featureCounts = "/mnt/nasapps/development/subread/2.0.6/bin/featureCounts"
bigwig = "/mnt/ccrsf-ifx/Software/tools/ucsc/bedGraphToBigWig"
deeptools = "export PATH=/mnt/nasapps/development/python/3.7.1/bin:$PATH; export PYTHONPATH=/mnt/nasapps/development/python/3.7.1/lib/python3.7/site-packages:$PYTHONPATHi"
#ChIPseeker = "export R_LIBS=/mnt/ccrsf-ifx/Software/tools/r_4.0.2/; /mnt/nasapps/development/R/4.2.2/bin/Rscript /mnt/ccrsf-ifx/Software/scripts/bin/currentsnake/atacseq/ChIPseeker.r"
ChIPseeker = "export R_LIBS=/mnt/nasapps/development/R/r_libs/4.2.2; /mnt/nasapps/development/R/4.2.2/bin/Rscript /mnt/ccrsf-ifx/Software/scripts/bin/currentsnake/atacseq/ChIPseeker.r"
ChIPseeker_combine = "export R_LIBS=/mnt/nasapps/development/R/r_libs/4.2.2; /mnt/nasapps/development/R/4.2.2/bin/Rscript /mnt/ccrsf-ifx/Software/scripts/bin/currentsnake/atacseq/ChIPseeker_combine.r"
modexcel = "export R_LIBS=/mnt/nasapps/development/R/r_libs/4.2.2; /mnt/nasapps/development/R/4.2.2/bin/Rscript /mnt/ccrsf-ifx/Software/scripts/bin/currentsnake/atacseq/modify_excel.r"
report = "/mnt/ccrsf-ifx/Software/scripts/bin/run_GenerateAllReports.pl"
wordreport = "/mnt/nasapps/development/python/3.7.1/bin/python /mnt/ccrsf-ifx/Software/scripts/bin/run_wordreport.py"
meta2jsonATAC = "/mnt/ccrsf-ifx/Software/scripts/bin/currentsnake/atacseq/run_meta2json_1.py"
multiQCATAC = "/mnt/ccrsf-ifx/Software/scripts/bin/currentsnake/atacseq/config_multiQC.yaml"
multiQCATAC_combine = "/mnt/ccrsf-ifx/Software/scripts/bin/currentsnake/atacseq/config_multiQC_combine.yaml"
#RSeQC
innerdistance = "/mnt/nasapps/development/RSeQC/5.0.1/bin/inner_distance.py"
inferexperiment = "/mnt/nasapps/development/RSeQC/5.0.1/bin/infer_experiment.py"
readgc = "/mnt/nasapps/development/RSeQC/5.0.1/bin/read_GC.py"
readdistribution = "/mnt/nasapps/development/RSeQC/5.0.1/bin/read_distribution.py"
junctionsaturation = "/mnt/nasapps/development/RSeQC/5.0.1/bin/junction_saturation.py"
rseqclib = "/mnt/nasapps/development/RSeQC/5.0.1/lib/python3.11/site-packages"
#RSeQC virtual environment
rseqcVenv = "source /mnt/nasapps/development/RSeQC/5.0.4/rseqc_5.0.4_venv/bin/activate"
innerdistanceVenv = "/mnt/nasapps/development/RSeQC/5.0.4/rseqc_5.0.4_venv/bin/inner_distance.py"
inferexperimentVenv = "/mnt/nasapps/development/RSeQC/5.0.4/rseqc_5.0.4_venv/bin/infer_experiment.py"
readgcVenv = "/mnt/nasapps/development/RSeQC/5.0.4/rseqc_5.0.4_venv/bin/read_GC.py"
readdistributionVenv = "/mnt/nasapps/development/RSeQC/5.0.4/rseqc_5.0.4_venv/bin/read_distribution.py"
junctionsaturationVenv = "/mnt/nasapps/development/RSeQC/5.0.4/rseqc_5.0.4_venv/bin/junction_saturation.py"
#phantomjs
phantomjs = "/mnt/ccrsf-ifx/Software/tools/phantomjs/phantomjs-2.1.1-linux-x86_64/bin/phantomjs"
rasterize = "/mnt/ccrsf-ifx/Software/tools/phantomjs/phantomjs-2.1.1-linux-x86_64/examples/rasterize.js"
runParametersImport = "/mnt/ccrsf-ifx/Software/scripts/bin/currentsnake/runParametersImport"
#microRNA
mirdeep2 = "module load mirdeep2/2.0.1.3; /mnt/nasapps/production/mirdeep2/2.0.1.3/bin/miRDeep2.pl"
mapper = "module load mirdeep2/2.0.1.3; /mnt/nasapps/production/mirdeep2/2.0.1.3/bin/mapper.pl"
trimGalore = 'module load samtools; module load fastqc; export PATH=$PATH:/mnt/ccrsf-ifx/Software/scripts/bin; /mnt/ccrsf-ifx/Software/tools/trimgalore/TrimGalore-0.6.7/trim_galore --path_to_cutadapt /mnt/nasapps/development/python/3.7.1/bin/cutadapt'
#virscan
fastxTrimmers = '/mnt/nasapps/development/fastx_toolkit/0.0.14/bin/fastx_trimmer'
calc_zipval='/mnt/ccrsf-ifx/Software/scripts/bin/currentsnake/virscan/bashScript/bin/calc_zipval.py'
density_plot='/mnt/ccrsf-ifx/Software/scripts/bin/currentsnake/virscan/bashScript/bindensity_plot.py'
call_hit_EM='/mnt/ccrsf-ifx/Software/scripts/bin/currentsnake/virscan/bashScript/bin/call_hits_EM.py'
