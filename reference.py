import config

#schaughencypm - Cleaned up and updated reference.py 060820

if config.ref == "mm9":
    refgen = "/mnt/ccrsf-ifx/RefGenomes/mm9_bowtie2/mm9"
    star_genome = "/mnt/ccrsf-ifx/RefGenomes/RNA_References/mm9_1/STAR/2.7.0f/genes-150"
    gtf_file = "/mnt/ccrsf-ifx/RefGenomes/RNA_References/mm9_1/genes.gtf"
    rseqc_file = "/mnt/ccrsf-ifx/RefGenomes/RNA_References/mm9_1/genes.ref.bed"
    rsem_transcriptome = "/mnt/ccrsf-ifx/RefGenomes/RNA_References/mm9_1/rsemref/mm9"
    refflat_file = "/mnt/ccrsf-ifx/RefGenomes/RNA_References/mm9_1/refFlat.txt"
    rRNA_interval = "/mnt/ccrsf-ifx/RefGenomes/RNA_References/mm9_1/mm9.rRNA_interval_list"
    conf_chip = "/mnt/ccrsf-ifx/RefGenomes/univec/fastq_screen_chip_slurm.conf"

if config.ref == "mm10":
    bwa_ref = "/mnt/ccrsf-ifx/RefGenomes/mm10_all/BWA/mm10_ordered_all.fa"
    library = "SureSelect_XT_Mouse_All_Exome"
    refgen = "/mnt/ccrsf-ifx/RefGenomes/mm10_all/BOWTIE2/mm10_ordered_all"
    bwa_ref = "/mnt/ccrsf-ifx/RefGenomes/mm10_all/BWA/mm10_ordered_all.fa"
    org = "MOUSE"
    target_bed = "/mnt/ccrsf-ifx/RefGenomes/exome/mouse/S0276129_Regions_mm10.bed6"
    star_genome = "/mnt/ccrsf-ifx/RefGenomes/RNA_References/mm10_M21/STAR/2.7.0f/genes-150"
    gtf_file = "/mnt/ccrsf-ifx/RefGenomes/RNA_References/mm10_M21/genes.gtf"
    rseqc_file = "/mnt/ccrsf-ifx/RefGenomes/RNA_References/mm10_M21/genes.ref.bed"
    rsem_transcriptome = "/mnt/ccrsf-ifx/RefGenomes/RNA_References/mm10_M21/rsemref/mm10"
    refflat_file = "/mnt/ccrsf-ifx/RefGenomes/RNA_References/mm10_M21/refFlat.txt"
    rRNA_interval = "/mnt/ccrsf-ifx/RefGenomes/RNA_References/mm10_M21/mm10.rRNA_interval_list"
    mature_miRNA = "/mnt/ccrsf-ifx/RefGenomes/mm10_miRNA/mirbaseV22_mature_mouse.fa"
    hairpin_miRNA = "/mnt/ccrsf-ifx/RefGenomes/mm10_miRNA/mirbaseV22_hairpin_mouse.fa"
    mirdeep2_genome = "/mnt/ccrsf-ifx/RefGenomes/mm10_miRNA/mm10.fa"
    known_loci_miRNA = "/mnt/ccrsf-ifx/RefGenomes/mm10_miRNA/mmu_hairpin.bed"
    blat_fasta_miRNA = "/mnt/ccrsf-ifx/RefGenomes/mm10_miRNA/mirbaseV22_mature_mouse_blat.fa"
    refgen_miRNA = "/mnt/ccrsf-ifx/RefGenomes/mm10_miRNA/mm10"
    fastq_screen_miRNA_conf = "/mnt/ccrsf-ifx/RefGenomes/FastqScreen/fastq_screen_mmu_small_RNA_slurm.conf"
    sizes = "/mnt/ccrsf-ifx/RefGenomes/mm10_all/mm10.sizes"
    deeptools_bed = "/mnt/ccrsf-ifx/RefGenomes/mm10_GTF/gencode.vM20.annotation.for.deeptools.bed"
    blacklist = "/mnt/ccrsf-ifx/Software/tools/GemCode/ATAC_Ref/refdata-cellranger-atac-mm10-1.0.1/regions/blacklist.bed"
    conf_chip = "/mnt/ccrsf-ifx/RefGenomes/univec/fastq_screen_chip_slurm.conf"

if config.ref == "hg19":
    bwa_ref = "/mnt/ccrsf-ifx/RefGenomes/hg19_BWA/hg19_chrM_1st.fa"
    org = "HUMAN"
    target_bed = "/mnt/ccrsf-ifx/RefGenomes/exome/S04380219_V5-UTR_covered.bed6"
    library = "SureSelect_hg_all_exon_v5_utr_exome"
    refgen = "/mnt/ccrsf-ifx/RefGenomes/hg19_bowtie2/hg19"
    star_genome = "/mnt/ccrsf-ifx/RefGenomes/RNA_References/hg19_19/STAR/2.7.0f/genes-150"
    gtf_file = "/mnt/ccrsf-ifx/RefGenomes/RNA_References/hg19_19/genes.gtf"
    rseqc_file = "/mnt/ccrsf-ifx/RefGenomes/RNA_References/hg19_19/genes.ref.bed"
    rsem_transcriptome = "/mnt/ccrsf-ifx/RefGenomes/RNA_References/hg19_19/rsemref/hg19"
    refflat_file = "/mnt/ccrsf-ifx/RefGenomes/RNA_References/hg19_19/refFlat.txt"
    rRNA_interval = "/mnt/ccrsf-ifx/RefGenomes/RNA_References/hg19_19/hg19.rRNA_interval_list"
    sizes = "/mnt/ccrsf-ifx/RefGenomes/hg19/hg19.sizes"
    deeptools_bed = "/mnt/ccrsf-ifx/RefGenomes/hg19_GTF/gencode.v19.annotation.for.deeptools.bed"
    blacklist = "/mnt/ccrsf-ifx/Software/tools/GemCode/ATAC_Ref/refdata-cellranger-atac-hg19-1.0.1/regions/blacklist.bed"
    conf_chip = "/mnt/ccrsf-ifx/RefGenomes/univec/fastq_screen_chip_slurm.conf"


if config.ref == "hg38":
    bwa_ref = "/mnt/ccrsf-ifx/RefGenomes/hg38/BWA/hg38_genome_with_contigs.fa"
    org = "HUMAN"
    target_bed = "/mnt/ccrsf-ifx/RefGenomes/exome/S31285117_Covered.bed6"
    library = "SureSelect_hg_all_exon_v7_exome"
    refgen = "/mnt/ccrsf-ifx/RefGenomes/hg38/BOWTIE2/hg38"
    star_genome = "/mnt/ccrsf-ifx/RefGenomes/RNA_References/hg38_30/STAR/2.7.0f/genes-150"
    gtf_file = "/mnt/ccrsf-ifx/RefGenomes/RNA_References/hg38_30/genes.gtf"
    rseqc_file = "/mnt/ccrsf-ifx/RefGenomes/RNA_References/hg38_30/genes.ref.bed"
    rsem_transcriptome = "/mnt/ccrsf-ifx/RefGenomes/RNA_References/hg38_30/rsemref/hg38"
    refflat_file = "/mnt/ccrsf-ifx/RefGenomes/RNA_References/hg38_30/refFlat_18S.txt"
    rRNA_interval = "/mnt/ccrsf-ifx/RefGenomes/RNA_References/hg38_30/hg38.rRNA_interval_list_18S"
    #refflat_file = "/mnt/ccrsf-ifx/RefGenomes/RNA_References/hg38_45/refseq_rRNA/GRCh38.refflat"
    #rRNA_interval = "/mnt/ccrsf-ifx/RefGenomes/RNA_References/hg38_45/refseq_rRNA/GRCh38.rRNA.interval"
    mature_miRNA = "/mnt/ccrsf-ifx/RefGenomes/hg38/miRNA/mirbaseV22_mature_human.fa"
    hairpin_miRNA = "/mnt/ccrsf-ifx/RefGenomes/hg38/miRNA/mirbaseV22_hairpin_human.fa"
    mirdeep2_genome = "/mnt/ccrsf-ifx/RefGenomes/hg38/BOWTIE/hg38_ordered_short.fa"
    known_loci_miRNA = "/mnt/ccrsf-ifx/RefGenomes/hg38/miRNA/hsa_hairpin.bed"
    blat_fasta_miRNA = "/mnt/ccrsf-ifx/RefGenomes/hg38/miRNA/mirbasev21_mature_oneline_for_blat.fa"
    refgen_miRNA = "/mnt/ccrsf-ifx/RefGenomes/hg38/BOWTIE/hg38_short"
    fastq_screen_miRNA_conf = "/mnt/ccrsf-ifx/RefGenomes/FastqScreen/fastq_screen_hsa_small_RNA_slurm.conf"
    sizes = "/mnt/ccrsf-ifx/RefGenomes/RNA_References/hg38_30/hg38.sizes"
    deeptools_bed = "/mnt/ccrsf-ifx/RefGenomes/RNA_References/hg38_30/genes.for.deeptools.bed"
    blacklist = "/mnt/ccrsf-ifx/Software/tools/GemCode/ATAC_Ref/refdata-cellranger-atac-GRCh38-1.0.1/regions/blacklist.bed"
    conf_chip = "/mnt/ccrsf-ifx/RefGenomes/univec/fastq_screen_chip_slurm.conf"

if config.ref == "canfam4":
    star_genome = "/mnt/ccrsf-ifx/RefGenomes/CanFam/GSD1.0/GSD1.0_rsem_overhang150"
    gtf_file = "/mnt/ccrsf-ifx/RefGenomes/CanFam/GSD1.0/GCF_011100685.1_UU_Cfam_GSD_1.0_genomic.gtf"
    rseqc_file = "/mnt/ccrsf-ifx/RefGenomes/CanFam/GSD1.0/GSD1.0.bed"
    rsem_transcriptome = "/mnt/ccrsf-ifx/RefGenomes/CanFam/GSD1.0/GSD1.0_rsem_overhang150/GSD1.0_rsem_overhang150"
    refflat_file = "/mnt/ccrsf-ifx/RefGenomes/CanFam/GSD1.0/GSD1.0.refflat"
    rRNA_interval = "/mnt/ccrsf-ifx/RefGenomes/CanFam/GSD1.0/GSD1.0.rRNA.interval"

if config.ref == "dm6":
    refgen = "/mnt/ccrsf-ifx/RefGenomes/Drosphila/bowtie2/Drosophila_BDGP6"

if config.ref == "ecoli":
    star_genome = "/mnt/ccrsf-ifx/RefGenomes/Ecoli_MG1655/Ensembl/STAR_RSEM"
    gtf_file = "/mnt/ccrsf-ifx/RefGenomes/Ecoli_MG1655/Ensembl/Escherichia_coli_str_k_12_substr_mg1655.ASM584v2.40.gtf"
    rseqc_file = "/mnt/ccrsf-ifx/RefGenomes/Ecoli_MG1655/Ensembl/ecoli.bed"
    rsem_transcriptome = "/mnt/ccrsf-ifx/RefGenomes/Ecoli_MG1655/Ensembl/STAR_RSEM/EcoliMG1655_Star_Rsem"
    refflat_file = "/mnt/ccrsf-ifx/RefGenomes/Ecoli_MG1655/Ensembl/refFlat.txt"
    rRNA_interval = "/mnt/ccrsf-ifx/RefGenomes/Ecoli_MG1655/Ensembl/rRNA.interval_list"

if config.ref == "rheMac10":
    star_genome = "/mnt/ccrsf-ifx/RefGenomes/Macaca_Mulatta/rheMac10_star_v2.7.0f/star_150"
    gtf_file = "/mnt/ccrsf-ifx/RefGenomes/Macaca_Mulatta/rheMac10_star_v2.7.0f/Macaca_mulatta.Mmul_10.103.chr.gtf"
    rseqc_file = "/mnt/ccrsf-ifx/RefGenomes/Macaca_Mulatta/rheMac10_star_v2.7.0f/Macaca_mulatta.bed"
    rsem_transcriptome = "/mnt/ccrsf-ifx/RefGenomes/Macaca_Mulatta/rheMac10_star_v2.7.0f/Macaca_mulatta_rsem"
    refflat_file = "/mnt/ccrsf-ifx/RefGenomes/Macaca_Mulatta/rheMac10_star_v2.7.0f/Macaca_mulatta.refflat"
    rRNA_interval = "/mnt/ccrsf-ifx/RefGenomes/Macaca_Mulatta/rheMac10_star_v2.7.0f/Macaca_mulatta.rRNA.interval"
    refgen = "/mnt/ccrsf-ifx/RefGenomes/Macaca_Mulatta/rheMac10_star_v2.7.0f/Macaca_mulatta"

if config.ref == "rheMac10_old":
    star_genome = "/mnt/ccrsf-ifx/RefGenomes/Macaca_Mulatta/v103_ensembl/Star_RSEM/overhang150"
    gtf_file = "/mnt/ccrsf-ifx/RefGenomes/Macaca_Mulatta/v103_ensembl/Macaca_mulatta.Mmul_10.103.chr.gtf"
    rseqc_file = "/mnt/ccrsf-ifx/RefGenomes/Macaca_Mulatta/v103_ensembl/Picard_RSEQC/rhemac10_gene_model_RSEQC.bed"
    rsem_transcriptome = "/mnt/ccrsf-ifx/RefGenomes/Macaca_Mulatta/v103_ensembl/Star_RSEM/overhang150/rhemac10_ens103_star_rsem_150"
    refflat_file = "/mnt/ccrsf-ifx/RefGenomes/Macaca_Mulatta/v103_ensembl/Picard_RSEQC/rhemac10_reflat_model_RSEQC.txt"
    rRNA_interval = "/mnt/ccrsf-ifx/RefGenomes/Macaca_Mulatta/v103_ensembl/Picard_RSEQC/Macaca_mulatta.Mmul_10.picard.rRNA.interval.txt"
    sizes = "/mnt/ccrsf-ifx/RefGenomes/Macaca_Mulatta/rheMac10.sizes"
    deeptools_bed = "/mnt/ccrsf-ifx/RefGenomes/Macaca_Mulatta/rheMac10.ncbiRefSeq.deeptools.sorted.merged.bed"
    blacklist = ""

if config.ref == "rheMac8":
    star_genome = "/mnt/ccrsf-ifx/RefGenomes/MacacaMulatta_RhesusMonkey_v8"
    gtf_file = "/mnt/ccrsf-ifx/RefGenomes/MacacaMulatta_RhesusMonkey_v8/Macaca_mulatta.Mmul_8.0.1.95.chr.gtf"
    rseqc_file = "/mnt/ccrsf-ifx/RefGenomes/MacacaMulatta_RhesusMonkey_v8/Macaca_mulatta.Mmul_8.0.1.89.chr.bed"
    rsem_transcriptome = "/mnt/ccrsf-ifx/RefGenomes/MacacaMulatta_RhesusMonkey_v8/macaca_rhesus_rsem"
    refflat_file = "/mnt/ccrsf-ifx/RefGenomes/MacacaMulatta_RhesusMonkey_v8/Picard_RSeQC/Macaca_mulatta.Mmul_8.0.1.89.chr.refflat"
    rRNA_interval = "/mnt/ccrsf-ifx/RefGenomes/MacacaMulatta_RhesusMonkey_v8/Picard_RSeQC/Macaca_mulatta.Mmul_8.0.1.89.rRNA.interval"
    blacklist = ""
    conf_chip = "/mnt/ccrsf-ifx/RefGenomes/univec/fastq_screen_chip_slurm_rhesus_macaque.conf"

if config.ref == 'virscan':
    bowtieRef = '/mnt/ccrsf-static/illumina/Project_Virscan/reference/ref_vir3'
