# Third-party software and design references

This repository does not vendor the packages or external repositories listed
below. They remain subject to their own licenses and citation requirements.

## UMI-tools

- Project: [CGAT UMI-tools](https://github.com/CGATOxford/UMI-tools)
- Pinned release: [v1.1.6](https://github.com/CGATOxford/UMI-tools/releases/tag/v1.1.6)
- Documentation:
  [quick start](https://umi-tools.readthedocs.io/en/latest/QUICK_START.html),
  [`extract`](https://umi-tools.readthedocs.io/en/latest/reference/extract.html),
  and [`dedup`](https://umi-tools.readthedocs.io/en/latest/reference/dedup.html)
- License: [MIT](https://github.com/CGATOxford/UMI-tools/blob/v1.1.6/LICENSE)

UMI-tools performs the native paired FASTQ extraction and the paired,
alignment-aware UMI deduplication in this workflow. Version 1.1.6 is pinned in
`environment.yml` so behavior is not silently changed by a later release.

## EVscope

- Project: [The Dong Lab EVscope](https://github.com/TheDongLab/EVscope)
- Reviewed revision:
  [`01ec22846f93ca732085718a97ff6c5f2d7ed6e2`](https://github.com/TheDongLab/EVscope/tree/01ec22846f93ca732085718a97ff6c5f2d7ed6e2)
- Relevant references:
  [Step 3 in EVscope.sh](https://github.com/TheDongLab/EVscope/blob/01ec22846f93ca732085718a97ff6c5f2d7ed6e2/EVscope.sh#L981-L1004)
  and
  [Step_03_UMIAdapterTrimR1.py](https://github.com/TheDongLab/EVscope/blob/01ec22846f93ca732085718a97ff6c5f2d7ed6e2/bin/Step_03_UMIAdapterTrimR1.py)
- License: [MIT](https://github.com/TheDongLab/EVscope/blob/01ec22846f93ca732085718a97ff6c5f2d7ed6e2/LICENSE)

EVscope was used as a design reference for its 14-base R2 extraction, use of an
8-base molecular index, optional reverse-complement UMI read-through handling
in R1, paired UMI deduplication, and realignment after BAM-to-FASTQ conversion.
This repository does not vendor an EVscope checkout. Its implementation is
adapted to the current CCRSF workflow and adds explicit configuration gates,
mate validation, name collation before FASTQ recovery, and conservative
read-through defaults.

## Existing CCRSF workflow dependencies

The inherited pipeline invokes additional externally installed tools including
Snakemake, STAR, samtools, cutadapt, FastQC, Kraken2, Krona, Picard, RSEM,
RSeQC, deepTools, and MultiQC. Their site-managed paths are recorded in
`program.py`; their source code is not redistributed here. Users must follow
the upstream licenses and citation guidance for each tool used in an analysis.

The BAM-to-FASTQ stage follows the mate-ordering requirements documented in the
[samtools fastq manual](https://www.htslib.org/doc/samtools-fasta.html) by
name-collating the paired BAM before FASTQ recovery.
