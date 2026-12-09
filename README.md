# CCRSF RNASeq UMI pipeline

This repository extends the current CCRSF bulk RNA-seq Snakemake workflow with
paired-end UMI extraction and UMI-aware duplicate removal. It is an HPC-first
workflow: its reference data, executables, Slurm settings, and operational
helpers are specific to the NCI CCRSF environment. It is not intended to run on
a workstation.

The project keeps the current RNA-seq workflow structure and downstream output
names so that existing STAR, RSEM, Picard, RSeQC, Kraken2, FastQC, and MultiQC
steps continue to work. The source snapshot and hashes are recorded in
[UPSTREAM_SNAPSHOT.md](UPSTREAM_SNAPSHOT.md).

## Supported library model

This release supports paired-end Illumina data with an inline UMI at the 5-prime
end of R2. The defaults encode the EVscope/SMARTer-inspired structure that was
used to develop the workflow, but the defaults are deliberately not treated as
proof of the actual library design:

| Setting | Default | Meaning |
| --- | --- | --- |
| Source read | R2 | UMI-tools extracts the inline sequence from the start of R2. |
| Extracted sequence | 14 nt | `umi_tools extract` uses `NNNNNNNNNNNNNN`. |
| Deduplication UMI | first 8 nt | The helper keeps the first eight bases in the read name for deduplication. |
| Diagnostic motif | `ACC`, positions 9-11 | Counted in the summary; it does not filter reads. |
| R1 UMI read-through trimming | off | Must be enabled only if the library design and read length make read-through possible. |
| Minimum read-through overlap | 6 nt | Reduces chance suffix matches relative to a three-base threshold. |
| Minimum post-trim read length | 35 nt | A pair is discarded together if either mate is too short. |

An 8-nt UMI has only 65,536 possible sequences. At high molecule counts at the
same alignment position, collisions can merge distinct molecules and bias
counts downward. Confirm which bases are genuinely random and assess expected
library complexity before approving the 8-nt default. Do not substitute a
longer UMI merely because 14 bases are extracted: the non-random motif and any
other structured bases must not enter deduplication.

## UMI-aware workflow

For each input pair, the added path is:

1. `umi_tools extract` 1.1.6 removes the configured inline sequence from R2 and
   appends the full tag to both mate names.
2. The existing paired cutadapt settings perform adapter and quality trimming.
3. `scripts/trim_umi_readthrough.py` validates synchronized mate names and UMI
   tags, records motif counts, shortens the read-name tag to the configured
   deduplication UMI, and optionally removes reverse-complement UMI read-through
   from the 3-prime end of R1.
4. The existing first- and second-pass STAR settings generate the pre-dedup
   genomic alignment.
5. The BAM is coordinate-sorted and indexed, then `umi_tools dedup --paired`
   removes duplicates with explicit, reproducible settings: directional
   clustering, edit distance 1, splice-aware uniqueness, the `NH` multimapping
   tag, random seed 1, and discard policies for unmapped, chimeric, and unpaired
   records.
6. The deduplicated BAM is name-collated before `samtools fastq`. The rule fails
   if mate counts differ or singleton/other records are produced.
7. The recovered pairs are aligned once more with the current STAR parameters.
   The final genomic and transcriptome BAM names match the existing workflow,
   allowing its RSEM and QC stages to remain downstream.

The existing Picard MarkDuplicates step remains for output compatibility and
marks any residual coordinate duplicates; physical UMI-based removal has
already occurred before the final STAR alignment.

The EVscope workflow motivated the extract, optional R1 read-through handling,
paired deduplication, BAM-to-FASTQ, and final realignment pattern. This
implementation adds strict mate validation, name collation before FASTQ
recovery, atomic helper outputs, a safer read-through default, and explicit
configuration gates. See [THIRD_PARTY.md](THIRD_PARTY.md) for attribution.

## Input and project layout

Use a dedicated HPC analysis directory for each run. The versioned runtime
files must remain together, and `config.analysis` must resolve to that same
directory because Snakemake outputs are relative to its working directory.
The expected core layout is:

```text
analysis-directory/
|-- Snakefile
|-- config.py
|-- program.py
|-- reference.py
|-- cluster.json
|-- submit.sh
|-- rsemcounts.R
|-- scripts/
|   `-- trim_umi_readthrough.py
|-- fastq/
|   |-- SAMPLE_A_R1_001.fastq.gz
|   |-- SAMPLE_A_R2_001.fastq.gz
|   `-- ...
`-- Sample_SAMPLE_A/       # generated
```

Every R1 must be nonempty and have a matching R2 with the same sample basename.
This release rejects single-end input. Derive `RNASEQ_UMI_REFERENCE` from the
sample sheet and project metadata, not from the investigator or sample name.
The supported labels are those defined in `reference.py`; commonly used values
include `hg38` and `mm10`.

## Validate the UMI helper without production data

From the repository root, use Python 3.11 (the CI version). The helper tests
generate synthetic paired FASTQs in temporary directories and require no
reference genome, cluster account, or external Python packages:

```bash
python3 -m unittest discover -s tests -v
```

To exercise actual extraction, paired deduplication, and BAM-to-FASTQ recovery
without site-managed tools, use the separate smoke environment on a supported
Bioconda Linux platform. This does not change the production environment. The
test does not invoke Slurm, STAR, or the full Snakemake workflow:

```bash
conda env create --prefix "$PWD/.conda/umi-smoke" --file environment.smoke.yml
RNASEQ_UMI_ENV="$PWD/.conda/umi-smoke" \
RNASEQ_UMI_SAMTOOLS="$PWD/.conda/umi-smoke/bin/samtools" \
  bash scripts/hpc_smoke_test.sh
```

The helper tests cover paired read names, UMI/sequence normalization, and
error handling. The smoke test adds native UMI-tools and samtools validation,
but neither checks the full analysis DAG or its statistical outputs.

## Full workflow portability

The startup currently includes a site-managed run-parameter helper even with
delivery off. A portable analysis profile would need to decouple that helper,
declare executable versions and adapter/QC resources, and supply a reference
bundle with a STAR genome index, RSEM transcriptome index, RSeQC BED, and
Picard refFlat and rRNA interval files. The current configuration does not
provide that profile. Archive/report generation and notifications are
institutional steps, not part of the standalone helper. Keep them disabled
when testing away from the production site.

## Install the pinned UMI environment on the HPC

From the HPC checkout:

```bash
cd /path/to/RNASeq-UMI-pipeline

CONDA="${CONDA_EXE:-conda}"
"${CONDA}" env create \
  --solver libmamba \
  --prefix "${PWD}/.conda/umi-tools-1.1.6" \
  --file environment.yml

"${PWD}/.conda/umi-tools-1.1.6/bin/umi_tools" --version
```

The expected UMI-tools version is exactly `1.1.6`. The rest of the workflow
continues to use the absolute, site-managed program paths in `program.py`.

## Configure a run

`config.py` accepts environment variables so site defaults do not need to be
rewritten in the repository. At minimum, set and review the following from the
dedicated analysis directory:

```bash
export RNASEQ_UMI_ANALYSIS="${PWD}"
export RNASEQ_UMI_UNALIGNED=/absolute/path/to/the/exact/Unaligned/project
export RNASEQ_UMI_REFERENCE=hg38
export RNASEQ_UMI_PAIRED=2
export RNASEQ_UMI_FLOWCELL=FLOWCELL_ID
export RNASEQ_UMI_ENV=/absolute/path/to/RNASeq-UMI-pipeline/.conda/umi-tools-1.1.6

# Set this only after the UMI layout has been verified against the library
# protocol and representative reads.
export RNASEQ_UMI_LAYOUT_CONFIRMED=true
```

Important optional controls are:

| Variable | Default | Review point |
| --- | --- | --- |
| `RNASEQ_UMI_BC_PATTERN2` | 14 `N` bases | Must match the full inline R2 prefix. |
| `RNASEQ_UMI_FULL_LENGTH` | `14` | Must equal the pattern length. |
| `RNASEQ_UMI_DEDUP_LENGTH` | `8` | Must cover only random molecular-index bases. |
| `RNASEQ_UMI_TRIM_READTHROUGH` | `false` | Enable only with chemistry/read-length evidence. |
| `RNASEQ_UMI_READTHROUGH_MIN_OVERLAP` | `6` | Shorter values increase chance matches. |
| `RNASEQ_UMI_EXPECTED_MOTIF` | `ACC` | Diagnostic only; no motif-based read removal. |
| `RNASEQ_UMI_ENABLE_DELIVERY` | `false` | Enables report/archive delivery targets. |
| `RNASEQ_UMI_SEND_NOTIFICATIONS` | `false` | Enables workflow success/error notification. |

The current release intentionally requires `R2`, string extraction, an all-`N`
pattern, and paired-end input. Invalid combinations fail at Snakefile load time.

## Validate on the HPC before submission

These checks are non-submitting. Run them on the HPC, not on a local computer:

```bash
cd /absolute/path/to/the/dedicated/analysis-directory

UMI_ENV=/absolute/path/to/RNASeq-UMI-pipeline/.conda/umi-tools-1.1.6
SNAKEMAKE=/path/to/site-supported/snakemake

"${UMI_ENV}/bin/python" -m unittest discover -s tests -v
"${UMI_ENV}/bin/python" -m py_compile \
  config.py program.py reference.py scripts/trim_umi_readthrough.py
python3 -m json.tool cluster.json >/dev/null
bash -n submit.sh
"${UMI_ENV}/bin/umi_tools" --version
RNASEQ_UMI_ENV="${UMI_ENV}" bash scripts/hpc_smoke_test.sh

"${SNAKEMAKE}" \
  --snakefile Snakefile \
  --dry-run \
  --printshellcmds \
  --reason
```

A valid dry-run must finish with a job-count table and `This was a dry-run`.
Treat `MissingInputException`, `WorkflowError`, `RuleException`, `SyntaxError`,
or a traceback as a failure. Also verify the sample count, the same number of
R1/R2 files, the intended reference, and the exact source paths behind any
FASTQ symlinks.

Before any authorized submission, verify that no earlier launch occurred:

```bash
find . -maxdepth 1 -type f \( -name 'slurm-*' -o -name 'job.log' \) -print
squeue -u "${USER}"
```

An empty artifact search is expected for a repository-only preparation. A
submission, if later authorized, should use only the reviewed analysis
directory and its reviewed `submit.sh` from the production `ccrsfifx` account;
capture and verify the returned Slurm job ID immediately.

## Main outputs

In addition to the existing bulk RNA-seq deliverables, each sample records:

- `logs/<sample>_umi_extract.log`
- `logs/<sample>_umi_readthrough.summary.tsv`
- `logs/<sample>_umi_dedup.log`
- `logs/<sample>_dedup_fastq.log`

Intermediate extracted, pre-dedup alignment, sorted BAM, and recovered FASTQ
files are temporary Snakemake products. The final STAR/RSEM/QC output names are
kept compatible with the current CCRSF workflow.

## Scope and limitations

- Paired-end Illumina only; single-end libraries are rejected.
- R2-inline, fixed-length string UMIs only in this release.
- No generic per-gene deduplication is enabled. Deduplication is based on
  genomic alignment coordinates, UMI, and the configured splice/multimap rules.
- Motif counts are diagnostic and are not a chemistry-validation substitute.
- A successful unit test or dry-run does not establish biological validity or
  prove a complete production run.
- The repository depends on live CCRSF paths. Recheck paths and versions before
  production use because site software and reference locations can change.
