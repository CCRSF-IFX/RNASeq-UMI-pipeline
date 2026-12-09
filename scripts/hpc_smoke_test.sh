#!/usr/bin/env bash
# Synthetic smoke test for UMI extraction, deduplication, and BAM-to-FASTQ recovery.
# This script never invokes Snakemake, Slurm, sbatch, or production inputs.

set -euo pipefail

fail() {
    printf 'ERROR: %s\n' "$*" >&2
    exit 1
}

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
umi_env="${RNASEQ_UMI_ENV:-${repo_root}/.conda/umi-tools-1.1.6}"
umi_tools="${umi_env}/bin/umi_tools"
umi_python="${umi_env}/bin/python"
helper="${repo_root}/scripts/trim_umi_readthrough.py"

[[ -x "$umi_tools" ]] || fail "UMI-tools executable not found at ${umi_tools}"
[[ -x "$umi_python" ]] || fail "Python executable not found at ${umi_python}"
[[ -f "$helper" ]] || fail "UMI normalization helper not found at ${helper}"

export PATH="${umi_env}/bin:${PATH}"

umi_version_output="$("$umi_tools" --version 2>&1)" || fail "UMI-tools is not runnable"
if [[ "$umi_version_output" =~ ([0-9]+\.[0-9]+\.[0-9]+) ]]; then
    umi_version="${BASH_REMATCH[1]}"
else
    fail "could not parse UMI-tools version from: ${umi_version_output}"
fi
[[ "$umi_version" == "1.1.6" ]] || fail "expected UMI-tools 1.1.6, found ${umi_version}"

if [[ -n "${RNASEQ_UMI_SAMTOOLS:-}" ]]; then
    samtools_bin="$RNASEQ_UMI_SAMTOOLS"
elif [[ -x /mnt/nasapps/production/samtools/1.16.1/bin/samtools ]]; then
    samtools_bin=/mnt/nasapps/production/samtools/1.16.1/bin/samtools
else
    samtools_bin="$(command -v samtools || true)"
fi
[[ -n "$samtools_bin" && -x "$samtools_bin" ]] || fail "samtools is not available"
samtools_version="$("$samtools_bin" --version | sed -n '1p')" || fail "samtools is not runnable"
[[ "$samtools_version" == samtools\ * ]] || fail "unexpected samtools version output: ${samtools_version}"

command -v gzip >/dev/null 2>&1 || fail "gzip is not available"
command -v mktemp >/dev/null 2>&1 || fail "mktemp is not available"

tmp_base="${TMPDIR:-/tmp}"
[[ -d "$tmp_base" ]] || fail "temporary directory base does not exist: ${tmp_base}"
smoke_dir="$(mktemp -d "${tmp_base%/}/rnaseq-umi-smoke.XXXXXX")"
cleanup() {
    if [[ -n "${smoke_dir:-}" && -d "$smoke_dir" && "$smoke_dir" != "/" ]]; then
        rm -rf -- "$smoke_dir"
    fi
}
trap cleanup EXIT
trap 'exit 130' INT
trap 'exit 143' TERM

read_id='INST_RUN_001:1:FC:1:1101:100:200'
full_tag='ACGTACGTACCCTA'
dedup_umi='ACGTACGT'
r1_sequence="$(printf 'ACGT%.0s' {1..10})"
r2_payload="$(printf 'TGCA%.0s' {1..10})"
r1_quality="$(printf 'I%.0s' {1..40})"
r2_quality="$(printf 'I%.0s' {1..54})"

{
    printf '@%s 1:N:0:ACGT\n%s\n+\n%s\n' "$read_id" "$r1_sequence" "$r1_quality"
} | gzip -c >"${smoke_dir}/input_R1.fastq.gz"
{
    printf '@%s 2:N:0:ACGT\n%s%s\n+\n%s\n' \
        "$read_id" "$full_tag" "$r2_payload" "$r2_quality"
} | gzip -c >"${smoke_dir}/input_R2.fastq.gz"

"$umi_tools" extract \
    --extract-method=string \
    --read2-only \
    --bc-pattern2=NNNNNNNNNNNNNN \
    --umi-separator=_ \
    --stdin="${smoke_dir}/input_R1.fastq.gz" \
    --read2-in="${smoke_dir}/input_R2.fastq.gz" \
    --stdout="${smoke_dir}/extracted_R1.fastq.gz" \
    --read2-out="${smoke_dir}/extracted_R2.fastq.gz" \
    --log="${smoke_dir}/umi_extract.log"

extracted_r1_header="$(gzip -dc "${smoke_dir}/extracted_R1.fastq.gz" | sed -n '1p')"
extracted_r2_header="$(gzip -dc "${smoke_dir}/extracted_R2.fastq.gz" | sed -n '1p')"
extracted_r2_sequence="$(gzip -dc "${smoke_dir}/extracted_R2.fastq.gz" | sed -n '2p')"
[[ "${extracted_r1_header%% *}" == "@${read_id}_${full_tag}" ]] || \
    fail "R1 header does not contain the full extracted tag: ${extracted_r1_header}"
[[ "${extracted_r2_header%% *}" == "@${read_id}_${full_tag}" ]] || \
    fail "R2 header does not contain the full extracted tag: ${extracted_r2_header}"
[[ "$extracted_r2_sequence" == "$r2_payload" ]] || \
    fail "UMI-tools did not remove exactly 14 bases from R2"

# Omitting --trim-readthrough is intentional: the conservative default leaves R1 unchanged.
"$umi_python" "$helper" \
    --input-r1 "${smoke_dir}/extracted_R1.fastq.gz" \
    --input-r2 "${smoke_dir}/extracted_R2.fastq.gz" \
    --output-r1 "${smoke_dir}/normalized_R1.fastq.gz" \
    --output-r2 "${smoke_dir}/normalized_R2.fastq.gz" \
    --summary "${smoke_dir}/normalization.tsv" \
    --full-length 14 \
    --dedup-length 8 \
    --separator _ \
    --min-overlap 6 \
    --error-rate 0.1 \
    --min-length 1 \
    --motif ACC \
    --motif-start 9

normalized_r1_header="$(gzip -dc "${smoke_dir}/normalized_R1.fastq.gz" | sed -n '1p')"
normalized_r2_header="$(gzip -dc "${smoke_dir}/normalized_R2.fastq.gz" | sed -n '1p')"
normalized_r1_sequence="$(gzip -dc "${smoke_dir}/normalized_R1.fastq.gz" | sed -n '2p')"
normalized_r2_sequence="$(gzip -dc "${smoke_dir}/normalized_R2.fastq.gz" | sed -n '2p')"

[[ "${normalized_r1_header%% *}" == "@${read_id}_${dedup_umi}" ]] || \
    fail "R1 header was not shortened to the 8-nt dedup UMI: ${normalized_r1_header}"
[[ "${normalized_r2_header%% *}" == "@${read_id}_${dedup_umi}" ]] || \
    fail "R2 header was not shortened to the 8-nt dedup UMI: ${normalized_r2_header}"
[[ "$normalized_r1_sequence" == "$r1_sequence" ]] || \
    fail "R1 changed even though read-through trimming was disabled"
[[ "$normalized_r2_sequence" == "$r2_payload" ]] || \
    fail "R2 changed after normalization"
grep -Fqx $'input_pairs\t1' "${smoke_dir}/normalization.tsv" || \
    fail "normalization summary does not report one input pair"
grep -Fqx $'output_pairs\t1' "${smoke_dir}/normalization.tsv" || \
    fail "normalization summary does not report one output pair"
grep -Fqx $'r1_readthrough_trimmed_pairs\t0' "${smoke_dir}/normalization.tsv" || \
    fail "normalization summary reports unexpected R1 trimming"
grep -Fqx $'motif_match_pairs\t1' "${smoke_dir}/normalization.tsv" || \
    fail "normalization summary does not report the expected ACC motif"

# Three coordinate-sorted read pairs exercise paired UMI deduplication: two
# pairs share coordinates/TLEN/UMI and should collapse, while one has a
# different UMI and must remain.
sam_sequence="$r1_sequence"
sam_quality="$r1_quality"
{
    printf '@HD\tVN:1.6\tSO:coordinate\n'
    printf '@SQ\tSN:chr1\tLN:1000\n'
    for qname in dup_one_AAAAAAAA dup_two_AAAAAAAA unique_read_CCCCCCCC; do
        printf '%s\t99\tchr1\t101\t60\t40M\t=\t201\t140\t%s\t%s\tNH:i:1\n' \
            "$qname" "$sam_sequence" "$sam_quality"
    done
    for qname in dup_one_AAAAAAAA dup_two_AAAAAAAA unique_read_CCCCCCCC; do
        printf '%s\t147\tchr1\t201\t60\t40M\t=\t101\t-140\t%s\t%s\tNH:i:1\n' \
            "$qname" "$sam_sequence" "$sam_quality"
    done
} >"${smoke_dir}/paired.sam"

"$samtools_bin" view -b -o "${smoke_dir}/paired.unsorted.bam" "${smoke_dir}/paired.sam"
"$samtools_bin" sort -o "${smoke_dir}/paired.bam" "${smoke_dir}/paired.unsorted.bam"
"$samtools_bin" index "${smoke_dir}/paired.bam"
mkdir -p "${smoke_dir}/umi_tmp"

"$umi_tools" dedup \
    -I "${smoke_dir}/paired.bam" \
    -S "${smoke_dir}/dedup.bam" \
    --paired \
    --extract-umi-method=read_id \
    --umi-separator=_ \
    --method=directional \
    --edit-distance-threshold=1 \
    --spliced-is-unique \
    --multimapping-detection-method=NH \
    --random-seed=1 \
    --unmapped-reads=discard \
    --chimeric-pairs=discard \
    --unpaired-reads=discard \
    --temp-dir="${smoke_dir}/umi_tmp" \
    --log="${smoke_dir}/umi_dedup.log"

"$samtools_bin" quickcheck "${smoke_dir}/dedup.bam" || fail "deduplicated BAM failed quickcheck"
input_alignments="$($samtools_bin view -c -F 0x900 "${smoke_dir}/paired.bam")"
dedup_alignments="$($samtools_bin view -c -F 0x900 "${smoke_dir}/dedup.bam")"
[[ "$input_alignments" -eq 6 ]] || fail "expected six input alignments, found ${input_alignments}"
[[ "$dedup_alignments" -eq 4 ]] || fail "expected four deduplicated alignments, found ${dedup_alignments}"

dedup_names="$($samtools_bin view "${smoke_dir}/dedup.bam" | cut -f1 | sort -u)"
grep -Eq '_AAAAAAAA$' <<<"$dedup_names" || fail "shared AAAAAAAA UMI family was not retained"
grep -Eq '_CCCCCCCC$' <<<"$dedup_names" || fail "distinct CCCCCCCC UMI family was lost"

"$samtools_bin" collate -@ 1 -O -u "${smoke_dir}/dedup.bam" |
    "$samtools_bin" fastq -@ 1 -n -F 0x900 \
        -1 "${smoke_dir}/dedup_R1.fastq.gz" \
        -2 "${smoke_dir}/dedup_R2.fastq.gz" \
        -s "${smoke_dir}/dedup_singletons.fastq.gz" \
        -0 "${smoke_dir}/dedup_other.fastq.gz" \
        - 2>"${smoke_dir}/samtools_fastq.log"

for fastq in dedup_R1 dedup_R2 dedup_singletons dedup_other; do
    gzip -t "${smoke_dir}/${fastq}.fastq.gz" || fail "invalid gzip output: ${fastq}.fastq.gz"
done
dedup_r1_count="$(gzip -dc "${smoke_dir}/dedup_R1.fastq.gz" | awk 'END {print NR / 4}')"
dedup_r2_count="$(gzip -dc "${smoke_dir}/dedup_R2.fastq.gz" | awk 'END {print NR / 4}')"
singleton_count="$(gzip -dc "${smoke_dir}/dedup_singletons.fastq.gz" | awk 'END {print NR / 4}')"
other_count="$(gzip -dc "${smoke_dir}/dedup_other.fastq.gz" | awk 'END {print NR / 4}')"
[[ "$dedup_r1_count" -eq 2 && "$dedup_r2_count" -eq 2 ]] || \
    fail "deduplicated FASTQ mate counts are not both two"
[[ "$singleton_count" -eq 0 && "$other_count" -eq 0 ]] || \
    fail "deduplicated FASTQ conversion produced singleton or other records"

printf 'PASS: UMI-tools %s extract/dedup and BAM-to-FASTQ round-trip; %s verified.\n' \
    "$umi_version" "$samtools_version"
