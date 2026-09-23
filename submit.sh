#!/bin/bash
#SBATCH --partition=norm
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --mem=4g
#SBATCH --time=96:00:00
#SBATCH --no-requeue
#SBATCH --job-name=RNASeq-UMI

set -euo pipefail
umask 0002

readonly SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
readonly SNAKEMAKE_BIN="/mnt/nasapps/development/python/3.7.1/bin/snakemake"
readonly CLUSTER_STATUS="/mnt/ccrsf-ifx/Software/scripts/bin/currentsnake/cluster_status.py"

cd "${SCRIPT_DIR}"
export RNASEQ_UMI_ENV="${RNASEQ_UMI_ENV:-${SCRIPT_DIR}/.conda/umi-tools-1.1.6}"

test -x "${SNAKEMAKE_BIN}"
test -x "${RNASEQ_UMI_ENV}/bin/umi_tools"
test -x "${RNASEQ_UMI_ENV}/bin/python"

"${SNAKEMAKE_BIN}" \
    --jobname 's.{jobid}.{rulename}' \
    --latency-wait 600 \
    -j 500 \
    --rerun-incomplete \
    --restart-times 4 \
    --keep-going \
    --stats snakemake.stats \
    --printshellcmds \
    --cluster-config cluster.json \
    --cluster "sbatch --partition={cluster.partition} --nodes=1 --ntasks={cluster.threads} --mem={cluster.mem} --time={cluster.time} --no-requeue" \
    --cluster-status "${CLUSTER_STATUS}" \
    >snakemake.log 2>&1
