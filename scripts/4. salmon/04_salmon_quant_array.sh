#!/usr/bin/env bash
#SBATCH --job-name=eury_salmon_quant
#SBATCH --partition=std
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --time=12:00:00
#SBATCH --array=1-9%9
#SBATCH --output=/beegfs/u/bbd8579/eurytemora_denovo/assembly/logs/salmon_quant/%A_%a.out
#SBATCH --error=/beegfs/u/bbd8579/eurytemora_denovo/assembly/logs/salmon_quant/%A_%a.err

set -euo pipefail

BASE="/beegfs/u/bbd8579/eurytemora_denovo"

INDEX_DIR="$BASE/salmon/index_3samples"
OUTDIR="$BASE/salmon/quants_3samples"
SAMPLE_LIST="$BASE/salmon/01_sample_list.txt"

source /beegfs/u/bbd8579/software/miniforge3/etc/profile.d/conda.sh
conda activate bioinfo

command -v salmon >/dev/null 2>&1 || {
    echo "ERROR: salmon not found"
    exit 1
}

[[ -f "$INDEX_DIR/info.json" ]] || {
    echo "ERROR: Salmon index not found"
    exit 1
}

[[ -f "$SAMPLE_LIST" ]] || {
    echo "ERROR: sample list not found"
    exit 1
}

TOTAL=$(wc -l < "$SAMPLE_LIST")
TASK_ID=${SLURM_ARRAY_TASK_ID:-1}

if (( TASK_ID > TOTAL )); then
    echo "No sample for task $TASK_ID"
    exit 0
fi

sample=$(sed -n "${TASK_ID}p" "$SAMPLE_LIST" | cut -f1)
r1=$(sed -n "${TASK_ID}p" "$SAMPLE_LIST" | cut -f2)
r2=$(sed -n "${TASK_ID}p" "$SAMPLE_LIST" | cut -f3)

[[ -f "$r1" ]] || {
    echo "ERROR: missing R1: $r1"
    exit 1
}

[[ -f "$r2" ]] || {
    echo "ERROR: missing R2: $r2"
    exit 1
}

mkdir -p "$OUTDIR/$sample"

echo "=== Salmon quantification ==="
echo "Sample: $sample"
echo "R1: $r1"
echo "R2: $r2"
echo "Output: $OUTDIR/$sample"

salmon quant \
    -i "$INDEX_DIR" \
    -l A \
    -1 "$r1" \
    -2 "$r2" \
    -p "$SLURM_CPUS_PER_TASK" \
    --validateMappings \
    --seqBias \
    --gcBias \
    -o "$OUTDIR/$sample"

echo "=== Finished: $sample ==="
date
