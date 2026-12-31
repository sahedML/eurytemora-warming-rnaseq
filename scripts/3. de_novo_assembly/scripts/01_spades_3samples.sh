#!/usr/bin/env bash
#SBATCH --job-name=eury_3samples
#SBATCH --partition=std
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=192
#SBATCH --time=12:00:00
#SBATCH --output=/beegfs/u/bbd8579/eurytemora_denovo/assembly_3samples/logs/%x_%j.out
#SBATCH --error=/beegfs/u/bbd8579/eurytemora_denovo/assembly_3samples/logs/%x_%j.err

set -euo pipefail

BASE="/beegfs/u/bbd8579/eurytemora_denovo"
DATASET="$BASE/assembly_3samples/sample_lists/eurytemora_spades_3samples.yaml"
OUTDIR="$BASE/assembly_3samples/spades_out"

eval "$(conda shell.bash hook)"
conda activate spades_env

echo "Starting Eurytemora three-sample assembly"
echo "Node: $(hostname)"
echo "CPUs: $SLURM_CPUS_PER_TASK"
echo "Start: $(date)"

[[ -s "$DATASET" ]] || {
    echo "ERROR: Dataset YAML missing"
    exit 1
}

if [[ -d "$OUTDIR" ]] && [[ -n "$(ls -A "$OUTDIR")" ]]; then
    echo "ERROR: Assembly output directory is not empty"
    exit 1
fi

rnaspades.py \
    --dataset "$DATASET" \
    -t "$SLURM_CPUS_PER_TASK" \
    -m 350 \
    --checkpoints last \
    -o "$OUTDIR"

[[ -s "$OUTDIR/transcripts.fasta" ]] || {
    echo "ERROR: transcripts.fasta missing"
    exit 1
}

echo "Assembly completed: $(date)"
ls -lh "$OUTDIR/transcripts.fasta"
