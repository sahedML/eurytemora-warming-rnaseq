#!/usr/bin/env bash
#SBATCH --job-name=eury_resume
#SBATCH --partition=std
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=192
#SBATCH --time=12:00:00
#SBATCH --output=/beegfs/u/bbd8579/eurytemora_denovo/assembly_3samples/logs/%x_%j.out
#SBATCH --error=/beegfs/u/bbd8579/eurytemora_denovo/assembly_3samples/logs/%x_%j.err

set -euo pipefail

BASE="/beegfs/u/bbd8579/eurytemora_denovo"
OUTDIR="$BASE/assembly_3samples/spades_out"

eval "$(conda shell.bash hook)"
conda activate spades_env

echo "Resuming Eurytemora transcriptome assembly"
echo "Node: $(hostname)"
echo "CPUs allocated: $SLURM_CPUS_PER_TASK"
echo "Start: $(date)"

[[ -s "$OUTDIR/params.txt" ]] || {
    echo "ERROR: Existing rnaSPAdes parameters not found"
    exit 1
}

rnaspades.py \
    --continue \
    -o "$OUTDIR"

echo "rnaSPAdes continuation finished: $(date)"

if [[ -s "$OUTDIR/transcripts.fasta" ]]; then
    echo "SUCCESS: transcripts.fasta exists"
    ls -lh "$OUTDIR/transcripts.fasta"
else
    echo "WARNING: transcripts.fasta not found"
    exit 1
fi
