#!/usr/bin/env bash
#SBATCH --job-name=eury_salmon_index
#SBATCH --partition=std
#SBATCH --cpus-per-task=16
#SBATCH --time=08:00:00
#SBATCH --output=/beegfs/u/bbd8579/eurytemora_denovo/assembly/logs/salmon_index/%j.out
#SBATCH --error=/beegfs/u/bbd8579/eurytemora_denovo/assembly/logs/salmon_index/%j.err

set -euo pipefail

# Paths
BASE="/beegfs/u/bbd8579/eurytemora_denovo"
TRANSCRIPTS="$BASE/assembly_3samples/spades_out/transcripts.fasta"
INDEX_DIR="$BASE/salmon/index_3samples"

mkdir -p "$INDEX_DIR"

# Environment
source /beegfs/u/bbd8579/software/miniforge3/etc/profile.d/conda.sh
conda activate bioinfo

# Checks
command -v salmon >/dev/null 2>&1 || {
    echo "ERROR: salmon not found"
    exit 1
}

[[ -f "$TRANSCRIPTS" ]] || {
    echo "ERROR: transcript FASTA not found: $TRANSCRIPTS"
    exit 1
}

echo "=== Salmon version ==="
salmon --version

echo "=== Building Salmon index ==="
echo "Transcript FASTA: $TRANSCRIPTS"
echo "Index directory: $INDEX_DIR"

salmon index \
    -t "$TRANSCRIPTS" \
    -i "$INDEX_DIR" \
    -k 31 \
    -p "$SLURM_CPUS_PER_TASK"

echo "=== Index complete ==="
date
