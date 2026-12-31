
#!/bin/bash
#SBATCH --job-name=eury_fastp
#SBATCH --partition=std
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --time=12:00:00
#SBATCH --array=1-9%6
#SBATCH --output=assembly/logs/%A_%a.fastp.out
#SBATCH --error=assembly/logs/%A_%a.fastp.err

set -euo pipefail

BASE=/beegfs/u/bbd8579/eurytemora_denovo
RAW="$BASE/raw_reads"
TRIM="$BASE/trimmed_strict"
REP="$BASE/reports/fastp"
SAMPLES="$BASE/sample_lists/eurytemora_samples.txt"

cd "$BASE"

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate bioinfo

mkdir -p "$TRIM" "$REP"

sample=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$SAMPLES")

echo "Processing sample: $sample"

fastp \
    -i "$RAW/${sample}_R1_001.fastq.gz" \
    -I "$RAW/${sample}_R2_001.fastq.gz" \
    -o "$TRIM/${sample}_R1.trim.fastq.gz" \
    -O "$TRIM/${sample}_R2.trim.fastq.gz" \
    --detect_adapter_for_pe \
    --trim_front1 3 \
    --trim_front2 3 \
    --cut_front \
    --cut_tail \
    --cut_window_size 4 \
    --cut_mean_quality 20 \
    --length_required 50 \
    --thread "$SLURM_CPUS_PER_TASK" \
    --html "$REP/${sample}.fastp.html" \
    --json "$REP/${sample}.fastp.json"

echo "Completed sample: $sample"

