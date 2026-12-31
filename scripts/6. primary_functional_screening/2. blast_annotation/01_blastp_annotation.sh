#!/bin/bash
#SBATCH --job-name=Eury_BLASTP
#SBATCH --partition=std
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=96
#SBATCH --time=12:00:00
#SBATCH --output=/beegfs/u/bbd8579/eurytemora_denovo/functional_annotation/logs/blastp_%A_%a.out
#SBATCH --error=/beegfs/u/bbd8579/eurytemora_denovo/functional_annotation/logs/blastp_%A_%a.err
#SBATCH --array=1-2

set -euo pipefail

BASE="/beegfs/u/bbd8579/eurytemora_denovo/functional_annotation"

BLASTP="/beegfs/u/bbd8579/software/envs/cyclops_blast/bin/blastp"

QUERY="$BASE/query/eurytemora_DGE_proteins.pep"

if [ "$SLURM_ARRAY_TASK_ID" -eq 1 ]; then
    DB="$BASE/blastdb/swissprot"
    OUT="$BASE/results/01_eurytemora_swissprot_blastp.tsv"
else
    DB="$BASE/blastdb/copepoda"
    OUT="$BASE/results/02_eurytemora_copepoda_blastp.tsv"
fi

echo "Database: $DB"
echo "Output: $OUT"
echo "CPUs: $SLURM_CPUS_PER_TASK"
date

"$BLASTP" \
    -query "$QUERY" \
    -db "$DB" \
    -evalue 1e-5 \
    -max_target_seqs 10 \
    -num_threads "$SLURM_CPUS_PER_TASK" \
    -outfmt "6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore stitle" \
    -out "$OUT"

echo "BLASTP completed"
date
