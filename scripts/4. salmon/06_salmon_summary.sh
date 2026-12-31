#!/usr/bin/env bash
#SBATCH --job-name=eury_salmon_summary
#SBATCH --partition=std
#SBATCH --cpus-per-task=1
#SBATCH --time=01:00:00
#SBATCH --output=/beegfs/u/bbd8579/eurytemora_denovo/assembly/logs/salmon_summary/%j.out
#SBATCH --error=/beegfs/u/bbd8579/eurytemora_denovo/assembly/logs/salmon_summary/%j.err

set -euo pipefail

BASE="/beegfs/u/bbd8579/eurytemora_denovo"
OUTDIR="$BASE/salmon/quants_3samples"
SUMMARY="$BASE/salmon/07_salmon_quant_summary.tsv"

echo -e "sample\tquant_sf\tmeta_info_json\tlib_type\tnum_processed\tnum_mapped\tpercent_mapped" > "$SUMMARY"

for d in "$OUTDIR"/*; do
    [[ -d "$d" ]] || continue

    sample=$(basename "$d")
    qsf="$d/quant.sf"
    meta="$d/aux_info/meta_info.json"

    qsf_status="missing"
    meta_status="missing"
    lib_type="NA"
    num_processed="NA"
    num_mapped="NA"
    percent_mapped="NA"

    [[ -f "$qsf" ]] && qsf_status="present"
    [[ -f "$meta" ]] && meta_status="present"

    if [[ -f "$meta" ]]; then
        lib_type=$(grep '"library_types"' "$meta" | sed 's/.*\[\(.*\)\].*/\1/' | tr -d '" ' || true)
        num_processed=$(grep '"num_processed"' "$meta" | head -1 | sed 's/.*: //; s/,//' || true)
        num_mapped=$(grep '"num_mapped"' "$meta" | head -1 | sed 's/.*: //; s/,//' || true)
        percent_mapped=$(grep '"percent_mapped"' "$meta" | head -1 | sed 's/.*: //; s/,//' || true)
    fi

    echo -e "${sample}\t${qsf_status}\t${meta_status}\t${lib_type}\t${num_processed}\t${num_mapped}\t${percent_mapped}" >> "$SUMMARY"
done

echo "Summary written to: $SUMMARY"
cat "$SUMMARY"
