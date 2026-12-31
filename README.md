# Eurytemora warming RNA-seq

Eurytemora transcriptomes from the warming experiment. Includes expression analysis, functional annotation and heat-shock protein plots.

## Using these scripts

Data and external reference files are excluded. Check input paths, software dependencies and computing environment in each script before running it. The list below is a file index and does not specify execution order.

## Scripts

- `scripts/2. trimming/run_trimming.sh`
- `scripts/3. de_novo_assembly/scripts/01_spades_3samples.sh`
- `scripts/3. de_novo_assembly/scripts/02_spades_continue.sh`
- `scripts/4. salmon/02_salmon_index.sh`
- `scripts/4. salmon/04_salmon_quant_array.sh`
- `scripts/4. salmon/06_salmon_summary.sh`
- `scripts/4. salmon/08_merge_salmon_counts.py`
- `scripts/5. DGE/3. eurytemora_dge.py`
- `scripts/6. primary_functional_screening/1. protein_prediction/5. extract_DGE_transcripts.py`
- `scripts/6. primary_functional_screening/2. blast_annotation/01_blastp_annotation.sh`
- `scripts/6. primary_functional_screening/2. blast_annotation/06_select_best_blast_hits.py`
- `scripts/6. primary_functional_screening/2. blast_annotation/09_merge_functional_annotations.py`
- `scripts/6. primary_functional_screening/3. functional_families/13. build_eurytemora_warming_master.py`
- `scripts/6. primary_functional_screening/3. functional_families/5. classify_functional_families_regulation.py`
- `scripts/7. find_HSP/5. Eurytemora_HSP_regulation.py`
- `scripts/heatmap/4. build_selected_gene_heatmap_tight.py`
