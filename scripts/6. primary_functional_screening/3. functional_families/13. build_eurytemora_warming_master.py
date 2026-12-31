#!/usr/bin/env python3
"""Build complete transcript-level warming DGE masters from existing local files.
Run in 3. functional_families: python 13_build_eurytemora_warming_master.py
Requires pandas. No reanalysis or BLAST is performed.
"""
from pathlib import Path
import re
import pandas as pd

ROOT = Path(__file__).resolve().parent
ANNOTATION = ROOT / '10. Eurytemora_protein_family_master.csv'
FAMILY = ROOT / '11. Eurytemora_transcript_family_master.csv'
DGE = {
    'Warm_vs_Control': ROOT / '1. DGE_Warm_vs_Control.csv',
    'Hot_vs_Control': ROOT / '2. DGE_Hot_vs_Control.csv',
    'Hot_vs_Warm': ROOT / '3. DGE_Hot_vs_Warm.csv',
}
OUT_ANNOT = ROOT / '13. Eurytemora_Unique_Transcript_Annotation_Master.csv'
OUT_DGE = ROOT / '14. Eurytemora_Warming_Complete_DGE_Master.csv'
OUT_QC = ROOT / '15. Eurytemora_Warming_Master_QC.txt'

for p in [ANNOTATION, FAMILY, *DGE.values()]:
    if not p.exists():
        raise FileNotFoundError(f'Missing required file: {p}')

def unique_join(series):
    values = sorted({str(v).strip() for v in series.dropna() if str(v).strip()})
    return '; '.join(values)

def symbols(desc):
    if pd.isna(desc):
        return None
    match = re.search(r'\bGN=([^\s]+)', str(desc))
    return match.group(1) if match else None

prot = pd.read_csv(ANNOTATION, low_memory=False)
required = {'transcript_id', 'protein_id', 'swissprot_description', 'swissprot_id',
            'selected_protein_name', 'preferred_description', 'annotation_source'}
missing = required - set(prot.columns)
if missing:
    raise ValueError(f'Protein master missing columns: {sorted(missing)}')
prot['gene_symbol_candidate'] = prot['swissprot_description'].map(symbols)
prot['swissprot_evalue_numeric'] = pd.to_numeric(prot.get('swissprot_evalue'), errors='coerce')
prot['swissprot_bitscore_numeric'] = pd.to_numeric(prot.get('swissprot_bitscore'), errors='coerce')
prot['swissprot_query_coverage_numeric'] = pd.to_numeric(prot.get('swissprot_query_coverage'), errors='coerce')
prot['swissprot_identity_numeric'] = pd.to_numeric(prot.get('swissprot_identity'), errors='coerce')

# Deterministic best representative: prefer informative Swiss-Prot symbol/name,
# then smaller e-value, higher bitscore, coverage and identity.
prot['_has_symbol'] = prot['gene_symbol_candidate'].notna().astype(int)
prot['_has_name'] = prot['selected_protein_name'].notna().astype(int)
prot = prot.sort_values(
    ['transcript_id', '_has_symbol', '_has_name', 'swissprot_evalue_numeric',
     'swissprot_bitscore_numeric', 'swissprot_query_coverage_numeric',
     'swissprot_identity_numeric', 'protein_id'],
    ascending=[True, False, False, True, False, False, False, True],
    na_position='last', kind='stable'
)
representatives = prot.drop_duplicates('transcript_id').copy()
aggregate = prot.groupby('transcript_id', sort=False).agg(
    protein_count_annotation=('protein_id', 'nunique'),
    gene_symbol_candidate_count=('gene_symbol_candidate', lambda s: s.dropna().nunique()),
    all_candidate_gene_symbols=('gene_symbol_candidate', unique_join),
    all_candidate_protein_names=('selected_protein_name', unique_join),
).reset_index()
cols = ['transcript_id', 'protein_id', 'gene_symbol_candidate', 'selected_protein_name',
        'swissprot_id', 'copepoda_id', 'preferred_description', 'annotation_source',
        'swissprot_evalue', 'swissprot_bitscore', 'swissprot_identity',
        'swissprot_query_coverage']
cols = [c for c in cols if c in representatives]
ann = representatives[cols].rename(columns={
    'protein_id': 'representative_protein_id',
    'gene_symbol_candidate': 'representative_gene_symbol',
    'selected_protein_name': 'representative_protein_name',
    'swissprot_id': 'representative_swissprot_id',
    'copepoda_id': 'representative_copepoda_id',
}).merge(aggregate, on='transcript_id', validate='one_to_one')
ann['gene_symbol_conflict'] = ann['gene_symbol_candidate_count'] > 1
ann['representative_gene_symbol'] = ann['representative_gene_symbol'].where(
    ~ann['gene_symbol_conflict'], pd.NA
)
ann['gene_symbol_status'] = 'No Swiss-Prot gene symbol'
ann.loc[ann['gene_symbol_candidate_count'] == 1, 'gene_symbol_status'] = 'Single candidate symbol'
ann.loc[ann['gene_symbol_conflict'], 'gene_symbol_status'] = 'Conflicting candidate symbols'
ann['putative_assembly_group'] = ann['transcript_id'].str.extract(r'_g(\d+)_i\d+$')[0].map(
    lambda x: 'g' + x if pd.notna(x) else pd.NA
)

fam = pd.read_csv(FAMILY, low_memory=False)
if 'transcript_id' not in fam:
    raise ValueError('Transcript family master has no transcript_id column')
if fam['transcript_id'].duplicated().any():
    raise ValueError('Transcript family master has duplicate transcript IDs; inspect before merging')
famcols = [c for c in ['transcript_id', 'functional_families', 'family_count',
                        'proteins_with_families'] if c in fam]
ann = ann.merge(fam[famcols], on='transcript_id', how='outer', validate='one_to_one')
ann = ann.sort_values('transcript_id').reset_index(drop=True)
ann.to_csv(OUT_ANNOT, index=False)

parts = []
qc = ['Eurytemora warming transcript-level DGE integration',
      'FDR threshold: padj < 0.05; no fold-change cutoff.',
      'Direction: positive log2FoldChange = upregulated in first-named treatment.',
      'Missing padj = FDR unavailable (not significant by demonstrated evidence).',
      'Gene symbols are homolog-based candidates, not validated unique gene identities.',
      'Representative annotation is selected heuristically; conflicts are flagged.',
      'Assembly _g group is exploratory only, not used for collapsing transcripts.', '']
sets = []
for contrast, path in DGE.items():
    d = pd.read_csv(path, low_memory=False)
    needed = {'transcript_id', 'baseMean', 'log2FoldChange', 'pvalue', 'padj'}
    if needed - set(d):
        raise ValueError(f'{path.name} missing columns {sorted(needed - set(d))}')
    if d['transcript_id'].duplicated().any():
        raise ValueError(f'Duplicate transcript IDs in {path.name}')
    d['contrast'] = contrast
    d['regulation'] = 'Not significant'
    d.loc[d['padj'].isna(), 'regulation'] = 'FDR unavailable'
    d.loc[(d['padj'] < 0.05) & (d['log2FoldChange'] > 0), 'regulation'] = 'Upregulated'
    d.loc[(d['padj'] < 0.05) & (d['log2FoldChange'] < 0), 'regulation'] = 'Downregulated'
    d.loc[(d['padj'] < 0.05) & (d['log2FoldChange'] == 0), 'regulation'] = 'Significant, zero LFC'
    merged = d.merge(ann, on='transcript_id', how='left', validate='many_to_one', indicator=True)
    unannotated = int((merged['_merge'] == 'left_only').sum())
    merged = merged.drop(columns='_merge')
    parts.append(merged)
    sets.append(set(d['transcript_id']))
    qc.extend([
        f'{contrast}:',
        f'  Total DGE rows: {len(d):,}',
        f'  Unique DGE transcripts: {d.transcript_id.nunique():,}',
        f'  FDR significant: {int((d.padj < 0.05).sum()):,}',
        f'  Upregulated: {int((d.regulation == "Upregulated").sum()):,}',
        f'  Downregulated: {int((d.regulation == "Downregulated").sum()):,}',
        f'  Missing padj: {int(d.padj.isna().sum()):,}',
        f'  Missing raw pvalue: {int(d.pvalue.isna().sum()):,}',
        f'  DGE transcripts absent from annotation/family masters: {unannotated:,}', ''])

full = pd.concat(parts, ignore_index=True)
assert len(full) == sum(map(len, parts))
assert not full.duplicated(['transcript_id', 'contrast']).any()
full.to_csv(OUT_DGE, index=False)
qc.extend([
    f'All contrasts share identical transcript IDs: {all(s == sets[0] for s in sets[1:])}',
    f'Unique DGE transcript IDs across contrasts: {len(set.union(*sets)):,}',
    f'Combined transcript-by-contrast rows: {len(full):,}',
    f'Unique transcripts in annotation/family master: {ann.transcript_id.nunique():,}',
    f'Transcripts with >1 distinct Swiss-Prot candidate symbol: {int(ann.gene_symbol_conflict.fillna(False).sum()):,}',
    f'Transcripts with a single candidate symbol: {int((ann.gene_symbol_candidate_count == 1).sum()):,}',
    '', 'Outputs:', str(OUT_ANNOT), str(OUT_DGE), str(OUT_QC),
])
OUT_QC.write_text('\n'.join(qc) + '\n', encoding='utf-8')
print('\n'.join(qc))
