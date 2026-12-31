#!/usr/bin/env python3
"""Exploratory HSP/chaperone regulation across Eurytemora warming contrasts.

Run in the directory containing files 6-11 with:
    python "13. Eurytemora_HSP_regulation.py"
No p-value/padj filtering. Transcript is the unit of counting.
"""
from pathlib import Path
import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
CONTRASTS = [
    ('Warm vs Control', '1. Eurytemora_Warm_vs_Control_annotated.csv'),
    ('Hot vs Control', '2. Eurytemora_Hot_vs_Control_annotated.csv'),
    ('Hot vs Warm', '3. Eurytemora_Hot_vs_Warm_annotated.csv'),
]
FAMILY = 'Heat shock and protein folding'
# Subfamilies are approximate, non-exclusive descriptive tags, not GO assignments.
SUBFAMILIES = {
    'HSP70/HSC70': r'\b(?:hsp[ -]?70|hsc[ -]?70|heat[ -]?shock(?: cognate)? 70|heat[ -]?shock 70)\b',
    'HSP90': r'\b(?:hsp[ -]?90|heat[ -]?shock protein 90)\b',
    'HSP60/chaperonin': r'\b(?:hsp[ -]?60|chaperonin|groel|groes)\b',
    'HSP40/DNAJ': r'\b(?:hsp[ -]?40|dna[jk]|heat[ -]?shock protein 40)\b',
    'Small HSP': r'\b(?:small heat[ -]?shock|hsp[ -]?(?:10|20|27))\b',
    'HSP100/110': r'\b(?:hsp[ -]?(?:100|110)|heat[ -]?shock protein (?:100|110))\b',
    'Other chaperone/folding': r'\b(?:chaperone|heat[ -]?shock|folding|isomerase|calnexin|calreticulin|prefoldin)\b',
}

def subfamily(name):
    name = str(name) if pd.notna(name) else ''
    found = [label for label, pattern in SUBFAMILIES.items() if label != 'Other chaperone/folding' and re.search(pattern, name, re.I)]
    return '; '.join(found) if found else 'Other chaperone/folding'

def direction(value):
    if pd.isna(value): return 'Unavailable'
    if value > 0: return 'Upregulated'
    if value < 0: return 'Downregulated'
    return 'Unchanged'

def main():
    assign = pd.read_csv(ROOT / '4. Eurytemora_protein_family_assignments.csv', low_memory=False)
    required = {'transcript_id','protein_id','functional_family','protein_name'}
    if required - set(assign):
        raise ValueError(f'Family assignments missing columns: {sorted(required-set(assign))}')
    hsp = assign.loc[assign['functional_family'].eq(FAMILY)].copy()
    if hsp.empty:
        raise ValueError(f'No assignments for {FAMILY!r}; check file 9 and its family labels.')
    hsp['hsp_subfamily'] = hsp['protein_name'].map(subfamily)
    # Retain every supporting protein annotation, but count unique transcripts downstream.
    hsp = hsp.drop_duplicates(['transcript_id','protein_id','functional_family'])
    hsp.to_csv(ROOT / '14. Eurytemora_HSP_protein_evidence.csv', index=False)
    by_transcript = (hsp.groupby('transcript_id', as_index=False)
        .agg(hsp_protein_count=('protein_id','nunique'),
             hsp_subfamilies=('hsp_subfamily', lambda s: '; '.join(sorted(set('; '.join(s).split('; '))))),
             hsp_protein_names=('protein_name', lambda s: ' | '.join(sorted(set(map(str,s)))))))
    ids = set(by_transcript['transcript_id'])
    print(f'HSP/protein-folding candidates: {len(ids):,} transcripts, {hsp.protein_id.nunique():,} proteins')
    all_rows = []
    for contrast, filename in CONTRASTS:
        df = pd.read_csv(ROOT / filename, low_memory=False)
        need = {'transcript_id','log2FoldChange'}
        if need - set(df): raise ValueError(f'{filename}: missing {sorted(need-set(df))}')
        if df['transcript_id'].duplicated().any():
            raise ValueError(f'{filename}: duplicate transcript IDs; aborting to prevent inflated counts')
        subset = df.loc[df['transcript_id'].isin(ids)].copy()
        subset = subset.drop(columns=[c for c in ('hsp_protein_count','hsp_subfamilies','hsp_protein_names') if c in subset])
        subset = subset.merge(by_transcript, on='transcript_id', how='left', validate='one_to_one')
        subset['contrast'] = contrast
        subset['log2FoldChange'] = pd.to_numeric(subset['log2FoldChange'], errors='coerce')
        subset['regulation'] = subset['log2FoldChange'].map(direction)
        subset['abs_log2FC'] = subset['log2FoldChange'].abs()
        subset['abs_log2FC_ge_1'] = subset['abs_log2FC'].ge(1)
        all_rows.append(subset)
        print(f'{contrast}: {len(subset):,} candidates in DGE; {subset.regulation.eq("Upregulated").sum():,} up; {subset.regulation.eq("Downregulated").sum():,} down')
    combined = pd.concat(all_rows, ignore_index=True)
    combined.to_csv(ROOT / '15. Eurytemora_HSP_DGE_all_contrasts.csv', index=False)
    categories = ['Upregulated','Downregulated','Unchanged','Unavailable']
    summary = (combined.groupby(['contrast','regulation']).size().unstack(fill_value=0)
               .reindex(index=[c for c,_ in CONTRASTS], columns=categories, fill_value=0))
    summary['total_transcripts'] = summary[categories].sum(axis=1)
    summary['abs_log2FC_ge_1'] = combined.groupby('contrast')['abs_log2FC_ge_1'].sum().reindex(summary.index).astype(int)
    summary.to_csv(ROOT / '16. Eurytemora_HSP_regulation_summary.csv')
    # Long subfamily table: one transcript can have several subfamilies.
    sub = combined.assign(hsp_subfamily=combined['hsp_subfamilies'].fillna('').str.split('; ')).explode('hsp_subfamily')
    sub = sub.loc[sub['hsp_subfamily'].ne('')].drop_duplicates(['contrast','transcript_id','hsp_subfamily'])
    sub_summary = (sub.groupby(['contrast','hsp_subfamily','regulation']).size().unstack(fill_value=0)
                   .reindex(columns=categories, fill_value=0).reset_index())
    sub_summary.to_csv(ROOT / '17. Eurytemora_HSP_subfamily_regulation_summary.csv', index=False)
    mat = (combined.pivot(index='transcript_id', columns='contrast', values='log2FoldChange')
           .reindex(columns=[c for c,_ in CONTRASTS]))
    mat.to_csv(ROOT / '18. Eurytemora_HSP_log2FC_matrix.csv')
    # Plot 1: stacked regulation counts, no fixed assumption of 83 genes.
    fig, ax = plt.subplots(figsize=(9, 4.8))
    y = np.arange(len(summary))
    left = np.zeros(len(summary))
    colors = {'Downregulated':'#377eb8','Upregulated':'#d95f02','Unchanged':'#999999','Unavailable':'#d9d9d9'}
    for category in ['Downregulated','Upregulated','Unchanged','Unavailable']:
        vals = summary[category].to_numpy()
        ax.barh(y, vals, left=left, label=category, color=colors[category])
        for i,v in enumerate(vals):
            if v: ax.text(left[i]+v/2, y[i], str(v), ha='center', va='center', fontsize=9, color='white' if category in ('Downregulated','Upregulated') else 'black')
        left += vals
    ax.set_yticks(y, summary.index)
    ax.invert_yaxis()
    ax.set_xlabel('Number of HSP/protein-folding candidate transcripts')
    ax.legend(frameon=False, ncol=2, loc='lower center', bbox_to_anchor=(0.5,1.01))
    ax.spines[['top','right']].set_visible(False)
    fig.tight_layout()
    fig.savefig(ROOT / '19. Eurytemora_HSP_regulation_counts.png', dpi=300, bbox_inches='tight')
    plt.close(fig)
    # Plot 2: heatmap; missing estimates are masked, not treated as zero.
    ordered = mat.assign(_mean=mat.mean(axis=1)).sort_values('_mean', ascending=False).drop(columns='_mean')
    arr = ordered.to_numpy(dtype=float)
    finite = np.abs(arr[np.isfinite(arr)])
    limit = max(1.0, float(np.percentile(finite, 95))) if finite.size else 1.0
    fig, ax = plt.subplots(figsize=(8.5, max(5, min(22, len(ordered)*0.12))))
    cmap = plt.get_cmap('RdBu_r').copy()
    cmap.set_bad('#eeeeee')
    im = ax.imshow(np.ma.masked_invalid(arr), aspect='auto', cmap=cmap, vmin=-limit, vmax=limit)
    ax.set_xticks(range(len(mat.columns)), mat.columns)
    if len(ordered) <= 100:
        ax.set_yticks(range(len(ordered)), ordered.index, fontsize=5 if len(ordered)>40 else 7)
    else:
        ax.set_yticks([])
        ax.set_ylabel(f'{len(ordered)} HSP/protein-folding candidate transcripts')
    fig.colorbar(im, ax=ax, shrink=0.6, label='log₂ fold change (color clipped at 95th percentile)')
    fig.tight_layout()
    fig.savefig(ROOT / '20. Eurytemora_HSP_log2FC_heatmap.png', dpi=300, bbox_inches='tight')
    plt.close(fig)
    print('\nSaved files 14–20 in:', ROOT)
    print('No filtering by pvalue or padj. Regulation describes estimated direction, not statistical significance.')
    print('This family includes chaperones and protein-folding proteins, not only canonical HSP genes.')

if __name__ == '__main__':
    main()
