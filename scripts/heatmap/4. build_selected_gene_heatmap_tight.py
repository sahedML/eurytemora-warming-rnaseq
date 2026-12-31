import pandas as pd,numpy as np,re
from scipy.cluster.hierarchy import linkage,leaves_list
from scipy.spatial.distance import pdist
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Patch
from pathlib import Path

# Publication typography
import matplotlib as mpl

mpl.rcParams.update({
    "font.family": "Arial",
    "font.size": 13,
    "font.weight": "bold",
    "axes.titlesize": 20,
    "axes.titleweight": "bold",
    "axes.labelsize": 17,
    "axes.labelweight": "bold",
    "xtick.labelsize": 13,
    "ytick.labelsize": 13,
    "legend.fontsize": 13,
    "figure.titlesize": 24,
    "figure.titleweight": "bold",
})


P=Path(__file__).resolve().parent
d=pd.read_csv(P/'5. DGE_master_with_gene_id.csv',low_memory=False)
c=pd.read_csv(P/'2. normalized_counts.tsv',sep='\t').set_index('Name')
meta=pd.read_csv(P/'1. sample_metadata.csv')
patterns={
'Stress response':r'heat.shock|chaperon|hsp\b|superoxide dismutase|catalase|peroxiredoxin|glutathione|thioredoxin',
'Energy metabolism':r'atp synthase|cytochrome c oxidase|nadh dehydrogenase|respiratory chain|glycolys|mitochondrial|succinate dehydrogenase',
'DNA repair & signaling':r'dna repair|dna damage|rad51|mismatch repair|excision repair|protein kinase|map kinase|signal transduc|checkpoint',
'Growth & molting':r'cuticle|cuticular|chitin|ecdys|molting|moulting|development|actin|tubulin',
'Protein turnover':r'ubiquitin|proteasom|ribosomal protein|translation initiation|proteolys|peptidase'
}
d['group']=d['transcript_id'].astype(str).str.extract(r'_g(\d+)_i\d+',expand=False)
d['annotation']=d[['representative_gene_symbol','preferred_description','representative_protein_name','functional_families']].fillna('').astype(str).agg(' '.join,axis=1)
d['family']=None
for fam,pat in patterns.items():
 m=d['family'].isna() & d['annotation'].str.contains(pat,case=False,regex=True,na=False)
 d.loc[m,'family']=fam
# Strongly prefer informative annotations and significant differential expression; one transcript per assembly gene group
x=d[d.family.notna() & d.group.notna() & d.transcript_id.isin(c.index)].copy()
x['significant']=x.padj.lt(.05).fillna(False)
x['score']=(-np.log10(x.padj.clip(lower=1e-300))).where(x.significant,0).fillna(0)+x.log2FoldChange.abs().clip(upper=15).fillna(0)*.12
x['symbol']=x.representative_gene_symbol.fillna('').astype(str).str.strip()
x['description']=x.preferred_description.fillna('').astype(str).str.strip()
x=x.sort_values(['significant','score'],ascending=False).drop_duplicates('group')
chosen=[]
for fam in patterns:
 z=x[x.family.eq(fam)].head(6)
 chosen.append(z)
s=pd.concat(chosen).drop_duplicates('group')
print('candidates',x.groupby('family').size().to_dict(),'selected',s.groupby('family').size().to_dict(),'significant',s.significant.sum())
# IDs are de novo assembly gene groups, not validated reference genes. one representative transcript per group.
M=np.log2(c.loc[s.transcript_id,meta['sample']].to_numpy(dtype=float)+1)
Z=(M-M.mean(axis=1,keepdims=True))/np.maximum(M.std(axis=1,keepdims=True),1e-9)
order=leaves_list(linkage(pdist(Z),method='average'))
s=s.iloc[order].reset_index(drop=True);Z=Z[order];M=M[order]
labels=[]
for _,r in s.iterrows():
 label=r['symbol'] if r['symbol'] and r['symbol'].lower() not in ['nan','none'] else re.sub(r'\s+OS=.*','',r['description'])[:27]
 if not label or label.lower() in ('nan','none'): label='g'+r['group']
 labels.append(label+' (g'+r['group']+')')

# Single-panel publication figure: selected gene-associated expression only.
# No treatment/category annotation strips, Panels B/C, CSVs, or PDFs.
fig = plt.figure(figsize=(11.8, 10.8), facecolor='white')
cmap = LinearSegmentedColormap.from_list('expression', ['#2463A6','#F7F7F7','#B82D35'])
ax = fig.add_axes([0.055, 0.145, 0.405, 0.755])
im = ax.imshow(Z, aspect='auto', cmap=cmap, vmin=-2, vmax=2, interpolation='nearest')
ax.set_xticks(np.arange(len(meta)))
ax.set_xticklabels(meta['sample'], rotation=55, ha='right', fontsize=12, fontweight='bold')
ax.set_yticks(np.arange(len(s)))
ax.set_yticklabels(labels, fontsize=11, fontweight='bold')
ax.yaxis.tick_right()
ax.tick_params(axis='y', length=0, pad=5)
ax.tick_params(axis='x', length=0)
# Center the sole title above the complete heatmap + labels + colorbar.
# Its x-coordinate is set after the colorbar is positioned.

fig.text(.055, .030, 'One representative transcript per de novo assembly gene group; putative gene identities.', fontsize=10, color='#555555')

# Position the expression scale from the actual rendered extent of gene labels.
# This avoids overlaps when labels or font sizes change.
fig.canvas.draw()
renderer = fig.canvas.get_renderer()
label_right = max(t.get_window_extent(renderer).x1 for t in ax.get_yticklabels())
fig_width_px = fig.get_window_extent(renderer).width
bar_left = label_right / fig_width_px + 0.034
bar_width = 0.018
if bar_left + bar_width + 0.075 >= 1:
    raise RuntimeError('Gene labels leave insufficient space for the colorbar; increase figure width.')
cax = fig.add_axes([bar_left, 0.345, bar_width, 0.34])
cb = fig.colorbar(im, cax=cax, orientation='vertical')
cb.set_ticks([-2, -1, 0, 1, 2])
cb.ax.tick_params(labelsize=12, pad=5)
for tick in cb.ax.get_yticklabels():
    tick.set_fontweight('bold')
cb.ax.set_title('Row Z-score', fontsize=12, fontweight='bold', pad=10)

# Center title across the complete occupied figure width, slightly higher.
right_edge = bar_left + bar_width + 0.045
title_center = (0.055 + right_edge) / 2
fig.text(title_center, 0.965, 'Selected gene-associated expression profiles',
         ha='center', va='center', fontsize=18, fontweight='bold')

# Tight bounding box removes unused canvas to the right of the color bar.
# Validate actual rendered artist boundaries.
fig.canvas.draw()
renderer = fig.canvas.get_renderer()
if max(t.get_window_extent(renderer).x1 for t in ax.get_yticklabels()) + 12 >= cax.get_window_extent(renderer).x0:
    raise RuntimeError('Gene labels overlap expression scale.')

output = P / 'Eurytemora_selected_genes_heatmap.png'
import os
DPI = int(os.environ.get('HEATMAP_DPI', '1200'))
fig.savefig(output, dpi=DPI, facecolor='white', bbox_inches='tight', pad_inches=0.12)
plt.close(fig)
print(f'Saved PNG: {output} ({DPI} dpi; {len(s)} selected gene-associated groups)')
