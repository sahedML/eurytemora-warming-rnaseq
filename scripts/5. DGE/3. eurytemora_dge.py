#!/usr/bin/env python3
"""Salmon transcript-level PyDESeq2 DGE, VST PCA, volcano, MA and summary plots."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

BASE = Path(__file__).resolve().parent
COUNTS = BASE / '2. salmon_counts_matrix.tsv'
METADATA = BASE / '1. sample_metadata.csv'
OUT = BASE / 'results_DGE_Control_Warm_Hot'
SAMPLES = [f'C{i}T{j}' for i in (1, 2, 3) for j in (1, 2, 3)]
LABELS = {'C1': 'Control', 'C2': 'Warm', 'C3': 'Hot'}
RENAME = {s: f'{LABELS[s[:2]]}_R{s[-1]}' for s in SAMPLES}
COLORS = {'Control': '#0072B2', 'Warm': '#E69F00', 'Hot': '#D55E00'}


def main():
    for path in (COUNTS, METADATA):
        if not path.is_file():
            raise FileNotFoundError(f'Missing input: {path}')
    df = pd.read_csv(COUNTS, sep='\t')
    if 'Name' not in df or not df['Name'].is_unique:
        raise ValueError('Count matrix must contain a unique Name column')
    if set(df.columns) != {'Name', *SAMPLES}:
        raise ValueError(f'Unexpected count columns: {list(df.columns)}')
    counts = df.set_index('Name')[SAMPLES]
    if not np.isfinite(counts.to_numpy()).all() or (counts.to_numpy() < 0).any():
        raise ValueError('Counts contain missing, infinite or negative values')
    counts = np.floor(counts + 0.5).astype(np.int64)

    metadata = pd.read_csv(METADATA).set_index('sample')
    if metadata.index.has_duplicates or set(metadata.index) != set(RENAME.values()):
        raise ValueError('Metadata samples do not match expected renamed count samples')
    metadata = metadata.loc[list(RENAME.values())].copy()
    for sample, row in metadata.iterrows():
        original = next(k for k, v in RENAME.items() if v == sample)
        if row['condition'] != LABELS[original[:2]] or row['replicate'] != f'R{original[-1]}':
            raise ValueError(f'Unexpected treatment/replicate in metadata: {sample}')
    metadata['condition'] = pd.Categorical(metadata['condition'], categories=['Control', 'Warm', 'Hot'])

    OUT.mkdir(parents=True, exist_ok=True)
    counts.to_csv(OUT / '01_integer_counts_for_PyDESeq2.tsv', sep='\t')
    keep = (counts >= 10).sum(axis=1) >= 3
    filtered = counts.loc[keep]
    print(f'Transcripts: {len(counts):,}; retained: {len(filtered):,}', flush=True)
    if len(filtered) <= 100:
        raise ValueError('Too few transcripts remain after filtering')
    filtered.to_csv(OUT / '02_filtered_integer_counts.tsv', sep='\t')
    metadata.to_csv(OUT / '03_sample_metadata_used.csv', index_label='sample')
    X = filtered.T.rename(index=RENAME)
    dds = DeseqDataSet(counts=X, metadata=metadata, design='~condition', refit_cooks=True)
    print('Fitting PyDESeq2...', flush=True)
    dds.deseq2()
    if 'normed_counts' in dds.layers:
        pd.DataFrame(dds.layers['normed_counts'], index=X.index, columns=X.columns).T.to_csv(
            OUT / '04_normalized_counts.tsv', sep='\t')

    contrasts = {
        'Warm_vs_Control': ['condition', 'Warm', 'Control'],
        'Hot_vs_Control': ['condition', 'Hot', 'Control'],
        'Hot_vs_Warm': ['condition', 'Hot', 'Warm'],
    }
    results = {}
    summary_rows = []
    for name, contrast in contrasts.items():
        print('Contrast:', name, flush=True)
        stats = DeseqStats(dds, contrast=contrast)
        stats.summary()
        res = stats.results_df.copy().sort_values('padj', na_position='last')
        res.index.name = 'transcript_id'
        res.to_csv(OUT / f'DGE_{name}.csv')
        results[name] = res
        sig = res['padj'].lt(0.05)
        up = int((sig & res.log2FoldChange.gt(0)).sum())
        down = int((sig & res.log2FoldChange.lt(0)).sum())
        tested = int(res['padj'].notna().sum())
        summary_rows.append({
            'contrast': name,
            'upregulated': up,
            'downregulated': down,
            'total_significant': up + down,
            'not_significant': tested - up - down,
            'tested_transcripts': tested,
            'padj_NA': int(res['padj'].isna().sum()),
            'padj_threshold': 0.05,
        })
        print(f'{name}: up={up}, down={down}', flush=True)

    summary_df = pd.DataFrame(summary_rows)
    summary_df.to_csv(OUT / 'DGE_summary.csv', index=False)
    fig, ax = plt.subplots(figsize=(9, 5.5))
    positions = np.arange(len(summary_df))
    bar_width = 0.36
    up_bars = ax.bar(positions - bar_width / 2, summary_df['upregulated'],
                     bar_width, color='#0072B2', label='Upregulated')
    down_bars = ax.bar(positions + bar_width / 2, summary_df['downregulated'],
                       bar_width, color='#D55E00', label='Downregulated')
    ax.bar_label(up_bars, padding=3, fontsize=10)
    ax.bar_label(down_bars, padding=3, fontsize=10)
    ax.set_xticks(positions, summary_df['contrast'].str.replace('_', ' ', regex=False))
    ax.set_ylabel('Significant differentially expressed transcripts')
    ax.set_title('DGE summary (adjusted p < 0.05)')
    ax.legend(frameon=False)
    ax.set_ylim(0, max(1, int(summary_df[['upregulated', 'downregulated']].to_numpy().max())) * 1.18 + 1)
    fig.tight_layout()
    fig.savefig(OUT / 'DGE_summary_barplot.png', dpi=1200)
    plt.close(fig)

    print('Calculating VST and PCA...', flush=True)
    dds.vst(use_design=False)
    vsd = np.asarray(dds.layers['vst_counts'], dtype=float)
    selected = np.argsort(vsd.var(axis=0))[-min(500, vsd.shape[1]):]
    pca_model = PCA(n_components=2)
    coordinates = pca_model.fit_transform(vsd[:, selected])
    pca_df = pd.DataFrame(coordinates, index=X.index, columns=['PC1', 'PC2'])
    pca_df['condition'] = metadata['condition']
    pca_df.to_csv(OUT / 'PCA_coordinates.csv', index_label='sample')
    fig, ax = plt.subplots(figsize=(8, 6))
    for cond in ('Control', 'Warm', 'Hot'):
        sub = pca_df[pca_df['condition'] == cond]
        ax.scatter(sub.PC1, sub.PC2, s=85, label=cond, color=COLORS[cond],
                   edgecolor='black', alpha=0.9)
        for sample, row in sub.iterrows():
            ax.annotate(sample, (row.PC1, row.PC2), xytext=(4, 4),
                        textcoords='offset points', fontsize=9)
    ax.set_xlabel(f'PC1 ({pca_model.explained_variance_ratio_[0]*100:.1f}% var)')
    ax.set_ylabel(f'PC2 ({pca_model.explained_variance_ratio_[1]*100:.1f}% var)')
    ax.set_title('PCA on VST-normalized counts')
    ax.legend(title='Treatment')
    fig.tight_layout()
    fig.savefig(OUT / 'PCA_VST_labeled.png', dpi=1200)
    plt.close(fig)

    for name, res in results.items():
        # MA plot: mean normalized expression versus log2 fold change.
        mean_expr = pd.to_numeric(res['baseMean'], errors='coerce')
        ma_lfc = pd.to_numeric(res['log2FoldChange'], errors='coerce')
        ma_padj = pd.to_numeric(res['padj'], errors='coerce')
        ma_valid = np.isfinite(mean_expr) & (mean_expr >= 0) & np.isfinite(ma_lfc)
        ma_sig = ma_padj.lt(0.05) & ma_valid
        fig, ax = plt.subplots(figsize=(8, 5.5))
        ax.scatter(mean_expr[ma_valid & ~ma_sig] + 1, ma_lfc[ma_valid & ~ma_sig],
                   s=9, alpha=0.35, color='#9E9E9E', rasterized=True,
                   label='Not significant')
        ax.scatter(mean_expr[ma_sig] + 1, ma_lfc[ma_sig],
                   s=11, alpha=0.65, color='#D55E00', rasterized=True,
                   label='padj < 0.05')
        ax.axhline(0, color='black', linestyle='--', linewidth=1)
        ax.set_xscale('log')
        ax.set_xlabel('Mean normalized counts (baseMean + 1; log scale)')
        ax.set_ylabel('log2 Fold Change')
        ax.set_title(f'MA Plot: {name.replace("_", " ")}')
        ax.legend(frameon=False)
        fig.tight_layout()
        fig.savefig(OUT / f'MA_{name}.png', dpi=1200)
        plt.close(fig)

        lfc = pd.to_numeric(res['log2FoldChange'], errors='coerce')
        padj = pd.to_numeric(res['padj'], errors='coerce')
        y = -np.log10(padj.clip(lower=np.finfo(float).tiny))
        valid = np.isfinite(lfc) & np.isfinite(y)
        sig = padj.lt(0.05) & valid
        fig, ax = plt.subplots(figsize=(7, 5.5))
        ax.scatter(lfc[valid & ~sig], y[valid & ~sig], s=12, alpha=0.4, label='n.s.')
        ax.scatter(lfc[sig], y[sig], s=14, alpha=0.8, label='padj < 0.05')
        ax.axvline(0, linestyle='--', color='#0072B2')
        ax.axhline(-np.log10(0.05), linestyle='--', color='#0072B2')
        ax.set_xlabel('log2 Fold Change')
        ax.set_ylabel('-log10(padj)')
        ax.set_title(f'Volcano Plot: {name}')
        ax.legend()
        fig.tight_layout()
        fig.savefig(OUT / f'Volcano_{name}.png', dpi=1200)
        plt.close(fig)
    print('Done. Results in:', OUT, flush=True)


if __name__ == '__main__':
    main()
