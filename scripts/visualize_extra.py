#!/usr/bin/env python3
"""补充可视化"""
import os
import scanpy as sc
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

data_dir = os.path.join(os.path.dirname(os.path.dirname(__file__)), "data")
results_dir = os.path.join(os.path.dirname(os.path.dirname(__file__)), "results")
figures_dir = os.path.join(results_dir, "figures")
os.makedirs(figures_dir, exist_ok=True)

adata = sc.read_h5ad(os.path.join(data_dir, "pbmc3k_processed.h5ad"))

# 1. UMAP with marker genes
marker_genes = ['IL7R', 'CD14', 'MS4A1', 'CD8A', 'FCGR3A', 'NKG7', 'GNLY', 'CD3D']
available = [g for g in marker_genes if g in adata.var_names]
print(f"可用 marker: {available}")

sc.settings.figdir = figures_dir
sc.pl.umap(adata, color=available[:4], save="_markers.png", show=False)
print("Marker UMAP 保存完成")

# 2. Stacked violin
top_markers = []
for g in adata.obs['leiden'].unique():
    if g not in adata.uns.get('rank_genes_groups', {}).get('names', {}):
        continue
    top_markers.append(adata.uns['rank_genes_groups']['names'][g][0])

if top_markers:
    sc.pl.stacked_violin(adata, top_markers[:6], groupby='leiden', 
                         save="_markers.png", show=False)
    print("Stacked violin 保存完成")

# 3. PCA
sc.pl.pca(adata, save="_overview.png", show=False)
print("PCA 保存完成")

# Rename files from scanpy default names
import shutil
rename_map = {
    'umap_markers.png': 'umap_markers.png',
    'stacked_violin_markers.png': 'stacked_violin.png',
    'pca_overview.png': 'pca_plot.png'
}

for f in os.listdir(figures_dir):
    if f.endswith('.png'):
        print(f"Found: {f}")

print("\n可视化完成!")
print(f"图片目录: {figures_dir}")
