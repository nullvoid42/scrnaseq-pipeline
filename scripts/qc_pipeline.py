#!/usr/bin/env python3
"""
scRNA-seq 分析 pipeline
PBMC 数据标准分析流程：QC → 聚类 → UMAP →マーカー基因
"""
import os
import sys
import pickle
import scanpy as sc
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def main():
    data_dir = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.dirname(__file__)), "data")
    results_dir = os.path.join(os.path.dirname(os.path.dirname(__file__)), "results")
    os.makedirs(os.path.join(results_dir, "figures"), exist_ok=True)
    os.makedirs(os.path.join(results_dir, "tables"), exist_ok=True)
    
    print("=== scRNA-seq PBMC 分析 ===")
    
    # 1. 加载数据
    adata_path = os.path.join(data_dir, "pbmc3k.h5ad")
    print(f"加载数据: {adata_path}")
    adata = sc.read_h5ad(adata_path)
    print(f"原始数据: {adata.shape[0]} genes x {adata.shape[1]} cells")
    
    # 2. QC - 计算 QC 指标
    print("\n计算 QC 指标...")
    adata.var['mt'] = adata.var_names.str.startswith('MT-')
    adata.var['ribo'] = adata.var_names.str.startswith(('RPS', 'RPL'))
    adata.var['hb'] = adata.var_names.str.contains('^HB[^(P)]', regex=True)
    sc.pp.calculate_qc_metrics(adata, qc_vars=['mt', 'ribo', 'hb'], 
                                 percent_top=None, log1p=False, inplace=True)
    
    # 保存 QC 统计
    qc_df = adata.obs[['n_genes_by_counts', 'total_counts', 'pct_counts_mt']].copy()
    qc_df.to_csv(os.path.join(results_dir, "tables", "qc_statistics.csv"))
    
    # 3. 过滤低质量细胞
    print("\n过滤细胞...")
    print(f"过滤前: {adata.shape[1]} cells")
    # 基本过滤
    adata = adata[adata.obs.n_genes_by_counts > 200, :]
    adata = adata[adata.obs.n_genes_by_counts < 2500, :]
    adata = adata[adata.obs.pct_counts_mt < 5, :]
    print(f"过滤后: {adata.shape[1]} cells")
    
    # 4. 归一化
    print("\n归一化 (CP10K)...")
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    
    # 5. 找到高变基因
    print("\n特征选择...")
    sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)
    n_hvg = adata.var.highly_variable.sum()
    print(f"高变基因数: {n_hvg}")
    adata = adata[:, adata.var.highly_variable]
    
    # 6. 缩放
    print("\n缩放数据...")
    sc.pp.scale(adata, max_value=10)
    
    # 7. PCA
    print("\nPCA...")
    sc.tl.pca(adata, svd_solver='arpack')
    
    # 8. 邻居 + UMAP
    print("\n计算邻居图...")
    sc.pp.neighbors(adata, n_neighbors=10, n_pcs=40)
    
    print("\nUMAP 降维...")
    sc.tl.umap(adata)
    
    # 9. 聚类
    print("\nLeiden 聚类...")
    sc.tl.leiden(adata, resolution=0.5)
    n_clusters = adata.obs['leiden'].nunique()
    print(f"聚类数: {n_clusters}")
    
    # 10. マーカー基因分析
    print("\nマーカー基因分析...")
    sc.tl.rank_genes_groups(adata, 'leiden', method='t-test')
    
    # 保存排名结果
    result = adata.uns['rank_genes_groups']
    groups = result['names'].dtype.names
    marker_df = pd.DataFrame({
        group: result['names'][group] for group in groups
    })
    marker_df.to_csv(os.path.join(results_dir, "tables", "marker_genes.csv"), index=False)
    
    # =========================================================================
    # 可视化
    # =========================================================================
    print("\n=== 生成可视化 ===")
    
    # 1. UMAP colored by cluster
    sc.settings.figdir = os.path.join(results_dir, "figures")
    sc.pl.umap(adata, color='leiden', title='PBMC scRNA-seq - Leiden Clustering', 
               legend_loc='on data', save="_clusters.png")
    print("UMAP 聚类图已保存")
    
    # 2. UMAP colored by top marker genes
    marker_genes = ['IL7R', 'CD14', 'MS4A1', 'CD8A', 'FCGR3A', 'NKG7', 'GNLY', 'CD3D']
    available_markers = [g for g in marker_genes if g in adata.var_names]
    if available_markers:
        sc.pl.umap(adata, color=available_markers[:4], save="_markers.png")
        print("Marker UMAP 已保存")
    
    # 3. PCA
    sc.pl.pca(adata, save="_overview.png")
    print("PCA 图已保存")
    
    # 4. Gene expression violin per cluster
    try:
        top2_markers = [adata.uns['rank_genes_groups']['names'][g][0] for g in list(groups)[:4]]
        sc.pl.violin(adata, keys=top2_markers, groupby='leiden', save="_markers.png")
        print("Marker violin 已保存")
    except:
        print("Violin 图跳过")
    
    # 重命名保存的文件
    import shutil
    figures_dir = os.path.join(results_dir, "figures")
    for f in os.listdir(figures_dir):
        if f == "umap_clusters.png" or f == "umap_markers.png" or f == "pca_overview.png":
            pass
    
    # 保存聚类结果
    cluster_df = adata.obs[['leiden']].copy()
    cluster_df.to_csv(os.path.join(results_dir, "tables", "cluster_assignments.csv"))
    
    # 保存处理后的 AnnData
    adata.write_h5ad(os.path.join(data_dir, "pbmc3k_processed.h5ad"))
    
    print("\n=== 分析完成 ===")
    print(f"聚类数: {n_clusters}")
    print(f"细胞数: {adata.shape[1]}")
    print(f"高变基因: {n_hvg}")
    print(f"\n图片: {os.path.join(results_dir, 'figures/')}")
    print(f"表格: {os.path.join(results_dir, 'tables/')}")

if __name__ == "__main__":
    main()
