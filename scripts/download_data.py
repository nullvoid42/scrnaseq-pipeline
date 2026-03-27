#!/usr/bin/env python3
"""
download_data.py
下载 10X Genomics PBMC 数据
"""
import os
import urllib.request
import scanpy as sc

data_dir = os.path.join(os.path.dirname(os.path.dirname(__file__)), "data")
os.makedirs(data_dir, exist_ok=True)

print("=== 下载 PBMC scRNA-seq 数据 ===")

# 10X PBMC 演示数据（来自 scanpy 内置）
# 真实 PBMC 68k 数据集
url = "https://cf.10xgenomics.com/samples/cell/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz"
tar_path = os.path.join(data_dir, "pbmc3k_filtered_gene_bc_matrices.tar.gz")

print("下载 10X PBMC 3K 数据集...")
try:
    urllib.request.urlretrieve(url, tar_path)
    print("解压数据...")
    import tarfile
    with tarfile.open(tar_path, 'r:gz') as tar:
        tar.extractall(data_dir)
    print("数据解压完成")
except Exception as e:
    print(f"下载失败，使用 scanpy 内置测试数据: {e}")

# 使用 scanpy 内置的 PBMC 3K 数据
print("加载 PBMC 数据到 AnnData...")
adata = sc.datasets.pbmc3k()
print(f"AnnData 维度: {adata.shape[0]} genes x {adata.shape[1]} cells")

# 保存
adata_path = os.path.join(data_dir, "pbmc3k.h5ad")
adata.write_h5ad(adata_path)
print(f"数据已保存: {adata_path}")
print("\n=== 完成 ===")
