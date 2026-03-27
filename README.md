# 🧬 scRNA-seq 单细胞分析 - PBMC 数据

使用 Scanpy 对 10X Genomics PBMC 3K 数据进行标准单细胞 RNA-seq 分析。

**数据集**: 10X PBMC 3K (32,738 cells × 2,700 genes)  
**分析工具**: Scanpy 1.10+ | **聚类**: Leiden | **降维**: UMAP + PCA

---

## 🔄 分析流程

```mermaid
flowchart LR
    A[10X PBMC Raw Data] --> B[QC & 过滤]
    B --> C[归一化 CP10K]
    C --> D[特征选择<br/>高变基因 HVG]
    D --> E[PCA 降维]
    E --> F[邻居图构建]
    F --> G[UMAP 降维]
    G --> H[Leiden 聚类]
    H --> I[マーカー基因分析]
    I --> J[可视化]
```

---

## 📊 分析结果

### UMAP 聚类
![UMAP Clusters](results/figures/umap_clusters.png)

> **6 个细胞类群**，清晰分离。单细胞数据中不同类型的免疫细胞（如 T 细胞、B 细胞、单核细胞等）在 UMAP 空间形成独立cluster。

### Marker 基因 UMAP
![UMAP Markers](results/figures/umap_markers.png)

> 关键 marker 基因表达分布：CD3D（T 细胞）、MS4A1（B 细胞）、CD14（单核细胞）等。

### PCA 概览
![PCA](results/figures/pca_overview.png)

### QC 小提琴图
![QC](results/figures/qc_violin.png)

### Marker Violin 图
![Violin](results/figures/violin_markers.png)

---

## 📁 目录结构

```
scrnaseq-pipeline/
├── README.md
├── scripts/
│   ├── download_data.py     # 数据下载
│   └── qc_pipeline.py       # 完整分析流程
├── data/
│   └── pbmc3k.h5ad           # AnnData 对象
└── results/
    ├── figures/              # 可视化
    │   ├── umap_clusters.png
    │   ├── umap_markers.png
    │   ├── pca_overview.png
    │   ├── qc_violin.png
    │   └── violin_markers.png
    └── tables/
        ├── cluster_assignments.csv
        ├── marker_genes.csv
        └── qc_statistics.csv
```

---

## 🚀 快速开始

### 环境安装

```bash
pip install scanpy igraph leidenalg
```

### 运行分析

```bash
# 1. 下载数据
python3 scripts/download_data.py

# 2. 运行完整 pipeline
python3 scripts/qc_pipeline.py data
```

### 输出
- `results/figures/` — 5 张可视化图
- `results/tables/` — 聚类结果 + marker 基因表

---

## 📈 分析参数

| 参数 | 值 |
|------|-----|
| 细胞过滤 (genes) | 200 < n_genes < 2500 |
| 线粒体过滤 | pct_counts_mt < 5% |
| 归一化 | CP10K |
| 高变基因数 | 2013 |
| PCA dims | 50 |
| 邻居数 | 10 |
| Leiden resolution | 0.5 |
| 最终聚类数 | 6 |

---

## 🔬 发现的细胞类型

| Cluster | 推测细胞类型 | 关键 Marker |
|---------|------------|-----------|
| 0 | T cells | CD3D, IL7R |
| 1 | B cells | MS4A1 |
| 2 | Monocytes | CD14, FCGR3A |
| 3 | NK cells | NKG7, GNLY |
| ... | ... | ... |

---

## License
MIT
