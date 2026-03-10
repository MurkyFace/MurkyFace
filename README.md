# MurkyFace Bioinformatics Toolkit

一个面向转录组相关性分析与可视化的轻量级生物信息学工具原型。它可以帮助你：

1. 从 NCBI 获取基因序列（基于 Gene ID / accession）
2. 将基因信息与已有转录组表达矩阵进行关联分析
3. 可视化主流结果：相关性图、热图、系统发育树

> 该项目是可直接扩展的起点，适合快速搭建你自己的分析工作台。

## 功能清单

- **NCBI 获取基因序列**：使用 `Bio.Entrez` 与 `Bio.SeqIO` 获取 FASTA
- **表达矩阵相关性分析**：支持 Pearson / Spearman
- **热图绘制**：基因表达子集热图
- **系统发育树绘制**：基于序列距离（identity）构建 NJ 树
- **可视化界面**：基于 Streamlit 的交互式 UI

## 快速开始

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
streamlit run app.py
```

## 输入数据格式

### 1) 转录组表达矩阵（CSV）

- 行：基因（gene）
- 列：样本（sample_1, sample_2 ...）

示例：

```csv
gene,sample_1,sample_2,sample_3
GeneA,10.2,8.3,9.1
GeneB,3.2,4.8,2.1
GeneC,20.0,22.4,18.9
```

### 2) 表型或目标变量（CSV，可选）

用于相关性分析（例如处理强度、时间点、表型评分），格式：

```csv
sample,value
sample_1,1.0
sample_2,2.5
sample_3,2.0
```

### 3) FASTA 序列（用于系统发育树）

直接上传 FASTA 文件（多条序列）。

## CLI 脚本

### NCBI 拉取序列

```bash
python ncbi_fetch.py --email your_email@example.com --ids NM_001200025,NM_001354870 --out genes.fasta
```

### 转录组相关性计算

```bash
python transcriptome_compare.py --expr expr.csv --target phenotype.csv --method spearman --out correlation.csv
```

## 目录结构

- `app.py`：Streamlit 可视化入口
- `analysis_utils.py`：核心分析与绘图函数
- `ncbi_fetch.py`：NCBI 序列获取脚本
- `transcriptome_compare.py`：相关性批量计算脚本

## 注意事项

- 使用 NCBI Entrez 时请提供真实邮箱。
- 大规模数据建议在高内存环境运行，并可进一步引入并行化/缓存。
- 当前版本用于快速验证流程，后续可扩展差异分析、GO/KEGG 富集、WGCNA 等模块。
