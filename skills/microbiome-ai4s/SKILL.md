---
name: microbiome-ai4s
description: 面向 AI4S 科研任务的微生物组数据分析与可视化工作流技能。将 QIIME2/DADA2 扩增子产物（特征表+分类注释+元数据）自动完成数据校验、标准化、Alpha/Beta 多样性、PERMANOVA/ANOSIM、组间检验、差异丰度、物种组成与出版级图表，并产出可复现报告与网页数据。当用户提到微生物、菌群、16S、ITS、扩增子、ASV/OTU、多样性、差异物种、物种组成或需要复现微生物组论文图表时使用本技能。Python 优先，脚本可直接执行。
agent_created: true
version: 1.0.0
---

# 微生物组 AI4S 分析与可视化工作流

## Overview

本技能把一次真实的微生物组科研分析沉淀为**可复用、可复现、出版级**的标准流程：
从 QIIME2 原始产物出发，历经数据准备 → 质量校验 → 群落结构 → 统计检验 →
差异分析 → 可视化 → 报告/网页数据，全程参数固定、随机种子固定、产物可追溯。

设计目标：AI 只要按本文件规定的步骤调用 `scripts/` 下的脚本，即可对不同数据集
复现同一套分析，而不需要每次重写代码。

## 何时使用 / 决策树

| 用户目标 | 调用路径 |
|---|---|
| 从 QIIME2 `.qza`/BIOM 原始数据开始 | `prepare_data.py` → Step 1 → 2 → 3 → 4 → 5 → 6 |
| 已有干净 TSV（样本×特征） | Step 1 起 |
| 只看群落组成 | Step 1 → 2 → Step 5 |
| 多样性与组间差异（完整论文复现） | Step 1 → 2 → 3 → 4 → 5 → 6（推荐） |
| 找差异物种/标志物 | Step 1 → 2 → Step 4（差异）→ Step 5 |

**不要默认全跑**：先向用户回报 Step 1 的数据概况与方向确认，再决定后续深度。

## 环境准备

依赖 `numpy`、`pandas`、`scipy`、`matplotlib`；`h5py` 仅在 Step 0 读取 BIOM 时需要。

```bash
python <skill_dir>/scripts/check_env.py
python -m pip install -r <skill_dir>/requirements.txt
```

Windows 应用控制策略可能拦截 D 盘加载 SciPy 原生 DLL。本机验证可用的方式：
`PYTHONPATH=C:\Users\19765\.workbuddy\bio_site`（依赖装在 C 盘用户目录）。

## 输入数据规范

1. **特征表**：TSV/CSV，行=样本、列=特征（ASV/OTU ID），值为非负整数 reads。
   - 允许 QIIME2 `.qza`（内部为 BIOM v2.1 HDF5）经 `prepare_data.py` 转换。
   - 方向必须确认：`read_feature_table(orientation="auto")` 会打印识别结果，
     识别模糊时须人工核对，方向错误会导致全盘错误。
2. **分类注释表**：首列特征 ID，需含 QIIME2 风格 `Taxon` 列
   （`k__; p__; ...`）或 domain~species 七个层级列。
3. **元数据表**：首列样本 ID，至少一列分组变量（如 `body-site`、`group`）。

模板见 `assets/`、`references/data_formats.md`。

## 标准分析流程

用 `<skill_dir>` 表示本技能目录，`<py>` 表示 Python 解释器。

### Step 0：数据准备（QIIME2 → TSV）

```bash
<py> <skill_dir>/scripts/prepare_data.py --out data/processed
```
自动查找 `data/raw/**/feature-table.biom`、`taxonomy.tsv`、`sample-metadata.tsv`，
输出 `asv_table.tsv`、`taxonomy.tsv`、`metadata.csv`，并打印方向/分组确认信息。

### Step 1：读取、校验与标准化

调用 `io_utils.py`：`read_feature_table` / `read_taxonomy` / `read_metadata` /
`harmonize`（取交集并对齐，报告丢失样本/特征）/ `summary_report`。
**先把样本数、特征数、reads 范围回报给用户再继续。**

### Step 2：质量控制与过滤

- 报告每样本 reads、稀疏度；深度差异过大时提醒考虑稀释或改用相对丰度。
- 低丰度过滤默认 `min_count=2`、`min_prevalence=0.1`，按样本量调整并写入报告。
- 除非有系统发育树且明确需要，否则用 Bray-Curtis/Jaccard/Shannon 等免外部依赖指标。

### Step 3：Alpha / Beta 多样性与组间检验

调用 `diversity.py`：`alpha_diversity`（Observed/Shannon/Simpson/Chao1/Pielou）、
`beta_diversity`（Bray-Curtis）、`pcoa`、`permanova`、`anosim`、`group_alpha_test`。
置换数开发用 999，最终结论用 9999。方法假设见 `references/statistics.md`。

### Step 4：差异丰度分析

调用 `differential.py`：`differential_abundance`（Mann-Whitney/t + log2FC + BH-FDR，
输出差异表）、`taxonomy_enrichment`（差异特征在分类层级的 Fisher 富集）。
两组直接比较；多组先 Kruskal-Wallis 再两两并校正。
**相对丰度为成分数据，须结合效应量与生物学意义，不能只看 p 值。**

### Step 5：可视化（出版级）

调用 `plots.py`，全部输出 300 dpi PNG + PDF：
`plot_stacked_bar`（门/属组成）、`plot_alpha_diversity`（箱线+散点+显著性）、
`plot_pcoa`（分组+置信椭圆+解释率）、`plot_heatmap`（Z-score）、
`plot_venn`（共有/特有 ASV）、`plot_volcano`/`plot_differential_bar`、
`plot_rarefaction`（稀释曲线）。样式 `assets/plot_style.mplstyle`。

### Step 6：一键端到端 + 网页数据

```bash
<py> <skill_dir>/scripts/run_pipeline.py \
  --asv data/processed/asv_table.tsv \
  --tax data/processed/taxonomy.tsv \
  --meta data/processed/metadata.csv \
  --out results --group group --level genus --permutations 9999
```
产物：标准化表、alpha/beta 结果、PCoA 坐标、距离矩阵、差异表、`*.png/pdf`、
`analysis_report.md`、`manifest.json`（参数+产物清单+软件版本）。

再用 `scripts/export_web_data.py` 把核心结果汇总为 `web/data/*.json` 供交互网页读取。

## 质量检查标准（QC Gate）

每个分析在给出结论前必须通过：

1. [ ] 数据方向已确认；样本/特征对齐无丢失或已说明原因。
2. [ ] reads 范围与中位数已报告；极低深度样本已标记。
3. [ ] 过滤参数、稀释深度、置换次数、随机种子均已记录。
4. [ ] 统计结论含**样本量、效应量、p/q 值与一句生物学解读**。
5. [ ] 样本量 n<3/组 时**不得**给统计显著性结论。
6. [ ] PCoA 视觉分离必须有 PERMANOVA/ANOSIM 支持。
7. [ ] 成分数据、多重检验、稀释偏差等局限写入报告。
8. [ ] 产物清单 manifest.json 与网页 JSON 可追溯、可复现。

## 输出格式与约定

- 文件写入用户指定输出目录；未指定按用户长期规则放 D 盘。
- 表格 UTF-8（Excel 用 `utf-8-sig`）；图 300 dpi、PNG+PDF 双格式。
- 每次分析同时给出：方法名+参数、样本量、显著性/效应量、一句生物学解读。
- 关键结论前标注不确定性；不替用户下最终生物学定论（仅提供统计证据与解读建议）。

## 关键原则

1. **先校验后分析**；2. **方向必须确认**；3. **可复现**（固定种子+记录版本参数）；
4. **不越界**（不替用户做生物学定论）；5. **诚实说明局限**。

## Resources

- `scripts/prepare_data.py` — QIIME2 QZA/BIOM → 干净 TSV。
- `scripts/io_utils.py` — 读取/方向识别/校验/过滤/标准化/稀释/按分类合并。
- `scripts/diversity.py` — Alpha/Beta 多样性、PCoA、PERMANOVA、ANOSIM、组间检验。
- `scripts/differential.py` — 差异丰度、BH-FDR、分类富集。
- `scripts/plots.py` — 出版级可视化函数集。
- `scripts/run_pipeline.py` — 端到端命令行流程。
- `scripts/export_web_data.py` — 汇总结果为网页 JSON。
- `references/statistics.md`、`references/data_formats.md` — 方法与格式依据。
- `assets/plot_style.mplstyle` — 出版级绘图样式。
