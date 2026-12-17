# AI4S 微生物组数据分析与可视化 · 作业项目

> 用自建 SKILL 驱动的微生物组分析工作流：复现已发表论文核心结论，并发布到 GitHub Pages。

## 📌 项目概览

| 项目 | 内容 |
|---|---|
| **科研任务** | 复现 Caporaso et al. (2011) *Moving Pictures of the Human Microbiome* 核心结论：身体部位显著塑造菌群群落结构 |
| **真实数据** | 34 样本 × 770 ASV，4 个身体部位（QIIME2 官方教程数据，真实公开数据集） |
| **自建 SKILL** | `skills/microbiome-ai4s/SKILL.md`（含 8 个可复用脚本 + QC 质量门） |
| **核心结论** | PERMANOVA p<10⁻⁴, R²=0.426；标志菌 Roseburia/Rothia 等符合部位生态 |
| **在线报告** | GitHub Pages（交互式 Plotly 图表） |

## 📁 目录结构

```
.
├── skills/microbiome-ai4s/      # ★ 自建可复用 SKILL
│   ├── SKILL.md                 # 工作流定义（目标/输入/步骤/QC/输出）
│   ├── scripts/                 # 8 个分析脚本
│   ├── references/              # 统计与格式依据
│   └── assets/                  # 出版级绘图样式
├── data/
│   ├── raw/                     # 原始 QIIME2 .qza / 元数据
│   └── processed/               # 干净 TSV
├── scripts/pairwise_analysis.py # 补充的两组差异分析
├── results/                     # 27 项分析产物 + manifest.json
├── docs/                        # ★ GitHub Pages 交互报告（web/ 为同源副本）
│   ├── index.html
│   ├── assets/css|js|figures
│   └── data/*.json
├── WORKFLOW_LOG.md              # ★ SKILL 调用记录
└── README.md
```

## 🚀 复现步骤

```bash
# 依赖：numpy pandas scipy matplotlib h5py
# Windows 本机如 DLL 被拦截：export PYTHONPATH=C:/Users/19765/.workbuddy/bio_site

python skills/microbiome-ai4s/scripts/prepare_data.py --out data/processed
python skills/microbiome-ai4s/scripts/run_pipeline.py \
  --asv data/processed/asv_table.tsv --tax data/processed/taxonomy.tsv \
  --meta data/processed/metadata.csv --out results \
  --group group --level genus --permutations 9999
python skills/microbiome-ai4s/scripts/export_web_data.py
python scripts/pairwise_analysis.py
```

## 📊 主要结果

- **群落结构**：PERMANOVA pseudo-F=7.43, R²=0.426, p=0.0001（9,999 置换）；ANOSIM R=0.685, p=0.0001。
- **Alpha 多样性**：Shannon Kruskal-Wallis p=0.0108, ε²=0.273。
- **差异标志菌**：gut 富集 *Roseburia*/*Oscillospira*/*Bacteroides*，tongue 富集 *Rothia*/*Veillonella*。

## ⚠️ 局限

小样本（n=8–9/组）、相对丰度为成分数据、1 个样本 reads<1000。结论为统计证据，最终生物学解释由研究者确认。

## 📚 引用

- Caporaso JG, et al. Moving pictures of the human microbiome. *Genome Biology*, 2011, 12:R50.
- 吴恩慧, 乔亮. 微生物宏蛋白质组——从样品处理、数据采集到数据分析. *色谱*, 2024, 42(7):658-668.
