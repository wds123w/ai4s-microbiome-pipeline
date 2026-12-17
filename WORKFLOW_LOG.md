# 工作流调用记录（SKILL Invocation Log）

本文件记录使用自建 SKILL `microbiome-ai4s` 驱动本次 AI4S 分析的完整过程，
证明「先沉淀工作流 → 再调用工作流执行」的作业要求。

---

## 1. 科研任务定义

- **任务**：复现 Caporaso et al. (2011) *Moving Pictures of the Human Microbiome* 的核心结论——身体部位显著塑造菌群群落结构。
- **数据来源**：QIIME2 官方教程数据（经 microbiomeMarker 仓库镜像），真实公开数据。
- **科学假设**：4 个身体部位（gut / tongue / left palm / right palm）的群落结构与多样性存在显著差异。

## 2. SKILL 建立（工作流沉淀）

创建文件：`skills/microbiome-ai4s/SKILL.md`（v1.0.0）

包含：
- 任务目标与决策树（何时走哪条路径）
- 输入数据规范（特征表方向、注释、元数据）
- 六步标准流程（Step 0 数据准备 → Step 6 端到端/网页）
- **8 项质量检查门（QC Gate）**
- 输出格式约定与关键原则
- 可复用脚本 8 个 + 参考文档 2 个 + 样式文件 1 个

## 3. SKILL 调用执行（按步骤）

| 时间/步骤 | 调用命令 / 动作 | 关键输出 |
|---|---|---|
| Step 0 | `python skills/microbiome-ai4s/scripts/prepare_data.py --out data/processed` | 34 样本 × 770 ASV；方向确认=样本为行；reads 898–9,820 |
| Step 1 | `run_pipeline.py` 内置 `read_feature_table / harmonize / summary_report` | 对齐 34×770，无样本丢失 |
| Step 2 | 内置 `filter_features(min_count=2, min_prevalence=0.1)` | 770 → 204 个特征 |
| Step 3 | `alpha_diversity / beta_diversity / pcoa / permanova / anosim / group_alpha_test` | Shannon p=0.0108, ε²=0.273；PCoA 28.4%/19.5%；PERMANOVA F=7.43 p=1e-4；ANOSIM R=0.685 p=1e-4 |
| Step 4 | `screen_groups`（多组 KW + BH-FDR）+ 补充 `pairwise_analysis.py`（gut vs tongue） | 104 个候选特征；55/257 个 ASV 显著 |
| Step 5 | `plots.py` 全部绘图函数 | 9 张 300 dpi PNG+PDF（PCoA、Alpha、堆叠图、热图、火山图、稀释曲线等） |
| Step 6 | `run_pipeline.py` 写报告 + `export_web_data.py` 导出 JSON | analysis_report.md、manifest.json、docs/data/*.json、交互网页 |

### 完整可复现命令

```bash
# 环境（Windows 本机验证路径）
export PYTHONPATH=C:/Users/19765/.workbuddy/bio_site

python skills/microbiome-ai4s/scripts/prepare_data.py --out data/processed
python skills/microbiome-ai4s/scripts/run_pipeline.py \
  --asv data/processed/asv_table.tsv --tax data/processed/taxonomy.tsv \
  --meta data/processed/metadata.csv --out results \
  --group group --level genus --permutations 9999
python skills/microbiome-ai4s/scripts/export_web_data.py
python scripts/pairwise_analysis.py
```

## 4. 质量检查门执行情况

- [x] 数据方向已确认（样本为行，34×770）
- [x] 样本/特征对齐无丢失
- [x] reads 范围已报告（898–9,820，中位 4,010）； flagged 1 个 <1000 样本
- [x] 过滤/置换/种子参数已记录（2 / 0.1 / 9999 / 42）
- [x] 统计结论含样本量、效应量、p/q 值
- [x] n=8–9/组 ≥ 3，可做检验
- [x] PCoA 分离有 PERMANOVA/ANOSIM 支持
- [x] 成分数据、小样本、多重检验局限写入报告与网页

## 5. 关键结论（统计证据）

1. **群落结构**：PERMANOVA pseudo-F=7.43, R²=0.426, p<10⁻⁴（9,999 次置换）；ANOSIM R=0.685, p<10⁻⁴ → 身体部位解释约 42.6% 群落距离变异。
2. **Alpha 多样性**：Shannon（p=0.0108, ε²=0.273）与 Chao1（p=0.0108）四组间显著差异。
3. **标志菌**：gut 富集 *Roseburia*、*Oscillospira*、*Bacteroides*；tongue 富集 *Rothia*、*Veillonella*、*Campylobacter*。

> 不确定性与局限：小样本（n=8–9）、成分数据组成效应、最低 reads<1000，结论为统计证据供研究者确认。

## 6. 产物清单

见 `results/manifest.json`（27 项）与 `docs/` 目录（交互报告）。
