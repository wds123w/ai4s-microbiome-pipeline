# 微生物组分析报告

## 1. 数据概况
- 样本数 34，特征数 770
- reads 范围 898–9820，中位数 4010
- 未稀释；相对丰度与 Bray-Curtis 分析不依赖稀释
- 低丰度过滤: min_count=2, min_prevalence=0.1，保留 204 个特征

## 2. Alpha 多样性
- 指标: Observed、Shannon、Simpson、Chao1、Pielou
- Shannon: kruskal p=0.01081，效应量 epsilon-squared=0.273
- Chao1: kruskal p=0.01075，效应量 epsilon-squared=0.273

## 3. Beta 多样性
- 距离: Bray-Curtis；PCoA 轴解释率: 28.4%, 19.5%
- PERMANOVA: pseudo_F=7.432, p=0.0001 (置换 9999 次)
- ANOSIM: R=0.6853, p=0.0001 (置换 9999 次)

## 4. 群落组成
- 已绘制门与属（genus）水平堆叠图及热图（行 Z-score）。

## 5. 差异丰度
- 多组 Kruskal-Wallis + BH-FDR，104 个候选特征。

## 6. 方法、参数与局限
- 随机种子 42；置换检验 9999 次。
- 距离指标 Bray-Curtis；差异检验 Mann-Whitney/秩和 + BH-FDR；Permanova 使用距离矩阵置换。
- 相对丰度为成分数据，存在组成效应；结果适合探索性分析，正式发表建议补充 ANCOM/ALDEx2 等专用方法。
- 图形分离须结合置换检验判断，不要仅凭 PCoA 视觉下结论。

### 注意事项
- 存在 reads < 1000 的样本，Alpha 多样性与稀疏分析需谨慎解释。
