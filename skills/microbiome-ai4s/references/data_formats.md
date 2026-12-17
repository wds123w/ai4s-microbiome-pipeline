# 输入数据格式规范

## 三类输入

| 输入 | 内容 | 常见来源 |
|---|---|---|
| 特征丰度表 | 行=样本或特征，列=另一维；值为 reads 计数（整数） | QIIME2 `table.qzv` 导出 TSV、DADA2 `seqtab.nochim.tsv`、BIOM 转 TSV |
| 分类注释表 | 特征 ID → 各分类层级 | QIIME2 `taxonomy.tsv`（`Taxon` 列）、SILVA/Greengenes 注释 |
| 样本元数据 | 样本 ID → 分组、时间点、处理、环境因子等 | 实验记录表 |

## 丰度表方向识别

`io_utils.read_feature_table(orientation="auto")` 按以下规则判断：

1. 列名匹配 `ASV1` / `OTU_3` / `seq_12` / 长 DNA 序列 → 判定为「特征在列」，需要转置。
2. 列名匹配 `S1` / `sample_01` 等 → 判定为「样本在列」，不转置。
3. 仍无法确定时，用形状（特征数通常远多于样本数）作为弱判据，并打印警告。

**必须向用户确认识别结果**。方向错误会导致后续全部分析失真。用户可用 `orientation="samples-as-rows"` 或 `"features-as-rows"` 强制指定。

值为非整数或含负数时：先检查是否误传了相对丰度表或标准化后的表；本流程的稀释与 Chao1 计算要求原始整数计数。

## 分类注释解析

支持两种格式：

- 宽表：`Feature ID` + `Domain/Phylum/Class/Order/Family/Genus/Species` 列。
- QIIME2 长表：`Taxon` 列，形如 `k__Bacteria; p__Proteobacteria; g__Pseudomonas`。

解析规则：按 `k/p/c/o/f/g/s__` 前缀映射到标准层级，去除前缀与分号空白；空值、NaN、`Unassigned`、`unknown` 统一为 `Unassigned`。无前缀的 7 级谱系按 domain→species 顺序对位解析。缺少前缀且层级数不等于 7 的谱系不会被猜测映射，仅在 `lineage` 列保留原始字符串。

属名相同的多个 ASV 在 `collapse_taxa(level="genus")` 时会被求和；此操作会丢失种/株水平信息，报告需注明。

## 元数据要求

- 第一列为样本 ID，与丰度表列名严格一致（注意空格、大小写、全角字符）。
- 分组列建议命名为 `group`，值为短字符串（如 `Control`、`Treatment`）。
- 时间点、批次等协变量单列存放；不要合并进分组列。
- 数值型环境因子保持纯数字，缺失值留空而非填 0。

## 质控清单

分析前逐项确认：

1. 丰度表、注释表、元数据三者的 ID 交集数量，报告丢失比例。
2. 每样本 reads 数范围；最低样本是否低于 1000（低于时需谨慎解释）。
3. 特征总数与低丰度特征占比。
4. 是否存在重复样本 ID、重复特征 ID。
5. 分组样本量是否均衡；每组 n<3 时不做显著性检验。
6. 是否有批次效应或时间混杂；有则在统计模型中纳入协变量。

## 常见坑

- 把「相对丰度表」当计数表做稀释 → Chao1 与稀疏分析失真。
- 用 `sum` 归一化后直接做 t 检验 → 成分数据假阳性；见 `statistics.md`。
- 特征 ID 在注释表中带后缀（如 `; taxon` 或未引号）导致匹配失败 → 先统一为纯 ID。
- Excel 另存 CSV 时把样本名 `S1` 自动改成日期 → 读取后核对 ID 列表。
