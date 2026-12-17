#!/usr/bin/env python3
"""微生物组分析端到端流程：数据校验 → 多样性 → 组成 → 差异 → 图表 → 报告。

示例：
  python run_pipeline.py --asv table.tsv --tax taxonomy.tsv --meta meta.csv \
      --out D:/project/analysis --group group --level genus
"""
from __future__ import annotations

import argparse
import importlib
import json
import platform
import sys
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from io_utils import (harmonize, read_feature_table, read_metadata, read_taxonomy,
                      relative_abundance, summary_report, filter_features,
                      collapse_taxa, rarefy)
from diversity import alpha_diversity, beta_diversity, pcoa, permanova, anosim, group_alpha_test
from differential import differential_abundance, screen_groups, taxonomy_enrichment
import plots


def _write_tsv(df: pd.DataFrame, path: Path, index: bool = True) -> None:
    df.to_csv(path, sep="\t", encoding="utf-8-sig", index=index)


def _write_json(obj, path: Path) -> None:
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2, default=str),
                    encoding="utf-8")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="微生物组分析端到端流程")
    parser.add_argument("--asv", required=True, help="ASV/OTU 丰度表（TSV/CSV）")
    parser.add_argument("--tax", help="分类注释表")
    parser.add_argument("--meta", help="样本元数据表")
    parser.add_argument("--out", help="输出目录（默认 D:/microbiome_analysis_output）")
    parser.add_argument("--group", default="group", help="元数据中的分组列名")
    parser.add_argument("--level", default="genus", help="组成分析合并到的分类层级")
    parser.add_argument("--sep", help="输入文件分隔符（默认自动识别）")
    parser.add_argument("--orientation", default="auto",
                        help="丰度表方向: auto / samples-as-rows / features-as-rows")
    parser.add_argument("--min-count", type=int, default=2)
    parser.add_argument("--min-prevalence", type=float, default=0.1)
    parser.add_argument("--permutations", type=int, default=999)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--rarefy", action="store_true", help="是否稀释到统一深度")
    parser.add_argument("--depth", type=int, help="稀释深度（默认第 5 百分位）")
    return parser


def main() -> int:
    args = build_parser().parse_args()
    out = Path(args.out or "D:/microbiome_analysis_output")
    out.mkdir(parents=True, exist_ok=True)
    manifest: dict = {
        "generated_at": datetime.now().isoformat(timespec="seconds"),
        "python": platform.python_version(),
        "arguments": vars(args),
        "outputs": [],
    }
    for module in ("numpy", "pandas", "scipy", "matplotlib"):
        manifest[module] = getattr(importlib.import_module(module), "__version__", "?")

    sections: list[str] = []
    warnings: list[str] = []

    print(f"[1/7] 读取数据: {args.asv}")
    asv = read_feature_table(args.asv, sep=args.sep, orientation=args.orientation)
    tax = read_taxonomy(args.tax, sep=args.sep) if args.tax else None
    meta = read_metadata(args.meta, sep=args.sep) if args.meta else None
    asv, tax, meta = harmonize(asv, tax, meta)
    report = summary_report(asv, tax, meta)
    _write_json(report, out / "data_summary.json")
    manifest["outputs"].append("data_summary.json")

    _write_tsv(asv, out / "asv_aligned.tsv")
    _write_tsv(relative_abundance(asv), out / "relative_abundance.tsv")
    manifest["outputs"] += ["asv_aligned.tsv", "relative_abundance.tsv"]
    if tax is not None:
        _write_tsv(tax, out / "taxonomy_aligned.tsv")
        manifest["outputs"].append("taxonomy_aligned.tsv")
    if meta is not None:
        meta.to_csv(out / "metadata_aligned.csv", encoding="utf-8-sig")
        manifest["outputs"].append("metadata_aligned.csv")

    sections.append("## 1. 数据概况\n")
    sections.append(f"- 样本数 {report['n_samples']}，特征数 {report['n_features']}\n")
    sections.append(f"- reads 范围 {report['min_reads']}–{report['max_reads']}，"
                    f"中位数 {report['median_reads']:.0f}\n")
    if report["min_reads"] < 1000:
        warnings.append("存在 reads < 1000 的样本，Alpha 多样性与稀疏分析需谨慎解释。")

    if args.rarefy:
        asv_used, depth = rarefy(asv, depth=args.depth, random_state=args.seed)
        sections.append(f"- 已稀释到 {depth} reads/样本，保留 {asv_used.shape[0]} 个样本\n")
    else:
        asv_used = asv
        sections.append("- 未稀释；相对丰度与 Bray-Curtis 分析不依赖稀释\n")
    rel = relative_abundance(asv_used)
    asv_used = filter_features(asv_used, min_count=args.min_count,
                               min_prevalence=args.min_prevalence)
    rel = rel[asv_used.columns]
    sections.append(f"- 低丰度过滤: min_count={args.min_count}, "
                    f"min_prevalence={args.min_prevalence}，保留 {asv_used.shape[1]} 个特征\n")

    print("[2/7] Alpha 多样性")
    alpha = alpha_diversity(asv_used)
    _write_tsv(alpha, out / "alpha_diversity.tsv")
    manifest["outputs"].append("alpha_diversity.tsv")
    alpha_tests: dict = {}
    has_group = meta is not None and args.group in meta.columns
    if has_group:
        for metric in ("Shannon", "Chao1"):
            alpha_tests[metric] = group_alpha_test(alpha, meta, args.group, metric=metric)
        _write_json(alpha_tests, out / "alpha_tests.json")
        manifest["outputs"].append("alpha_tests.json")
    plots.plot_alpha_diversity(alpha, meta, args.group, output=out / "alpha_diversity.png",
                               tests=alpha_tests if has_group else None)
    manifest["outputs"] += ["alpha_diversity.png", "alpha_diversity.pdf"]
    sections.append("\n## 2. Alpha 多样性\n")
    sections.append("- 指标: Observed、Shannon、Simpson、Chao1、Pielou\n")
    if has_group:
        for metric, test in alpha_tests.items():
            if test.get("p") is not None:
                sections.append(f"- {metric}: {test['test']} p={test['p']:.4g}，"
                                f"效应量 {test['effect_name']}={test['effect']:.3g}\n")
            else:
                sections.append(f"- {metric}: {test.get('note', '未检验')}\n")

    print("[3/7] Beta 多样性与 PCoA")
    dm = beta_diversity(asv_used, metric="braycurtis")
    _write_tsv(dm, out / "bray_curtis_distance.tsv")
    coords, explained = pcoa(dm, n_components=3)
    _write_tsv(coords, out / "pcoa_coordinates.tsv")
    (out / "pcoa_variance_explained.txt").write_text(
        "\n".join(f"PCoA{i + 1}: {v * 100:.2f}%" for i, v in enumerate(explained)),
        encoding="utf-8")
    manifest["outputs"] += ["bray_curtis_distance.tsv", "pcoa_coordinates.tsv",
                            "pcoa_variance_explained.txt"]
    beta_tests: dict = {}
    if has_group:
        labels = meta.loc[dm.index, args.group].astype(str)
        beta_tests = {
            "PERMANOVA": permanova(dm, labels, permutations=args.permutations,
                                   random_state=args.seed),
            "ANOSIM": anosim(dm, labels, permutations=args.permutations,
                             random_state=args.seed),
        }
        _write_json(beta_tests, out / "beta_tests.json")
        manifest["outputs"].append("beta_tests.json")
        plots.plot_pcoa(coords, explained, meta, args.group, out / "pcoa.png")
    else:
        plots.plot_pcoa(coords, explained, None, "", out / "pcoa.png")
    manifest["outputs"] += ["pcoa.png", "pcoa.pdf"]
    sections.append("\n## 3. Beta 多样性\n")
    sections.append("- 距离: Bray-Curtis；PCoA 轴解释率: " +
                    ", ".join(f"{v * 100:.1f}%" for v in explained[:2]) + "\n")
    for name, test in beta_tests.items():
        key = "pseudo_F" if name == "PERMANOVA" else "R"
        sections.append(f"- {name}: {key}={test[key]:.4g}, p={test['p']:.4g} "
                        f"(置换 {test['permutations']} 次)\n")

    print("[4/7] 群落组成")
    if tax is not None:
        for level, filename in (("phylum", "stacked_phylum.png"),
                                (args.level, f"stacked_{args.level}.png")):
            if level not in tax.columns:
                continue
            comp = collapse_taxa(rel, tax, level=level)
            _write_tsv(comp, out / f"composition_{level}.tsv")
            manifest["outputs"].append(f"composition_{level}.tsv")
            plots.plot_stacked_bar(comp, meta if has_group else None,
                                   args.group, top_n=10, output=out / filename)
            manifest["outputs"] += [filename, Path(filename).with_suffix(".pdf").name]
        comp_level = args.level if args.level in tax.columns else "genus"
        if comp_level in tax.columns:
            comp = collapse_taxa(rel, tax, level=comp_level)
            plots.plot_heatmap(comp, meta if has_group else None, args.group,
                               top_n=30, output=out / "heatmap.png", zscore=True)
            manifest["outputs"] += ["heatmap.png", "heatmap.pdf"]
        level_cn = {"domain": "域", "phylum": "门", "class": "纲", "order": "目",
                    "family": "科", "genus": "属", "species": "种"}.get(args.level, args.level)
        sections.append(f"\n## 4. 群落组成\n- 已绘制门与{level_cn}（{args.level}）水平堆叠图及热图（行 Z-score）。\n")

    print("[5/7] 差异丰度")
    if has_group:
        labels = meta.loc[rel.index, args.group].astype(str)
        groups = sorted(labels.unique())
        if len(groups) == 2:
            try:
                diff = differential_abundance(rel, meta, args.group, groups[0], groups[1])
                _write_tsv(diff, out / "differential_abundance.tsv", index=False)
                manifest["outputs"].append("differential_abundance.tsv")
                plots.plot_volcano(diff, out / "volcano.png")
                if tax is not None and args.level in tax.columns:
                    sig = diff.loc[diff["significant"], "feature"].tolist()
                    bg = diff["feature"].tolist()
                    if sig:
                        enrich = taxonomy_enrichment(sig, bg, tax, level=args.level)
                        _write_tsv(enrich, out / "taxonomy_enrichment.tsv", index=False)
                        manifest["outputs"].append("taxonomy_enrichment.tsv")
                    plots.plot_differential_bar(diff, tax, args.level, output=out / "diff_bar.png")
                else:
                    plots.plot_differential_bar(diff, output=out / "diff_bar.png")
                manifest["outputs"] += ["volcano.png", "volcano.pdf", "diff_bar.png", "diff_bar.pdf"]
                sections.append(f"\n## 5. 差异丰度\n- {groups[0]} vs {groups[1]}："
                                f"Mann-Whitney + BH-FDR，"
                                f"{int(diff['significant'].sum())} 个特征满足 "
                                f"q<0.05 且 |log2FC|>1。\n")
            except ValueError as exc:
                warnings.append(f"差异分析跳过: {exc}")
        elif len(groups) >= 3:
            screen = screen_groups(rel, meta, args.group)
            _write_tsv(screen, out / "group_screening.tsv", index=False)
            manifest["outputs"].append("group_screening.tsv")
            sections.append(f"\n## 5. 差异丰度\n- 多组 Kruskal-Wallis + BH-FDR，"
                            f"{int(screen['significant'].sum())} 个候选特征。\n")
        if 2 <= len(groups) <= 3:
            sets = {}
            for group in groups:
                idx = labels[labels == group].index
                sub = rel.loc[idx]
                sets[group] = set(sub.columns[(sub > 0).mean(axis=0) >= 0.5])
            try:
                plots.plot_venn(sets, out / "venn.png")
                manifest["outputs"] += ["venn.png", "venn.pdf"]
            except ValueError as exc:
                warnings.append(f"韦恩图跳过: {exc}")

    print("[6/7] 稀释曲线")
    plots.plot_rarefaction(asv_used, meta if has_group else None, args.group,
                           out / "rarefaction.png")
    manifest["outputs"] += ["rarefaction.png", "rarefaction.pdf"]

    print("[7/7] 写出报告")
    sections.append("\n## 6. 方法、参数与局限\n")
    sections.append(f"- 随机种子 {args.seed}；置换检验 {args.permutations} 次。\n")
    sections.append("- 距离指标 Bray-Curtis；差异检验 Mann-Whitney/秩和 + BH-FDR；"
                    "Permanova 使用距离矩阵置换。\n")
    sections.append("- 相对丰度为成分数据，存在组成效应；结果适合探索性分析，"
                    "正式发表建议补充 ANCOM/ALDEx2 等专用方法。\n")
    sections.append("- 图形分离须结合置换检验判断，不要仅凭 PCoA 视觉下结论。\n")
    if warnings:
        sections.append("\n### 注意事项\n")
        sections += [f"- {w}\n" for w in warnings]
    report_text = "# 微生物组分析报告\n\n" + "".join(sections)
    (out / "analysis_report.md").write_text(report_text, encoding="utf-8")
    manifest["outputs"].append("analysis_report.md")
    _write_json(manifest, out / "manifest.json")

    print(f"\n完成。输出目录: {out}")
    print(f"产物 {len(set(manifest['outputs']))} 项；报告: {out / 'analysis_report.md'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
