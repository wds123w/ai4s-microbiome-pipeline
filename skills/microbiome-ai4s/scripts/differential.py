#!/usr/bin/env python3
"""差异丰度分析、BH-FDR 校正与分类层级富集。"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from io_utils import RANKS, _log


def bh_fdr(pvalues) -> np.ndarray:
    """Benjamini-Hochberg 校正，返回 q 值。"""
    p = np.asarray(pvalues, dtype=float)
    if p.size == 0:
        return p
    n = p.size
    order = np.argsort(p)
    ranked = p[order] * n / np.arange(1, n + 1)
    q_sorted = np.minimum.accumulate(ranked[::-1])[::-1]
    q = np.empty(n, dtype=float)
    q[order] = np.clip(q_sorted, 0.0, 1.0)
    return q


def differential_abundance(abund: pd.DataFrame, meta: pd.DataFrame, group_col: str,
                           group_a: str, group_b: str, method: str = "auto",
                           min_prevalence: float = 0.1, q_threshold: float = 0.05,
                           lfc_threshold: float = 1.0) -> pd.DataFrame:
    """两组差异丰度分析（相对丰度输入）。

    返回按 q 值排序的结果表，含 mean_a / mean_b / log2FC / pvalue / qvalue / significant。
    """
    if group_col not in meta.columns:
        raise ValueError(f"元数据中无分组列: {group_col}")
    common = [s for s in abund.index if s in meta.index]
    df = pd.concat([abund.loc[common], meta.loc[common, [group_col]]], axis=1)
    labels = df[group_col].astype(str)
    a = df[labels == str(group_a)]
    b = df[labels == str(group_b)]
    if min(len(a), len(b)) < 3:
        raise ValueError(f"每组样本量需 >= 3，当前 A={len(a)}、B={len(b)}。")

    fa, fb = a[abund.columns].astype(float), b[abund.columns].astype(float)
    prev_a, prev_b = (fa > 0).mean(axis=0), (fb > 0).mean(axis=0)
    keep = (prev_a >= min_prevalence) | (prev_b >= min_prevalence)
    fa, fb = fa.loc[:, keep], fb.loc[:, keep]
    variable = (fa.var(axis=0) > 0) | (fb.var(axis=0) > 0)
    fa, fb = fa.loc[:, variable], fb.loc[:, variable]
    if fa.shape[1] == 0:
        raise ValueError("过滤后无可变特征，请降低 min_prevalence。")
    _log(f"差异分析: A={group_a}(n={len(a)}) vs B={group_b}(n={len(b)})，检验 {fa.shape[1]} 个特征")

    mean_a, mean_b = fa.mean(), fb.mean()
    log2fc = np.log2((mean_a + 1e-6) / (mean_b + 1e-6))
    pvalues = []
    for feature in fa.columns:
        x, y = fa[feature].to_numpy(float), fb[feature].to_numpy(float)
        selected = method
        if method == "auto":
            selected = "mannwhitney"
        try:
            if selected in ("mannwhitney", "wilcoxon"):
                p = stats.mannwhitneyu(x, y, alternative="two-sided").pvalue
            elif selected in ("ttest", "welch"):
                p = stats.ttest_ind(x, y, equal_var=(selected == "ttest")).pvalue
            else:
                raise ValueError(f"不支持的检验方法: {method}")
        except ValueError:
            p = 1.0
        pvalues.append(float(p))

    qvalues = bh_fdr(pvalues)
    result = pd.DataFrame({
        "feature": fa.columns,
        "mean_a": mean_a.values,
        "mean_b": mean_b.values,
        "log2FC": log2fc.values,
        "pvalue": pvalues,
        "qvalue": qvalues,
    })
    result["significant"] = ((result["qvalue"] < q_threshold) &
                             (result["log2FC"].abs() > lfc_threshold))
    result.insert(0, "comparison", f"{group_a}_vs_{group_b}")
    return result.sort_values("qvalue").reset_index(drop=True)


def screen_groups(abund: pd.DataFrame, meta: pd.DataFrame, group_col: str,
                  min_prevalence: float = 0.1, q_threshold: float = 0.05) -> pd.DataFrame:
    """多组 Kruskal-Wallis 筛查，返回候选特征表。"""
    if group_col not in meta.columns:
        raise ValueError(f"元数据中无分组列: {group_col}")
    common = [s for s in abund.index if s in meta.index]
    df = pd.concat([abund.loc[common], meta.loc[common, [group_col]]], axis=1)
    labels = df[group_col].astype(str)
    groups = sorted(labels.unique())
    if len(groups) < 3:
        raise ValueError("screen_groups 需要至少 3 个分组。")
    data = df[abund.columns].astype(float)
    prevalence = (data > 0).mean(axis=0)
    data = data.loc[:, prevalence >= min_prevalence]
    rows = []
    for feature in data.columns:
        series = [data.loc[labels == g, feature].to_numpy(float) for g in groups]
        try:
            stat, p = stats.kruskal(*series)
        except ValueError:
            stat, p = np.nan, 1.0
        record = {"feature": feature, "H": float(stat), "pvalue": float(p)}
        for group_name, values in zip(groups, series):
            record[f"mean_{group_name}"] = float(values.mean())
        rows.append(record)
    out = pd.DataFrame(rows)
    out["qvalue"] = bh_fdr(out["pvalue"].to_numpy())
    out["significant"] = out["qvalue"] < q_threshold
    return out.sort_values("qvalue").reset_index(drop=True)


def taxonomy_enrichment(sig_features, background_features, tax: pd.DataFrame,
                        level: str = "genus", q_threshold: float = 0.05) -> pd.DataFrame:
    """差异特征集合相对背景集合的分类层级富集（Fisher 精确检验，单侧 greater）。"""
    if level not in RANKS:
        raise ValueError(f"level 必须是以下之一: {', '.join(RANKS)}")
    sig = [f for f in set(sig_features) if f in tax.index]
    bg = [f for f in set(background_features) if f in tax.index]
    if not sig or not bg:
        raise ValueError("富集分析需要非空的特征集合。")
    tax_sig, tax_bg = tax.loc[sig, level], tax.loc[bg, level]
    rows = []
    for taxon, count in tax_sig.value_counts().items():
        if taxon == "Unassigned":
            continue
        a, b = int(count), int((tax_bg == taxon).sum())
        table = [[a, len(tax_sig) - a], [b, len(tax_bg) - b]]
        odds, p = stats.fisher_exact(table, alternative="greater")
        rows.append({"level": level, "taxon": taxon, "n_sig": a, "n_background": b,
                     "odds_ratio": float(odds), "pvalue": float(p)})
    if not rows:
        return pd.DataFrame(columns=["level", "taxon", "n_sig", "n_background",
                                     "odds_ratio", "pvalue", "qvalue", "significant"])
    out = pd.DataFrame(rows).sort_values("pvalue").reset_index(drop=True)
    out["qvalue"] = bh_fdr(out["pvalue"].to_numpy())
    out["significant"] = out["qvalue"] < q_threshold
    return out
