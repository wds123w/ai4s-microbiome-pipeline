#!/usr/bin/env python3
"""Alpha / Beta 多样性、PCoA 与组间置换检验。"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.spatial.distance import pdist, squareform

sys.path.insert(0, str(Path(__file__).resolve().parent))
from io_utils import _log


def alpha_diversity(asv: pd.DataFrame) -> pd.DataFrame:
    """计算 Observed / Shannon / Simpson / Chao1 / Pielou，返回 样本 × 指标。"""
    result = {}
    for sid, row in asv.iterrows():
        counts = row.to_numpy(dtype=float)
        counts = counts[counts > 0]
        s = counts.size
        total = counts.sum()
        p = counts / total if total > 0 else counts
        shannon = float(-np.sum(p * np.log(p))) if p.size else 0.0
        simpson = float(1.0 - np.sum(p ** 2)) if p.size else 0.0
        singletons = float(np.sum(counts == 1))
        doubletons = float(np.sum(counts == 2))
        if singletons > 0 and doubletons > 0:
            chao1 = s + singletons * (singletons - 1) / (2 * (doubletons + 1))
        else:
            chao1 = float(s)
        evenness = shannon / np.log(s) if s > 1 else 0.0
        result[sid] = {
            "Observed": int(s),
            "Shannon": round(shannon, 6),
            "Simpson": round(simpson, 6),
            "Chao1": round(chao1, 4),
            "Pielou": round(evenness, 6),
        }
    out = pd.DataFrame.from_dict(result, orient="index")
    out.index.name = "sample_id"
    return out


def beta_diversity(asv: pd.DataFrame, metric: str = "braycurtis",
                   tree=None) -> pd.DataFrame:
    """计算样本间距离矩阵。

    metric: braycurtis | jaccard | euclidean | cityblock | weighted_unifrac | unweighted_unifrac
    仅 UniFrac 需要 scikit-bio 与系统发育树（tree 可为 Newick 路径或 TreeNode）。
    """
    key = metric.lower().replace("-", "_")
    if key in ("weighted_unifrac", "unweighted_unifrac", "unifrac"):
        try:
            from skbio import TreeNode
            from skbio.diversity import beta_diversity as sk_beta
        except ImportError as exc:
            raise RuntimeError(
                "UniFrac 需要 scikit-bio：python -m pip install scikit-bio；"
                "并需提供系统发育树。可改用 braycurtis / jaccard。"
            ) from exc
        if tree is None:
            raise ValueError("UniFrac 必须提供系统发育树（tree 参数）。")
        if isinstance(tree, (str, Path)):
            tree = TreeNode.read(str(tree))
        sk_metric = "weighted_unifrac" if key != "unweighted_unifrac" else "unweighted_unifrac"
        dm = sk_beta(sk_metric, counts=asv.to_numpy(dtype=int),
                     ids=asv.index.tolist(), tree=tree, taxa=asv.columns.tolist())
        return pd.DataFrame(dm.data, index=asv.index, columns=asv.index)

    values = asv.to_numpy(dtype=float)
    try:
        dist = pdist(values, metric=key)
    except ValueError as exc:
        raise ValueError(f"不支持的距离度量: {metric}") from exc
    return pd.DataFrame(squareform(dist), index=asv.index, columns=asv.index)


def pcoa(dm: pd.DataFrame, n_components: int = 3) -> tuple[pd.DataFrame, np.ndarray]:
    """经典多维标度（PCoA）。返回 (坐标 DataFrame, 各轴解释率数组)。"""
    arr = dm.to_numpy(dtype=float)
    n = arr.shape[0]
    if arr.shape[0] != arr.shape[1]:
        raise ValueError("距离矩阵必须为方阵。")
    j = np.eye(n) - np.ones((n, n)) / n
    b = -0.5 * j @ (arr ** 2) @ j
    b = (b + b.T) / 2
    eigenvalues, eigenvectors = np.linalg.eigh(b)
    order = np.argsort(eigenvalues)[::-1]
    eigenvalues, eigenvectors = eigenvalues[order], eigenvectors[:, order]
    positive = eigenvalues > 1e-10
    if not positive.any():
        raise ValueError("距离矩阵无法产生正特征值，请检查输入。")
    if (eigenvalues < -1e-8).any():
        _log("PCoA 存在负特征值，已按 0 截断；解释率仅基于正特征值。")
    vals = eigenvalues[positive]
    vecs = eigenvectors[:, positive]
    k = min(n_components, len(vals))
    coords = vecs[:, :k] * np.sqrt(vals[:k])
    for col in range(k):  # 固定符号，保证可复现
        idx = int(np.argmax(np.abs(coords[:, col])))
        if coords[idx, col] < 0:
            coords[:, col] *= -1
    explained = vals[:k] / vals.sum()
    out = pd.DataFrame(coords, index=dm.index,
                       columns=[f"PCoA{i + 1}" for i in range(k)])
    out.index.name = "sample_id"
    return out, explained


def _ss_components(arr: np.ndarray, labels: np.ndarray) -> tuple[float, float, float]:
    n = len(labels)
    total = np.sum(arr ** 2) / n
    within = 0.0
    for group in np.unique(labels):
        idx = np.where(labels == group)[0]
        within += np.sum(arr[np.ix_(idx, idx)] ** 2) / len(idx)
    return total - within, within, total


def permanova(dm: pd.DataFrame, groups: pd.Series | np.ndarray | list,
              permutations: int = 999, random_state: int = 42) -> dict:
    """基于距离矩阵的置换多元方差分析（PERMANOVA）。"""
    labels = np.asarray(groups, dtype=object)
    if len(labels) != dm.shape[0]:
        raise ValueError("分组长度与距离矩阵维度不一致。")
    arr = dm.to_numpy(dtype=float)
    n, g = arr.shape[0], len(np.unique(labels))
    if g < 2:
        raise ValueError("至少需要两个分组。")
    if permutations < 99:
        raise ValueError("置换数至少为 99。")

    def _fstat(lab):
        ssb, ssw, _ = _ss_components(arr, lab)
        return (ssb / (g - 1)) / (ssw / (n - g)) if ssw > 0 else np.inf

    observed = _fstat(labels)
    rng = np.random.default_rng(random_state)
    count = 0
    for _ in range(permutations):
        if _fstat(rng.permutation(labels)) >= observed:
            count += 1
    ssb, ssw, sst = _ss_components(arr, labels)
    return {
        "method": "PERMANOVA",
        "pseudo_F": float(observed),
        "R2": float(ssb / sst) if sst > 0 else np.nan,
        "p": (count + 1) / (permutations + 1),
        "permutations": permutations,
        "n_groups": g,
        "n_samples": n,
    }


def anosim(dm: pd.DataFrame, groups: pd.Series | np.ndarray | list,
           permutations: int = 999, random_state: int = 42) -> dict:
    """基于距离秩的 ANOSIM 检验。"""
    labels = np.asarray(groups, dtype=object)
    arr = dm.to_numpy(dtype=float)
    n = arr.shape[0]
    iu = np.triu_indices(n, k=1)
    d = arr[iu]
    ranks = np.argsort(np.argsort(d)) + 1
    within = labels[iu[0]] == labels[iu[1]]

    def _rstat(w):
        rw = ranks[w].mean() if w.any() else np.nan
        rb = ranks[~w].mean() if (~w).any() else np.nan
        return (rb - rw) / (n * (n - 1) / 4)

    observed = _rstat(within)
    rng = np.random.default_rng(random_state)
    count = 0
    for _ in range(permutations):
        perm = rng.permutation(labels)
        if _rstat(perm[iu[0]] == perm[iu[1]]) >= observed:
            count += 1
    return {
        "method": "ANOSIM",
        "R": float(observed),
        "p": (count + 1) / (permutations + 1),
        "permutations": permutations,
        "n_groups": len(np.unique(labels)),
        "n_samples": n,
    }


def group_alpha_test(alpha_df: pd.DataFrame, meta: pd.DataFrame, group_col: str,
                     metric: str = "Shannon", test: str = "auto") -> dict:
    """Alpha 多样性指标的组间比较。

    test: auto | mannwhitney | welch | ttest | anova | kruskal
    """
    if group_col not in meta.columns:
        raise ValueError(f"元数据中无分组列: {group_col}")
    if metric not in alpha_df.columns:
        raise ValueError(f"Alpha 指标不存在: {metric}")
    df = pd.concat([alpha_df[[metric]], meta[[group_col]]], axis=1).dropna()
    labels = sorted(df[group_col].astype(str).unique())
    series = [df.loc[df[group_col].astype(str) == g, metric].to_numpy() for g in labels]
    for g, s in zip(labels, series):
        if len(s) < 3:
            return {"metric": metric, "test": "none", "p": None,
                    "note": f"分组 {g} 样本量 n={len(s)} < 3，不做显著性检验。"}
    if len(labels) == 2:
        method = "mannwhitney" if test == "auto" else test
        if method in ("mannwhitney", "wilcoxon"):
            res = stats.mannwhitneyu(series[0], series[1], alternative="two-sided")
            u = float(res.statistic)
            effect = 2 * u / (len(series[0]) * len(series[1])) - 1
            stat_name, effect_name = "U", "Cliff's delta"
        elif method in ("welch", "ttest"):
            res = stats.ttest_ind(series[0], series[1],
                                  equal_var=(method == "ttest"))
            stat_name, effect_name = "t", "Cohen's d"
            pooled = np.sqrt(((len(series[0]) - 1) * series[0].var(ddof=1) +
                              (len(series[1]) - 1) * series[1].var(ddof=1)) /
                             (len(series[0]) + len(series[1]) - 2))
            effect = (series[0].mean() - series[1].mean()) / pooled if pooled else np.nan
        else:
            raise ValueError(f"两组不支持的检验: {test}")
        return {
            "metric": metric, "test": method, "groups": labels,
            "stat_name": stat_name, "statistic": float(res.statistic),
            "p": float(res.pvalue), "effect_name": effect_name,
            "effect": float(effect),
            "summary": {g: {"n": int(len(s)), "mean": float(np.mean(s)),
                            "median": float(np.median(s)), "sd": float(np.std(s, ddof=1))}
                        for g, s in zip(labels, series)},
        }
    method = "kruskal" if test in ("auto", "kruskal") else test
    if method == "kruskal":
        res = stats.kruskal(*series)
        stat_name, effect_name = "H", "epsilon-squared"
        h = float(res.statistic)
        n_total = sum(len(s) for s in series)
        denominator = n_total - len(labels)
        effect = (h - len(labels) + 1) / denominator if denominator > 0 else np.nan
    elif method == "anova":
        res = stats.f_oneway(*series)
        stat_name, effect_name = "F", "eta-squared"
        grand = np.concatenate(series).mean()
        ss_b = sum(len(s) * (s.mean() - grand) ** 2 for s in series)
        ss_t = np.sum((np.concatenate(series) - grand) ** 2)
        effect = ss_b / ss_t if ss_t else np.nan
    else:
        raise ValueError(f"多组不支持的检验: {test}")
    return {
        "metric": metric, "test": method, "groups": labels,
        "stat_name": stat_name, "statistic": float(res.statistic),
        "p": float(res.pvalue), "effect_name": effect_name,
        "effect": float(effect),
        "summary": {g: {"n": int(len(s)), "mean": float(np.mean(s)),
                        "median": float(np.median(s)), "sd": float(np.std(s, ddof=1))}
                    for g, s in zip(labels, series)},
    }
