#!/usr/bin/env python3
"""出版级科研图表函数集。所有 plot_* 函数保存 PNG + PDF（300 dpi）。"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse, Rectangle
from scipy import stats
from scipy.cluster.hierarchy import leaves_list, linkage

sys.path.insert(0, str(Path(__file__).resolve().parent))
from io_utils import _log

_STYLE = Path(__file__).resolve().parent.parent / "assets" / "plot_style.mplstyle"
if _STYLE.exists():
    plt.style.use(str(_STYLE))
plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["figure.dpi"] = 120


def _save(fig, output: str | Path, also_pdf: bool = True) -> str:
    out = Path(output)
    if not out.suffix:
        out = out.with_suffix(".png")
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=300, bbox_inches="tight")
    if also_pdf:
        fig.savefig(out.with_suffix(".pdf"), dpi=300, bbox_inches="tight")
    plt.close(fig)
    return str(out)


def _group_palette(groups):
    cmap = plt.get_cmap("tab10")
    return {g: cmap(i % 10) for i, g in enumerate(sorted(map(str, groups)))}


def _sorted_by_group(data: pd.DataFrame, meta, group_col, axis: int = 0):
    """按分组标签排序样本。axis=0 表示样本在行，axis=1 表示样本在列。"""
    if meta is None or not group_col or group_col not in meta.columns:
        return data, None
    keys = data.index if axis == 0 else data.columns
    labels = meta.loc[keys, group_col].astype(str)
    order = labels.sort_values(kind="stable").index
    if axis == 0:
        return data.loc[order], labels.loc[order]
    return data[order], labels.loc[order]


# ---------------------------------------------------------------- 组成

def plot_stacked_bar(abund: pd.DataFrame, meta=None, group_col: str | None = None,
                     top_n: int = 10, output="stacked_bar.png") -> str:
    """样本×分类单元相对丰度的水平堆叠柱状图。"""
    means = abund.mean().sort_values(ascending=False)
    top = list(means.head(top_n).index)
    plot_df = abund[top].copy()
    if len(means) > top_n:
        plot_df["Other"] = abund.drop(columns=top).sum(axis=1)
    plot_df, labels = _sorted_by_group(plot_df, meta, group_col)

    fig, ax = plt.subplots(figsize=(9, max(4.0, 0.25 * len(plot_df) + 2.0)))
    left = np.zeros(len(plot_df))
    colors = plt.get_cmap("Set2")(np.linspace(0, 1, max(len(plot_df.columns), 3)))
    for i, col in enumerate(plot_df.columns):
        ax.barh(np.arange(len(plot_df)), plot_df[col].to_numpy(), left=left,
                height=0.78, color=colors[i], label=str(col))
        left += plot_df[col].to_numpy()

    ax.set_yticks(np.arange(len(plot_df)))
    ax.set_yticklabels(plot_df.index, fontsize=7)
    ax.invert_yaxis()
    ax.set_xlabel("Relative abundance")
    ax.set_xlim(0, 1)
    ax.set_title(f"Taxonomic composition (top {top_n})")

    if labels is not None:
        palette = _group_palette(labels.unique())
        for i, sid in enumerate(plot_df.index):
            ax.get_yticklabels()[i].set_color(palette[labels[sid]])
        handles = [Rectangle((0, 0), 1, 1, color=palette[g]) for g in sorted(labels.unique())]
        fig.legend(handles, sorted(labels.unique()), title=group_col,
                   fontsize=8, loc="lower center", bbox_to_anchor=(0.38, 0.01),
                   ncol=3, frameon=False)

    ax.legend(fontsize=8, ncol=3, loc="upper left", bbox_to_anchor=(1.01, 1.0),
              title="Taxon", frameon=False)
    fig.subplots_adjust(right=0.72, bottom=0.22 if labels is not None else 0.10)
    return _save(fig, output)


def plot_heatmap(abund: pd.DataFrame, meta=None, group_col: str | None = None,
                 top_n: int = 30, output="heatmap.png", cluster: bool = True,
                 zscore: bool = False) -> str:
    """丰度热图；行按平均丰度取前 top_n，可选层级聚类与行标准化。"""
    means = abund.mean().sort_values(ascending=False)
    mat = abund[list(means.head(top_n).index)].T.copy()
    if zscore:
        mat = mat.sub(mat.mean(axis=1), axis=0).div(
            mat.std(axis=1).replace(0, np.nan), axis=0).fillna(0).clip(-3, 3)
    mat, labels = _sorted_by_group(mat, meta, group_col, axis=1)
    if cluster and mat.shape[0] >= 3:
        mat = mat.iloc[leaves_list(linkage(mat.values, method="average", metric="euclidean"))]

    fig, ax = plt.subplots(figsize=(max(7, 0.22 * mat.shape[1] + 3),
                                    max(5, 0.24 * mat.shape[0] + 2)))
    im = ax.imshow(mat.values, aspect="auto", cmap="RdBu_r" if zscore else "viridis")
    ax.set_yticks(np.arange(mat.shape[0]))
    ax.set_yticklabels(mat.index, fontsize=7)
    ax.set_xticks(np.arange(mat.shape[1]))
    ax.set_xticklabels(labels.values if labels is not None else [""] * mat.shape[1],
                       fontsize=7, rotation=90)
    if labels is not None:
        palette = _group_palette(labels.unique())
        for i, group in enumerate(labels.values):
            ax.add_patch(Rectangle((i - 0.5, mat.shape[0] + 0.15), 1, 0.7,
                                   transform=ax.transData, color=palette[group],
                                   clip_on=False))
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label("Z-score" if zscore else "Relative abundance")
    ax.set_title("Abundance heatmap" + (" (row Z-score)" if zscore else ""))
    return _save(fig, output)


# ---------------------------------------------------------------- Alpha / Beta

def plot_alpha_diversity(alpha_df: pd.DataFrame, meta, group_col: str,
                         metrics=("Shannon", "Chao1"), output="alpha_diversity.png",
                         tests: dict | None = None) -> str:
    """Alpha 多样性箱线图 + 抖动散点；可传入 group_alpha_test 结果标注 p 值。"""
    labels = meta.loc[alpha_df.index, group_col].astype(str)
    groups = sorted(labels.unique())
    palette = _group_palette(groups)
    metrics = list(metrics)
    fig, axes = plt.subplots(1, len(metrics), figsize=(5.0 * len(metrics), 4.6))
    if len(metrics) == 1:
        axes = [axes]
    for ax, metric in zip(axes, metrics):
        data = [alpha_df.loc[labels[labels == g].index, metric].to_numpy(float)
                for g in groups]
        bp = ax.boxplot(data, patch_artist=True, showfliers=False, widths=0.55)
        for patch, group in zip(bp["boxes"], groups):
            patch.set_facecolor(palette[group])
            patch.set_alpha(0.45)
            patch.set_edgecolor(palette[group])
        rng = np.random.default_rng(42)
        for i, (vals, group) in enumerate(zip(data, groups), 1):
            ax.scatter(rng.normal(i, 0.055, len(vals)), vals, s=20, alpha=0.85,
                       color=palette[group], edgecolor="white", linewidth=0.4, zorder=3)
        ax.set_xticks(np.arange(1, len(groups) + 1))
        ax.set_xticklabels(groups)
        ax.set_ylabel(metric)
        if tests and metric in tests:
            test = tests[metric]
            if isinstance(test, dict) and test.get("p") is not None:
                ax.set_title(f"{test['test']} p={test['p']:.3g}")
    fig.suptitle("Alpha diversity by group", y=1.03)
    return _save(fig, output)


def plot_pcoa(coords: pd.DataFrame, explained, meta, group_col: str,
              output="pcoa.png", ellipse: bool = True) -> str:
    """PCoA 散点图，按组着色并绘制 95% 置信椭圆。"""
    labels = meta.loc[coords.index, group_col].astype(str)
    groups = sorted(labels.unique())
    palette = _group_palette(groups)
    fig, ax = plt.subplots(figsize=(6.6, 5.6))
    for group in groups:
        idx = labels[labels == group].index
        x = coords.loc[idx, "PCoA1"].to_numpy(float)
        y = coords.loc[idx, "PCoA2"].to_numpy(float)
        ax.scatter(x, y, s=48, alpha=0.85, color=palette[group], edgecolor="white",
                   linewidth=0.5, label=f"{group} (n={len(idx)})")
        if ellipse and len(idx) >= 4:
            cov = np.cov(x, y)
            vals, vecs = np.linalg.eigh(cov)
            order = np.argsort(vals)[::-1]
            vals, vecs = vals[order], vecs[:, order]
            angle = np.degrees(np.arctan2(vecs[1, 0], vecs[0, 0]))
            scale = np.sqrt(stats.chi2.ppf(0.95, df=2))
            ax.add_patch(Ellipse((x.mean(), y.mean()), 2 * scale * np.sqrt(vals[0]),
                                 2 * scale * np.sqrt(vals[1]), angle=angle,
                                 fill=False, edgecolor=palette[group],
                                 linestyle="--", linewidth=1.2, alpha=0.85))
    ax.axhline(0, color="grey", linewidth=0.5, zorder=0)
    ax.axvline(0, color="grey", linewidth=0.5, zorder=0)
    ax.set_xlabel(f"PCoA1 ({explained[0] * 100:.1f}%)")
    ax.set_ylabel(f"PCoA2 ({explained[1] * 100:.1f}%)" if len(explained) > 1 else "PCoA2")
    ax.set_title("Principal coordinates analysis")
    ax.legend(fontsize=9, frameon=False)
    return _save(fig, output)


def plot_rarefaction(asv: pd.DataFrame, meta=None, group_col: str | None = None,
                     output="rarefaction.png", steps: int = 12) -> str:
    """基于超几何期望的稀释曲线（无随机性），按组绘制均值±标准差。"""
    sizes = asv.sum(axis=1)
    max_depth = int(sizes.min())
    depths = np.unique(np.linspace(1, max(1, max_depth), steps).astype(int))
    curves = []
    for sid, row in asv.iterrows():
        counts = row.to_numpy(float)
        n = counts.sum()
        expected = []
        for m in depths:
            m = min(m, int(n))
            log_missing = (np.where(n - counts >= m,
                          np.array([_gammaln_diff(n - c, m) for c in counts]), -np.inf))
            expected.append(float(np.sum(1.0 - np.exp(log_missing))))
        curves.append(expected)
    curves = np.asarray(curves)
    labels = meta.loc[asv.index, group_col].astype(str) if (
        meta is not None and group_col in meta.columns) else None

    fig, ax = plt.subplots(figsize=(7, 5))
    if labels is None:
        ax.plot(depths, curves.mean(axis=0), color="#2c7bb6", linewidth=2,
                label=f"All samples (n={len(curves)})")
        ax.fill_between(depths, curves.mean(axis=0) - curves.std(axis=0),
                        curves.mean(axis=0) + curves.std(axis=0), alpha=0.2, color="#2c7bb6")
    else:
        palette = _group_palette(labels.unique())
        for group in sorted(labels.unique()):
            idx = np.where(labels.to_numpy() == group)[0]
            sub = curves[idx]
            ax.plot(depths, sub.mean(axis=0), color=palette[group], linewidth=2,
                    label=f"{group} (n={len(idx)})")
            ax.fill_between(depths, sub.mean(axis=0) - sub.std(axis=0),
                            sub.mean(axis=0) + sub.std(axis=0), alpha=0.18,
                            color=palette[group])
    ax.set_xlabel("Sequencing depth")
    ax.set_ylabel("Observed features (expected)")
    ax.set_title("Rarefaction curve")
    ax.legend(fontsize=9, frameon=False)
    return _save(fig, output)


def _gammaln_diff(n: float, m: int) -> float:
    """log( (n-m)! / n! ) = -sum(log(n-i))，稳定计算 C(n-m,m)/C(n,m) 的对数。"""
    if n < m:
        return -np.inf
    from scipy.special import gammaln
    return gammaln(n - m + 1) - gammaln(n + 1)


# ---------------------------------------------------------------- 差异 / 集合

def plot_volcano(diff_df: pd.DataFrame, output="volcano.png",
                 lfc_col: str = "log2FC", q_col: str = "qvalue",
                 lfc_threshold: float = 1.0, q_threshold: float = 0.05) -> str:
    """差异丰度火山图：红=上调，蓝=下调，灰=不显著。"""
    x = diff_df[lfc_col].astype(float).to_numpy()
    q = diff_df[q_col].astype(float).clip(lower=1e-300).to_numpy()
    y = -np.log10(q)
    up = (x > lfc_threshold) & (q < q_threshold)
    down = (x < -lfc_threshold) & (q < q_threshold)
    fig, ax = plt.subplots(figsize=(7, 5.6))
    ax.scatter(x[~up & ~down], y[~up & ~down], s=20, alpha=0.45, color="grey", label="NS")
    ax.scatter(x[up], y[up], s=28, alpha=0.85, color="#d62728", label="Up")
    ax.scatter(x[down], y[down], s=28, alpha=0.85, color="#1f77b4", label="Down")
    ax.axvline(lfc_threshold, color="grey", linestyle="--", linewidth=0.8)
    ax.axvline(-lfc_threshold, color="grey", linestyle="--", linewidth=0.8)
    ax.axhline(-np.log10(q_threshold), color="grey", linestyle="--", linewidth=0.8)
    ax.set_xlabel("log2 fold change")
    ax.set_ylabel("-log10 (q value)")
    ax.set_title("Differential abundance")
    ax.legend(frameon=False, fontsize=9)
    return _save(fig, output)


def plot_differential_bar(diff_df: pd.DataFrame, tax: pd.DataFrame | None = None,
                          level: str | None = None, top_n: int = 15,
                          output="diff_bar.png") -> str:
    """差异特征 log2FC 横向条形图；提供注释表时可替换为分类名称。"""
    sub = diff_df.sort_values("qvalue").head(top_n).copy()
    if tax is not None and level is not None and level in tax.columns:
        sub["label"] = [f"{tax.loc[f, level]} ({f})" if f in tax.index else f
                        for f in sub["feature"]]
    else:
        sub["label"] = sub["feature"].astype(str)
    sub = sub.iloc[::-1]
    colors = ["#d62728" if v > 0 else "#1f77b4" for v in sub["log2FC"]]
    fig, ax = plt.subplots(figsize=(8.5, max(4.0, 0.36 * len(sub) + 1.5)))
    ax.barh(sub["label"], sub["log2FC"], color=colors, height=0.7)
    ax.axvline(0, color="black", linewidth=0.8)
    ax.set_xlabel("log2 fold change")
    ax.set_title("Top differential features (by q value)")
    ax.tick_params(axis="y", labelsize=8)
    return _save(fig, output)


def plot_venn(sets_dict: dict, output="venn.png", labels: dict | None = None) -> str:
    """2 或 3 组韦恩图；数字为集合元素个数，面积不表示比例。"""
    sets = {str(k): set(v) for k, v in sets_dict.items()}
    keys = list(sets)
    if len(keys) not in (2, 3):
        raise ValueError("韦恩图仅支持 2 或 3 个集合。")
    if labels:
        keys = [labels.get(k, k) for k in keys]
    fig, ax = plt.subplots(figsize=(6.2, 5.4))
    colors = ["#4c9be8", "#f2a93b", "#63c394"]

    if len(keys) == 2:
        a, b = sets[keys[0]], sets[keys[1]]
        for (x, color, label) in zip((-0.52, 0.52), colors[:2], keys):
            ax.add_patch(Circle((x, 0), 1.0, facecolor=color, alpha=0.45,
                                edgecolor=color, linewidth=2))
            ax.text(x, 1.22, label, ha="center", fontsize=12, weight="bold")
        ax.text(-0.62, 0, str(len(a - b)), ha="center", va="center", fontsize=15)
        ax.text(0.62, 0, str(len(b - a)), ha="center", va="center", fontsize=15)
        ax.text(0, 0, str(len(a & b)), ha="center", va="center", fontsize=15)
        ax.set_xlim(-1.7, 1.7); ax.set_ylim(-1.3, 1.6)
    else:
        k1, k2, k3 = keys
        s1, s2, s3 = sets[k1], sets[k2], sets[k3]
        positions = [(0, 0.6), (-0.55, -0.35), (0.55, -0.35)]
        for (x, y), color, label in zip(positions, colors, keys):
            ax.add_patch(Circle((x, y), 0.95, facecolor=color, alpha=0.42,
                                edgecolor=color, linewidth=2))
        ax.text(0, 1.72, k1, ha="center", fontsize=12, weight="bold")
        ax.text(-1.05, -1.42, k2, ha="center", fontsize=12, weight="bold")
        ax.text(1.05, -1.42, k3, ha="center", fontsize=12, weight="bold")
        regions = [
            ((0, 0.95), len(s1 - s2 - s3)),
            ((-0.85, -0.62), len(s2 - s1 - s3)),
            ((0.85, -0.62), len(s3 - s1 - s2)),
            ((-0.42, 0.28), len((s1 & s2) - s3)),
            ((0.42, 0.28), len((s1 & s3) - s2)),
            ((0, -0.42), len((s2 & s3) - s1)),
            ((0, 0.05), len(s1 & s2 & s3)),
        ]
        for (x, y), value in regions:
            ax.text(x, y, str(value), ha="center", va="center", fontsize=12)
        ax.set_xlim(-1.8, 1.8); ax.set_ylim(-1.7, 2.0)

    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title("Shared and unique features")
    return _save(fig, output)
