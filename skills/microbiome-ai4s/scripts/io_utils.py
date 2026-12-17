#!/usr/bin/env python3
"""微生物组数据的读取、方向识别、校验、过滤与标准化。

所有公开函数均可直接 import 使用。丰度表统一为「样本 × 特征」的整数计数表。
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))

RANKS = ["domain", "phylum", "class", "order", "family", "genus", "species"]
RANK_PREFIX = {"k": "domain", "p": "phylum", "c": "class", "o": "order",
               "f": "family", "g": "genus", "s": "species"}
RANK_ALIASES = {"kingdom": "domain", "domain": "domain", "phylum": "phylum",
                "class": "class", "order": "order", "family": "family",
                "genus": "genus", "species": "species"}


def _log(msg: str) -> None:
    print(f"[io_utils] {msg}", file=sys.stderr)


def _infer_sep(path: Path) -> str:
    text = path.read_text(encoding="utf-8-sig", errors="replace")[:8192]
    lines = [ln for ln in text.splitlines() if ln.strip()]
    first = lines[0] if lines else ""
    if "\t" in first:
        return "\t"
    if ";" in first and "," not in first:
        return ";"
    return ","


def _looks_like_feature(name: object) -> bool:
    s = str(name).strip()
    if len(s) >= 20 and set(s.upper()) <= set("ACGTUN-"):
        return True
    if re.match(r"^(asv|otu|seq|feature|f)[_\-]?\d+$", s, re.IGNORECASE):
        return True
    return False


def _looks_like_sample(name: object) -> bool:
    s = str(name).strip()
    if re.match(r"^(s|sample|smp)[_\-]?\d+$", s, re.IGNORECASE):
        return True
    if re.match(r"^\d+$", s):
        return True
    return False


def read_feature_table(path: str | Path, sep: str | None = None,
                       orientation: str = "auto", verbose: bool = True):
    """读取 OTU/ASV 丰度表，返回「样本 × 特征」整数计数 DataFrame。

    orientation: auto | samples-as-rows | features-as-rows
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"丰度表不存在: {path}")
    sep = sep or _infer_sep(path)
    df = pd.read_csv(path, sep=sep, index_col=0)
    df.index = df.index.astype(str).str.strip()
    df.columns = df.columns.astype(str).str.strip()
    df = df.loc[:, ~df.columns.str.match(r"^Unnamed")]
    df = df.loc[~df.index.str.match(r"^Unnamed")]

    key = orientation.lower().replace(" ", "").replace("_", "-")
    if key in ("samples-as-rows", "rows=samples", "samples"):
        need_transpose = False
    elif key in ("features-as-rows", "rows=features", "features"):
        need_transpose = True
    else:
        col_score = sum((1 if _looks_like_feature(c) else 0) -
                        (1 if _looks_like_sample(c) else 0) for c in df.columns)
        row_score = sum((1 if _looks_like_feature(c) else 0) -
                        (1 if _looks_like_sample(c) else 0) for c in df.index)
        # 行名像特征 / 列名像样本 → 特征在行 → 需要转置
        if row_score > col_score:
            need_transpose = True
        elif col_score > row_score:
            need_transpose = False
        elif df.shape[0] > 3 * df.shape[1]:
            need_transpose = True
        elif df.shape[1] > 3 * df.shape[0]:
            need_transpose = False
        else:
            need_transpose = False
            _log("方向不明确：默认按「样本为行」处理，请务必与用户确认。")
        if verbose:
            _log(f"自动识别方向: {'特征为行 → 已转置' if need_transpose else '样本为行 → 未转置'} "
                 f"(原始形状 {df.shape[0]} 行 × {df.shape[1]} 列)")

    if need_transpose:
        df = df.T

    df = df.apply(pd.to_numeric, errors="coerce")
    if df.isna().any().any():
        n = int(df.isna().sum().sum())
        _log(f"发现 {n} 个非数值单元格，已按 0 处理。")
        df = df.fillna(0.0)
    if (df < 0).any().any():
        raise ValueError("丰度表含负值，请检查输入是否为原始计数。")

    df.index.name = "sample_id"
    df.columns.name = "feature_id"
    return df


def _clean_taxon(value: object) -> str:
    if value is None or (isinstance(value, float) and pd.isna(value)):
        return "Unassigned"
    s = str(value).strip().strip(";").strip()
    if not s or s.lower() in ("nan", "none", "unassigned", "unknown", "unclassified"):
        return "Unassigned"
    return s


def parse_taxon_string(value: object) -> dict[str, str]:
    """解析 QIIME2 风格谱系字符串为 7 个标准层级。"""
    out = {r: "Unassigned" for r in RANKS}
    if value is None or (isinstance(value, float) and pd.isna(value)):
        return out
    parts = [p.strip() for p in str(value).split(";") if p.strip()]
    mapped: dict[str, str] = {}
    for part in parts:
        if "__" in part:
            prefix, name = part.split("__", 1)
            rank = RANK_PREFIX.get(prefix.strip().lower())
            if rank:
                mapped[rank] = name.strip()
    if mapped:
        for rank, name in mapped.items():
            out[rank] = name
    elif 1 <= len(parts) <= 7:
        for rank, name in zip(RANKS, parts):
            out[rank] = name
    return {r: _clean_taxon(v) for r, v in out.items()}


def read_taxonomy(path: str | Path, sep: str | None = None) -> pd.DataFrame:
    """读取分类注释表，返回以特征 ID 为索引、7 个标准层级为列的 DataFrame。"""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"注释表不存在: {path}")
    sep = sep or _infer_sep(path)
    df = pd.read_csv(path, sep=sep)
    df.columns = [str(c).strip() for c in df.columns]
    if df.shape[1] < 2:
        raise ValueError("注释表至少需要 ID 列与分类列。")

    id_col = df.columns[0]
    ids = df[id_col].astype(str).str.strip().tolist()

    alias = {name.lower(): rank for name, rank in RANK_ALIASES.items()}
    rank_cols: dict[str, str] = {}
    for col in df.columns[1:]:
        rank = alias.get(col.lower())
        if rank and rank not in rank_cols:
            rank_cols[rank] = col
    taxon_col = next((c for c in df.columns[1:]
                      if c.lower() in ("taxon", "taxonomy", "lineage")), None)

    records: dict[str, dict[str, str]] = {}
    for i, fid in enumerate(ids):
        if rank_cols:
            rec = {r: _clean_taxon(df.iloc[i][c]) for r, c in rank_cols.items()}
            full = {r: rec.get(r, "Unassigned") for r in RANKS}
        elif taxon_col:
            full = parse_taxon_string(df.iloc[i][taxon_col])
        else:
            raise ValueError("未识别分类列：需要标准层级列（如 Phylum/Genus）或 Taxon 列。")
        if fid in records:
            _log(f"注释表存在重复特征 ID: {fid}，保留第一条。")
            continue
        records[fid] = full

    tax = pd.DataFrame.from_dict(records, orient="index")[RANKS]
    tax.index.name = "feature_id"
    return tax


def read_metadata(path: str | Path, sep: str | None = None,
                  index_col: int = 0) -> pd.DataFrame:
    """读取样本元数据表，第一列为样本 ID。"""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"元数据表不存在: {path}")
    sep = sep or _infer_sep(path)
    df = pd.read_csv(path, sep=sep, index_col=index_col)
    df.index = df.index.astype(str).str.strip()
    df.columns = [str(c).strip() for c in df.columns]
    for col in df.select_dtypes(include="object").columns:
        df[col] = df[col].astype(str).str.strip().replace({"nan": np.nan, "None": np.nan})
    df.index.name = "sample_id"
    return df


def harmonize(asv: pd.DataFrame, tax: pd.DataFrame | None = None,
              meta: pd.DataFrame | None = None, verbose: bool = True):
    """按特征与样本取交集对齐，返回 (asv, tax, meta)。"""
    asv = asv.copy()
    n_features, n_samples = asv.shape[1], asv.shape[0]

    if tax is not None:
        tax = tax[~tax.index.duplicated(keep="first")].copy()
        common = [f for f in asv.columns if f in tax.index]
        dropped = n_features - len(common)
        if verbose and dropped:
            _log(f"注释表缺失 {dropped}/{n_features} 个特征，已从丰度表剔除。")
        if not common:
            raise ValueError("丰度表与注释表无任何共同特征，请检查特征 ID 格式。")
        asv = asv[common]
        tax = tax.loc[common]

    if meta is not None:
        meta = meta[~meta.index.duplicated(keep="first")].copy()
        common = [s for s in asv.index if s in meta.index]
        dropped = n_samples - len(common)
        if verbose and dropped:
            _log(f"元数据缺失 {dropped}/{n_samples} 个样本，已从丰度表剔除。")
        if not common:
            raise ValueError("丰度表与元数据无任何共同样本，请检查样本 ID 格式。")
        asv = asv.loc[common]
        meta = meta.loc[common]

    before = asv.shape
    asv = asv.loc[asv.sum(axis=1) > 0, asv.sum(axis=0) > 0]
    if verbose and asv.shape != before:
        _log(f"剔除全零样本/特征: {before[0]}×{before[1]} → {asv.shape[0]}×{asv.shape[1]}")

    tax = None if tax is None else tax.loc[[c for c in asv.columns if c in tax.index]]
    meta = None if meta is None else meta.loc[[s for s in asv.index if s in meta.index]]
    if verbose:
        _log(f"对齐完成: {asv.shape[0]} 样本 × {asv.shape[1]} 特征")
    return asv, tax, meta


def relative_abundance(asv: pd.DataFrame) -> pd.DataFrame:
    """按样本归一化为相对丰度（每行总和为 1）。"""
    totals = asv.sum(axis=1).replace(0, np.nan)
    rel = asv.div(totals, axis=0).fillna(0.0)
    return rel


def filter_features(asv: pd.DataFrame, min_count: int = 2,
                    min_prevalence: float = 0.1, verbose: bool = True):
    """按最低计数与流行度过滤特征，返回过滤后的表。"""
    prevalence = (asv >= min_count).mean(axis=0)
    keep = prevalence[prevalence >= min_prevalence].index
    if verbose:
        _log(f"特征过滤 (min_count={min_count}, min_prevalence={min_prevalence}): "
             f"{asv.shape[1]} → {len(keep)}")
    return asv.loc[:, keep]


def collapse_taxa(abund: pd.DataFrame, tax: pd.DataFrame,
                  level: str = "genus") -> pd.DataFrame:
    """按分类层级合并特征丰度（如 ASV → 属），返回样本 × 分类单元表。"""
    if level not in RANKS:
        raise ValueError(f"level 必须是以下之一: {', '.join(RANKS)}")
    labels = tax[level].fillna("Unassigned").replace("", "Unassigned")
    common = [f for f in abund.columns if f in labels.index]
    sub = abund[common].copy()
    sub.columns = labels.loc[common].astype(str).values
    collapsed = sub.T.groupby(level=0, sort=True).sum().T
    collapsed.index.name = "sample_id"
    collapsed.columns.name = level
    return collapsed


def rarefy(asv: pd.DataFrame, depth: int | None = None,
           random_state: int = 42, verbose: bool = True):
    """稀释到统一测序深度，返回 (稀释后的计数表, 实际深度)。"""
    rng = np.random.default_rng(random_state)
    sizes = asv.sum(axis=1)
    if depth is None:
        depth = int(np.percentile(sizes, 5))
    keep = sizes[sizes >= depth].index
    dropped = len(sizes) - len(keep)
    if verbose:
        _log(f"稀释深度={depth}，保留 {len(keep)}/{len(sizes)} 个样本（剔除 {dropped} 个）")
    if len(keep) == 0:
        raise ValueError("没有样本达到指定稀释深度，请降低 depth。")
    out = asv.loc[keep].astype(float).copy()
    for sid in out.index:
        vals = out.loc[sid].to_numpy(dtype=float)
        probs = vals / vals.sum()
        out.loc[sid] = rng.multinomial(depth, probs)
    return out.astype(int), depth


def summary_report(asv: pd.DataFrame, tax: pd.DataFrame | None = None,
                   meta: pd.DataFrame | None = None) -> dict:
    """生成数据概况字典并打印。"""
    sizes = asv.sum(axis=1)
    report = {
        "n_samples": int(asv.shape[0]),
        "n_features": int(asv.shape[1]),
        "min_reads": int(sizes.min()),
        "median_reads": float(sizes.median()),
        "max_reads": int(sizes.max()),
        "n_taxa_annotated": int(tax.shape[0]) if tax is not None else None,
        "n_metadata_samples": int(meta.shape[0]) if meta is not None else None,
    }
    print("=== 数据概况 ===")
    for key, value in report.items():
        print(f"  {key}: {value}")
    if report["min_reads"] < 1000:
        print("  [警告] 存在 reads < 1000 的样本，多样性结果需谨慎解释。")
    return report
