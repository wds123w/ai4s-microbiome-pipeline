#!/usr/bin/env python3
"""Step 0 (SKILL): QIIME2 .qza / BIOM v2.1 -> clean TSV.

把 QIIME2 的特征表 (.qza 内的 feature-table.biom, HDF5-CSR) 与分类注释表
转换为本 SKILL 的 io_utils.read_feature_table / read_taxonomy 可直接读取的
纯文本格式，并重命名元数据分组列。

输出（默认 data/processed/）：
  asv_table.tsv      行=样本, 列=特征(ASV), 值=原始 reads 计数
  taxonomy.tsv       feature_id + domain..species 七级注释
  metadata.csv       sample_id + group(=body-site) 等协变量
"""
from __future__ import annotations

import argparse
import glob
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

RANKS = ["domain", "phylum", "class", "order", "family", "genus", "species"]
PREFIX = {"k": "domain", "p": "phylum", "c": "class", "o": "order",
          "f": "family", "g": "genus", "s": "species"}


def read_biom_table(biom_path: str | Path) -> pd.DataFrame:
    """读取 BIOM v2.1 HDF5 文件，返回 样本×特征 的计数整数表。"""
    with h5py.File(biom_path, "r") as fh:
        obs_ids = [x.decode() if isinstance(x, bytes) else str(x)
                   for x in fh["observation/ids"][:]]
        sam_ids = [x.decode() if isinstance(x, bytes) else str(x)
                   for x in fh["sample/ids"][:]]
        mat = fh["observation/matrix"]
        data = mat["data"][:]
        indices = mat["indices"][:]
        indptr = mat["indptr"][:]
        shape = tuple(fh.attrs["shape"])  # (n_observations, n_samples)

    n_obs, n_sam = int(shape[0]), int(shape[1])
    # CSR: 行=observation。手工展开成稠密 (n_obs × n_sam)
    dense = np.zeros((n_obs, n_sam), dtype=np.int64)
    for row in range(n_obs):
        start, end = indptr[row], indptr[row + 1]
        dense[row, indices[start:end]] = data[start:end]

    df = pd.DataFrame(dense, index=obs_ids, columns=sam_ids).T  # -> 样本×特征
    df.index.name = "sample_id"
    df.columns.name = "feature_id"
    return df.astype(int)


def parse_taxon_string(value: str) -> dict[str, str]:
    out = {r: "Unassigned" for r in RANKS}
    for part in str(value).split(";"):
        part = part.strip()
        if "__" in part:
            pfx, name = part.split("__", 1)
            rank = PREFIX.get(pfx.strip().lower())
            if rank and name.strip():
                out[rank] = name.strip()
    return out


def read_taxonomy_tsv(path: str | Path) -> pd.DataFrame:
    raw = pd.read_csv(path, sep="\t")
    id_col = raw.columns[0]
    records = {}
    for _, row in raw.iterrows():
        fid = str(row[id_col]).strip()
        records[fid] = parse_taxon_string(row["Taxon"])
    tax = pd.DataFrame.from_dict(records, orient="index")[RANKS]
    tax.index.name = "feature_id"
    return tax


def clean_metadata(path: str | Path, group_col: str = "body-site") -> pd.DataFrame:
    # QIIME2 元数据第 2 行是 #q2:types，需跳过
    meta = pd.read_csv(path, sep="\t", comment="#")
    meta = meta.rename(columns={"sample-id": "sample_id"})
    meta = meta.set_index("sample_id")
    meta.index = meta.index.astype(str).str.strip()
    if group_col in meta.columns:
        meta["group"] = meta[group_col].astype(str).str.strip()
    meta.index.name = "sample_id"
    return meta


def main() -> int:
    ap = argparse.ArgumentParser(description="QIIME2 QZA/BIOM -> clean TSV")
    ap.add_argument("--biom", help="feature-table.biom 路径（默认自动查找 data/raw）")
    ap.add_argument("--tax", help="taxonomy.tsv 路径（默认自动查找）")
    ap.add_argument("--meta", help="sample-metadata.tsv 路径（默认自动查找）")
    ap.add_argument("--out", default="data/processed", help="输出目录")
    args = ap.parse_args()

    root = Path(__file__).resolve().parents[3]  # 项目根: scripts -> skill -> skills -> project

    def locate(given, pattern):
        if given:
            return given
        hits = glob.glob(str(root / "data/raw" / pattern), recursive=True)
        if not hits:
            raise FileNotFoundError(f"未找到 {pattern}，请用参数显式指定")
        return hits[0]

    biom = locate(args.biom, "**/feature-table.biom")
    tax = locate(args.tax, "**/taxonomy.tsv")
    meta = locate(args.meta, "sample-metadata.tsv")
    out = Path(args.out)
    if not out.is_absolute():
        out = root / out
    out.mkdir(parents=True, exist_ok=True)

    print("[0/3] 读取 BIOM 特征表 ...")
    asv = read_biom_table(biom)
    print(f"    方向确认: 行=样本({asv.shape[0]}), 列=特征({asv.shape[1]})  "
          f"reads 合计={int(asv.values.sum())}")

    print("[1/3] 读取分类注释 ...")
    tax_df = read_taxonomy_tsv(tax)
    print(f"    注释特征数={len(tax_df)}")

    print("[2/3] 读取样本元数据 ...")
    meta_df = clean_metadata(meta)
    print(f"    样本数={len(meta_df)}, 分组={meta_df['group'].value_counts().to_dict()}")

    print("[3/3] 写出干净表格 ...")
    asv.to_csv(out / "asv_table.tsv", sep="\t", encoding="utf-8-sig")
    tax_df.to_csv(out / "taxonomy.tsv", sep="\t", encoding="utf-8-sig")
    meta_df.to_csv(out / "metadata.csv", encoding="utf-8-sig")
    print(f"完成 -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
