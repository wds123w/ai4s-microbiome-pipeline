#!/usr/bin/env python3
"""把分析结果汇总为交互网页读取的 JSON（SKILL Step 6 的网页数据导出）。"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


def read_tsv(p: Path) -> pd.DataFrame:
    return pd.read_csv(p, sep="\t", encoding="utf-8-sig", index_col=0)


def _log_hyper(n: float, c: float, m: int) -> float:
    """log( C(n-c, m) / C(n, m) )，用 gammaln 稳定计算。"""
    from scipy.special import gammaln
    if n - c < m:
        return -np.inf
    return float(gammaln(n - c + 1) - gammaln(n - c - m + 1) -
                 gammaln(n + 1) + gammaln(n - m + 1))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default="results")
    ap.add_argument("--web-data", default="web/data")
    ap.add_argument("--group", default="group")
    args = ap.parse_args()
    root = Path(__file__).resolve().parents[3]
    res = Path(args.results)
    if not res.is_absolute():
        res = root / res
    web = Path(args.web_data)
    if not web.is_absolute():
        web = root / web
    web.mkdir(parents=True, exist_ok=True)

    def load_json(name, default=None):
        p = res / name
        return json.loads(p.read_text(encoding="utf-8")) if p.exists() else default

    summary = load_json("data_summary.json", {})
    beta = load_json("beta_tests.json", {})
    alpha = load_json("alpha_tests.json", {})
    manifest = load_json("manifest.json", {})

    out = {
        "summary": summary,
        "beta_tests": beta,
        "alpha_tests": alpha,
        "manifest": {
            "generated_at": manifest.get("generated_at"),
            "python": manifest.get("python"),
            "versions": {k: manifest.get(k) for k in ("numpy", "pandas", "scipy", "matplotlib")},
            "arguments": manifest.get("arguments", {}),
        },
    }

    # 组成数据（属水平）：堆叠图 + 热图
    for f, key in (("composition_phylum.tsv", "phylum"),
                   ("composition_genus.tsv", "genus")):
        p = res / f
        if p.exists():
            comp = read_tsv(p)
            meta = pd.read_csv(res / "metadata_aligned.csv", encoding="utf-8-sig", index_col=0)
            if key == "genus":
                mean_by = comp.groupby(meta.loc[comp.index, args.group]).mean()
                out["genus_by_group"] = {
                    "groups": [str(x) for x in mean_by.index],
                    "taxa": [str(x) for x in mean_by.columns[-15:]],
                    "values": mean_by.iloc[:, -15:].round(5).values.tolist(),
                }
            top = comp.mean(axis=0).nlargest(10).index
            out[f"stacked_{key}"] = {
                "samples": [str(x) for x in comp.index],
                "groups": [str(x) for x in meta.loc[comp.index, args.group]],
                "taxa": [str(x) for x in top],
                "values": comp[top].round(5).values.tolist(),
            }

    # Alpha 多样性
    p = res / "alpha_diversity.tsv"
    if p.exists():
        a = read_tsv(p)
        meta = pd.read_csv(res / "metadata_aligned.csv", encoding="utf-8-sig", index_col=0)
        out["alpha"] = {
            "samples": [str(x) for x in a.index],
            "groups": [str(x) for x in meta.loc[a.index, args.group]],
            "metrics": {c: [round(float(x), 4) for x in a[c]] for c in
                        ("Shannon", "Chao1", "Observed", "Simpson", "Pielou") if c in a},
        }

    # PCoA 坐标 + 解释率
    p = res / "pcoa_coordinates.tsv"
    if p.exists():
        c = read_tsv(p)
        meta = pd.read_csv(res / "metadata_aligned.csv", encoding="utf-8-sig", index_col=0)
        var = (res / "pcoa_variance_explained.txt").read_text(encoding="utf-8")
        pct = [float(line.split(":")[1].strip().rstrip("%"))
               for line in var.strip().splitlines() if ":" in line]
        cols = [x for x in c.columns if str(x).lower().startswith("pcoa")][:3]
        out["pcoa"] = {
            "samples": [str(x) for x in c.index],
            "groups": [str(x) for x in meta.loc[c.index, args.group]],
            "coords": [[round(float(c.loc[s, col]), 4) for col in cols] for s in c.index],
            "axes": [str(x) for x in cols],
            "variance": pct,
        }

    # 差异丰度表（两组：pvalue/qvalue）
    p = res / "differential_abundance.tsv"
    if p.exists():
        d = pd.read_csv(p, sep="\t", encoding="utf-8-sig")
        if {"feature", "log2FC", "pvalue", "qvalue"}.issubset(d.columns):
            d = d.sort_values("qvalue").head(20)
            out["differential"] = {
                "feature": [str(x) for x in d["feature"]],
                "log2FC": [round(float(x), 3) for x in d["log2FC"]],
                "p": [float(x) for x in d["pvalue"]],
                "q": [float(x) for x in d["qvalue"]],
                "significant": [bool(x) for x in d["significant"]] if "significant" in d else [],
            }

    # 多组 Kruskal-Wallis 候选（含属名注释）
    p = res / "group_screening.tsv"
    if p.exists():
        d = pd.read_csv(p, sep="\t", encoding="utf-8-sig")
        if {"feature", "pvalue", "qvalue"}.issubset(d.columns):
            tax_path = res / "taxonomy_aligned.tsv"
            if tax_path.exists():
                tax = pd.read_csv(tax_path, sep="\t", encoding="utf-8-sig", index_col=0)
                d["genus"] = [str(tax.loc[f, "genus"]) if f in tax.index else "Unassigned"
                              for f in d["feature"]]
                d["phylum"] = [str(tax.loc[f, "phylum"]) if f in tax.index else "Unassigned"
                               for f in d["feature"]]
            d = d.sort_values("pvalue").head(15)
            out["group_screening"] = json.loads(d.to_json(orient="records", force_ascii=False))

    # 稀释曲线数据（从对齐计数表按组计算期望 OTU 数）
    p = res / "asv_aligned.tsv"
    if p.exists():
        asv = read_tsv(p)
        sizes = asv.sum(axis=1)
        max_depth = int(sizes.min())
        depths = np.unique(np.linspace(1, max(1, max_depth), 12).astype(int))
        meta = pd.read_csv(res / "metadata_aligned.csv", encoding="utf-8-sig", index_col=0)
        labels = meta.loc[asv.index, args.group].astype(str)
        rows = []
        for depth in depths:
            row = {"depth": int(depth)}
            for group in sorted(labels.unique()):
                sub = asv.loc[labels[labels == group].index].to_numpy(float)
                obs = []
                for counts in sub:
                    n = counts.sum()
                    if n <= 0:
                        obs.append(0.0)
                        continue
                    c = counts[counts > 0]
                    m = min(depth, int(n))
                    # 期望观察到的特征数 = Σ[1 - C(n-ci, m)/C(n, m)]
                    expected = np.sum(1 - np.exp(
                        np.array([_log_hyper(n, ci, m) for ci in c])))
                    obs.append(expected)
                row[group] = round(float(np.mean(obs)), 2)
            rows.append(row)
        out["rarefaction"] = rows

    target = web / "analysis.json"
    target.write_text(json.dumps(out, ensure_ascii=False, indent=1, allow_nan=False),
                      encoding="utf-8")
    print(f"网页数据已导出: {target} ({target.stat().st_size} bytes)")
    print("包含字段:", list(out.keys()))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
