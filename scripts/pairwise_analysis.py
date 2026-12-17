#!/usr/bin/env python3
"""两组差异丰度补充分析（gut vs tongue），复现论文中的标志物比较图。"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SK = ROOT / "skills/microbiome-ai4s/scripts"
sys.path.insert(0, str(SK))
from differential import differential_abundance, taxonomy_enrichment  # noqa: E402
import plots  # noqa: E402

res = ROOT / "results"
web = ROOT / "web/data"

rel = pd.read_csv(res / "relative_abundance.tsv", sep="\t", encoding="utf-8-sig", index_col=0)
meta = pd.read_csv(res / "metadata_aligned.csv", encoding="utf-8-sig", index_col=0)
tax = pd.read_csv(res / "taxonomy_aligned.tsv", sep="\t", encoding="utf-8-sig", index_col=0)

diff = differential_abundance(rel, meta, "group", "gut", "tongue")
diff.to_csv(res / "differential_gut_vs_tongue.tsv", sep="\t", encoding="utf-8-sig", index=False)

# 火山图 + 差异条形图（带属名）
plots.plot_volcano(diff, res / "volcano_gut_vs_tongue.png", q_col="qvalue")
plots.plot_differential_bar(diff, tax, "genus", output=res / "diff_bar_gut_vs_tongue.png")

sig = diff.loc[diff["significant"], "feature"].tolist()
enrich = taxonomy_enrichment(sig, diff["feature"].tolist(), tax, level="genus")
enrich.to_csv(res / "enrichment_gut_vs_tongue.tsv", sep="\t", encoding="utf-8-sig", index=False)

# 附加属名到差异表供网页使用
diff["genus"] = [str(tax.loc[f, "genus"]) if f in tax.index else "Unassigned"
                 for f in diff["feature"]]
webdata = {
    "comparison": "gut vs tongue",
    "n_sig": int(diff["significant"].sum()),
    "n_tested": int(len(diff)),
    "top": json.loads(diff.head(25).to_json(orient="records", force_ascii=False)),
    "enrichment": json.loads(enrich.head(10).to_json(orient="records", force_ascii=False)),
}
(web / "differential.json").write_text(
    json.dumps(webdata, ensure_ascii=False, indent=1, allow_nan=False), encoding="utf-8")

print(f"差异分析: {webdata['n_sig']}/{webdata['n_tested']} 个 ASV 显著 (q<0.05 且 |log2FC|>1)")
print("Top5:", diff.head(5)[["feature", "genus", "log2FC", "qvalue"]].to_string(index=False))
