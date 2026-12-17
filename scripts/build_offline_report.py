"""把在线交互报告打包成完全自包含的离线 HTML（图片/CSS 全部 base64 内嵌）。"""
from pathlib import Path
import base64
import re

root = Path(__file__).resolve().parents[1]
html = (root / "docs" / "index.html").read_text(encoding="utf-8")
css = (root / "docs" / "assets" / "css" / "style.css").read_text(encoding="utf-8")


def b64_image(name: str) -> str:
    data = (root / "docs" / "assets" / "figures" / name).read_bytes()
    return "data:image/png;base64," + base64.b64encode(data).decode("ascii")


# 1) 内联 CSS
html = html.replace(
    '<link rel="stylesheet" href="assets/css/style.css">',
    "<style>\n" + css + "\n</style>",
)

# 2) 去掉依赖网络的脚本
html = re.sub(r"\s*<script src=\"https://cdn\.plot\.ly[^\"]*\"[^>]*></script>", "", html)
html = re.sub(r"\s*<script src=\"assets/js/main\.js\"></script>", "", html)

# 3) 6 个交互图容器 -> 内嵌静态 PNG
mapping = {
    "plot-pcoa": "pcoa.png",
    "plot-alpha": "alpha_diversity.png",
    "plot-composition": "stacked_phylum.png",
    "plot-heatmap": "heatmap.png",
    "plot-rarefaction": "rarefaction.png",
    "plot-volcano": "volcano_gut_vs_tongue.png",
}
for pid, fname in mapping.items():
    needle = f'<div id="{pid}" class="plot"></div>'
    image = (
        '<figure class="offline-fig">'
        f'<img src="{b64_image(fname)}" alt="{fname}" />'
        "</figure>"
    )
    if needle not in html:
        raise SystemExit(f"未找到图表容器: {needle}")
    html = html.replace(needle, image)

# 4) 静态图链接改为锚点，避免离线失效
html = re.sub(r'href="assets/figures/[^\"]+"', 'href="#"', html)

# 5) 离线图片样式 + 顶部提示
extra_css = """
<style>
.offline-fig{margin:20px 0;text-align:center}
.offline-fig img{max-width:100%;width:min(900px,100%);border:1px solid #e3e8ef;border-radius:10px;box-shadow:0 4px 20px rgba(0,0,0,.06)}
.offline-banner{background:#eef6ff;border:1px solid #cfe3ff;color:#1d4ed8;padding:12px 20px;font-size:14px;text-align:center}
</style>
"""
html = html.replace("</head>", extra_css + "</head>")
html = html.replace(
    "<body>",
    '<body><div class="offline-banner">离线版报告 · 所有图表已内嵌，无需联网即可查看（交互悬停功能不可用，图表为静态高清图）</div>',
    1,
)

out = root / "分析报告_离线版.html"
out.write_text(html, encoding="utf-8")
print(f"OK -> {out}  ({out.stat().st_size} bytes)")
