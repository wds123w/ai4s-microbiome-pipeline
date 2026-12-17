#!/usr/bin/env python3
"""检查微生物分析所需依赖，输出可执行的安装提示。"""
from __future__ import annotations

import importlib
import platform
import sys
from pathlib import Path

REQUIRED = {
    "numpy": "numpy>=1.24",
    "pandas": "pandas>=2.0",
    "scipy": "scipy>=1.10",
    "matplotlib": "matplotlib>=3.7",
}
OPTIONAL = {
    "skbio": "scikit-bio>=0.14 (UniFrac / Faith PD)",
    "statsmodels": "statsmodels>=0.14 (高级统计模型)",
}


def check() -> bool:
    print("Python:", sys.version.split()[0])
    print("解释器:", sys.executable)
    print("平台:", platform.platform())
    print("\n必需依赖:")
    missing = []
    for module, spec in REQUIRED.items():
        try:
            mod = importlib.import_module(module)
            print(f"  [OK]      {module} {getattr(mod, '__version__', '?')}")
        except ImportError:
            print(f"  [MISSING] {module}")
            missing.append(spec)
    print("\n可选依赖:")
    for module, spec in OPTIONAL.items():
        try:
            mod = importlib.import_module(module)
            print(f"  [OK]      {module} {getattr(mod, '__version__', '?')}")
        except ImportError:
            print(f"  [SKIP]    {module}  ({spec})")

    if missing:
        print("\n缺少必需依赖。请执行：")
        print("  python -m pip install " + " ".join(missing))
        print("\n或使用技能目录中的依赖清单：")
        req = Path(__file__).resolve().parent.parent / "requirements.txt"
        print(f"  python -m pip install -r \"{req}\"")
        return False
    print("\nREADY：核心依赖齐全。")
    return True


if __name__ == "__main__":
    sys.exit(0 if check() else 1)
