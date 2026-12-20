"""从当前检出目录启动 BP-FEM 本地管理工具，无需安装。"""
from pathlib import Path
import sys


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
    from workspace.manage import main

    sys.exit(main())
