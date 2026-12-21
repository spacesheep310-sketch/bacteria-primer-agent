"""从内部记录读取一次操作，后台运行四个通用工具之一。"""
import sys
from pathlib import Path
from engine import execute

if __name__ == "__main__":
    raise SystemExit(execute(Path(sys.argv[1]), sys.argv[2]))
