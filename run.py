
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))

from isomer.cli import main  # noqa: E402  （必须在 sys.path 修改之后导入）

if __name__ == "__main__":
    sys.exit(main())
