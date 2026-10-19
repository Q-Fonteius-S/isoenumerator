"""让 tests 能直接 ``import isomer``：把 ``src`` 加入模块搜索路径。

每个测试模块的第一行都 ``import _bootstrap``，这样无论用
``py run_tests.py`` 还是 ``py -m unittest discover -s tests`` 都能跑。
"""

import os
import sys

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_SRC = os.path.join(_ROOT, "src")

if _SRC not in sys.path:
    sys.path.insert(0, _SRC)

ROOT = _ROOT
