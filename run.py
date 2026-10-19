"""仓库根目录的入口脚本，免去配置 PYTHONPATH。

包本身放在 ``src/isomer/``（符合大作业建议的目录结构），这个脚本只做一件事：
把 ``src`` 加进模块搜索路径，然后转交给 :func:`isomer.cli.main`。

    py run.py list C6H14
    py run.py svg C6H12 --gallery examples/gallery.html
    py run.py serve

等价于在 ``src`` 目录下执行 ``py -m isomer ...``。

.. note::
   这个文件**不要加 shebang 行**。Windows 的 ``py`` 启动器会解析首行的
   ``#!``，``#!/usr/bin/env python`` 在 Windows 上找不到解释器，
   会让 ``py run.py`` 直接以退出码 49 失败且不打印任何信息。
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))

from isomer.cli import main  # noqa: E402  （必须在 sys.path 修改之后导入）

if __name__ == "__main__":
    sys.exit(main())
