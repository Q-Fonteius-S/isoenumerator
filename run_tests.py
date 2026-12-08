"""一键跑全部测试。

用法::

    py run_tests.py                 # 跑 tests/ 下所有 test_*.py
    py run_tests.py test_formula    # 只跑指定模块（可写多个）
    py run_tests.py -q              # 精简输出

.. note::
   和 ``run.py`` 一样，这个文件**不要加 shebang 行**：Windows 的 ``py``
   启动器会去解析首行的 ``#!``，``#!/usr/bin/env python`` 在 Windows 上
   找不到解释器，会让命令以退出码 49 静默失败。
"""

import os
import sys
import unittest

ROOT = os.path.dirname(os.path.abspath(__file__))
TESTS = os.path.join(ROOT, "tests")

for path in (TESTS, os.path.join(ROOT, "src")):
    if path not in sys.path:
        sys.path.insert(0, path)

# Windows 控制台默认代码页常是 GBK，中文摘要会变成一堆问号，先切到 UTF-8。
for _stream in (sys.stdout, sys.stderr):
    _reconfigure = getattr(_stream, "reconfigure", None)
    if _reconfigure is not None:
        try:
            _reconfigure(encoding="utf-8")
        except (ValueError, OSError):
            pass


def build_suite(names):
    loader = unittest.TestLoader()
    if not names:
        return loader.discover(TESTS, pattern="test_*.py", top_level_dir=TESTS)
    suite = unittest.TestSuite()
    for name in names:
        module = name if name.startswith("test_") else "test_" + name
        suite.addTests(loader.loadTestsFromName(module))
    return suite


def main(argv):
    verbosity = 1
    names = []
    for arg in argv:
        if arg in ("-q", "--quiet"):
            verbosity = 0
        elif arg in ("-v", "--verbose"):
            verbosity = 2
        elif arg in ("-h", "--help"):
            print(__doc__)
            return 0
        else:
            names.append(arg)

    result = unittest.TextTestRunner(verbosity=verbosity).run(build_suite(names))
    print("\n运行 {} 个用例，失败 {}，错误 {}，跳过 {}".format(
        result.testsRun, len(result.failures), len(result.errors), len(result.skipped)))
    return 0 if result.wasSuccessful() else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
