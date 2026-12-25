"""命令行接口的端到端测试。

这里不 subprocess 起子进程，而是直接调 :func:`isomer.cli.main` 并用
``redirect_stdout`` 捕获输出——同样的覆盖，但快一个数量级，也更容易断言。
"""

import _bootstrap  # noqa: F401  —— 必须先于 isomer 导入

import io
import json
import os
import shutil
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout

from isomer.cli import display_width, main, pad


def run_cli(argv):
    """执行 ``main(argv)``，返回 ``(退出码, stdout, stderr)``。"""
    out, err = io.StringIO(), io.StringIO()
    with redirect_stdout(out), redirect_stderr(err):
        code = main(argv)
    return code, out.getvalue(), err.getvalue()


class TestDisplayWidth(unittest.TestCase):
    def test_cjk_counts_as_two_columns(self):
        self.assertEqual(display_width("烷烃"), 4)
        self.assertEqual(display_width("CCCC"), 4)
        self.assertEqual(display_width("烷烃C4"), 6)

    def test_pad_aligns_mixed_text(self):
        self.assertEqual(pad("ab", 5), "ab   ")
        self.assertEqual(pad("烷烃", 6), "烷烃  ")
        self.assertEqual(display_width(pad("烷烃", 6)), 6)

    def test_pad_never_truncates(self):
        self.assertEqual(pad("abcdef", 2), "abcdef")


class TestListCommand(unittest.TestCase):
    def test_table_for_pentane(self):
        code, out, err = run_cli(["list", "C5H12"])
        self.assertEqual(code, 0)
        self.assertEqual(err, "")
        self.assertIn("共 3 个构造异构体", out)
        self.assertIn("CCCCC", out)          # 正戊烷
        self.assertIn("CC(C)C", out)         # 异戊烷
        self.assertIn("C(C)(C)C", out)       # 新戊烷

    def test_table_lines_have_no_trailing_space(self):
        _, out, _ = run_cli(["list", "C6H14"])
        for line in out.splitlines():
            self.assertEqual(line, line.rstrip(), "行尾有多余空格：{!r}".format(line))

    def test_kind_filter(self):
        code, out, _ = run_cli(["list", "C4H8", "--kind", "cycloalkane"])
        self.assertEqual(code, 0)
        # 标题要同时给出"分子式总共多少"和"筛选出多少"，只报后者会误导
        self.assertIn("共 5 个构造异构体", out)
        self.assertIn("其中环烷烃（一个环、全单键） 2 个", out)

        _, out, _ = run_cli(["list", "C4H8", "--kind", "alkene"])
        self.assertIn("其中单烯烃（一个 C=C、无环） 3 个", out)

    def test_no_match_is_not_an_error(self):
        """C2H4 无法成环（环至少 3 个碳），应当友好提示而不是崩溃。"""
        code, out, err = run_cli(["list", "C2H4", "--kind", "cycloalkane"])
        self.assertEqual(code, 0)
        self.assertEqual(err, "")
        self.assertIn("没有符合条件的异构体", out)

    def test_truncation_reports_true_total(self):
        code, out, _ = run_cli(["list", "C8H18", "--max-render", "3"])
        self.assertEqual(code, 0)
        self.assertIn("共 18 个构造异构体", out)
        self.assertIn("仅显示前 3 个", out)
        # 标题行 + 表头 + 分隔线 + 3 行数据 + 截断提示 = 7 行
        body = [line for line in out.splitlines() if line.strip()]
        self.assertEqual(len(body), 7)

    def test_json_output(self):
        code, out, _ = run_cli(["list", "C5H12", "--json"])
        self.assertEqual(code, 0)
        payload = json.loads(out)
        self.assertEqual(payload["formula"], "C5H12")
        self.assertEqual(len(payload["isomers"]), 3)
        first = payload["isomers"][0]
        for key in ("index", "kind", "smiles", "canonical", "longest_chain",
                    "carbon_types", "hydrogens"):
            self.assertIn(key, first)
        self.assertEqual([item["index"] for item in payload["isomers"]], [1, 2, 3])

    def test_json_respects_kind_filter(self):
        _, out, _ = run_cli(["list", "C4H8", "--kind", "alkene", "--json"])
        payload = json.loads(out)
        self.assertEqual(len(payload["isomers"]), 3)
        self.assertTrue(all(item["kind"] == "alkene" for item in payload["isomers"]))


class TestCountCommand(unittest.TestCase):
    def test_count_hexane(self):
        code, out, err = run_cli(["count", "C6H14"])
        self.assertEqual(code, 0)
        self.assertEqual(err, "")
        self.assertIn("不饱和度 = 0", out)
        self.assertIn("烷烃", out)
        self.assertIn("合计", out)

    def test_count_c4h8_splits_into_two_families(self):
        code, out, _ = run_cli(["count", "C4H8"])
        self.assertEqual(code, 0)
        self.assertIn("不饱和度 = 1", out)
        self.assertIn("单烯烃", out)
        self.assertIn("环烷烃", out)
        self.assertIn("规范形去重后唯一值 = 5", out)


class TestSvgCommand(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="isomer-cli-test-")

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_stdout_emits_svg(self):
        code, out, _ = run_cli(["svg", "C4H10"])
        self.assertEqual(code, 0)
        self.assertEqual(out.count("<svg"), 2)
        self.assertIn("--- #1", out)

    def test_out_dir_writes_one_file_per_isomer(self):
        target = os.path.join(self.tmp, "nested", "svg")
        code, out, _ = run_cli(["svg", "C5H12", "--out", target])
        self.assertEqual(code, 0)
        self.assertIn("已写出 3 个 SVG", out)
        files = sorted(os.listdir(target))
        self.assertEqual(len(files), 3)
        self.assertTrue(all(name.endswith(".svg") for name in files))
        with open(os.path.join(target, files[0]), encoding="utf-8") as handle:
            self.assertIn("<svg", handle.read())

    def test_gallery_writes_html(self):
        path = os.path.join(self.tmp, "gallery.html")
        code, out, _ = run_cli(["svg", "C6H14", "--gallery", path])
        self.assertEqual(code, 0)
        self.assertIn("已写出画廊", out)
        with open(path, encoding="utf-8") as handle:
            html = handle.read()
        self.assertIn("<!DOCTYPE html>", html)
        self.assertEqual(html.count("<figure>"), 5)

    def test_show_hydrogens_adds_atom_labels(self):
        _, skeletal, _ = run_cli(["svg", "C4H10"])
        _, labeled, _ = run_cli(["svg", "C4H10", "--show-hydrogens"])
        self.assertNotIn("<text", skeletal)
        self.assertNotIn("<circle", skeletal)
        self.assertIn("<text", labeled)
        self.assertIn("<circle", labeled)

    def test_show_rs_adds_rs_labels(self):
        _, plain, _ = run_cli(["svg", "C7H16"])
        _, labeled, _ = run_cli(["svg", "C7H16", "--show-rs"])
        self.assertNotIn(">R</text>", plain)
        self.assertNotIn(">S</text>", plain)
        self.assertTrue((">R</text>" in labeled) or (">S</text>" in labeled))

    def test_show_ze_adds_ze_labels(self):
        _, plain, _ = run_cli(["svg", "C5H10", "--kind", "alkene"])
        _, labeled, _ = run_cli(["svg", "C5H10", "--kind", "alkene", "--show-ze"])
        self.assertNotIn(">Z</text>", plain)
        self.assertNotIn(">E</text>", plain)
        self.assertTrue((">Z</text>" in labeled) or (">E</text>" in labeled))

    def test_list_table_shows_stereoisomer_counts(self):
        code, out, _ = run_cli(["list", "C7H16"])
        self.assertEqual(code, 0)
        self.assertIn("立体", out)

    def test_nothing_to_render_exits_one(self):
        code, out, _ = run_cli(["svg", "C2H4", "--kind", "cycloalkane"])
        self.assertEqual(code, 1)
        self.assertIn("没有可渲染的异构体", out)


class TestBenchCommand(unittest.TestCase):
    def test_small_range(self):
        code, out, err = run_cli(["bench", "--start", "1", "--max", "4"])
        self.assertEqual(code, 0)
        self.assertEqual(err, "")
        self.assertIn("碳数", out)
        for label in ("C1", "C2", "C3", "C4"):
            self.assertIn(label, out)
        rows = [line for line in out.splitlines() if line.startswith("C")]
        self.assertEqual(len(rows), 4)


class TestErrorPaths(unittest.TestCase):
    """非法输入必须给出解释并以退出码 2 结束，而不是抛栈。"""

    CASES = {
        "H2O": "暂不支持元素 O",
        "C6H8": "不饱和度为 3",
        "CH2": "既无法成环也无法形成碳碳双键",
        "C6H13": "氢原子数不合法",
        "banana": "不是合法的元素符号",
        "": "不能为空",
    }

    def test_bad_formula_exits_two_with_explanation(self):
        for text, fragment in self.CASES.items():
            with self.subTest(formula=text):
                code, out, err = run_cli(["list", text])
                self.assertEqual(code, 2)
                self.assertEqual(out, "")
                self.assertIn("输入有误", err)
                self.assertIn(fragment, err)

    def test_error_path_is_shared_by_all_subcommands(self):
        for argv in (["count", "C6H8"], ["svg", "C6H8"]):
            with self.subTest(argv=argv):
                code, _, err = run_cli(argv)
                self.assertEqual(code, 2)
                self.assertIn("不饱和度为 3", err)

    def test_carbon_limit_explains_itself(self):
        code, _, err = run_cli(["list", "C20H42"])
        self.assertEqual(code, 2)
        self.assertIn("超过上限", err)

    def test_limit_can_be_lowered(self):
        code, _, err = run_cli(["list", "C6H14", "--limit", "5"])
        self.assertEqual(code, 2)
        self.assertIn("超过上限 5", err)

    def test_missing_positional_argument_is_argparse_error(self):
        with self.assertRaises(SystemExit) as caught:
            run_cli(["list"])
        self.assertEqual(caught.exception.code, 2)

    def test_out_of_range_numbers_are_argparse_errors(self):
        for argv in (["list", "C6H14", "--max-render", "-2"],
                     ["serve", "--port", "99999"]):
            with self.subTest(argv=argv):
                with self.assertRaises(SystemExit) as caught:
                    run_cli(argv)
                self.assertEqual(caught.exception.code, 2)

    def test_unknown_kind_is_argparse_error(self):
        with self.assertRaises(SystemExit):
            run_cli(["list", "C5H12", "--kind", "not-a-kind"])


class TestNoCommand(unittest.TestCase):
    def test_bare_invocation_prints_help(self):
        code, out, err = run_cli([])
        self.assertEqual(code, 0)
        self.assertEqual(err, "")
        self.assertIn("usage", out)
        for name in ("list", "count", "svg", "serve", "bench"):
            self.assertIn(name, out)


if __name__ == "__main__":
    unittest.main()
