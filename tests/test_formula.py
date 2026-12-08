"""分子式解析：正常输入、边界输入、异常输入。"""

import _bootstrap  # noqa: F401  —— 必须先于 isomer 导入

import unittest

from isomer.formula import Formula, FormulaError, parse


class TestParseValid(unittest.TestCase):
    def test_basic(self):
        formula = parse("C6H14")
        self.assertEqual((formula.carbons, formula.hydrogens), (6, 14))
        self.assertEqual(formula.unsaturation, 0)
        self.assertEqual(str(formula), "C6H14")

    def test_implicit_counts(self):
        self.assertEqual((parse("CH4").carbons, parse("CH4").hydrogens), (1, 4))
        self.assertEqual(parse("C2H4").unsaturation, 1)

    def test_surrounding_whitespace_is_tolerated(self):
        self.assertEqual(parse("  C6H12  "), Formula(6, 12))

    def test_repeated_element_tokens_are_summed(self):
        # 不是规范写法，但按"逐段解析"的规则应得到 C2H6
        self.assertEqual(parse("CH3CH3"), Formula(2, 6))

    def test_unsaturation_values(self):
        self.assertEqual(parse("C6H14").unsaturation, 0)
        self.assertEqual(parse("C6H12").unsaturation, 1)
        self.assertEqual(parse("C6H10").unsaturation, 2)
        self.assertEqual(parse("C2H2").unsaturation, 2)


class TestParseInvalid(unittest.TestCase):
    """每一条都要给出**说明原因**的错误信息，而不是笼统的"格式错误"。"""

    CASES = {
        "": "不能为空",
        "   ": "不能为空",
        "H2O": "暂不支持元素 O",
        "C2H6O": "暂不支持元素 O",
        "C6H8": "不饱和度为 3",
        "C6H6": "不饱和度为 4",
        "CH2": "既无法成环也无法形成碳碳双键",
        "H4": "没有碳原子",
        "C6": "没有氢原子",
        "C6H15": "氢原子过多",
        "C6H13": "氢原子数不合法",
        "C6H14x": "不是合法的元素符号",
        "6C": "不是合法的元素符号",
        "c6h14": "不是合法的元素符号",
    }

    def test_rejected_with_explanation(self):
        for text, fragment in self.CASES.items():
            with self.subTest(formula=text):
                with self.assertRaises(FormulaError) as caught:
                    parse(text)
                self.assertIn(fragment, str(caught.exception))

    def test_none_is_rejected(self):
        with self.assertRaises(FormulaError):
            parse(None)

    def test_too_many_hydrogens_message_reports_the_right_numbers(self):
        """消息里的两个数字必须分别是碳数和该碳数的氢上限。

        曾经写反过一次（C6H16 报成"16 个碳最多只能结合 14 个氢"），
        上面的片段断言抓不到这种错，所以单独盯着数字。
        """
        with self.assertRaises(FormulaError) as caught:
            parse("C6H16")
        self.assertIn("6 个碳最多只能结合 14 个氢", str(caught.exception))

    def test_error_is_a_value_error(self):
        # 方便调用方用 except ValueError 一把抓住
        self.assertTrue(issubclass(FormulaError, ValueError))


if __name__ == "__main__":
    unittest.main()
