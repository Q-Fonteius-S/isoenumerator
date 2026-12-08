"""枚举结果对照权威数据与手工核对的化学事实。"""

import _bootstrap  # noqa: F401  —— 必须先于 isomer 导入

import unittest

from isomer.enumerate import ALKANE, ALKENE, CYCLOALKANE, enumerate_isomers
from isomer.descriptors import molecular_formula
from isomer.formula import FormulaError

#: 烷烃 CnH(2n+2) 的构造异构体数，取自 OEIS A000602（不含立体异构）
#: https://oeis.org/A000602
OEIS_A000602 = {
    1: 1, 2: 1, 3: 1, 4: 2, 5: 3, 6: 5, 7: 9, 8: 18,
    9: 35, 10: 75, 11: 159, 12: 355,
}

#: CnH(2n) 的分类计数。n=4、n=5 是逐个手写核对过的：
#:
#: C4H8（5 种）：1-丁烯、2-丁烯、2-甲基丙烯、环丁烷、甲基环丙烷
#: C5H10（10 种）：戊烯 5 种（1-戊烯、2-戊烯、2-甲基-1-丁烯、3-甲基-1-丁烯、
#:                2-甲基-2-丁烯）+ 环烷烃 5 种（环戊烷、甲基环丁烷、乙基环丙烷、
#:                1,1-二甲基环丙烷、1,2-二甲基环丙烷）
CNH2N_COUNTS = {
    2: {ALKENE: 1, CYCLOALKANE: 0},
    3: {ALKENE: 1, CYCLOALKANE: 1},
    4: {ALKENE: 3, CYCLOALKANE: 2},
    5: {ALKENE: 5, CYCLOALKANE: 5},
    6: {ALKENE: 13, CYCLOALKANE: 12},
}


class TestAgainstOEIS(unittest.TestCase):
    def test_alkane_counts(self):
        for n, expected in sorted(OEIS_A000602.items()):
            with self.subTest(carbons=n):
                self.assertEqual(len(enumerate_isomers("C{}H{}".format(n, 2 * n + 2))), expected)

    def test_alkane_counts_beyond_reference_range(self):
        """n=13、14 没有写进上面的表，单独跑（较慢，但能覆盖更大的规模）。"""
        for n, expected in ((13, 802), (14, 1858)):
            with self.subTest(carbons=n):
                self.assertEqual(len(enumerate_isomers("C{}H{}".format(n, 2 * n + 2))), expected)


class TestMonoUnsaturated(unittest.TestCase):
    def test_counts_by_kind(self):
        for n, expected in sorted(CNH2N_COUNTS.items()):
            isomer_set = enumerate_isomers("C{}H{}".format(n, 2 * n))
            for kind, count in expected.items():
                with self.subTest(carbons=n, kind=kind):
                    self.assertEqual(len(isomer_set.by_kind(kind)), count)

    def test_total_is_sum_of_kinds(self):
        for n in range(2, 9):
            with self.subTest(carbons=n):
                isomer_set = enumerate_isomers("C{}H{}".format(n, 2 * n))
                self.assertEqual(len(isomer_set), sum(c for _, c in isomer_set.counts()))


class TestInvariants(unittest.TestCase):
    """不管输入什么分子式，结果都必须满足这几条硬性约束。"""

    FORMULAS = [
        "CH4", "C2H6", "C4H10", "C6H14", "C8H18",
        "C2H4", "C4H8", "C6H12", "C8H16",
    ]

    def test_no_duplicate_canonical_forms(self):
        for text in self.FORMULAS:
            with self.subTest(formula=text):
                isomer_set = enumerate_isomers(text)
                forms = [item.canonical_form for item in isomer_set]
                self.assertEqual(len(forms), len(set(forms)))

    def test_every_skeleton_is_valid_and_has_requested_formula(self):
        for text in self.FORMULAS:
            with self.subTest(formula=text):
                isomer_set = enumerate_isomers(text)
                for isomer in isomer_set:
                    isomer.skeleton.validate()
                    self.assertEqual(molecular_formula(isomer.skeleton), text)

    def test_result_order_is_deterministic(self):
        for text in self.FORMULAS:
            with self.subTest(formula=text):
                first = [i.canonical_form for i in enumerate_isomers(text)]
                second = [i.canonical_form for i in enumerate_isomers(text)]
                self.assertEqual(first, second)

    def test_ring_size_matches_kind(self):
        for text in ("C4H8", "C6H12", "C8H16"):
            isomer_set = enumerate_isomers(text)
            for isomer in isomer_set.by_kind(CYCLOALKANE):
                self.assertEqual(isomer.skeleton.find_cycle() is not None, True)
            for isomer in isomer_set.by_kind(ALKENE):
                self.assertIsNone(isomer.skeleton.find_cycle())

    def test_alkene_has_exactly_one_double_bond(self):
        for text in ("C4H8", "C6H12", "C8H16"):
            for isomer in enumerate_isomers(text).by_kind(ALKENE):
                doubled = [b for b in isomer.skeleton.bonds if b[2] == 2]
                self.assertEqual(len(doubled), 1)


class TestLimits(unittest.TestCase):
    def test_rejects_too_many_carbons(self):
        with self.assertRaises(FormulaError):
            enumerate_isomers("C20H42")

    def test_limit_message_explains_why(self):
        # 默认上限 14。这里只检查"碳数超限"这条护栏本身，不真的去枚举 C15H32
        # （那要几十秒），CLI 的 --limit 可以放开，README 里有实测耗时表。
        with self.assertRaises(FormulaError) as caught:
            enumerate_isomers("C15H32")
        self.assertIn("超过上限", str(caught.exception))

    def test_rejects_unsupported_unsaturation(self):
        # C6H8 不饱和度为 3（如苯），超出支持范围（0、1、2）
        with self.assertRaises(FormulaError):
            enumerate_isomers("C6H8")

    def test_rejects_heteroatom(self):
        with self.assertRaises(FormulaError):
            enumerate_isomers("C2H6O")


if __name__ == "__main__":
    unittest.main()
