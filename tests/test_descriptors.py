"""化学描述符：用能叫出名字、可手工核对的分子做定点检查。"""

import _bootstrap  # noqa: F401  —— 必须先于 isomer 导入

import unittest

from isomer.descriptors import (
    branch_points,
    carbon_types,
    describe,
    double_bond,
    hydrogens,
    is_terminal_double_bond,
    longest_chain,
    molecular_formula,
    ring_size,
)
from isomer.smiles import parse_smiles


class TestStraightChain(unittest.TestCase):
    def setUp(self):
        self.skeleton = parse_smiles("CCCCCC")  # 正己烷

    def test_longest_chain(self):
        self.assertEqual(len(longest_chain(self.skeleton)), 6)

    def test_no_branch(self):
        self.assertEqual(branch_points(self.skeleton), [])

    def test_carbon_types(self):
        self.assertEqual(carbon_types(self.skeleton), {0: 0, 1: 2, 2: 4, 3: 0, 4: 0})

    def test_hydrogens(self):
        self.assertEqual(hydrogens(self.skeleton), [3, 2, 2, 2, 2, 3])

    def test_formula(self):
        self.assertEqual(molecular_formula(self.skeleton), "C6H14")

    def test_no_ring_no_double_bond(self):
        self.assertEqual(ring_size(self.skeleton), 0)
        self.assertIsNone(double_bond(self.skeleton))


class TestBranched(unittest.TestCase):
    def test_22_dimethylbutane(self):
        skeleton = parse_smiles("CC(C)(C)CC")
        self.assertEqual(len(longest_chain(skeleton)), 4)  # 母链是丁烷
        self.assertEqual(len(branch_points(skeleton)), 1)
        self.assertEqual(carbon_types(skeleton), {0: 0, 1: 4, 2: 1, 3: 0, 4: 1})

    def test_neopentane_is_the_most_compact_c5(self):
        skeleton = parse_smiles("CC(C)(C)C")
        self.assertEqual(len(longest_chain(skeleton)), 3)
        self.assertEqual(carbon_types(skeleton)[4], 1)


class TestRings(unittest.TestCase):
    def test_cyclohexane(self):
        skeleton = parse_smiles("C1CCCCC1")
        self.assertEqual(ring_size(skeleton), 6)
        self.assertEqual(len(longest_chain(skeleton)), 6)
        self.assertEqual(carbon_types(skeleton)[2], 6)  # 全是仲碳

    def test_methylcyclopropane(self):
        skeleton = parse_smiles("C1CC1C")
        self.assertEqual(ring_size(skeleton), 3)
        # 最长简单路径：甲基 → 环上三个碳，共 4 个
        self.assertEqual(len(longest_chain(skeleton)), 4)
        self.assertEqual(len(branch_points(skeleton)), 1)
        self.assertEqual(carbon_types(skeleton), {0: 0, 1: 1, 2: 2, 3: 1, 4: 0})

    def test_longest_chain_needs_backtracking_not_two_bfs(self):
        """含环时"两次 BFS 求直径"给出的是最长**最短**路径，会算错。

        甲基环丙烷的最长简单路径有 4 个碳，但从任一顶点出发的 BFS 最远点
        只有 2~3 步。这条测试就是钉住 :func:`longest_chain` 走的是回溯穷举
        而不是 BFS 直径。
        """
        skeleton = parse_smiles("C1CC1C")
        self.assertGreater(len(longest_chain(skeleton)), 3)


class TestDoubleBonds(unittest.TestCase):
    def test_terminal(self):
        skeleton = parse_smiles("CCC=C")  # 1-丁烯
        self.assertIsNotNone(double_bond(skeleton))
        self.assertTrue(is_terminal_double_bond(skeleton))

    def test_internal(self):
        skeleton = parse_smiles("CC=CC")  # 2-丁烯
        self.assertFalse(is_terminal_double_bond(skeleton))

    def test_isobutylene(self):
        skeleton = parse_smiles("C=C(C)C")  # 2-甲基丙烯
        self.assertTrue(is_terminal_double_bond(skeleton))
        self.assertEqual(carbon_types(skeleton)[3], 1)


class TestMethane(unittest.TestCase):
    """n=1 是最容易出问题的边界：没有键、没有链、度数全为 0。"""

    def setUp(self):
        self.skeleton = parse_smiles("C")

    def test_single_carbon(self):
        self.assertEqual(self.skeleton.n, 1)
        self.assertEqual(len(longest_chain(self.skeleton)), 1)
        self.assertEqual(hydrogens(self.skeleton), [4])
        self.assertEqual(molecular_formula(self.skeleton), "CH4")
        self.assertEqual(carbon_types(self.skeleton)[0], 1)


class TestDescribe(unittest.TestCase):
    def test_payload_keys(self):
        info = describe(parse_smiles("CC(C)CCC"))
        for key in (
            "formula", "carbons", "hydrogens", "longest_chain", "branch_points",
            "ring_size", "double_bond", "terminal_double_bond", "carbon_types",
        ):
            self.assertIn(key, info)
        self.assertEqual(info["formula"], "C6H14")

    def test_carbon_type_names_are_readable(self):
        info = describe(parse_smiles("CCCCCC"))
        self.assertEqual(info["carbon_types"], {"伯碳": 2, "仲碳": 4})


if __name__ == "__main__":
    unittest.main()
