"""不饱和度 2 的完整性：双环枚举与规范形的独立复核。

``count`` 命令自带的"规范形去重后唯一值 = 合计"查不出漏枚举：两个不同的
分子一旦被规范形误并，在计数之前就已经少了一个。所以这里用两条不经过
:mod:`isomer.canonical` 的路线来核对。
"""

import _bootstrap  # noqa: F401  —— 必须先于 isomer 导入

import unittest

from helpers import add_ring_bond, colour_invariant

from isomer.bicyclic import bicyclics
from isomer.canonical import canonical
from isomer.enumerate import (
    ALKYNE,
    BICYCLIC,
    CYCLOALKENE,
    DIENE,
    enumerate_isomers,
)
from isomer.graph import Skeleton
from isomer.layout import BOND_LENGTH, layout
from isomer.rings import cycloalkanes
from isomer.smiles import parse_smiles, round_trip_is_consistent

#: CnH(2n-2) 的分类计数。由独立程序核对：从烷烃骨架出发任意加两次键
#: （升键级或成环），用 RDKit 的规范 SMILES 去重。合计 9、26、77、222、654。
CNH2N_2_COUNTS = {
    4: {ALKYNE: 2, DIENE: 2, CYCLOALKENE: 4, BICYCLIC: 1},
    5: {ALKYNE: 3, DIENE: 6, CYCLOALKENE: 12, BICYCLIC: 5},
    6: {ALKYNE: 7, DIENE: 16, CYCLOALKENE: 37, BICYCLIC: 17},
    7: {ALKYNE: 14, DIENE: 44, CYCLOALKENE: 108, BICYCLIC: 56},
    8: {ALKYNE: 32, DIENE: 120, CYCLOALKENE: 320, BICYCLIC: 182},
}


class TestCounts(unittest.TestCase):
    def test_counts_by_kind(self):
        for n, expected in sorted(CNH2N_2_COUNTS.items()):
            isomer_set = enumerate_isomers("C{}H{}".format(n, 2 * n - 2))
            for kind, count in expected.items():
                with self.subTest(carbons=n, kind=kind):
                    self.assertEqual(len(isomer_set.by_kind(kind)), count)


class TestCompleteness(unittest.TestCase):
    """任何双环骨架去掉一条环上的键就是单环骨架，反过来逐对加键即可穷举。"""

    def test_matches_adding_a_bond_to_every_cycloalkane(self):
        for n in range(4, 9):
            with self.subTest(carbons=n):
                expected = {
                    colour_invariant(candidate)
                    for ring in cycloalkanes(n)
                    for candidate in add_ring_bond(ring)
                }
                found = [colour_invariant(s) for s in bicyclics(n)]
                self.assertEqual(len(found), len(set(found)), "输出里有重复")
                self.assertEqual(set(found), expected)


class TestCanonicalSeparatesIsomers(unittest.TestCase):
    """三种核心各一对曾被误并（或漏掉）的结构。"""

    def assert_distinct(self, first, second):
        self.assertNotEqual(
            canonical(parse_smiles(first)), canonical(parse_smiles(second)))

    def test_theta_keeps_bridgeheads_tied_to_path_direction(self):
        # 双环[2.1.0]戊烷的两个甲基：在同一侧与在异侧
        self.assert_distinct("CC1CC2(C)CC12", "CC1CC2CC12C")

    def test_figure8_ring_does_not_rotate(self):
        # 螺[2.3]己烷的 4-甲基与 5-甲基
        self.assert_distinct("CC1CCC12CC2", "CC1CC2(C1)CC2")

    def test_same_skeleton_any_numbering(self):
        for first, second in (
            ("CC1CCC12CC2", "C1CC12CCC2C"),
            ("CC1CC2(C)CC12", "C1C2C(C)CC12C"),
            ("C1CC1C1CC1", "C1(CC1)C1CC1"),
        ):
            with self.subTest(first=first):
                self.assertEqual(canonical(parse_smiles(first)),
                                 canonical(parse_smiles(second)))


class TestDirectlyBondedRings(unittest.TestCase):
    """两环直接以单键相连（桥上没有中间碳），最小的例子是联环丙烷 C6H10。"""

    def bicyclopropyl(self):
        return Skeleton(6, [(0, 1, 1), (1, 2, 1), (2, 0, 1), (0, 3, 1),
                            (3, 4, 1), (4, 5, 1), (5, 3, 1)])

    def test_bicyclopropyl_is_enumerated(self):
        target = canonical(self.bicyclopropyl())
        self.assertIn(target, {canonical(s) for s in bicyclics(6)})
        self.assertTrue(round_trip_is_consistent(self.bicyclopropyl()))

    def test_layout_keeps_bond_length_and_separates_rings(self):
        skeleton = self.bicyclopropyl()
        positions = layout(skeleton)
        for u, v, _ in skeleton.bonds:
            dx = positions[u][0] - positions[v][0]
            dy = positions[u][1] - positions[v][1]
            self.assertAlmostEqual((dx * dx + dy * dy) ** 0.5, BOND_LENGTH, places=6)
        self.assertLess(max(positions[i][0] for i in (0, 1, 2)),
                        min(positions[i][0] for i in (3, 4, 5)))


if __name__ == "__main__":
    unittest.main()
