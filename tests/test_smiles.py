"""SMILES 输出与解析，重点是对**全部**结果做回环验证。

回环验证的思路：``parse_smiles(to_smiles(s))`` 必须与原骨架同构。
这比人工盯几个例子可靠得多——它同时检验了"生成的是不是合法 SMILES"
和"生成的 SMILES 是不是原来那个分子"。
"""

import _bootstrap  # noqa: F401  —— 必须先于 isomer 导入

import unittest

from isomer.canonical import canonical
from isomer.enumerate import enumerate_isomers
from isomer.smiles import parse_smiles, round_trip_is_consistent, to_smiles

SUPPORTED_CHARS = set("C=()0123456789")


class TestRoundTrip(unittest.TestCase):
    FORMULAS = [
        "CH4", "C2H6", "C3H8", "C4H10", "C5H12", "C6H14", "C7H16", "C8H18",
        "C2H4", "C3H6", "C4H8", "C5H10", "C6H12", "C7H14",
    ]

    def test_every_isomer_survives_a_round_trip(self):
        for text in self.FORMULAS:
            for isomer in enumerate_isomers(text):
                with self.subTest(formula=text, canonical=iso_canonical(isomer)):
                    self.assertTrue(round_trip_is_consistent(isomer.skeleton))

    def test_output_only_uses_supported_characters(self):
        for text in self.FORMULAS:
            for isomer in enumerate_isomers(text):
                smiles = to_smiles(isomer.skeleton)
                with self.subTest(formula=text, smiles=smiles):
                    self.assertTrue(set(smiles) <= SUPPORTED_CHARS)


def iso_canonical(isomer):
    """给 subTest 一个可读的标签，失败时能直接定位是哪个分子。"""
    return isomer.canonical_form


class TestKnownMolecules(unittest.TestCase):
    """用几个能叫出名字、可以手工核对的分子做定点检查。"""

    def test_hexane_is_straight_chain(self):
        skeleton = parse_smiles("CCCCCC")
        self.assertEqual(skeleton.n, 6)
        self.assertTrue(skeleton.is_tree())
        self.assertEqual(to_smiles(skeleton), "CCCCCC")

    def test_cyclohexane_has_six_membered_ring(self):
        skeleton = parse_smiles("C1CCCCC1")
        self.assertEqual(skeleton.n, 6)
        self.assertTrue(skeleton.is_unicyclic())
        self.assertEqual(len(skeleton.find_cycle()), 6)

    def test_methylcyclopentane(self):
        skeleton = parse_smiles("C1(C)CCCC1")
        self.assertEqual(skeleton.n, 6)
        self.assertEqual(len(skeleton.find_cycle()), 5)

    def test_double_bond_is_preserved(self):
        skeleton = parse_smiles("CC=CC")
        self.assertEqual([b for b in skeleton.bonds if b[2] == 2], [(1, 2, 2)])

    def test_two_notations_of_the_same_molecule_agree(self):
        # 1-丁烯的两种写法必须解析成同一个分子
        self.assertEqual(canonical(parse_smiles("CCC=C")), canonical(parse_smiles("C=CCC")))

    def test_ethylene_and_cyclopropane_are_different(self):
        self.assertNotEqual(
            canonical(parse_smiles("C=C")), canonical(parse_smiles("C1CC1"))
        )

    def test_narrowest_ring_size(self):
        self.assertEqual(len(parse_smiles("C1CC1").find_cycle()), 3)


class TestParserRejectsBadInput(unittest.TestCase):
    CASES = {
        "": "没有碳原子",
        "O": "不在支持的 SMILES 子集内",
        "c1ccccc1": "不在支持的 SMILES 子集内",
        "C%10CCCCC%10": "不在支持的 SMILES 子集内",
        "CC(C": "未闭合",
        "CC)C": "没有匹配的 '('",
        "C1CCCCC": "未闭合的环标记",
    }

    def test_rejected(self):
        for text, fragment in self.CASES.items():
            with self.subTest(smiles=text):
                with self.assertRaises(ValueError) as caught:
                    parse_smiles(text)
                self.assertIn(fragment, str(caught.exception))


if __name__ == "__main__":
    unittest.main()
