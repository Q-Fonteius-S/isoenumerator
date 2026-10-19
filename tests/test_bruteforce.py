"""对主算法的第三方复核：暴力穷举 + 独立同构不变量。

三层检查，一层比一层独立：

1. **穷举器自检** —— K_n 的生成树个数应等于 Cayley 公式 n^(n-2)。
   这验证"穷举选边 + 连通性过滤"这条参考路线本身没有 bug。
2. **生成完整性** —— 暴力穷举（用主算法的规范形去重）得到的异构体个数，
   应与主算法一致。两条完全不同的生成路径给出同一个数，说明主算法既没漏
   也没多。
3. **规范形正确性** —— 对 n ≤ 6，改用 O(n!) 的暴力排列不变量
   （:func:`helpers.permutation_invariant`，完全不依赖 ``isomer.canonical``）
   重新去重，并检查主算法的输出在这个不变量下两两不同。
   这能抓出"把不同分子误判为同构"（数量偏少）和"把同一分子拆成两类"
   （数量偏多）两类错误。
"""

import _bootstrap  # noqa: F401  —— 必须先于 isomer 导入

import unittest

from helpers import (
    ALKANE,
    ALKENE,
    CYCLOALKANE,
    brute_force_unique,
    count_labeled_trees,
    permutation_invariant,
)

from isomer.canonical import canonical
from isomer.rings import cycloalkanes
from isomer.trees import alkanes, alkenes

KIND_TO_FUNCTION = {
    ALKANE: alkanes,
    ALKENE: alkenes,
    CYCLOALKANE: cycloalkanes,
}


class TestBruteForceGenerator(unittest.TestCase):
    """第 1 层：先确认参考实现自己是可信的。"""

    def test_cayley_formula(self):
        for n in range(3, 8):
            with self.subTest(n=n):
                self.assertEqual(count_labeled_trees(n), n ** (n - 2))


class TestGenerationCompleteness(unittest.TestCase):
    """第 2 层：暴力穷举与主算法的数量必须一致。"""

    def test_counts_agree(self):
        for kind, function in KIND_TO_FUNCTION.items():
            for n in range(1, 8):
                with self.subTest(kind=kind, n=n):
                    expected = brute_force_unique(n, kind)
                    self.assertEqual(len(function(n)), len(expected))


class TestCanonicalFormIndependently(unittest.TestCase):
    """第 3 层：用 O(n!) 的暴力不变量复核规范形。仅限 n ≤ 6。"""

    def test_dedup_matches_brute_force_permutation_invariant(self):
        for kind, function in KIND_TO_FUNCTION.items():
            for n in range(1, 7):
                with self.subTest(kind=kind, n=n):
                    fast = {permutation_invariant(s) for s in function(n)}
                    slow = {
                        permutation_invariant(s) for s in brute_force_unique(n, kind)
                    }
                    self.assertEqual(fast, slow)

    def test_fast_results_are_pairwise_non_isomorphic(self):
        """主算法输出两两不同构——即没有把同一个分子重复输出。"""
        for kind, function in KIND_TO_FUNCTION.items():
            for n in range(1, 7):
                with self.subTest(kind=kind, n=n):
                    results = function(n)
                    invariants = [permutation_invariant(s) for s in results]
                    self.assertEqual(len(invariants), len(set(invariants)))
                    # 顺带确认 canonical 与暴力不变量给出同样的划分
                    self.assertEqual(len(results), len({canonical(s) for s in results}))


if __name__ == "__main__":
    unittest.main()
