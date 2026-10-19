"""布局几何与 SVG 结构的程序化校验。

浏览器截图不适合放进自动化测试，所以这里改成**用几何和 XML 结构来验证渲染**：
原子圆不能重叠、键长要落在合理区间、SVG 必须是良构 XML、图元数量要和分子
对得上。这些断言比肉眼扫一遍更严格，也能在 CI 里跑。
"""

import _bootstrap  # noqa: F401  —— 必须先于 isomer 导入

import unittest
import xml.etree.ElementTree as ElementTree

from isomer.enumerate import enumerate_isomers
from isomer.layout import frame, layout, tidy
from isomer.svg import ATOM_RADIUS, DOUBLE_BOND_GAP, render

SVG_NS = "{http://www.w3.org/2000/svg}"

#: 两个原子圆心的最小间距。tidy 布局里同深度的叶序至少相差 1，
#: 乘上 Y_STEP=38 就是 38，所以 2×ATOM_RADIUS=24 这个下限留了足够余量。
MIN_ATOM_GAP = 2.0 * ATOM_RADIUS
MIN_BOND_LENGTH = 30.0
MAX_BOND_LENGTH = 420.0

SAMPLE_FORMULAS = ["CH4", "C2H6", "C6H14", "C8H18", "C10H22", "C4H8", "C6H12", "C8H16"]


def sample_skeletons():
    for text in SAMPLE_FORMULAS:
        for isomer in enumerate_isomers(text):
            yield text, isomer


def min_pairwise_distance(points):
    values = list(points)
    best = float("inf")
    for i in range(len(values)):
        for j in range(i + 1, len(values)):
            dx = values[i][0] - values[j][0]
            dy = values[i][1] - values[j][1]
            best = min(best, (dx * dx + dy * dy) ** 0.5)
    return best


class TestLayout(unittest.TestCase):
    def test_every_vertex_gets_a_coordinate(self):
        for text, isomer in sample_skeletons():
            positions = layout(isomer.skeleton)
            with self.subTest(formula=text, canonical=isomer.canonical_form):
                self.assertEqual(sorted(positions), list(range(isomer.skeleton.n)))

    def test_atoms_do_not_overlap(self):
        for text, isomer in sample_skeletons():
            positions = layout(isomer.skeleton)
            if len(positions) < 2:
                continue
            gap = min_pairwise_distance(positions.values())
            with self.subTest(formula=text, canonical=isomer.canonical_form):
                self.assertGreaterEqual(
                    gap, MIN_ATOM_GAP,
                    "有两个原子圆心只隔 {:.1f}px，标签会糊在一起".format(gap),
                )

    def test_bond_lengths_are_reasonable(self):
        for text, isomer in sample_skeletons():
            skeleton = isomer.skeleton
            positions = layout(skeleton)
            for u, v, _ in skeleton.bonds:
                dx = positions[u][0] - positions[v][0]
                dy = positions[u][1] - positions[v][1]
                length = (dx * dx + dy * dy) ** 0.5
                with self.subTest(formula=text, canonical=iso_key(isomer), bond=(u, v)):
                    self.assertGreaterEqual(length, MIN_BOND_LENGTH)
                    self.assertLessEqual(length, MAX_BOND_LENGTH)

    def test_frame_shifts_into_positive_quadrant(self):
        for _, isomer in sample_skeletons():
            positions, width, height = frame(layout(isomer.skeleton), 20.0)
            for x, y in positions.values():
                self.assertGreaterEqual(x, 20.0)
                self.assertGreaterEqual(y, 20.0)
            self.assertLessEqual(max(x for x, _ in positions.values()), width)
            self.assertLessEqual(max(y for _, y in positions.values()), height)

    def test_tidy_leaf_slots_are_a_permutation_of_the_counter(self):
        """tidy 布局"不重叠"的前提：叶子拿到互不相同的连续叶序。

        注意不能用"叶序是整数"来认叶子——只有一个孩子的内部结点，其叶序
        等于那个孩子的叶序，同样是整数。这里按结构判断：在以 ``root`` 为根、
        排除 ``excluded`` 边之后没有孩子的顶点才是叶子。
        """
        for text, isomer in sample_skeletons():
            skeleton = isomer.skeleton
            if not skeleton.is_tree():
                continue
            adjacency = skeleton.adjacency()
            root = 0
            with self.subTest(formula=text, canonical=isomer.canonical_form):
                raw = tidy(adjacency, root)
                self.assertEqual(sorted(raw), list(range(skeleton.n)))

                parent = {root: -1}
                stack = [root]
                children = {node: [] for node in range(skeleton.n)}
                while stack:
                    node = stack.pop()
                    for neighbour, _ in adjacency[node]:
                        if neighbour == parent[node]:
                            continue
                        parent[neighbour] = node
                        children[node].append(neighbour)
                        stack.append(neighbour)

                leaves = [node for node in range(skeleton.n) if not children[node]]
                slots = sorted(raw[node][1] for node in leaves)
                self.assertEqual(slots, [float(i) for i in range(len(leaves))])

                # 内部结点的叶序必须是其子树叶序区间的中点
                for node in range(skeleton.n):
                    if not children[node]:
                        continue
                    kid_slots = [raw[kid][1] for kid in children[node]]
                    self.assertAlmostEqual(
                        raw[node][1], (min(kid_slots) + max(kid_slots)) / 2.0
                    )


def iso_key(isomer):
    return isomer.canonical_form


class TestSvgStructure(unittest.TestCase):
    def test_svg_is_well_formed_xml(self):
        for text, isomer in sample_skeletons():
            with self.subTest(formula=text, canonical=iso_key(isomer)):
                root = ElementTree.fromstring(render(isomer.skeleton))
                self.assertEqual(root.tag, SVG_NS + "svg")

    def test_element_counts_match_the_molecule(self):
        for text, isomer in sample_skeletons():
            skeleton = isomer.skeleton
            singles = sum(1 for b in skeleton.bonds if b[2] == 1)
            doubles = sum(1 for b in skeleton.bonds if b[2] == 2)
            root = ElementTree.fromstring(render(skeleton, show_hydrogens=True))
            with self.subTest(formula=text, canonical=iso_key(isomer)):
                self.assertEqual(len(root.findall(".//" + SVG_NS + "circle")), skeleton.n)
                self.assertEqual(len(root.findall(".//" + SVG_NS + "text")), skeleton.n)
                self.assertEqual(
                    len(root.findall(".//" + SVG_NS + "line")), singles + 2 * doubles
                )

    def test_dot_mode_has_no_text(self):
        for _, isomer in sample_skeletons():
            root = ElementTree.fromstring(render(isomer.skeleton, show_hydrogens=False))
            self.assertEqual(root.findall(".//" + SVG_NS + "text"), [])
            self.assertEqual(len(root.findall(".//" + SVG_NS + "circle")), isomer.skeleton.n)

    def test_double_bond_gap_keeps_the_two_lines_apart(self):
        # 双键的两条平行线必须真的分开，否则看起来就是一条粗线
        self.assertGreater(DOUBLE_BOND_GAP * 2, 3.0)


if __name__ == "__main__":
    unittest.main()
