"""布局几何与 SVG 结构的程序化校验。

键线式渲染的正确性分两层来测：布局层直接检查几何不变量（原子间距、
键长、键角、线段交叉），SVG 层检查 XML 结构与图元数量。浏览器截图
不进自动化测试，这些断言比肉眼扫一遍更严格，也能在 CI 里跑。

晶格布局的几何不变量（见 :mod:`isomer.layout` 的模块说明）：

* 任意两个原子间距 ≥ 一根键长——三角晶格上"原子点互不重合"等价于
  "整张图没有交叉"；
* 键长是一根键长的整数倍（拥挤处允许用一根加长的键绕行）；
* 不含环边的键角是 60° 的整数倍（链上 120° 锯齿、支链 60° 折出）；
* 含环边的键角 ≥ 20°（多边形内角如七元环的 128.6° 是合法的）；
* 单环画成正多边形。
"""

import _bootstrap  # noqa: F401  —— 必须先于 isomer 导入

import math
import unittest
import xml.etree.ElementTree as ElementTree

from isomer.enumerate import enumerate_isomers
from isomer.layout import BOND_LENGTH, _sp_vertices, frame, layout
from isomer.smiles import to_smiles
from isomer.svg import (
    BOND_WIDTH,
    MULTI_BOND_OFFSET,
    MULTI_BOND_WIDTH,
    render,
)

SVG_NS = "{http://www.w3.org/2000/svg}"

DISTANCE_TOLERANCE = 0.01
ANGLE_TOLERANCE_DEG = 0.5
RING_EDGE_MIN_ANGLE_DEG = 20.0

SAMPLE_FORMULAS = [
    "CH4", "C2H6", "C2H4", "C3H6", "C4H8", "C5H12",
    "C6H14", "C6H12", "C7H14", "C8H16",
]


def sample_skeletons():
    for text in SAMPLE_FORMULAS:
        for isomer in enumerate_isomers(text):
            yield text, isomer


def iso_key(isomer):
    return "{} {}".format(isomer.kind, isomer.canonical_form)


def min_pairwise_distance(points):
    values = list(points)
    best = float("inf")
    for i in range(len(values)):
        for j in range(i + 1, len(values)):
            dx = values[i][0] - values[j][0]
            dy = values[i][1] - values[j][1]
            best = min(best, (dx * dx + dy * dy) ** 0.5)
    return best


def angle_at(p, q, r):
    """顶点 ``q`` 处的内角（弧度，0..π）。"""
    vx, vy = p[0] - q[0], p[1] - q[1]
    wx, wy = r[0] - q[0], r[1] - q[1]
    dot = vx * wx + vy * wy
    norms = math.hypot(vx, vy) * math.hypot(wx, wy)
    cos = max(-1.0, min(1.0, dot / norms))
    return math.acos(cos)


def orientation(p, q, r):
    return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])


def on_segment(p, q, r):
    return (
        min(p[0], q[0]) - 1e-6 <= r[0] <= max(p[0], q[0]) + 1e-6
        and min(p[1], q[1]) - 1e-6 <= r[1] <= max(p[1], q[1]) + 1e-6
    )


def segments_cross(a, b, c, d):
    """两条线段是否真交叉（共享端点不算，共线重叠算）。"""
    if a == c or a == d or b == c or b == d:
        return False
    o1 = orientation(a, b, c)
    o2 = orientation(a, b, d)
    o3 = orientation(c, d, a)
    o4 = orientation(c, d, b)
    if o1 * o2 < -1e-9 and o3 * o4 < -1e-9:
        return True
    return (
        (abs(o1) <= 1e-9 and on_segment(a, b, c))
        or (abs(o2) <= 1e-9 and on_segment(a, b, d))
        or (abs(o3) <= 1e-9 and on_segment(c, d, a))
        or (abs(o4) <= 1e-9 and on_segment(c, d, b))
    )


def ring_edges_of(skeleton):
    """环边的端点集合（无环时为空集）。"""
    cycle = skeleton.find_cycle()
    if cycle is None:
        return set()
    size = len(cycle)
    return {
        (min(cycle[i], cycle[(i + 1) % size]), max(cycle[i], cycle[(i + 1) % size]))
        for i in range(size)
    }


class TestLayout(unittest.TestCase):
    def test_every_vertex_gets_a_coordinate(self):
        for text, isomer in sample_skeletons():
            positions = layout(isomer.skeleton)
            with self.subTest(formula=text, canonical=iso_key(isomer)):
                self.assertEqual(sorted(positions), list(range(isomer.skeleton.n)))

    def test_atoms_keep_bond_length_apart(self):
        for text, isomer in sample_skeletons():
            positions = layout(isomer.skeleton)
            if len(positions) < 2:
                continue
            gap = min_pairwise_distance(positions.values())
            with self.subTest(formula=text, canonical=iso_key(isomer)):
                self.assertGreaterEqual(
                    gap, BOND_LENGTH - DISTANCE_TOLERANCE,
                    "有两个原子只隔 {:.1f}px，键线式下会糊在一起".format(gap),
                )

    def test_bond_lengths_are_lattice_multiples(self):
        for text, isomer in sample_skeletons():
            skeleton = isomer.skeleton
            positions = layout(skeleton)
            for u, v, _ in skeleton.bonds:
                dx = positions[u][0] - positions[v][0]
                dy = positions[u][1] - positions[v][1]
                length = (dx * dx + dy * dy) ** 0.5
                multiples = length / BOND_LENGTH
                with self.subTest(formula=text, canonical=iso_key(isomer), bond=(u, v)):
                    self.assertGreaterEqual(length, BOND_LENGTH - DISTANCE_TOLERANCE)
                    self.assertAlmostEqual(
                        multiples, round(multiples), delta=DISTANCE_TOLERANCE / BOND_LENGTH,
                        msg="键长 {:.2f} 不是一根键长的整数倍".format(length),
                    )

    def test_bonds_never_cross(self):
        for text, isomer in sample_skeletons():
            skeleton = isomer.skeleton
            positions = layout(skeleton)
            bonds = [
                (positions[u], positions[v]) for u, v, _ in skeleton.bonds
            ]
            for i in range(len(bonds)):
                for j in range(i + 1, len(bonds)):
                    with self.subTest(formula=text, canonical=iso_key(isomer), pair=(i, j)):
                        self.assertFalse(
                            segments_cross(bonds[i][0], bonds[i][1], bonds[j][0], bonds[j][1]),
                            "键 {} 与键 {} 交叉".format(bonds[i], bonds[j]),
                        )

    def test_acyclic_bond_angles_are_multiples_of_60(self):
        for text, isomer in sample_skeletons():
            skeleton = isomer.skeleton
            positions = layout(skeleton)
            ring_edges = ring_edges_of(skeleton)
            adjacency = skeleton.adjacency()
            for vertex in range(skeleton.n):
                neighbours = [v for v, _ in adjacency[vertex]]
                for i in range(len(neighbours)):
                    for j in range(i + 1, len(neighbours)):
                        a, b = neighbours[i], neighbours[j]
                        first_ring = (min(vertex, a), max(vertex, a)) in ring_edges
                        second_ring = (min(vertex, b), max(vertex, b)) in ring_edges
                        if first_ring and second_ring:
                            continue
                        angle = math.degrees(
                            angle_at(positions[a], positions[vertex], positions[b])
                        )
                        with self.subTest(
                            formula=text, canonical=iso_key(isomer),
                            vertex=vertex, pair=(a, b),
                        ):
                            if first_ring or second_ring:
                                self.assertGreaterEqual(
                                    angle, RING_EDGE_MIN_ANGLE_DEG,
                                    "含环边的键角只有 {:.1f}°".format(angle),
                                )
                            else:
                                self.assertAlmostEqual(
                                    angle, round(angle / 60.0) * 60.0,
                                    delta=ANGLE_TOLERANCE_DEG,
                                    msg="键角 {:.1f}° 不是 60° 的整数倍".format(angle),
                                )

    def test_ring_is_regular_polygon(self):
        for text, isomer in sample_skeletons():
            skeleton = isomer.skeleton
            cycle = skeleton.find_cycle()
            if cycle is None:
                continue
            positions = layout(skeleton)
            size = len(cycle)
            with self.subTest(formula=text, canonical=iso_key(isomer)):
                # 环序在骨架里确实是相邻的环边
                edge_set = {(u, v) for u, v, _ in skeleton.bonds}
                for i in range(size):
                    pair = (cycle[i], cycle[(i + 1) % size])
                    self.assertIn(
                        pair, edge_set | {(v, u) for (u, v) in edge_set},
                        "find_cycle 给出的环序 {} 不是骨架里的边".format(pair),
                    )
                # 到环心的距离相等（正多边形）且边长相等
                cx = sum(positions[v][0] for v in cycle) / size
                cy = sum(positions[v][1] for v in cycle) / size
                radii = [math.hypot(positions[v][0] - cx, positions[v][1] - cy) for v in cycle]
                self.assertLess(max(radii) - min(radii), 0.5,
                                "环顶点到环心距离不等，不是正多边形")
                sides = [
                    math.hypot(
                        positions[cycle[i]][0] - positions[cycle[(i + 1) % size]][0],
                        positions[cycle[i]][1] - positions[cycle[(i + 1) % size]][1],
                    )
                    for i in range(size)
                ]
                self.assertLess(max(sides) - min(sides), DISTANCE_TOLERANCE,
                                "环边长不相等")

    def test_straight_chain_zigzags_at_120_degrees(self):
        found = False
        for isomer in enumerate_isomers("C5H12"):
            skeleton = isomer.skeleton
            degrees = [len(row) for row in skeleton.adjacency()]
            if sorted(degrees) != [1, 1, 2, 2, 2]:
                continue
            found = True
            positions = layout(skeleton)
            for vertex in range(skeleton.n):
                if degrees[vertex] != 2:
                    continue
                a, b = [v for v, _ in skeleton.adjacency()[vertex]]
                angle = math.degrees(angle_at(positions[a], positions[vertex], positions[b]))
                with self.subTest(vertex=vertex):
                    self.assertAlmostEqual(
                        angle, 120.0, delta=ANGLE_TOLERANCE_DEG,
                        msg="直链内角 {:.1f}°，不是锯齿形的 120°".format(angle),
                    )
        self.assertTrue(found, "C5H12 里没有找到直链骨架")

    def test_frame_shifts_into_positive_quadrant(self):
        for _, isomer in sample_skeletons():
            positions, width, height = frame(layout(isomer.skeleton), 20.0)
            for x, y in positions.values():
                self.assertGreaterEqual(x, 20.0)
                self.assertGreaterEqual(y, 20.0)
            self.assertLessEqual(max(x for x, _ in positions.values()), width)
            self.assertLessEqual(max(y for _, y in positions.values()), height)


class TestSpLinearGeometry(unittest.TestCase):
    """sp 碳（三键端点、累积双键中间碳）必须取 180° 直线，不是锯齿。"""

    def test_sp_carbons_are_linear(self):
        checked = 0
        for text in ("C3H4", "C4H6", "C6H10"):
            for isomer in enumerate_isomers(text):
                skeleton = isomer.skeleton
                adjacency = skeleton.adjacency()
                positions = layout(skeleton)
                for vertex in _sp_vertices(skeleton):
                    neighbours = [v for v, _ in adjacency[vertex]]
                    if len(neighbours) != 2:
                        continue
                    angle = math.degrees(angle_at(
                        positions[neighbours[0]], positions[vertex],
                        positions[neighbours[1]],
                    ))
                    with self.subTest(
                        formula=text, smiles=to_smiles(skeleton), vertex=vertex,
                    ):
                        self.assertAlmostEqual(
                            angle, 180.0, delta=1.0,
                            msg="sp 碳键角 {:.1f}°，不是直线型".format(angle),
                        )
                    checked += 1
        self.assertGreater(checked, 0, "没有找到任何 sp 碳")

    def test_axis_stops_at_first_branch(self):
        # 己-2-炔：CH3–C1–C2≡C3–C4–C5–CH3 中 C1–C2≡C3–C4 共线，
        # C4 是 sp3 碳，C5 应以 120° 折出而不是继续走直线
        found = False
        for isomer in enumerate_isomers("C6H10"):
            if isomer.kind != "alkyne":
                continue
            skeleton = isomer.skeleton
            if to_smiles(skeleton) != "CCC#CCC":
                continue
            found = True
            adjacency = skeleton.adjacency()
            positions = layout(skeleton)
            u, v = [(a, b) for a, b, order in skeleton.bonds if order == 3][0]
            left = [x for x, _ in adjacency[u] if x != v][0]
            right = [x for x, _ in adjacency[v] if x != u][0]
            for a, b, c in ((left, u, v), (u, v, right)):
                angle = math.degrees(angle_at(positions[a], positions[b], positions[c]))
                self.assertAlmostEqual(angle, 180.0, delta=1.0)
            nxt = [x for x, _ in adjacency[right] if x != v][0]
            angle = math.degrees(angle_at(
                positions[v], positions[right], positions[nxt],
            ))
            self.assertAlmostEqual(
                angle, 120.0, delta=ANGLE_TOLERANCE_DEG,
                msg="轴线之外的第一根键应折出 120°，得到 {:.1f}°".format(angle),
            )
        self.assertTrue(found, "C6H10 里没有找到己-2-炔")


class TestSvgStructure(unittest.TestCase):
    def test_svg_is_well_formed_xml(self):
        for text, isomer in sample_skeletons():
            with self.subTest(formula=text, canonical=iso_key(isomer)):
                root = ElementTree.fromstring(render(isomer.skeleton))
                self.assertEqual(root.tag, SVG_NS + "svg")

    def test_skeletal_mode_draws_only_bond_lines(self):
        for text, isomer in sample_skeletons():
            skeleton = isomer.skeleton
            if not skeleton.bonds:
                continue
            singles = sum(1 for bond in skeleton.bonds if bond[2] == 1)
            doubles = sum(1 for bond in skeleton.bonds if bond[2] == 2)
            triples = len(skeleton.bonds) - singles - doubles
            root = ElementTree.fromstring(render(skeleton))
            with self.subTest(formula=text, canonical=iso_key(isomer)):
                self.assertEqual(root.findall(".//" + SVG_NS + "circle"), [])
                self.assertEqual(root.findall(".//" + SVG_NS + "text"), [])
                lines = root.findall(".//" + SVG_NS + "line")
                self.assertEqual(len(lines), singles + 2 * doubles + 3 * triples)
                for line in lines:
                    self.assertEqual(line.get("stroke-linecap"), "butt")

    def test_labeled_mode_draws_atom_labels(self):
        for text, isomer in sample_skeletons():
            skeleton = isomer.skeleton
            root = ElementTree.fromstring(render(skeleton, show_hydrogens=True))
            with self.subTest(formula=text, canonical=iso_key(isomer)):
                self.assertEqual(len(root.findall(".//" + SVG_NS + "circle")), skeleton.n)
                self.assertEqual(len(root.findall(".//" + SVG_NS + "text")), skeleton.n)

    def test_lone_atom_falls_back_to_label(self):
        # 键线式没有键可画，孤原子（CH4）退化为标出原子的简式
        isomers = list(enumerate_isomers("CH4"))
        self.assertEqual(len(isomers), 1)
        root = ElementTree.fromstring(render(isomers[0].skeleton))
        self.assertEqual(root.findall(".//" + SVG_NS + "line"), [])
        self.assertEqual(len(root.findall(".//" + SVG_NS + "circle")), 1)
        texts = root.findall(".//" + SVG_NS + "text")
        self.assertEqual(len(texts), 1)
        self.assertIn("CH", "".join(texts[0].itertext()))

    def test_double_bond_is_two_parallel_lines(self):
        isomers = list(enumerate_isomers("C2H4"))
        self.assertEqual(len(isomers), 1)
        root = ElementTree.fromstring(render(isomers[0].skeleton))
        lines = root.findall(".//" + SVG_NS + "line")
        self.assertEqual(len(lines), 2)
        ends = []
        for line in lines:
            ends.append([float(line.get(key)) for key in ("x1", "y1", "x2", "y2")])
        (x1, y1, x2, y2), (x3, y3, x4, y4) = ends
        dx, dy = x2 - x1, y2 - y1
        length = math.hypot(dx, dy)
        # 两条线平行：方向叉积为 0
        cross = dx * (y4 - y3) - dy * (x4 - x3)
        self.assertAlmostEqual(
            abs(cross) / (length * math.hypot(x4 - x3, y4 - y3)), 0.0, delta=1e-6
        )
        # 垂直偏移 = 2 × 半间距
        perpendicular = abs((x3 - x1) * (-dy / length) + (y3 - y1) * (dx / length))
        self.assertAlmostEqual(
            perpendicular, 2.0 * MULTI_BOND_OFFSET, delta=0.05,
            msg="双键两条线间距 {:.2f}px，不像两条分开的平行线".format(perpendicular),
        )

    def test_bond_widths_match_bond_order(self):
        checked = False
        for text, isomer in sample_skeletons():
            skeleton = isomer.skeleton
            if text != "C4H8" or isomer.kind != "alkene":
                continue
            singles = sum(1 for bond in skeleton.bonds if bond[2] == 1)
            multi = len(skeleton.bonds) - singles
            root = ElementTree.fromstring(render(skeleton))
            widths = [line.get("stroke-width") for line in root.findall(".//" + SVG_NS + "line")]
            with self.subTest(canonical=iso_key(isomer)):
                self.assertEqual(widths.count(str(BOND_WIDTH)), singles)
                self.assertEqual(widths.count(str(MULTI_BOND_WIDTH)), 2 * multi)
            checked = True
        self.assertTrue(checked, "没有找到 C4H8 的烯烃骨架")


if __name__ == "__main__":
    unittest.main()
