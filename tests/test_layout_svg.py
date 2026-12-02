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

from isomer.bicyclic import bicyclics
from isomer.canonical import _peel_core
from isomer.enumerate import enumerate_isomers
from isomer.graph import GraphError
from isomer.layout import (
    BOND_LENGTH,
    _STAR_BASES,
    _sp_vertices,
    _theta_paths,
    _theta_positions,
    _theta_star_positions,
    frame,
    layout,
)
from isomer.smiles import to_smiles
from isomer.stereo import stereoisomer_draws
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


class TestStereoWedgePlacement(unittest.TestCase):
    """楔形与散列键不得在同一根键的两端重复标记（两条标记互相遮挡）。"""

    @staticmethod
    def _bond_keys(pairs):
        return {(u, v) if u < v else (v, u) for u, v in pairs}

    def _assert_no_overlap(self, skeleton, draws):
        for bits, draw, label, meso in draws:
            wedges = self._bond_keys(draw["wedges"])
            hashes = self._bond_keys(draw["hashes"])
            with self.subTest(
                smiles=to_smiles(skeleton), bits=bits, label=label,
            ):
                self.assertEqual(
                    wedges & hashes, set(),
                    "同一根键同时画了楔形和散列，标记会互相重叠",
                )

    def test_regression_adjacent_bridgeheads(self):
        # C12(C)C(C2)(C1C)CC：相邻桥头碳各带一个手性中心，修复前
        # 选标贪心各自取到同一根键的两端，实楔与散列横线互相遮挡
        target = [
            skeleton for skeleton in bicyclics(8)
            if to_smiles(skeleton) == "C12(C)C(C2)(C1C)CC"
        ]
        self.assertEqual(len(target), 1, "目标骨架未找到")
        draws = stereoisomer_draws(target[0])
        self.assertEqual(len(draws), 8)  # 3 个手性中心 → 2^3 构型
        for bits, draw, label, meso in draws:
            with self.subTest(bits=bits, label=label):
                self.assertGreaterEqual(
                    len(draw["wedges"]) + len(draw["hashes"]), 1,
                    "立体画法没有落下任何楔形/散列标记",
                )
        self._assert_no_overlap(target[0], draws)

    def test_no_double_marks_on_any_bicyclic(self):
        checked = 0
        skipped = 0
        for n in range(4, 10):
            for skeleton in bicyclics(n):
                try:
                    draws = stereoisomer_draws(skeleton)
                except GraphError:
                    skipped += 1
                    continue
                checked += 1
                self._assert_no_overlap(skeleton, draws)
        self.assertGreater(checked, 500, "覆盖的双环骨架太少")
        self.assertEqual(skipped, 0, "星形兜底修复后不应再有双环布局失败")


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


def positions_close(p, q):
    return abs(p[0] - q[0]) < 0.01 and abs(p[1] - q[1]) < 0.01


def point_segment_distance(p, a, b):
    dx = b[0] - a[0]
    dy = b[1] - a[1]
    length2 = dx * dx + dy * dy
    if length2 < 1e-12:
        return math.hypot(p[0] - a[0], p[1] - a[1])
    t = ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / length2
    t = max(0.0, min(1.0, t))
    return math.hypot(p[0] - a[0] - t * dx, p[1] - a[1] - t * dy)


def atom_on_segment(p, a, b):
    """点 ``p`` 是否落在开线段 ``ab`` 内部。"""
    if p == a or p == b:
        return False
    if abs(orientation(a, b, p)) > 1e-9:
        return False
    return on_segment(a, b, p)


def _is_side(side):
    return (
        isinstance(side, tuple)
        and all(isinstance(p, tuple) and len(p) == 2 for p in side)
    )


def _is_v(pair):
    return isinstance(pair, tuple) and len(pair) == 2


def star_bases_of(value):
    """兼容单基座 ``(顶脊, 左环, 右环[, (vx, vy)])`` 与多基座元组两种格式。"""
    if (
        isinstance(value[0], tuple)
        and len(value[0]) in (3, 4)
        and all(_is_side(s) for s in value[0][:3])
        and (len(value[0]) == 3 or _is_v(value[0][3]))
    ):
        return value
    return (value,)


def star_base_positions(key, base):
    """把 (p1,p2,p3) 的星形基座展开成 ``{角色: (x, y)}``（单位 d）。"""
    p1, p2, p3 = key
    roof, left, right = base[:3]
    vx, vy = base[3] if len(base) == 4 else (1.0, 0.0)
    positions = {"u": (0.0, 0.0), "v": (vx * BOND_LENGTH, vy * BOND_LENGTH)}
    for side, seq in (("roof", roof), ("left", left), ("right", right)):
        for i, (x, y) in enumerate(seq):
            positions["{}{}".format(side, i)] = (x * BOND_LENGTH, y * BOND_LENGTH)
    return positions


def star_base_segments(positions, key):
    p1, p2, p3 = key
    segments = []
    for side, length in (("roof", p1), ("left", p2), ("right", p3)):
        seq = ["u"] + ["{}{}".format(side, i) for i in range(length - 1)] + ["v"]
        for a, b in zip(seq, seq[1:]):
            segments.append((positions[a], positions[b]))
    return segments


class TestStarBaseFallback(unittest.TestCase):
    """星形兜底基座的几何不变量与全量布局回归（θ 核心布局失败修复）。

    每个基座都必须满足搜索时的硬约束：键长 ∈ [1, 2.8]d、核心键互不
    交叉、无键穿过原子、原子离非相邻键 ≥ 0.45d（(2,2,2)/(3,3,3) 晶格
    上限 0.33d 放宽到 0.30d）、原子间距 ≥ 0.9d。
    """

    def test_star_bases_satisfy_geometric_invariants(self):
        for key, bases in _STAR_BASES.items():
            for base in star_bases_of(bases):
                positions = star_base_positions(key, base)
                segments = star_base_segments(positions, key)
                atoms = list(positions.values())
                clearance = 0.30 if key in ((2, 2, 2), (3, 3, 3)) else 0.45
                with self.subTest(pattern=key, base=base):
                    for a, b in segments:
                        length = math.hypot(b[0] - a[0], b[1] - a[1])
                        self.assertGreaterEqual(length, BOND_LENGTH - 0.01)
                        self.assertLessEqual(length, 2.8 * BOND_LENGTH + 0.01)
                    for i in range(len(segments)):
                        for j in range(i + 1, len(segments)):
                            a, b = segments[i]
                            c, d = segments[j]
                            self.assertFalse(
                                segments_cross(a, b, c, d),
                                "核心键 {} 与 {} 交叉".format(i, j),
                            )
                    for a, b in segments:
                        for p in atoms:
                            self.assertFalse(
                                atom_on_segment(p, a, b), "键穿过原子"
                            )
                            if p != a and p != b:
                                self.assertGreaterEqual(
                                    point_segment_distance(p, a, b),
                                    clearance * BOND_LENGTH - 0.01,
                                )
                    for i in range(len(atoms)):
                        for j in range(i + 1, len(atoms)):
                            dx = atoms[i][0] - atoms[j][0]
                            dy = atoms[i][1] - atoms[j][1]
                            self.assertGreaterEqual(
                                math.hypot(dx, dy), 0.9 * BOND_LENGTH - 0.01,
                                "原子间距小于 0.9d",
                            )

    def test_no_bicyclic_layout_failure_n12(self):
        checked = 0
        for n in range(4, 13):
            for skeleton in bicyclics(n):
                with self.subTest(n=n, smiles=to_smiles(skeleton)):
                    positions = layout(skeleton)
                    self.assertEqual(len(positions), skeleton.n)
                checked += 1
        self.assertGreater(checked, 15000, "覆盖的双环骨架太少")

    def test_star_used_layouts_are_crossing_free(self):
        star_used = 0
        for n in range(4, 13):
            for skeleton in bicyclics(n):
                adjacency = skeleton.adjacency()
                core, alive = _peel_core(adjacency)
                deg3 = [
                    u for u in core
                    if sum(1 for nb, _ in adjacency[u] if alive[nb]) == 3
                ]
                if len(deg3) != 2:
                    continue
                paths = _theta_paths(adjacency, alive, tuple(deg3))
                if paths is None:
                    continue
                with self.subTest(n=n, smiles=to_smiles(skeleton)):
                    positions = layout(skeleton)
                    core_positions = {v: positions[v] for v in core}
                    chord = [
                        _theta_positions(paths, long_below=b)
                        for b in (False, True)
                    ]
                    try:
                        star = _theta_star_positions(paths)
                    except GraphError:
                        star = []
                    used = None
                    for kind, variants in (("chord", chord), ("star", star)):
                        for variant in variants:
                            if all(
                                positions_close(core_positions[v], variant[v])
                                for v in core
                            ):
                                used = kind
                                break
                        if used:
                            break
                    self.assertIsNotNone(used, "布局与弦式/星形变体都不一致")
                    if used != "star":
                        continue
                    star_used += 1
                    segments = [
                        (positions[u], positions[v])
                        for u, v, _ in skeleton.bonds
                    ]
                    for i in range(len(segments)):
                        for j in range(i + 1, len(segments)):
                            a, b = segments[i]
                            c, d = segments[j]
                            self.assertFalse(
                                segments_cross(a, b, c, d),
                                "星形布局出现交叉键",
                            )
                    self.assertGreaterEqual(
                        min_pairwise_distance(positions.values()),
                        BOND_LENGTH - 0.01,
                        "星形布局原子间距小于一根键长",
                    )
        self.assertGreater(star_used, 800, "用上星形兜底的骨架太少")


if __name__ == "__main__":
    unittest.main()
