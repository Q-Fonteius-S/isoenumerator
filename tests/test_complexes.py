# -*- coding: utf-8 -*-
"""配合物异构体枚举的验证测试：教材答案 + 独立的群轨道交叉验证。

模型：配体排布 = 多面体顶点染色（单齿）+ 可螯合位置对（双齿）。用正当
旋转群 R 去重——旋转等价的两个排布是同一个几何异构体；用全对称群 F 判定
手性——排布与其镜像旋转等价则非手性，否则手性（一对对映体）。R 是 F 的
指数 2 子群，所以"手性"对整个旋转轨道是良定义的。

计数口径（与无机教材一致）：每对对映体计为 1 个"化学异构体"，
即 化学异构体数 = 几何异构体数 - 对映体对数。

单齿配体的对照值是教材里的经典计数，例如：
  [MA4B2] 八面体 2（顺/反），[MA3B3] 2（fac/mer），[MA2B2C2] 6
  （全顺式一对对映体 + 全反式 + 三个一反式；教材把对映体对计 1 得 5），
  [MABCDEF] 30（15 对对映体）；[MABCD] 四面体 2（1 对）、平面正方形 3
  （全非手性——分子平面镜面使排布与其镜像重合）；
  五配位 [MABCDE]：三角双锥 20（10 对）、四方锥 30（15 对）。

双齿配体（en，占两个相邻配位点）的对照值：
  [M(en)3] 八面体 2（Δ/Λ 一对，化学计 1）、[M(en)2B2] 3（cis 一对 +
  trans，化学计 2）；四面体与平面正方形 [M(en)AB] 均 1（非手性）；
  三角双锥 [M(en)ABC] 6（3 对）、四方锥 [M(en)ABC] 12（6 对）。

交叉验证（与枚举模块互不复用代码）：对每个异构体的代表排布，独立计算
R 轨道与 F 轨道的大小，验证 手性 ⇔ |F 轨道| = 2 × |R 轨道|；再独立
计算镜面像的旋转轨道，验证对映体配对。
"""

import _bootstrap  # noqa: F401  —— 必须先于 isomer 导入
from _bootstrap import ROOT

import io
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from contextlib import redirect_stderr, redirect_stdout

from isomer.cli import main as cli_main
from isomer.complex_data import all_cards, match_cards
from isomer.complex_svg import (
    CAMERA_D,
    CENTER,
    FIG_W,
    FRAME_COUNT,
    SPHERE_R,
    VIEW_PITCH,
    VIEW_YAW,
    _MODEL3D,
    _gradient_ids,
    _project,
    _project_vertices,
    _rotate,
    _view_items,
    ligand_colors,
    render_isomer_frames_all,
    render_isomers as render_complex_isomers,
)
from isomer.complexes import (
    GEOMETRIES,
    GEOMETRY_ORDER,
    ComplexError,
    check_occupancy,
    enumerate_complexes,
    parse_ligand_counts,
)
from isomer.server import build_complex_payload

#: 各构型的群阶数 (|R|, |F|)。平面正方形 F = R：分子平面镜面作用在顶点
#: 上是恒等置换，所以该构型任何排布都与其镜像重合，永不手性。
GROUP_SIZES = {
    "tetrahedral": (12, 24),
    "square_planar": (8, 8),
    "trigonal_bipyramidal": (6, 12),
    "square_pyramidal": (4, 8),
    "octahedral": (24, 48),
    "trigonal_prismatic": (6, 12),
}

#: (构型, 单齿配体, 几何异构体数, 对映体对数, 化学异构体数)
MONODENTATE_CASES = [
    ("tetrahedral", {"A": 2, "B": 2}, 1, 0, 1),
    ("tetrahedral", {"A": 1, "B": 1, "C": 1, "D": 1}, 2, 1, 1),
    ("square_planar", {"A": 2, "B": 2}, 2, 0, 2),
    ("square_planar", {"A": 1, "B": 1, "C": 1, "D": 1}, 3, 0, 3),
    ("trigonal_bipyramidal", {"A": 4, "B": 1}, 2, 0, 2),
    ("trigonal_bipyramidal", {"A": 3, "B": 2}, 3, 0, 3),
    ("trigonal_bipyramidal", {"A": 1, "B": 1, "C": 1, "D": 1, "E": 1}, 20, 10, 10),
    ("square_pyramidal", {"A": 4, "B": 1}, 2, 0, 2),
    ("square_pyramidal", {"A": 3, "B": 2}, 3, 0, 3),
    ("square_pyramidal", {"A": 1, "B": 1, "C": 1, "D": 1, "E": 1}, 30, 15, 15),
    ("octahedral", {"A": 4, "B": 2}, 2, 0, 2),
    ("octahedral", {"A": 3, "B": 3}, 2, 0, 2),
    ("octahedral", {"A": 2, "B": 2, "C": 2}, 6, 1, 5),
    ("octahedral", {"A": 1, "B": 1, "C": 1, "D": 1, "E": 1, "F": 1}, 30, 15, 15),
    ("trigonal_prismatic", {"A": 4, "B": 2}, 4, 1, 3),
    ("trigonal_prismatic", {"A": 3, "B": 3}, 4, 1, 3),
]

#: (构型, 单齿配体, 双齿配体, 几何异构体数, 对映体对数, 化学异构体数)
BIDENTATE_CASES = [
    ("octahedral", {}, {"en": 3}, 2, 1, 1),
    ("octahedral", {"B": 2}, {"en": 2}, 3, 1, 2),
    ("octahedral", {"A": 2, "B": 2}, {"en": 1}, 4, 1, 3),
    ("tetrahedral", {"A": 1, "B": 1}, {"en": 1}, 1, 0, 1),
    ("square_planar", {"A": 1, "B": 1}, {"en": 1}, 1, 0, 1),
    ("trigonal_bipyramidal", {"A": 1, "B": 1, "C": 1}, {"en": 1}, 6, 3, 3),
    ("square_pyramidal", {"A": 3}, {"en": 1}, 2, 0, 2),
    ("square_pyramidal", {"A": 1, "B": 1, "C": 1}, {"en": 1}, 12, 6, 6),
    ("trigonal_prismatic", {"A": 2}, {"en": 2}, 5, 1, 4),
    ("trigonal_prismatic", {"A": 1, "B": 1, "C": 1, "D": 1}, {"en": 1}, 36, 18, 18),
]

#: 八面体的相对（trans）位置对，按顶点编号约定 0/1=±x, 2/3=±y, 4/5=±z
OCTAHEDRAL_OPPOSITE = {frozenset(p) for p in ((0, 1), (2, 3), (4, 5))}


def ligand_label(ligands, bidentate=None):
    parts = []
    for name, count in sorted(ligands.items()):
        parts.append(name if count == 1 else "%s%d" % (name, count))
    for name, count in sorted((bidentate or {}).items()):
        parts.append("%s×%d" % (name, count))
    return ",".join(parts)


def vertices_with_label(item, label):
    """从排布中取出某单齿配体占的顶点集合。"""
    _, mono = item["arrangement"]
    return {v for v, text in enumerate(mono) if text == label}


# ---- 独立的群轨道实现（刻意不复用枚举模块的 _apply/_canonical） --------


def _apply_perm(perm, pairs, mono):
    """把置换作用在排布上：新位置 w = g(v) 放的是旧位置 v 的配体。"""
    n = len(mono)
    inv = [0] * n
    for i, j in enumerate(perm):
        inv[j] = i
    new_pairs = tuple(sorted(
        (tuple(sorted(perm[i] for i in p)), t) for p, t in pairs))
    new_mono = tuple(mono[inv[v]] for v in range(n))
    return new_pairs, new_mono


def _orbit_size(perms, pairs, mono):
    """排布在给定置换集合下的轨道大小（BFS）。"""
    start = (pairs, mono)
    seen = {start}
    frontier = [start]
    for arr in frontier:
        for g in perms:
            nxt = _apply_perm(g, arr[0], arr[1])
            if nxt not in seen:
                seen.add(nxt)
                frontier.append(nxt)
    return len(seen)


def _canonical_under(perms, pairs, mono):
    best = None
    for g in perms:
        cand = _apply_perm(g, pairs, mono)
        if best is None or cand < best:
            best = cand
    return best


class TestGroupDefinitions(unittest.TestCase):
    """群的定义必须满足组合学前提：R ⊆ F、|F| = |R| 或 2|R|。"""

    def test_group_sizes(self):
        for geometry, (r_size, f_size) in GROUP_SIZES.items():
            with self.subTest(geometry=geometry):
                geo = GEOMETRIES[geometry]
                self.assertEqual(len(geo["rotations"]), r_size)
                self.assertEqual(len(geo["full"]), f_size)

    def test_rotations_are_a_subgroup_of_full(self):
        for geometry, geo in GEOMETRIES.items():
            with self.subTest(geometry=geometry):
                rot, full = set(geo["rotations"]), set(geo["full"])
                self.assertTrue(rot.issubset(full))
                # R 要么等于 F（该构型永不手性），要么是 F 的指数 2 子群
                self.assertIn(len(full), (len(rot), 2 * len(rot)))

    def test_identity_is_a_rotation(self):
        for geometry, geo in GEOMETRIES.items():
            with self.subTest(geometry=geometry):
                self.assertIn(tuple(range(geo["n"])), geo["rotations"])

    def test_square_planar_has_no_improper_operations(self):
        self.assertEqual(GEOMETRIES["square_planar"]["improper"], ())

    def test_geometry_order_has_no_duplicates(self):
        self.assertEqual(len(GEOMETRY_ORDER), len(set(GEOMETRY_ORDER)))
        self.assertEqual(set(GEOMETRY_ORDER), set(GEOMETRIES))


class TestMonodentateCounts(unittest.TestCase):
    """单齿配体的经典计数，全部与教材结果一致。"""

    def test_textbook_counts(self):
        for geometry, ligands, geom, pairs, chem in MONODENTATE_CASES:
            with self.subTest(geometry=geometry, ligands=ligand_label(ligands)):
                result = enumerate_complexes(geometry, ligands)
                self.assertEqual(result["geometric_isomers"], geom)
                self.assertEqual(result["chiral_pairs"], pairs)
                self.assertEqual(result["chemical_isomers"], chem)

    def test_chiral_pairs_match_chiral_isomers(self):
        for geometry, ligands, _, _, _ in MONODENTATE_CASES:
            with self.subTest(geometry=geometry, ligands=ligand_label(ligands)):
                result = enumerate_complexes(geometry, ligands)
                chiral = [item for item in result["isomers"] if item["chiral"]]
                self.assertEqual(len(chiral), 2 * result["chiral_pairs"])
                self.assertEqual(
                    result["chemical_isomers"],
                    len(result["isomers"]) - result["chiral_pairs"])

    def test_octahedral_ma4b2_is_cis_and_trans(self):
        result = enumerate_complexes("octahedral", {"A": 4, "B": 2})
        self.assertEqual(len(result["isomers"]), 2)
        self.assertTrue(all(not item["chiral"] for item in result["isomers"]))
        sets = [vertices_with_label(item, "B") for item in result["isomers"]]
        # 一个 B 对相对（trans），一个 B 对相邻（cis）
        self.assertEqual(sum(1 for s in sets if s in OCTAHEDRAL_OPPOSITE), 1)
        self.assertEqual(sum(1 for s in sets if s not in OCTAHEDRAL_OPPOSITE), 1)

    def test_octahedral_ma3b3_is_fac_and_mer(self):
        result = enumerate_complexes("octahedral", {"A": 3, "B": 3})
        self.assertEqual(len(result["isomers"]), 2)
        sets = [vertices_with_label(item, "B") for item in result["isomers"]]
        # fac：三个 B 两两相邻（不含相对位置对）；mer：含一对相对位置
        has_opposite = [
            any(frozenset((a, b)) in OCTAHEDRAL_OPPOSITE
                for a in s for b in s if a < b)
            for s in sets]
        self.assertEqual(sorted(has_opposite), [False, True])


class TestBidentateCounts(unittest.TestCase):
    """双齿螯合配体的计数（en 占两个相邻配位点）。"""

    def test_textbook_counts(self):
        for geometry, ligands, bidentate, geom, pairs, chem in BIDENTATE_CASES:
            with self.subTest(geometry=geometry,
                              ligands=ligand_label(ligands, bidentate)):
                result = enumerate_complexes(geometry, ligands, bidentate)
                self.assertEqual(result["geometric_isomers"], geom)
                self.assertEqual(result["chiral_pairs"], pairs)
                self.assertEqual(result["chemical_isomers"], chem)

    def test_octahedral_en3_is_delta_lambda_pair(self):
        result = enumerate_complexes("octahedral", {}, {"en": 3})
        self.assertEqual(len(result["isomers"]), 2)
        self.assertTrue(all(item["chiral"] for item in result["isomers"]))
        self.assertEqual(result["chiral_pairs"], 1)
        self.assertEqual(result["chemical_isomers"], 1)
        first, second = result["isomers"]
        self.assertEqual(first["enantiomer_index"], second["index"])
        self.assertEqual(second["enantiomer_index"], first["index"])

    def test_tetrahedral_and_square_planar_enAB_are_achiral(self):
        """C2 旋转 / 正方形对角镜面交换 A、B，使排布与镜像旋转等价。"""
        for geometry in ("tetrahedral", "square_planar"):
            with self.subTest(geometry=geometry):
                result = enumerate_complexes(
                    geometry, {"A": 1, "B": 1}, {"en": 1})
                self.assertEqual(result["geometric_isomers"], 1)
                self.assertEqual(result["chiral_pairs"], 0)


class TestChiralityCrossCheck(unittest.TestCase):
    """独立验证手性判定：手性 ⇔ |F 轨道| = 2 × |R 轨道|。

    轨道大小用本文件自己的实现计算（不复用枚举模块的 _apply/_canonical）。
    """

    CASES = [(g, lig, {}) for g, lig, *_ in MONODENTATE_CASES] + \
            [(g, lig, bi) for g, lig, bi, *_ in BIDENTATE_CASES]

    def test_full_orbit_is_twice_rotation_orbit_iff_chiral(self):
        for geometry, ligands, bidentate in self.CASES:
            result = enumerate_complexes(geometry, ligands, bidentate)
            geo = GEOMETRIES[geometry]
            for item in result["isomers"]:
                pairs, mono = item["arrangement"]
                r_size = _orbit_size(geo["rotations"], pairs, mono)
                f_size = _orbit_size(geo["full"], pairs, mono)
                expected = 2 * r_size if item["chiral"] else r_size
                with self.subTest(geometry=geometry,
                                  ligands=ligand_label(ligands, bidentate),
                                  index=item["index"]):
                    self.assertEqual(f_size, expected)

    def test_mirror_of_mirror_returns_to_same_rotation_orbit(self):
        """R 是 F 的指数 2 子群，任意非正当操作 g0 满足 g0² ∈ R。"""
        for geometry, ligands, bidentate in self.CASES:
            result = enumerate_complexes(geometry, ligands, bidentate)
            geo = GEOMETRIES[geometry]
            if not geo["improper"]:
                continue
            g0 = geo["improper"][0]
            for item in result["isomers"]:
                pairs, mono = item["arrangement"]
                once = _apply_perm(g0, pairs, mono)
                twice = _apply_perm(g0, once[0], once[1])
                with self.subTest(geometry=geometry, index=item["index"]):
                    self.assertEqual(
                        _canonical_under(geo["rotations"], pairs, mono),
                        _canonical_under(geo["rotations"], twice[0], twice[1]))

    def test_enantiomer_partner_is_mirror_orbit(self):
        """对映体配对：镜面像的旋转轨道应恰是配对对象。"""
        for geometry, ligands, bidentate in self.CASES:
            result = enumerate_complexes(geometry, ligands, bidentate)
            geo = GEOMETRIES[geometry]
            if not geo["improper"]:
                continue
            g0 = geo["improper"][0]
            for item in result["isomers"]:
                if not item["chiral"]:
                    continue
                pairs, mono = item["arrangement"]
                mirrored = _apply_perm(g0, pairs, mono)
                mirror_can = _canonical_under(
                    geo["rotations"], mirrored[0], mirrored[1])
                partner = result["isomers"][item["enantiomer_index"] - 1]
                with self.subTest(geometry=geometry, index=item["index"]):
                    self.assertEqual(mirror_can, partner["canonical"])


class TestDeterminism(unittest.TestCase):
    """枚举结果跨进程必须逐字一致。

    候选排布曾用 set 遍历（哈希随机化使每个进程的迭代顺序不同），
    导致"首个代表排布"漂移、输出顺序每次运行都不一样。此测试用
    子进程复现跨进程场景，锁住这个回归。
    """

    SCRIPT = (
        "import sys, json\n"
        "sys.path.insert(0, 'src')\n"
        "from isomer.complexes import enumerate_complexes\n"
        "r = enumerate_complexes('octahedral', {'A': 2, 'B': 2, 'C': 2})\n"
        "print(json.dumps([(i['chiral'], i['description'], i['enantiomer_index'])\n"
        "                  for i in r['isomers']], ensure_ascii=False))\n"
    )

    def test_output_is_identical_across_processes(self):
        env = dict(os.environ)
        env["PYTHONIOENCODING"] = "utf-8"
        outputs = set()
        for _ in range(3):
            proc = subprocess.run(
                [sys.executable, "-c", self.SCRIPT],
                capture_output=True, text=True, encoding="utf-8",
                cwd=ROOT, env=env, timeout=120)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            outputs.add(proc.stdout)
        self.assertEqual(len(outputs), 1,
                         "不同进程的输出不一致：\n%s"
                         % "\n---\n".join(sorted(outputs)))


class TestEnantiomerPairing(unittest.TestCase):
    """对映体配对在结构上必须自洽。"""

    CASES = TestChiralityCrossCheck.CASES

    def test_pairing_is_mutual_and_complete(self):
        for geometry, ligands, bidentate in self.CASES:
            result = enumerate_complexes(geometry, ligands, bidentate)
            isomers = result["isomers"]
            chiral = [item for item in isomers if item["chiral"]]
            self.assertEqual(len(chiral), 2 * result["chiral_pairs"])
            for item in isomers:
                with self.subTest(geometry=geometry, index=item["index"]):
                    if item["chiral"]:
                        partner = isomers[item["enantiomer_index"] - 1]
                        self.assertTrue(partner["chiral"])
                        self.assertIsNot(partner, item)
                        self.assertEqual(
                            partner["enantiomer_index"], item["index"])
                    else:
                        self.assertIsNone(item["enantiomer_index"])

    def test_indexes_are_sequential_and_descriptions_unique(self):
        for geometry, ligands, bidentate in self.CASES:
            with self.subTest(geometry=geometry,
                              ligands=ligand_label(ligands, bidentate)):
                result = enumerate_complexes(geometry, ligands, bidentate)
                isomers = result["isomers"]
                self.assertEqual([item["index"] for item in isomers],
                                 list(range(1, len(isomers) + 1)))
                self.assertEqual(len({item["description"] for item in isomers}),
                                 len(isomers))

    def test_counts_are_consistent_with_isomer_list(self):
        for geometry, ligands, bidentate in self.CASES:
            with self.subTest(geometry=geometry,
                              ligands=ligand_label(ligands, bidentate)):
                result = enumerate_complexes(geometry, ligands, bidentate)
                self.assertEqual(result["geometric_isomers"],
                                 len(result["isomers"]))
                self.assertEqual(
                    result["chemical_isomers"],
                    len(result["isomers"]) - result["chiral_pairs"])


class TestParseAndErrors(unittest.TestCase):
    def test_parse_ligand_counts(self):
        self.assertEqual(parse_ligand_counts("NH3:4,Cl:2"),
                         {"NH3": 4, "Cl": 2})
        self.assertEqual(parse_ligand_counts("en"), {"en": 1})
        self.assertEqual(parse_ligand_counts("A:2,,B:1"), {"A": 2, "B": 1})
        self.assertEqual(parse_ligand_counts(" A : 3 , B "), {"A": 3, "B": 1})
        self.assertEqual(parse_ligand_counts("A:2,A:1"), {"A": 3})
        self.assertEqual(parse_ligand_counts(""), {})
        self.assertEqual(parse_ligand_counts(None), {})

    def test_parse_rejects_bad_input(self):
        for text in ("A:x", "A:0", "A:-1", ":2", "A:2,:"):
            with self.subTest(text=text):
                with self.assertRaises(ComplexError):
                    parse_ligand_counts(text)

    def test_occupancy_must_match_coordination_number(self):
        with self.assertRaises(ComplexError) as caught:
            enumerate_complexes("octahedral", {"A": 2, "B": 2})
        self.assertIn("配位点", str(caught.exception))

    def test_ligand_cannot_be_both_monodentate_and_bidentate(self):
        with self.assertRaises(ComplexError) as caught:
            enumerate_complexes("octahedral", {"A": 4, "B": 2}, {"B": 1})
        self.assertIn("既是单齿又是双齿", str(caught.exception))

    def test_at_least_one_ligand_is_required(self):
        with self.assertRaises(ComplexError):
            enumerate_complexes("octahedral", {})

    def test_unknown_geometry_is_rejected(self):
        with self.assertRaises(ComplexError) as caught:
            enumerate_complexes("dodecahedral", {"A": 2, "B": 2})
        self.assertIn("未知构型", str(caught.exception))

    def test_check_occupancy_returns_vertex_counts(self):
        self.assertEqual(
            check_occupancy("octahedral", {"A": 4, "B": 2}), (6, 6))


class TestSvgRendering(unittest.TestCase):
    """SVG 必须是良构 XML；手性异构体渲染成镜像对并排图。"""

    SVG_CASES = [
        ("tetrahedral", {"A": 1, "B": 1, "C": 1, "D": 1}, {}),
        ("square_planar", {"A": 2, "B": 2}, {}),
        ("trigonal_bipyramidal", {"A": 1, "B": 1, "C": 1, "D": 1, "E": 1}, {}),
        ("square_pyramidal", {"A": 3}, {"en": 1}),
        ("octahedral", {"A": 2, "B": 2, "C": 2}, {}),
        ("octahedral", {}, {"en": 3}),
        ("trigonal_prismatic", {"A": 4, "B": 2}, {}),
    ]

    def test_every_isomer_renders_well_formed_svg(self):
        for geometry, ligands, bidentate in self.SVG_CASES:
            result = enumerate_complexes(geometry, ligands, bidentate)
            svgs = render_complex_isomers(result)
            self.assertEqual(len(svgs), len(result["isomers"]))
            for item, svg_text in zip(result["isomers"], svgs):
                with self.subTest(geometry=geometry, index=item["index"]):
                    root = ET.fromstring(svg_text)
                    self.assertEqual(root.tag,
                                     "{http://www.w3.org/2000/svg}svg")
                    self.assertIn("M</text>", svg_text)
                    if item["chiral"]:
                        self.assertIn("对映体①", svg_text)
                        self.assertIn("对映体②（镜像）", svg_text)
                    else:
                        self.assertNotIn("对映体", svg_text)

    def _achiral_svg(self, geometry, ligands, bidentate):
        """取一个非手性异构体的 SVG（手性的是镜像对图，含两个金属球）。"""
        result = enumerate_complexes(geometry, ligands, bidentate)
        for item, svg_text in zip(result["isomers"], render_complex_isomers(result)):
            if not item["chiral"]:
                return svg_text
        self.fail("{} 没有非手性异构体".format(geometry))

    def test_ball_and_stick_style(self):
        """球棍风格：金属球 + 配体球 + 普通连线键，无楔形/虚线/辅助轮廓。"""
        svg_text = self._achiral_svg("octahedral", {"A": 2, "B": 2, "C": 2}, {})
        root = ET.fromstring(svg_text)
        ns = "{http://www.w3.org/2000/svg}"
        # 金属球（渐变灰）+ 6 个单齿配体球；所有球都用径向渐变着立体感
        fills = [c.get("fill") for c in root.iter(ns + "circle")]
        self.assertEqual(fills.count("url(#g-m)"), 1)
        self.assertEqual(len(fills), 7)
        self.assertTrue(all(f.startswith("url(#g-") for f in fills))
        grads = [g.get("id") for g in root.iter(ns + "radialGradient")]
        self.assertIn("g-m", grads)
        self.assertEqual(len(grads), 4)  # 金属 + A/B/C 各一个渐变
        # 球旁标签：三种配体名各出现
        for label in ("A", "B", "C"):
            self.assertIn(">{}</text>".format(label), svg_text)
        # 键是棍状（底杆 + 高光两层描边）：6 条 M–L 键 × 2 层；
        # 透视下键宽随深度变化（底杆 3.4×(0.6+0.4n) ∈ [2.04, 3.4]，高光 ×0.42）
        lines = list(root.iter(ns + "line"))
        self.assertEqual(len(lines), 12)
        widths = [float(l.get("stroke-width")) for l in lines]
        base = sorted(widths)[6:]
        highlight = sorted(widths)[:6]
        self.assertTrue(all(2.0 <= w <= 3.5 for w in base))
        self.assertTrue(all(w < 1.6 for w in highlight))
        # 透视投影：近处球半径 > 远处球半径（≥3 种不同半径）
        radii = {c.get("r") for c in root.iter(ns + "circle")}
        self.assertGreaterEqual(len(radii), 3)
        # 不允许楔形多边形、虚线或辅助轮廓线
        self.assertNotIn("<polygon", svg_text)
        self.assertNotIn("stroke-dasharray", svg_text)

    def test_bidentate_arc_and_label(self):
        """双齿配体：两个供体球 + 向外拱起的棍状弧管 + 弧外侧配体名。"""
        svg_text = self._achiral_svg("square_pyramidal", {"A": 3}, {"en": 1})
        root = ET.fromstring(svg_text)
        ns = "{http://www.w3.org/2000/svg}"
        circles = list(root.iter(ns + "circle"))
        # 1 个金属球 + 3 个单齿 A 球 + en 的 2 个供体球
        self.assertEqual(len(circles), 6)
        fills = [c.get("fill") for c in circles]
        self.assertEqual(fills.count("url(#g-m)"), 1)
        # en 的 2 个供体球与弧线同色；渐变 id 按名称排序分配（A → g-l0，en → g-l1）
        self.assertEqual(fills.count("url(#g-l1)"), 2)
        self.assertIn(">en</text>", svg_text)
        # 弧管也是棍状：底弧 + 高光弧两层
        paths = list(root.iter(ns + "path"))
        self.assertEqual(len(paths), 2)
        # 弧管两端画到供体球球心（线"插进球里"）
        donor = [c for c in circles if c.get("fill") == "url(#g-l1)"]
        d = paths[0].get("d")
        parts = d.split()
        start, end = (float(parts[1]), float(parts[2])), \
            (float(parts[6]), float(parts[7]))
        centers = {(float(c.get("cx")), float(c.get("cy"))) for c in donor}
        self.assertIn(start, centers)
        self.assertIn(end, centers)
        # 弧管深度取两球更远者 +ε，排序后先于两球绘制（球覆盖线端）
        result = enumerate_complexes("square_pyramidal", {"A": 3}, {"en": 1})
        arrangement = next(i["arrangement"] for i in result["isomers"]
                           if not i["chiral"])
        items = _view_items("square_pyramidal", arrangement,
                            {"A": "#a1a1aa", "en": "#a1a1aa"},
                            {"A": "g-l0", "en": "g-l1"},
                            False, VIEW_YAW, VIEW_PITCH)
        proj = _project_vertices("square_pyramidal", False, VIEW_YAW,
                                 VIEW_PITCH)
        chelate_depth = next(i[1] for i in items if i[0] == "chelate")
        pair = arrangement[0][0][0]
        self.assertGreater(chelate_depth, proj[pair[0]][3])
        self.assertGreater(chelate_depth, proj[pair[1]][3])

    def test_ligand_labels_are_xml_escaped(self):
        """配体名是用户输入，必须转义（与网页端 textContent 防线一致）。"""
        result = enumerate_complexes("tetrahedral", {"A<B": 2, "C": 2})
        svg_text = render_complex_isomers(result)[0]
        ET.fromstring(svg_text)  # 未转义会直接解析失败
        self.assertIn("A&lt;B", svg_text)
        self.assertNotIn("A<B", svg_text)


class TestComplex3D(unittest.TestCase):
    """3D 渲染管线：透视投影、画家算法、旋转帧序列与镜像关系。"""

    def test_perspective_near_vertex_looks_larger(self):
        """yaw=pitch=0 时 +z 顶点朝向相机，scale 应大于 −z 顶点。"""
        proj = _project_vertices("octahedral", False, 0.0, 0.0)
        self.assertGreater(proj[4][2], proj[5][2])  # 4=+z 近，5=−z 远
        # 深度 = CAMERA_D − z，scale = CAMERA_D / depth
        self.assertAlmostEqual(proj[4][3], CAMERA_D - 1.0)
        self.assertAlmostEqual(proj[4][2], CAMERA_D / (CAMERA_D - 1.0))

    def test_depth_sorted_painter_algorithm(self):
        """所有构型的所有异构体：绘制元素按深度降序（远在前）。"""
        for geometry, ligands, bidentate in TestSvgRendering.SVG_CASES:
            result = enumerate_complexes(geometry, ligands, bidentate)
            colors = ligand_colors(
                set(result["ligands"]) | set(result["bidentate"]))
            gids = _gradient_ids(colors)
            for item in result["isomers"]:
                with self.subTest(geometry=geometry, index=item["index"]):
                    items = _view_items(geometry, item["arrangement"], colors,
                                        gids, False, 25.0, 20.0)
                    depths = [d for _, d, _ in items]
                    self.assertTrue(all(a >= b for a, b in
                                        zip(depths, depths[1:])))
                    # 金属球深度恒为 CAMERA_D
                    metal = [(t, d) for t, d, _ in items if t == "metal"]
                    self.assertEqual(metal, [("metal", CAMERA_D)])

    def test_octahedral_metal_is_occluded_midway(self):
        """八面体斜视时金属球应位于远、近配体球之间。"""
        result = enumerate_complexes("octahedral", {"A": 4, "B": 2}, {})
        colors = ligand_colors(set(result["ligands"]))
        items = _view_items("octahedral", result["isomers"][0]["arrangement"],
                            colors, _gradient_ids(colors), False, 25.0, 20.0)
        sphere_depths = [d for t, d, _ in items if t == "sphere"]
        self.assertGreater(max(sphere_depths), CAMERA_D)
        self.assertLess(min(sphere_depths), CAMERA_D)

    def test_rotation_frames_well_formed_and_distinct(self):
        """每帧都是良构 XML；帧 0 与主视图一致；旋转后帧之间互不相同。"""
        result = enumerate_complexes("octahedral", {"A": 2, "B": 2, "C": 2}, {})
        svgs = render_complex_isomers(result)
        frames_all = render_isomer_frames_all(result)
        self.assertEqual(len(frames_all), len(result["isomers"]))
        for item, svg_text, frames in zip(result["isomers"], svgs,
                                          frames_all):
            with self.subTest(index=item["index"]):
                self.assertEqual(len(frames), FRAME_COUNT)
                self.assertEqual(frames[0], svg_text)
                for frame in frames:
                    ET.fromstring(frame)
                    self.assertEqual(ET.fromstring(frame).tag,
                                     "{http://www.w3.org/2000/svg}svg")
                self.assertGreater(len(set(frames)), 1)  # 确实在转
        # 手性异构体的每一帧都是镜像对并排图
        chiral = enumerate_complexes("octahedral", {}, {"en": 3})
        first = render_isomer_frames_all(chiral)[0]
        self.assertTrue(all("对映体②（镜像）" in f for f in first))

    def test_mirror_is_negated_x_before_rotation(self):
        """镜像 = 先取反 x 坐标再旋转（yaw=pitch=0 时两者相等）。"""
        self.assertEqual(_rotate((1.0, 2.0, 3.0), True, 0.0, 0.0),
                         _rotate((-1.0, 2.0, 3.0), False, 0.0, 0.0))
        # 绕 y 轴转满 360° 回到原方向（帧序列循环闭合的几何基础）
        import math
        from isomer.complex_svg import VIEW_YAW, VIEW_PITCH
        for p in ((1.0, 0.5, -0.25), (0.0, -1.0, 1.0), (0.3, 0.3, 0.3)):
            self.assertEqual(
                _rotate(p, False, VIEW_YAW + 360.0, VIEW_PITCH),
                _rotate(p, False, VIEW_YAW, VIEW_PITCH))

    def test_depth_cueing_changes_opacity_and_width(self):
        """远球更透明、键更细：opacity 与键宽都随深度连续变化。"""
        result = enumerate_complexes("octahedral", {"A": 4, "B": 2}, {})
        svg_text = render_complex_isomers(result)[0]
        root = ET.fromstring(svg_text)
        ns = "{http://www.w3.org/2000/svg}"
        opacities = {c.get("opacity") for c in root.iter(ns + "circle")
                     if c.get("opacity")}
        self.assertGreaterEqual(len(opacities), 3)
        widths = {l.get("stroke-width") for l in root.iter(ns + "line")}
        self.assertGreaterEqual(len(widths), 3)

    def test_trigonal_prism_is_eclipsed_translation(self):
        """三棱柱：下三角是上三角沿 z 的平移（3 在 0 正下方），且等边。"""
        import math

        model = _MODEL3D["trigonal_prismatic"]
        for i in range(3):
            upper = model[i]
            lower = model[i + 3]
            self.assertAlmostEqual(upper[0], lower[0])  # 同一 x、y
            self.assertAlmostEqual(upper[1], lower[1])
            self.assertGreater(upper[2], lower[2])      # 上三角在 z 上方
        sides = [math.dist(model[a], model[b])
                 for a, b in ((0, 1), (1, 2), (2, 0))]
        self.assertAlmostEqual(min(sides), max(sides), places=4)

    def test_all_spheres_inside_figure_bounds(self):
        """所有构型 × 16 帧 × 镜像：配体球（含半径）整体落在图幅内。"""
        for geometry, model in _MODEL3D.items():
            for i in range(FRAME_COUNT):
                yaw = VIEW_YAW + 360.0 * i / FRAME_COUNT
                for mirror in (False, True):
                    for vertex, p3 in model.items():
                        with self.subTest(geometry=geometry, frame=i,
                                          mirror=mirror, vertex=vertex):
                            x, y, scale, depth = _project(
                                _rotate(p3, mirror, yaw, VIEW_PITCH),
                                CENTER, 52.0)
                            r = SPHERE_R * scale
                            self.assertGreaterEqual(x, r)
                            self.assertGreaterEqual(y, r)
                            self.assertLessEqual(x + r, FIG_W)
                            self.assertLessEqual(y + r, FIG_W)


def run_cli(argv):
    """执行 ``main(argv)``，返回 ``(退出码, stdout, stderr)``。"""
    out, err = io.StringIO(), io.StringIO()
    with redirect_stdout(out), redirect_stderr(err):
        code = cli_main(argv)
    return code, out.getvalue(), err.getvalue()


class TestCliComplex(unittest.TestCase):
    def test_overview_lists_all_geometries(self):
        code, out, err = run_cli(["complex"])
        self.assertEqual(code, 0)
        self.assertEqual(err, "")
        self.assertIn("支持的配位构型", out)
        for name in ("四面体", "平面正方形", "三角双锥", "四方锥",
                     "八面体", "三棱柱"):
            self.assertIn(name, out)
        self.assertIn("可螯合位置对", out)

    def test_enumeration_prints_summary_and_isomer_lines(self):
        code, out, err = run_cli(["complex", "octahedral", "A:4,B:2"])
        self.assertEqual(code, 0)
        self.assertEqual(err, "")
        self.assertIn("几何异构体 2 个；对映体 0 对", out)
        self.assertIn("化学异构体 2 个", out)
        self.assertEqual(out.count("[非手性]"), 2)

    def test_chiral_isomers_are_tagged_and_paired(self):
        code, out, _ = run_cli(["complex", "tetrahedral", "A,B,C,D"])
        self.assertEqual(code, 0)
        self.assertIn("对映体 1 对", out)
        self.assertIn("[手性]", out)
        self.assertIn("互为对映体", out)

    def test_bidentate_only_input_works(self):
        """只有 --bidentate 而没有单齿配体时不应当崩溃。"""
        code, out, err = run_cli(["complex", "octahedral", "--bidentate", "en:3"])
        self.assertEqual(code, 0)
        self.assertEqual(err, "")
        self.assertIn("几何异构体 2 个；对映体 1 对", out)

    def test_json_output(self):
        code, out, _ = run_cli(["complex", "tetrahedral", "A,B,C,D", "--json"])
        self.assertEqual(code, 0)
        payload = json.loads(out)
        self.assertEqual(payload["geometric_isomers"], 2)
        self.assertEqual(payload["chiral_pairs"], 1)
        self.assertEqual(len(payload["isomers"]), 2)
        for key in ("index", "chiral", "description", "enantiomer_index"):
            self.assertIn(key, payload["isomers"][0])
        self.assertEqual([item["index"] for item in payload["isomers"]], [1, 2])

    def test_svg_writes_one_file_per_isomer(self):
        tmp = tempfile.mkdtemp(prefix="complex-svg-test-")
        try:
            target = os.path.join(tmp, "out")
            code, out, _ = run_cli(
                ["complex", "octahedral", "A:4,B:2", "--svg", target])
            self.assertEqual(code, 0)
            self.assertIn("已写出 2 张图", out)
            files = sorted(os.listdir(target))
            self.assertEqual(files, ["isomer_01.svg", "isomer_02.svg"])
            with open(os.path.join(target, files[0]), encoding="utf-8") as handle:
                self.assertIn("<svg", handle.read())
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    def test_bad_input_exits_two_with_explanation(self):
        cases = [
            (["complex", "octahedral", "A:2,B:2"], "配位点"),
            (["complex", "octahedral", "A:x"], "数量应为整数"),
            (["complex", "octahedral", "A:4,B:2", "--bidentate", "B:1"],
             "既是单齿又是双齿"),
        ]
        for argv, fragment in cases:
            with self.subTest(argv=argv):
                code, out, err = run_cli(argv)
                self.assertEqual(code, 2)
                self.assertEqual(out, "")
                self.assertIn("配合物输入有误", err)
                self.assertIn(fragment, err)

    def test_unknown_geometry_is_argparse_error(self):
        with self.assertRaises(SystemExit) as caught:
            run_cli(["complex", "dodecahedral", "A,B"])
        self.assertEqual(caught.exception.code, 2)


class TestComplexDataCards(unittest.TestCase):
    """data/complexes.json 数据卡片的完整性、匹配与 CLI/网页接入。"""

    def test_data_file_integrity(self):
        import math

        cards = all_cards()
        self.assertEqual(len(cards), 12)
        self.assertEqual(len({card["formula"] for card in cards}), 12)
        for card in cards:
            with self.subTest(formula=card["formula"]):
                self.assertIn(card["geometry"], GEOMETRY_ORDER)
                self.assertEqual(
                    card["doi"],
                    "10.1007/978-3-540-44694-1_{}".format(card["chapter"] + 1))
                values = card["values"]
                self.assertTrue(values)
                for value in values:
                    self.assertIsInstance(value["cgs"], (int, float))
                    self.assertIsInstance(value["si"], (int, float))
                    # SI 列 = 4π × cgs 列（允许原表的舍入差）
                    self.assertLess(
                        abs(value["si"] - 4 * math.pi * value["cgs"]),
                        0.005 * value["si"] + 0.5)
                    self.assertTrue(value.get("refs"))
                self.assertTrue(card.get("references"))
                # 配体组成与配位数一致
                occupancy = (sum(card.get("ligands", {}).values())
                             + 2 * sum(card.get("bidentate", {}).values()))
                self.assertEqual(occupancy, GEOMETRIES[card["geometry"]]["n"])

    def test_meta_attribution(self):
        from isomer.complex_data import load

        meta = load().get("meta", {})
        self.assertEqual(meta.get("card_count"), 12)
        self.assertIn("Landolt", meta.get("source_title", ""))
        self.assertEqual(meta.get("publisher"), "Springer")
        self.assertIn("Springer 2007", meta.get("copyright", ""))
        self.assertIn("journalpermissions@springernature.com",
                      "\n".join(meta.get("notes", [])))

    def test_match_cards_exact_composition(self):
        # 组成与数据卡片一致才命中；键名区分大小写
        nh3 = match_cards("octahedral", {"NH3": 6})
        self.assertEqual([c["formula"] for c in nh3], ["[Co(NH3)6]Cl3"])
        self.assertEqual(match_cards("octahedral", {"nh3": 6}), [])
        # 同一组成可对应多张卡片（中心金属不同）
        cn6 = match_cards("octahedral", {"CN": 6})
        self.assertEqual({c["formula"] for c in cn6},
                         {"K3[Co(CN)6]", "K4[Fe(CN)6]"})
        # 顺/反铂两张卡片
        pt = match_cards("square_planar", {"Cl": 2, "NH3": 2})
        self.assertEqual({c["formula"] for c in pt},
                         {"cis-[PtCl2(NH3)2]", "trans-[PtCl2(NH3)2]"})
        # 双齿 en:3 与 Fe(CO)5、K2[HgI4]
        en3 = match_cards("octahedral", {}, {"en": 3})
        self.assertEqual([c["formula"] for c in en3], ["[Co(en)3]Cl3"])
        self.assertEqual(match_cards("trigonal_bipyramidal", {"CO": 5})[0]["formula"],
                         "Fe(CO)5")
        self.assertEqual(match_cards("tetrahedral", {"I": 4})[0]["formula"],
                         "K2[HgI4]")
        # 没有卡片时返回空列表，不报错
        self.assertEqual(match_cards("octahedral", {"A": 4, "B": 2}), [])
        self.assertEqual(match_cards("trigonal_prismatic", {"NH3": 6}), [])

    def test_cli_prints_matched_cards(self):
        code, out, err = run_cli(["complex", "octahedral", "NH3:6"])
        self.assertEqual(code, 0)
        self.assertEqual(err, "")
        self.assertIn("数据卡片", out)
        self.assertIn("[Co(NH3)6]Cl3", out)
        self.assertIn("六氨合钴", out)
        self.assertIn("10.1007/978-3-540-44694-1_606", out)
        self.assertIn("87.7", out)
        self.assertIn("1102.514", out)

    def test_cli_no_cards_for_unmatched_composition(self):
        code, out, _ = run_cli(["complex", "octahedral", "A:4,B:2"])
        self.assertEqual(code, 0)
        self.assertNotIn("数据卡片", out)

    def test_cli_data_flag_lists_all_cards(self):
        code, out, err = run_cli(["complex", "--data"])
        self.assertEqual(code, 0)
        self.assertEqual(err, "")
        self.assertIn("共 12 张", out)
        self.assertIn("Landolt", out)
        self.assertIn("Springer", out)
        for formula in ("[Co(NH3)6]Cl3", "[Co(en)3]Cl3", "K4[Fe(CN)6]",
                        "cis-[PtCl2(NH3)2]", "K2[HgI4]", "Fe(CO)5"):
            self.assertIn(formula, out)
        # 多值卡片两个数值与条件都列出
        self.assertIn("261.0", out)
        self.assertIn("dissolved in ethyl alcohol", out)

    def test_server_payload_includes_cards(self):
        payload = build_complex_payload("octahedral", "NH3:6", "")
        self.assertEqual([c["formula"] for c in payload["data_cards"]],
                         ["[Co(NH3)6]Cl3"])
        meta = payload["data_meta"]
        self.assertIn("Landolt", meta["source_title"])
        self.assertIn("10⁻⁶ cm³ mol⁻¹", meta["unit_cgs"])
        self.assertIn("Springer 2007", meta["copyright"])
        self.assertTrue(all(item.get("svg") for item in payload["isomers"]))
        # 3D 旋转帧：每个异构体 FRAME_COUNT 帧，帧 0 与主视图一致
        self.assertEqual(payload["frame_count"], FRAME_COUNT)
        for item in payload["isomers"]:
            frames = item.get("frames")
            self.assertIsNotNone(frames)
            self.assertEqual(len(frames), FRAME_COUNT)
            self.assertEqual(frames[0], item["svg"])
        # 未命中时返回空列表而不是缺字段
        plain = build_complex_payload("octahedral", "A:4,B:2", "")
        self.assertEqual(plain["data_cards"], [])
        self.assertTrue(plain["data_meta"]["notes"])


if __name__ == "__main__":
    unittest.main()
