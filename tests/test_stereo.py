"""立体化学：CIP 优先级、图上的 R/S 是否与楔形/散列一致、异构体计数。

R/S 的检查**不调用** ``isomer.stereo`` 的判定函数：优先级由测试手写，几何
直接取自画法坐标，按"最低优先配体背向观察者、其余三者顺时针为 R"的定义
另算一遍。坐标是 SVG 坐标，y 轴向下。
"""

import _bootstrap  # noqa: F401  —— 必须先于 isomer 导入

import unittest

from isomer.graph import Skeleton
from isomer.layout import layout
from isomer.smiles import parse_smiles
from isomer.stereo import (
    _ligand_key,
    rs_labels,
    stereocenters,
    stereoisomer_count,
    stereoisomer_draws,
)


def handedness(center, ligands, positions, heights, hydrogen=None):
    """由立体坐标判 R/S。``ligands`` 按优先级降序；含隐式氢时只给三个。"""
    cx, cy = positions[center]

    def vector(point, z):
        return (point[0] - cx, -(point[1] - cy), z)  # y 翻成向上

    points = [vector(positions[v], heights.get(v, 0.0)) for v in ligands]
    if len(points) == 3:
        points.append(hydrogen if hydrogen else (0.0, 0.0, -20.0))
    low = points[3]
    a, b, c = [tuple(p[k] - low[k] for k in range(3)) for p in points[:3]]
    det = (a[0] * (b[1] * c[2] - b[2] * c[1])
           - a[1] * (b[0] * c[2] - b[2] * c[0])
           + a[2] * (b[0] * c[1] - b[1] * c[0]))
    return "R" if det < 0 else "S"


#: (名称, 骨架, 手性中心, 按 CIP 降序的碳配体)，优先级为手工判定
CASES = [
    ("3-甲基己烷",
     Skeleton(7, [(0, 1, 1), (1, 2, 1), (2, 3, 1), (3, 4, 1), (4, 5, 1), (2, 6, 1)]),
     2, (3, 1, 6)),  # 丙基 > 乙基 > 甲基
    ("3-甲基-1-戊烯",
     Skeleton(6, [(0, 1, 2), (1, 2, 1), (2, 3, 1), (3, 4, 1), (2, 5, 1)]),
     2, (1, 3, 5)),  # 乙烯基 > 乙基 > 甲基
    ("3,4,4-三甲基-1-戊烯",
     Skeleton(8, [(0, 1, 2), (1, 2, 1), (2, 3, 1), (3, 4, 1), (3, 5, 1),
                  (3, 6, 1), (2, 7, 1)]),
     2, (3, 1, 7)),  # 叔丁基 > 乙烯基 > 甲基
    ("3-甲基-3-乙基-1-己烯",
     Skeleton(9, [(0, 1, 2), (1, 2, 1), (2, 3, 1), (3, 4, 1), (4, 5, 1),
                  (2, 6, 1), (6, 7, 1), (2, 8, 1)]),
     2, (1, 3, 6, 8)),  # 乙烯基 > 丙基 > 乙基 > 甲基，季碳无氢
]


class TestLabelsMatchTheDrawing(unittest.TestCase):
    def test_flat_drawing(self):
        """默认画法：隐式氢在纸面后方。"""
        for name, skeleton, center, ligands in CASES:
            if len(ligands) != 3:
                continue
            with self.subTest(name):
                positions = layout(skeleton)
                self.assertEqual(rs_labels(skeleton, positions)[center],
                                 handedness(center, ligands, positions, {}))

    def test_wedge_and_hash_drawing(self):
        for name, skeleton, center, ligands in CASES:
            draws = stereoisomer_draws(skeleton)
            self.assertEqual({d["rs"][center] for _, d, _, _ in draws}, {"R", "S"})
            for _, draw, label, _ in draws:
                with self.subTest(name, label=label):
                    heights = {}
                    heights.update((v, 20.0) for c, v in draw["wedges"] if c == center)
                    heights.update((v, -20.0) for c, v in draw["hashes"] if c == center)
                    hydrogen = None
                    for c, tip in draw["h_wedges"]:
                        if c == center:
                            x, y = draw["positions"][center]
                            hydrogen = (tip[0] - x, -(tip[1] - y), 20.0)
                    self.assertEqual(
                        draw["rs"][center],
                        handedness(center, ligands, draw["positions"], heights, hydrogen))


class TestCipPriority(unittest.TestCase):
    def test_substituent_order(self):
        """常见取代基的优先级，由高到低（SMILES 首个碳是连接点的甲基）。"""
        ordered = [
            ("乙炔基", "CC#C"), ("叔丁基", "CC(C)(C)C"), ("乙烯基", "CC=C"),
            ("异丙基", "CC(C)C"), ("异丁基", "CCC(C)C"), ("丙基", "CCCC"),
            ("乙基", "CCC"), ("甲基", "CC"),
        ]
        keys = [_ligand_key(parse_smiles(text).adjacency(), 1, 0)
                for _, text in ordered]
        for (high, _), (low, _), a, b in zip(ordered, ordered[1:], keys, keys[1:]):
            with self.subTest("{} > {}".format(high, low)):
                self.assertGreater(a, b)

    def test_branches_are_not_pooled_within_a_sphere(self):
        # 3-戊基与 1,2-二甲基丙基：各球层的键数相同，但不是同一个取代基
        skeleton = parse_smiles("CC(C(CC)CC)C(C)C(C)C")
        self.assertEqual([c for c, _ in stereocenters(skeleton)], [1, 7])


class TestCounts(unittest.TestCase):
    def test_textbook_counts(self):
        for name, text, expected in (
            ("2-丁烯", "CC=CC", 2),
            ("3-甲基己烷", "CCC(C)CCC", 2),
            ("3,4-二甲基己烷", "CCC(C)C(C)CC", 3),
            ("1,2-二甲基环丙烷", "CC1CC1C", 3),
            # 对称分子里成对的单元必须一起交换：(2^4 + 2^2) / 2 = 10
            ("4,5-二甲基-2,6-辛二烯", "CC=CC(C)C(C)C=CC", 10),
            ("3,4,5,6-四甲基辛烷", "CCC(C)C(C)C(C)C(C)CC", 10),
        ):
            with self.subTest(name):
                self.assertEqual(stereoisomer_count(parse_smiles(text)), expected)


if __name__ == "__main__":
    unittest.main()
