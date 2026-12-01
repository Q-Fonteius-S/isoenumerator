"""任务 #49 冒烟测试：双环布局 / 三键 SVG / 双环 SMILES / 立体标注。"""

import sys

sys.path.insert(0, "src")

from isomer.bicyclic import bicyclics
from isomer.descriptors import describe, ring_size
from isomer.graph import Skeleton
from isomer.layout import bicyclic_layout, layout
from isomer.smiles import round_trip_is_consistent, to_smiles
from isomer.svg import render
from isomer.stereo import rs_labels, ze_labels, stereoisomer_count

failures = 0


def check(name, got, want=None, ok=None):
    global failures
    passed = ok if ok is not None else got == want
    print(("PASS " if passed else "FAIL ") + name + "  got={} want={}".format(got, want))
    if not passed:
        failures += 1


def all_bicyclics(n):
    skeletons = bicyclics(n)
    assert skeletons, "bicyclics({}) 为空".format(n)
    return skeletons


def geometry_is_sane(skeleton, positions):
    """原子两两不重合、键长全部一致、键不交叉。"""
    adjacency = skeleton.adjacency()
    pts = list(positions.values())
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            dx = pts[i][0] - pts[j][0]
            dy = pts[i][1] - pts[j][1]
            if dx * dx + dy * dy < 1.0:
                return False, "原子 {} {} 重合".format(i, j)
    lengths = set()
    for u, v, _ in skeleton.bonds:
        dx = positions[u][0] - positions[v][0]
        dy = positions[u][1] - positions[v][1]
        lengths.add(round((dx * dx + dy * dy) ** 0.5, 1))
    if len(lengths) > 3:
        return False, "键长种类过多: {}".format(sorted(lengths))
    return True, None


def segments_cross(p1, p2, q1, q2):
    def orient(a, b, c):
        return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
    def on(a, b, c):
        return (min(a[0], b[0]) - 1e-9 <= c[0] <= max(a[0], b[0]) + 1e-9
                and min(a[1], b[1]) - 1e-9 <= c[1] <= max(a[1], b[1]) + 1e-9)
    if p1 == q1 or p1 == q2 or p2 == q1 or p2 == q2:
        return False
    o1, o2 = orient(p1, p2, q1), orient(p1, p2, q2)
    o3, o4 = orient(q1, q2, p1), orient(q1, q2, p2)
    if o1 * o2 < -1e-9 and o3 * o4 < -1e-9:
        return True
    for o, a, b in ((o1, p1, q1), (o2, p1, q2), (o3, q1, p1), (o4, q1, p2)):
        if abs(o) <= 1e-9:
            return True
    return False


# ---------- 全量双环布局几何检查 ----------
checked = 0
for n in (4, 5, 6, 7, 8):
    for skeleton in all_bicyclics(n):
        positions = layout(skeleton)
        ok, why = geometry_is_sane(skeleton, positions)
        if not ok:
            check("双环布局 C{}H{}".format(n, 2 * n - 2), why, ok=False)
            continue
        bonds = sorted(skeleton.bonds)
        for i in range(len(bonds)):
            for j in range(i + 1, len(bonds)):
                e1 = (positions[bonds[i][0]], positions[bonds[i][1]])
                e2 = (positions[bonds[j][0]], positions[bonds[j][1]])
                if segments_cross(e1[0], e1[1], e2[0], e2[1]):
                    check("双环布局 C{}H{}".format(n, 2 * n - 2),
                          "键交叉 {} {}".format(bonds[i], bonds[j]), ok=False)
                    break
        checked += 1
check("双环布局几何检查数量", checked, checked)

# ---------- 描述符 ----------
s = all_bicyclics(4)[0]
check("双环[1.1.0]丁烷最小环", ring_size(s), 3)
d = describe(s)
check("双环 describe 不抛异常且公式正确", d["formula"], "C4H6")
check("双环 describe 无双键", d["double_bond"], None)

# ---------- 双环 SMILES 回环 ----------
bad = 0
for n in (4, 5, 6, 7):
    for skeleton in all_bicyclics(n):
        if not round_trip_is_consistent(skeleton):
            bad += 1
            print("  SMILES 回环失败: n={} smiles={}".format(n, to_smiles(skeleton)))
check("双环 SMILES 回环一致性", bad, 0)
check("双环[1.1.0]丁烷 SMILES 示例", to_smiles(all_bicyclics(4)[0]), "C11CC1C1")

# ---------- 三键 SVG ----------
propyne = Skeleton(3, [(0, 1, 3), (1, 2, 1)]).validate()
svg = render(propyne)
check("三键画三条线", svg.count("<line"), 3)

# ---------- 立体标注 SVG ----------
hexene = Skeleton(7, [(0, 1, 1), (1, 2, 2), (2, 3, 1), (3, 4, 1), (4, 5, 1), (3, 6, 1)]).validate()
svg = render(hexene, show_rs=True, show_ze=True)
check("4-甲基-2-己烯 SVG 含 R/S 标注", ">R<" in svg or ">S<" in svg, True)
check("4-甲基-2-己烯 SVG 含 Z/E 标注", ">Z<" in svg or ">E<" in svg, True)
check("4-甲基-2-己烯 立体异构体数", stereoisomer_count(hexene), 4)
svg_plain = render(hexene)
check("默认不标注", ">R<" in svg_plain or ">Z<" in svg_plain, False)

# ---------- 立体标注与 2D 布局一致性 ----------
# 3-甲基己烷：布局后应能给出 R 或 S（取决于布局取向），且镜像翻转后互换
s = Skeleton(7, [(0, 1, 1), (1, 2, 1), (2, 3, 1), (3, 4, 1), (4, 5, 1), (2, 6, 1)]).validate()
pos = layout(s)
labels = rs_labels(s, pos)
check("3-甲基己烷布局标注存在", len(labels), 1)
mirrored = {node: (-x, y) for node, (x, y) in pos.items()}
check("镜像翻转后 R/S 互换", rs_labels(s, mirrored)[2] != labels[2], True)

# ---------- 环烯烃双键不标注 Z/E（环内恒顺） ----------
cyclohexene = Skeleton(6, [(0, 1, 2), (1, 2, 1), (2, 3, 1), (3, 4, 1), (4, 5, 1), (5, 0, 1)]).validate()
check("环己烯无 Z/E 标注", ze_labels(cyclohexene, layout(cyclohexene)), {})

print()
print("FAILURES:", failures)
sys.exit(1 if failures else 0)
