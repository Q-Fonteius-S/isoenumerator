"""stereo.py 冒烟测试：教科书计数 + R/S、Z/E 标注约定（手摆坐标锚定）。"""

import sys

sys.path.insert(0, "src")

from isomer.graph import Skeleton
from isomer.stereo import (
    is_meso_configuration,
    mirror_bits,
    rs_labels,
    stereocenters,
    stereogenic_double_bonds,
    stereoisomer_count,
    ze_labels,
)

failures = 0


def check(name, got, want):
    global failures
    ok = got == want
    print(("PASS " if ok else "FAIL ") + name + "  got={} want={}".format(got, want))
    if not ok:
        failures += 1


# ---------- 教科书立体异构体计数 ----------

# 3-甲基己烷：链 0-1-2-3-4-5，甲基在 2 → 1 个手性中心 → 对映体 2 种
s = Skeleton(7, [(0, 1, 1), (1, 2, 1), (2, 3, 1), (3, 4, 1), (4, 5, 1), (2, 6, 1)]).validate()
check("3-甲基己烷 中心数", len(stereocenters(s)), 1)
check("3-甲基己烷 中心顶点", [c for c, _ in stereocenters(s)], [2])
check("3-甲基己烷 异构体数", stereoisomer_count(s), 2)

# 3,4-二甲基己烷：甲基在 2、3 → 2 个等价中心 → RR/SS 对 + meso = 3
s = Skeleton(8, [(0, 1, 1), (1, 2, 1), (2, 3, 1), (3, 4, 1), (4, 5, 1), (2, 6, 1), (3, 7, 1)]).validate()
check("3,4-二甲基己烷 中心数", len(stereocenters(s)), 2)
check("3,4-二甲基己烷 异构体数", stereoisomer_count(s), 3)
check("3,4-二甲基己烷 meso 判定", is_meso_configuration(s, (1, -1)), True)
check("3,4-二甲基己烷 对映体判定", is_meso_configuration(s, (1, 1)), False)
check("3,4-二甲基己烷 镜像取反", mirror_bits(s, (1, -1)), (-1, 1))

# 2-丁烯 CH3-CH=CH-CH3 → 1 个顺反双键 → 2
s = Skeleton(4, [(0, 1, 1), (1, 2, 2), (2, 3, 1)]).validate()
check("2-丁烯 双键数", len(stereogenic_double_bonds(s)), 1)
check("2-丁烯 双键位置", stereogenic_double_bonds(s), [(1, 2)])
check("2-丁烯 异构体数", stereoisomer_count(s), 2)

# 1,2-二甲基环丙烷：环 0-1-2，甲基在 0、1 → 顺式 meso + 反式对映体 = 3
s = Skeleton(5, [(0, 1, 1), (1, 2, 1), (2, 0, 1), (0, 3, 1), (1, 4, 1)]).validate()
check("1,2-二甲基环丙烷 中心数", len(stereocenters(s)), 2)
check("1,2-二甲基环丙烷 异构体数", stereoisomer_count(s), 3)

# 2-甲基丁烷：两个相同甲基 → 无手性中心 → 1
s = Skeleton(5, [(0, 1, 1), (1, 2, 1), (2, 3, 1), (2, 4, 1)]).validate()
check("2-甲基丁烷 中心数", len(stereocenters(s)), 0)
check("2-甲基丁烷 异构体数", stereoisomer_count(s), 1)

# 甲基环己烷：两条环路径相同 → 无手性中心 → 1
s = Skeleton(7, [(0, 1, 1), (1, 2, 1), (2, 3, 1), (3, 4, 1), (4, 5, 1), (5, 0, 1), (0, 6, 1)]).validate()
check("甲基环己烷 中心数", len(stereocenters(s)), 0)
check("甲基环己烷 异构体数", stereoisomer_count(s), 1)

# 丙二烯 CH2=C=CH2：累积双键 → 不算立体源 → 1
s = Skeleton(3, [(0, 1, 2), (1, 2, 2)]).validate()
check("丙二烯 双键数", len(stereogenic_double_bonds(s)), 0)
check("丙二烯 异构体数", stereoisomer_count(s), 1)

# 环己烯：6 元环内双键锁死为顺式 → 1
s = Skeleton(6, [(0, 1, 2), (1, 2, 1), (2, 3, 1), (3, 4, 1), (4, 5, 1), (5, 0, 1)]).validate()
check("环己烯 双键数", len(stereogenic_double_bonds(s)), 0)
check("环己烯 异构体数", stereoisomer_count(s), 1)

# 环辛烯：8 元环内双键有顺反 → 2
s = Skeleton(8, [(0, 1, 2), (1, 2, 1), (2, 3, 1), (3, 4, 1), (4, 5, 1), (5, 6, 1), (6, 7, 1), (7, 0, 1)]).validate()
check("环辛烯 双键数", len(stereogenic_double_bonds(s)), 1)
check("环辛烯 异构体数", stereoisomer_count(s), 2)

# 3-甲基-2-戊烯：C1-C2=C3(-CH3)-C4-C5 → C3 是 sp2 不算中心，只有顺反 → 2
s = Skeleton(6, [(0, 1, 1), (1, 2, 2), (2, 3, 1), (3, 4, 1), (2, 5, 1)]).validate()
check("3-甲基-2-戊烯 中心数", len(stereocenters(s)), 0)
check("3-甲基-2-戊烯 双键数", len(stereogenic_double_bonds(s)), 1)
check("3-甲基-2-戊烯 异构体数", stereoisomer_count(s), 2)

# 4-甲基-2-己烯：C1-C2=C3-C4(-CH3)-C5-C6 → 中心 × 顺反 → 2×2 = 4
s = Skeleton(7, [(0, 1, 1), (1, 2, 2), (2, 3, 1), (3, 4, 1), (4, 5, 1), (3, 6, 1)]).validate()
check("4-甲基-2-己烯 中心数", len(stereocenters(s)), 1)
check("4-甲基-2-己烯 双键数", len(stereogenic_double_bonds(s)), 1)
check("4-甲基-2-己烯 异构体数", stereoisomer_count(s), 4)
check("4-甲基-2-己烯 镜像保留双键符号", mirror_bits(s, (1, 1)), (-1, 1))

# ---------- R/S 标注约定（SVG 坐标，y 轴向下） ----------

# 3-甲基己烷中心 2：配体序 l1=3（长链）、l2=1、l3=6（甲基）、H 在后。
# 画面上 l1 在上、l2 在右、l3 在左下 → 顺时针 → R。y 向下，所以"上"是负值。
s = Skeleton(7, [(0, 1, 1), (1, 2, 1), (2, 3, 1), (3, 4, 1), (4, 5, 1), (2, 6, 1)]).validate()
pos = {0: (2, -1), 1: (1, 0), 2: (0, 0), 3: (0, -1), 4: (0, -2), 5: (0, -3),
       6: (-0.5, 0.5)}
check("R/S 顺时针→R", rs_labels(s, pos)[2], "R")
pos[1], pos[6] = pos[6], pos[1]
check("R/S 逆时针→S", rs_labels(s, pos)[2], "S")

# ---------- Z/E 标注约定 ----------

# 2-丁烯 u=1, v=2：两端高优先取代基（甲基）同侧 → Z，异侧 → E。
s = Skeleton(4, [(0, 1, 1), (1, 2, 2), (2, 3, 1)]).validate()
pos_z = {0: (0, 1), 1: (0, 0), 2: (1, 0), 3: (1, 1)}
check("Z/E 同侧→Z", ze_labels(s, pos_z)[(1, 2)], "Z")
pos_e = {0: (0, 1), 1: (0, 0), 2: (1, 0), 3: (1, -1)}
check("Z/E 异侧→E", ze_labels(s, pos_e)[(1, 2)], "E")

print()
print("FAILURES:", failures)
sys.exit(1 if failures else 0)
