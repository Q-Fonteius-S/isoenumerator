"""双环烷烃（圈秩 2、全单键）的枚举。

双环骨架剥叶后的核心只有三种形态（度数和 = 2n+2 且最小度 ≥ 2 唯一决定，
见 :mod:`isomer.canonical`），枚举按形态分别构造：

1. **θ 图**：两个 3 度顶点 u、v 被三条内部不相交的路径连接。路径长度
   ``p1 ≤ p2 ≤ p3``；``p = 1`` 表示 u–v 直达边（``p1 = p2 = 1`` 会出现
   平行边，排除）。悬挂树按剩余价分配：u、v 最多 1 个孩子，路径内部
   顶点最多 2 个。注意等长路径上悬挂树的交换是真实同构（θ 的同构群
   允许任意置换路径），会在生成侧产生重复，由规范形去重统一吸收——
   所以这里的 ``collisions`` 不恒为 0，与环烷烃枚举不同。

2. **8 字形**：一个 4 度顶点 w 连着两个环，环长 ``k1 ≤ k2``。w 把环钉死，
   环上其余顶点是一段路径，只能翻转、不能旋转，用路径最小表示筛选；``k1 == k2`` 时两环可互换，只保留珠子序列
   不降的一种次序。

3. **哑铃型**：两个 3 度顶点 a、b 各在一个环上，由桥连接，``L ≥ 0`` 是桥
   上中间碳的个数。``L = 0`` 表示 a、b 直接成键（如联环丙烷），两环没有
   公共顶点，仍是哑铃而不是 θ 图。每个环的珠子带一个"附着点"
   标记珠：标记钉死旋转自由度，合法对称只剩"穿过标记珠的翻转"，
   用与规范形一致的 ``{恒等, 翻转}`` 最小表示筛选；两环 + 桥的整体
   方向再按规范形的"两端最小拼接"筛选一次，保证每个同构类只生成
   一个代表。

三种形态的核心互不同构（度分布不同，θ 与哑铃各有 2 个 3 度顶点但
路径数不同），不会互相碰撞；所有候选统一交给
:func:`~isomer.canonical.bicyclic_canonical` 去重作为最终保险。
"""

from __future__ import annotations

from itertools import product

from .canonical import bicyclic_canonical, path_min
from .graph import MAX_VALENCE, Skeleton
from .rings import attached_pool, compositions
from .trees import tree_key


def _marked_min(beads):
    """带一个标记珠（beads[0]）的环在 ``{恒等, 穿标记翻转}`` 下的最小表示。

    与 :func:`~isomer.canonical._marked_necklace_min` 取同样的候选集，
    这样生成侧的筛选与规范形完全一致：珠子序列已是最小表示时，规范形
    直接等于本序列的拼接。
    """
    reflected = (beads[0],) + tuple(reversed(beads[1:]))
    return reflected if reflected < beads else beads


def _assemble(core_bonds, parents):
    """把核心键与各核心顶点的悬挂树组装成 :class:`~isomer.graph.Skeleton`。

    ``parents[i]`` 是核心顶点 ``i`` 的悬挂有根树（根即顶点 i 自己）。
    """
    counter = [len(parents)]
    bonds = list(core_bonds)

    def graft(subtree, parent):
        for child in subtree:
            index = counter[0]
            counter[0] += 1
            bonds.append((parent, index, 1))
            graft(child, index)

    for vertex, tree in enumerate(parents):
        graft(tree, vertex)
    return Skeleton(counter[0], bonds)


def _theta(carbons, keep):
    """θ 图核心：三条 u–v 路径，长度 p1 ≤ p2 ≤ p3。"""
    for p1 in range(1, carbons):
        for p2 in range(p1, carbons):
            if p1 == 1 and p2 == 1:
                continue
            for p3 in range(p2, carbons - p1 - p2 + 2):
                core = p1 + p2 + p3 - 1
                extra = carbons - core
                # 顶点 0 和 core-1 是 u、v（最多 1 个悬挂孩子），路径内部
                # 顶点最多 2 个。路径 1 的内部顶点占 1..p1-1，路径 2 占
                # p1..p1+p2-2，路径 3 占 p1+p2-1..core-2。
                caps = [1] + [2] * (core - 2) + [1]
                core_bonds = []
                for offset, length in (
                    (0, p1), (p1 - 1, p2), (p1 + p2 - 2, p3)
                ):
                    if length == 1:
                        core_bonds.append((0, core - 1, 1))
                        continue
                    first = offset + 1
                    core_bonds.append((0, first, 1))
                    for i in range(length - 2):
                        core_bonds.append((first + i, first + i + 1, 1))
                    core_bonds.append((first + length - 2, core - 1, 1))
                for comp in compositions(extra, core):
                    pools = [attached_pool(x, cap)
                             for x, cap in zip(comp, caps)]
                    if any(not pool for pool in pools):
                        continue
                    for picked in product(*pools):
                        keep(_assemble(core_bonds, picked))


def _two_cycle_bonds(n1, n2):
    """8 字形的核心键：顶点 0 是 4 度顶点，环 1 占 1..n1，环 2 占 n1+1..n1+n2。"""
    bonds = []
    for start, size in ((1, n1), (n1 + 1, n2)):
        for i in range(size - 1):
            bonds.append((start + i, start + i + 1, 1))
        bonds.append((0, start, 1))
        bonds.append((0, start + size - 1, 1))
    return bonds


def _figure8(carbons, keep):
    """8 字形核心：4 度顶点 w 连着两个环，环长 k1 ≤ k2。"""
    for k1 in range(3, carbons + 1):
        for k2 in range(k1, carbons + 1):
            core = k1 + k2 - 1
            if core > carbons:
                break
            n1, n2 = k1 - 1, k2 - 1
            extra = carbons - core
            for e1 in range(extra + 1):
                e2 = extra - e1
                for comp1 in compositions(e1, n1):
                    pools1 = [attached_pool(x, MAX_VALENCE - 2)
                              for x in comp1]
                    if any(not pool for pool in pools1):
                        continue
                    for picked1 in product(*pools1):
                        beads1 = tuple(tree_key(tree) for tree in picked1)
                        if path_min(beads1) != beads1:
                            continue
                        for comp2 in compositions(e2, n2):
                            pools2 = [attached_pool(x, MAX_VALENCE - 2)
                                      for x in comp2]
                            if any(not pool for pool in pools2):
                                continue
                            for picked2 in product(*pools2):
                                beads2 = tuple(tree_key(tree)
                                               for tree in picked2)
                                if path_min(beads2) != beads2:
                                    continue
                                if k1 == k2 and beads1 > beads2:
                                    continue
                                keep(_assemble(
                                    _two_cycle_bonds(n1, n2),
                                    ((),) + picked1 + picked2))


def _dumbbell_bonds(k1, k2, L):
    """哑铃核心键：a=0、环 1 占 1..k1-1、桥占 k1..k1+L-1、b=k1+L、环 2 接着排。

    ``L = 0`` 时桥上没有中间碳，a 与 b 直接成键。
    """
    bonds = []
    for i in range(k1 - 2):
        bonds.append((1 + i, 2 + i, 1))
    bonds.append((0, 1, 1))
    bonds.append((0, k1 - 1, 1))
    b = k1 + L
    bonds.append((0, k1, 1))  # L = 0 时 k1 就是 b
    for i in range(L):
        bonds.append((k1 + i, k1 + i + 1, 1))
    first2 = b + 1
    for i in range(k2 - 2):
        bonds.append((first2 + i, first2 + i + 1, 1))
    bonds.append((b, first2, 1))
    bonds.append((b, first2 + k2 - 2, 1))
    return bonds


def _dumbbell(carbons, keep):
    """哑铃核心：两环各带一个 3 度附着点，由含 L ≥ 0 个中间碳的桥连接。"""
    for k1 in range(3, carbons + 1):
        for k2 in range(3, carbons + 1):
            for L in range(carbons + 1):
                core = k1 + k2 + L
                if core > carbons:
                    break
                extra = carbons - core
                caps = ([1] + [2] * (k1 - 1) + [2] * L +
                        [1] + [2] * (k2 - 1))
                for comp in compositions(extra, core):
                    pools = [attached_pool(x, cap)
                             for x, cap in zip(comp, caps)]
                    if any(not pool for pool in pools):
                        continue
                    for picked in product(*pools):
                        beads1 = (tree_key(picked[0]) + "*",) + tuple(
                            tree_key(tree) for tree in picked[1:k1])
                        if _marked_min(beads1) != beads1:
                            continue
                        attach2 = k1 + L
                        beads2 = (tree_key(picked[attach2]) + "*",) + tuple(
                            tree_key(tree) for tree in picked[attach2 + 1:])
                        if _marked_min(beads2) != beads2:
                            continue
                        bridge = [tree_key(picked[k1 + i]) for i in range(L)]
                        cyc_a = "{}:{}".format(k1, ",".join(beads1))
                        cyc_b = "{}:{}".format(k2, ",".join(beads2))
                        bridge_up = "{}:{}".format(L, ",".join(bridge))
                        bridge_down = "{}:{}".format(
                            L, ",".join(reversed(bridge)))
                        if (cyc_a + "|" + bridge_up + "|" + cyc_b >
                                cyc_b + "|" + bridge_down + "|" + cyc_a):
                            continue
                        keep(_assemble(_dumbbell_bonds(k1, k2, L), picked))


def bicyclics(carbons, stats=None):
    """``CnH(2n-2)`` 中圈秩为 2、全单键的骨架，即双环烷烃。

    ``stats`` 若给出一个 dict，会写入 ``collisions``（规范形去重时发生的
    碰撞次数；θ 等长路径的悬挂树交换会产生重复生成，因此它不恒为 0）
    和 ``scanned``（构造过的候选骨架数）。
    """
    unique = {}
    collisions = 0
    scanned = 0

    def keep(skeleton):
        nonlocal collisions, scanned
        scanned += 1
        key = bicyclic_canonical(skeleton)
        if key in unique:
            collisions += 1
        else:
            unique[key] = skeleton

    _theta(carbons, keep)
    _figure8(carbons, keep)
    _dumbbell(carbons, keep)

    if stats is not None:
        stats["collisions"] = collisions
        stats["scanned"] = scanned
    return [unique[key] for key in sorted(unique)]
