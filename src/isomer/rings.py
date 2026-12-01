"""环烷烃（单环饱和烃）与环烯烃（含一个环和一条碳碳双键）的枚举。

单环图 = 一个唯一的环 + 挂在环上各顶点的树。于是枚举分两步：

1. **定环**：环长 ``k`` 从 3 到 n。剩下 ``n-k`` 个碳作为悬挂树分配到 k 个
   环顶点上。环顶点已经用掉 2 个价在环上，所以它最多还能带 2 个孩子，
   对应 :func:`~isomer.trees.rooted_trees` 的 ``root_children_max=2``。
2. **去重（关键）**：环上的 k 个位置本身没有编号，一个分子的环可以旋转，
   也可以翻转，对称群是二面体群 ``D_k``（2k 个元素）。所以"悬挂树序列"
   是一个**项链**，同一条项链的所有旋转/翻转都对应同一个分子。
   这里用项链最小表示法：只保留在自己二面体轨道中字典序最小的序列。

因为唯一的环在同构映射下必然映到唯一的环，环长、环边键级和悬挂树的多重集
就是完整不变量，所以"轨道最小代表"与"分子同构类"是一一对应的——不需要再做
一次全局去重。:func:`cycloalkanes` / :func:`cycloalkenes` 内部仍然统计了一次
碰撞次数，测试里断言它恒为 0，作为对上面这个论证的独立检验。

环烯烃（含一个环和恰好一条碳碳双键）的双键位置有三种：环内（endo，
环上某条边）、环外（exo，环顶点与悬挂碳成键，如亚甲基环丙烷）、以及
离环更远的取代基内部（如乙烯基环丙烷）。与其对三种位置分别枚举，
:func:`cycloalkenes` 采用统一做法：先枚举全部环烷烃候选（环 + 饱和悬挂树，
经项链筛选），再对每个候选逐条单键尝试升为双键，交给规范形去重。
每个环烯烃把双键降级后必是某个环烷烃候选，所以不会漏。
"""

from __future__ import annotations

from itertools import product

from .canonical import necklace_min, unicyclic_canonical
from .graph import MAX_VALENCE, Skeleton
from .trees import tree_key, rooted_trees


def attached_pool(extra, children_max):
    """环顶点上悬挂 ``extra`` 个非环碳时，可选的悬挂树。

    返回的树**包含环顶点自己作为根**，所以顶点数是 ``extra + 1``。
    ``children_max`` 是该环顶点除环上键外还能使用的价数。
    ``extra = 0`` 时就是光秃秃的一个根，规范串为 ``"()"``。
    """
    return rooted_trees(extra + 1, children_max)


def compositions(total, parts):
    """把 ``total`` 拆成 ``parts`` 个非负整数的**有序**合成。

    这里必须有序：环上的位置在取商（模二面体群）之前是可区分的，
    去重交给项链最小表示来做。
    """
    if parts == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for rest in compositions(total - first, parts - 1):
            yield (first,) + rest


def build_ring(ring_size, attachments, ring_orders=None):
    """由环长、各环顶点悬挂树和环边键级构造骨架。

    ``attachments[i]`` 是 ``(tree, order)``：``tree`` 以环顶点 i 为根，
    它的孩子与根之间所有键的键级是 ``order``（普通悬挂为 1，环外双键为 2）。
    ``ring_orders[i]`` 是环边 ``(i, i+1)`` 的键级，缺省全是单键。
    """
    if ring_orders is None:
        ring_orders = [1] * ring_size
    bonds = [(i, (i + 1) % ring_size, ring_orders[i]) for i in range(ring_size)]
    counter = [ring_size]

    def graft(subtree, parent, order):
        # subtree 的根已经是 parent，只需要挂它的孩子
        for child in subtree:
            index = counter[0]
            counter[0] += 1
            bonds.append((parent, index, order))
            graft(child, index, 1)

    for vertex, (tree, order) in enumerate(attachments):
        graft(tree, vertex, order)
    return Skeleton(counter[0], bonds)


def cycloalkanes(carbons, stats=None):
    """``CnH(2n)`` 中含一个环、无双键的骨架，即环烷烃。

    ``stats`` 若给出一个 dict，会写入 ``collisions``（去重时发生的碰撞次数，
    理论上恒为 0）和 ``scanned``（项链筛选前扫描过的候选序列数）。
    """
    unique = {}
    collisions = 0
    scanned = 0
    for ring_size in range(3, carbons + 1):
        extra_total = carbons - ring_size
        for comp in compositions(extra_total, ring_size):
            choices = [attached_pool(extra, MAX_VALENCE - 2) for extra in comp]
            for picked in product(*choices):
                scanned += 1
                beads = tuple(tree_key(tree) for tree in picked)
                if necklace_min(beads) != beads:
                    continue
                skeleton = build_ring(ring_size, [(tree, 1) for tree in picked])
                key = unicyclic_canonical(skeleton)
                if key in unique:
                    collisions += 1
                else:
                    unique[key] = skeleton
    if stats is not None:
        stats["collisions"] = collisions
        stats["scanned"] = scanned
    return [unique[key] for key in sorted(unique)]


def cycloalkenes(carbons, stats=None):
    """``CnH(2n)`` 中含一个环、恰好一条碳碳双键的骨架，即环烯烃（广义）。

    双键可以在环上（环烯）、在环顶点与悬挂碳之间（亚甲基型）、或在悬挂
    取代基内部（乙烯基型）。统一做法：先枚举环烷烃候选（环 + 饱和悬挂树，
    经项链最小表示筛选），再对每个候选逐条单键尝试升为双键——每个环烯烃
    把双键降级后必是某个环烷烃候选，所以不会漏；重复交给
    :func:`~isomer.canonical.unicyclic_canonical`（环边键级 + 悬挂树键级都在
    规范形里）去重。

    升级前要检查两端碳的价：全单键时价 = 度数，升为双键后要 +1，必须仍
    不超过四价，所以只有两端度数都 ≤3 的键才能升级。

    ``stats`` 若给出，写入 ``collisions`` 与 ``scanned``：``scanned`` 是
    构造过的升级候选骨架数（不是饱和候选数）。
    """
    unique = {}
    collisions = 0
    scanned = 0

    def keep(skeleton):
        nonlocal collisions, scanned
        scanned += 1
        key = unicyclic_canonical(skeleton)
        if key in unique:
            collisions += 1
        else:
            unique[key] = skeleton

    for ring_size in range(3, carbons + 1):
        extra_total = carbons - ring_size
        for comp in compositions(extra_total, ring_size):
            choices = [attached_pool(extra, MAX_VALENCE - 2)
                       for extra in comp]
            if any(not pool for pool in choices):
                continue
            for picked in product(*choices):
                beads = tuple(tree_key(tree) for tree in picked)
                if necklace_min(beads) != beads:
                    continue
                saturated = build_ring(ring_size,
                                       [(tree, 1) for tree in picked])
                degrees = [0] * carbons
                for u, v, _ in saturated.bonds:
                    degrees[u] += 1
                    degrees[v] += 1
                for u, v, order in saturated.bonds:
                    if degrees[u] >= MAX_VALENCE or degrees[v] >= MAX_VALENCE:
                        continue
                    keep(Skeleton(
                        carbons,
                        [(a, b, 2 if (a, b) == (u, v) else o)
                         for a, b, o in saturated.bonds],
                    ))

    if stats is not None:
        stats["collisions"] = collisions
        stats["scanned"] = scanned
    return [unique[key] for key in sorted(unique)]
