"""环烷烃（单环饱和烃）的枚举。

单环图 = 一个唯一的环 + 挂在环上各顶点的树。于是枚举分两步：

1. **定环**：环长 ``k`` 从 3 到 n。剩下 ``n-k`` 个碳作为悬挂树分配到 k 个
   环顶点上。环顶点已经用掉 2 个价在环上，所以它最多还能带 2 个孩子，
   对应 :func:`~isomer.trees.rooted_trees` 的 ``root_children_max=2``。
2. **去重（关键）**：环上的 k 个位置本身没有编号，一个分子的环可以旋转，
   也可以翻转，对称群是二面体群 ``D_k``（2k 个元素）。所以"悬挂树序列"
   是一个**项链**，同一条项链的所有旋转/翻转都对应同一个分子。
   这里用项链最小表示法：只保留在自己二面体轨道中字典序最小的序列。

因为唯一的环在同构映射下必然映到唯一的环，环长和悬挂树的多重集就是完整
不变量，所以"轨道最小代表"与"分子同构类"是一一对应的——不需要再做一次
全局去重。:func:`cycloalkanes` 内部仍然统计了一次碰撞次数，测试里断言它
恒为 0，作为对上面这个论证的独立检验。
"""

from __future__ import annotations

from itertools import product

from .canonical import necklace_min, unicyclic_canonical
from .graph import MAX_VALENCE, Skeleton
from .trees import tree_key, rooted_trees


def attached_pool(extra):
    """环顶点上悬挂 ``extra`` 个非环碳时，可选的悬挂树。

    返回的树**包含环顶点自己作为根**，所以顶点数是 ``extra + 1``。
    ``extra = 0`` 时就是光秃秃的一个根，规范串为 ``"()"``。
    """
    return rooted_trees(extra + 1, MAX_VALENCE - 2)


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


def build_ring(ring_size, attachments):
    """由环长和各环顶点的悬挂树构造骨架。``attachments[i]`` 的根即环顶点 i。"""
    bonds = [(i, (i + 1) % ring_size, 1) for i in range(ring_size)]
    counter = [ring_size]

    def graft(subtree, parent):
        # subtree 的根已经是 parent，只需要挂它的孩子
        for child in subtree:
            index = counter[0]
            counter[0] += 1
            bonds.append((parent, index, 1))
            graft(child, index)

    for vertex, tree in enumerate(attachments):
        graft(tree, vertex)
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
            choices = [attached_pool(extra) for extra in comp]
            for picked in product(*choices):
                scanned += 1
                beads = tuple(tree_key(tree) for tree in picked)
                if necklace_min(beads) != beads:
                    continue
                skeleton = build_ring(ring_size, picked)
                key = unicyclic_canonical(skeleton)
                if key in unique:
                    collisions += 1
                else:
                    unique[key] = skeleton
    if stats is not None:
        stats["collisions"] = collisions
        stats["scanned"] = scanned
    return [unique[key] for key in sorted(unique)]
