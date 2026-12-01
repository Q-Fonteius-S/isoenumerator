"""烷烃（无环饱和烃）、单烯烃、二烯烃与炔烃的枚举。

**为什么不直接搜边集**：n 个顶点的完全图有 C(n,2) 条边，暴力枚举子集是
2^(n(n-1)/2)，n=10 时约 3.5×10^13，完全不可行。

**这里用的构造**：任何有根树都唯一分解为"根 + 孩子的多重集"。于是

1. 按顶点数从小到大递推：``size`` 个顶点的有根树 = 根 + 若干个更小的
   子树，子树顶点数构成 ``size-1`` 的一个整数拆分；
2. 同尺寸的子树之间无序，所以用**可重复组合**（而不是排列）来选，
   从源头消除"交换孩子顺序"造成的重复；
3. 孩子按规范串升序排列，于是每棵有根树恰好被生成一次；
4. 度数约束靠参数控制：根最多 4 个孩子，非根顶点最多 3 个孩子
   （它还有一个父亲，总度数才不超过碳的四价）。

这样得到的是**有根**树且无重复；无根树还需要按规范形去重——同一棵无根树
会以"分别以每个顶点为根"的形式出现多次。
"""

from __future__ import annotations

from functools import lru_cache
from itertools import combinations_with_replacement, product

from .canonical import BOND_MARK, acyclic_canonical, acyclic_canonical_from_adjacency
from .graph import MAX_VALENCE, Skeleton

SINGLE = BOND_MARK[1]


def tree_key(tree):
    """有根树（嵌套元组表示）的规范串，与 :mod:`isomer.canonical` 完全一致。

    刻意用同一套编码，这样环枚举里的"项链最小表示"筛选和规范化去重
    可以在同一个字符串空间里比较，重复计数应恒为 0（测试里会断言）。
    """
    return "(" + "".join(SINGLE + tree_key(child) for child in tree) + ")"


def partitions(total, max_parts, max_part=None):
    """把 ``total`` 拆成至多 ``max_parts`` 个正整数，按非增序产出。

    拆分（partition）而非合成（composition）——孩子的顺序无意义，
    用非增序就自动去掉了排列重复。
    """
    if max_part is None:
        max_part = total
    if total == 0:
        yield ()
        return
    if max_parts <= 0 or max_part <= 0:
        return
    for first in range(min(total, max_part), 0, -1):
        for rest in partitions(total - first, max_parts - 1, first):
            yield (first,) + rest


@lru_cache(maxsize=None)
def rooted_trees(size, root_children_max):
    """``size`` 个顶点、根最多 ``root_children_max`` 个孩子的全部有根树。

    返回嵌套元组的元组：叶子是 ``()``，内部结点是排好序的孩子元组。
    结果互不同构，且覆盖所有同构类各一次。
    """
    if size < 1 or root_children_max < 0:
        return ()
    if size == 1:
        return ((),)

    pool = {s: rooted_trees(s, MAX_VALENCE - 1) for s in range(1, size)}
    result = []
    for parts in partitions(size - 1, root_children_max):
        groups = []
        for part in parts:
            if groups and groups[-1][0] == part:
                groups[-1][1] += 1
            else:
                groups.append([part, 1])
        choices = [
            tuple(combinations_with_replacement(pool[part], count))
            for part, count in groups
        ]
        for picked in product(*choices):
            children = [tree for group in picked for tree in group]
            children.sort(key=tree_key)
            result.append(tuple(children))
    return tuple(result)


def adjacency_from_rooted(tree):
    """把嵌套元组表示的有根树直接展开成邻接表。

    去重阶段只需要邻接表，不需要完整的 :class:`~isomer.graph.Skeleton`
    （后者带键的规范化、frozenset、价键校验）。候选树的数量是同构类数量的
    十几倍，所以这里走轻量路径，只为去重后的"幸存者"构造 Skeleton。
    """
    adjacency = []

    def walk(subtree):
        index = len(adjacency)
        adjacency.append([])
        for child in subtree:
            child_index = walk(child)
            adjacency[index].append((child_index, 1))
            adjacency[child_index].append((index, 1))
        return index

    walk(tree)
    for row in adjacency:
        row.sort()
    return tuple(tuple(row) for row in adjacency)


def bonds_from_adjacency(adjacency):
    """邻接表 → 规范化键列表 ``[(u, v, order), ...]``，``u < v``。"""
    bonds = []
    for u, row in enumerate(adjacency):
        for v, order in row:
            if u < v:
                bonds.append((u, v, order))
    return bonds


def skeleton_from_rooted(tree):
    """把嵌套元组表示的有根树展开成 :class:`~isomer.graph.Skeleton`。"""
    adjacency = adjacency_from_rooted(tree)
    return Skeleton(len(adjacency), bonds_from_adjacency(adjacency))


def _alkane_adjacencies(carbons):
    """``{规范形: 邻接表}``，覆盖 CnH(2n+2) 的全部同构类各一次。

    单独抽出来是因为 :func:`alkenes` 要在烷烃的基础上改键级，直接用邻接表
    比反复构造 Skeleton 快得多。
    """
    unique = {}
    for tree in rooted_trees(carbons, MAX_VALENCE):
        adjacency = adjacency_from_rooted(tree)
        unique.setdefault(acyclic_canonical_from_adjacency(adjacency), adjacency)
    return unique


def alkanes(carbons):
    """``CnH(2n+2)`` 的全部碳骨架，即烷烃的构造异构体。

    先用有根树生成（无重复），再对无根同构去重。返回值按规范形排序，
    因此同一碳数下多次调用的顺序是稳定的。
    """
    unique = _alkane_adjacencies(carbons)
    return [
        Skeleton(carbons, bonds_from_adjacency(unique[key])) for key in sorted(unique)
    ]


def alkenes(carbons):
    """``CnH(2n)`` 中含一个碳碳双键、无环的骨架，即单烯烃。

    任何单烯烃把双键降为单键后就是一棵度数 ≤4 的树，所以直接复用烷烃的
    结果，逐条边尝试升级为双键即可——不会漏（每个单烯烃都由它的骨架树产生），
    也不会重（重复交给规范形去重处理）。

    升级前要检查两端碳的价：全单键时价 = 度数，升为双键后要 +1，
    必须仍不超过四价，所以只有两端度数都 ≤3 的边才能升级。
    """
    unique = {}
    for adjacency in _alkane_adjacencies(carbons).values():
        degrees = [len(row) for row in adjacency]
        bonds = bonds_from_adjacency(adjacency)
        for target in bonds:
            u, v = target[0], target[1]
            if degrees[u] >= MAX_VALENCE or degrees[v] >= MAX_VALENCE:
                continue
            candidate = Skeleton(
                carbons,
                [(a, b, 2 if (a, b) == (u, v) else order) for a, b, order in bonds],
            )
            unique.setdefault(acyclic_canonical(candidate), candidate)
    return [unique[key] for key in sorted(unique)]


def alkynes(carbons):
    """``CnH(2n-2)`` 中含一个碳碳三键、无环的骨架，即炔烃。

    任何炔烃把三键降为单键后就是一棵度数 ≤4 的树。三键本身占 3 个价，
    端点除三键外至多再连 1 个邻居——只有两端度数都 ≤2 的边才能升级。
    """
    unique = {}
    for adjacency in _alkane_adjacencies(carbons).values():
        degrees = [len(row) for row in adjacency]
        bonds = bonds_from_adjacency(adjacency)
        for target in bonds:
            u, v = target[0], target[1]
            if degrees[u] > 2 or degrees[v] > 2:
                continue
            candidate = Skeleton(
                carbons,
                [(a, b, 3 if (a, b) == (u, v) else order) for a, b, order in bonds],
            )
            unique.setdefault(acyclic_canonical(candidate), candidate)
    return [unique[key] for key in sorted(unique)]


def dienes(carbons):
    """``CnH(2n-2)`` 中含两个碳碳双键、无环的骨架，即二烯烃（含累积二烯）。

    同样复用烷烃骨架树，任选两条**不同的**边升级为双键。每升一条双键，
    端点价 +1；两条升级边共用顶点时该顶点价 +2，即累积二烯 C=C=C——
    只有它度数恰为 2 时才不超四价。逐顶点按"度数 + 入射升级边数 ≤ 4"
    校验即可，无需特判。
    """
    unique = {}
    for adjacency in _alkane_adjacencies(carbons).values():
        degrees = [len(row) for row in adjacency]
        bonds = bonds_from_adjacency(adjacency)
        for i in range(len(bonds)):
            for j in range(i + 1, len(bonds)):
                e1 = (bonds[i][0], bonds[i][1])
                e2 = (bonds[j][0], bonds[j][1])
                extra = [0] * carbons
                for u, v in (e1, e2):
                    extra[u] += 1
                    extra[v] += 1
                if any(degrees[k] + extra[k] > MAX_VALENCE
                       for k in range(carbons)):
                    continue
                candidate = Skeleton(
                    carbons,
                    [(a, b, 2 if (a, b) in (e1, e2) else order)
                     for a, b, order in bonds],
                )
                unique.setdefault(acyclic_canonical(candidate), candidate)
    return [unique[key] for key in sorted(unique)]
