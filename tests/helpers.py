"""交叉验证用的**独立**参考实现。

这里的两条路线刻意不复用 ``isomer`` 包里的枚举与规范化逻辑：

* :func:`brute_force` —— 从完全图 K_n 里直接穷举选边，再用连通性和价键
  规则过滤。慢得多，但思路直白，不共享任何代码路径。
* :func:`permutation_invariant` —— 对全部 n! 个顶点排列取最小键列表。这是
  暴力图同构，复杂度 O(n!)，只能用于 n ≤ 6，但它完全不依赖
  :mod:`isomer.canonical`，因此能真正独立地检验"规范形有没有把两个不同
  分子误判成同构"或"把同一个分子拆成两个类"。

两者一起构成对主算法的第三方复核。
"""

import _bootstrap  # noqa: F401  —— 必须在导入 isomer 之前执行

from itertools import combinations, permutations, product

from isomer.graph import GraphError, Skeleton

ALKANE = "alkane"
ALKENE = "alkene"
CYCLOALKANE = "cycloalkane"


def complete_graph_edges(carbons):
    return list(combinations(range(carbons), 2))


def brute_force(carbons, kind):
    """穷举所有满足边数要求的骨架（含重复、含同构），不做任何过滤。"""
    pairs = complete_graph_edges(carbons)
    if kind == ALKANE:
        edge_count, double_count = carbons - 1, 0
    elif kind == ALKENE:
        edge_count, double_count = carbons - 1, 1
    elif kind == CYCLOALKANE:
        edge_count, double_count = carbons, 0
    else:
        raise ValueError("未知的类别 {!r}".format(kind))
    if edge_count > len(pairs):
        return

    for chosen in combinations(pairs, edge_count):
        doubled_options = (
            combinations(chosen, double_count) if double_count else ((),)
        )
        for doubled in doubled_options:
            doubled_set = set(doubled)
            yield Skeleton(
                carbons,
                [(u, v, 2 if (u, v) in doubled_set else 1) for u, v in chosen],
            )


def valid_skeletons(carbons, kind, check_valence=True):
    """穷举 + 过滤：连通、（可选）不超价。

    边数已经保证了环数：``n-1`` 条边且连通 ⟹ 树；``n`` 条边且连通 ⟹ 恰好
    一个环（圈秩 = m - n + 1）。所以不需要再单独判断"有没有环"。

    ``check_valence=False`` 时只查连通性，用于校验穷举器本身（见
    :func:`count_labeled_trees`）。
    """
    for skeleton in brute_force(carbons, kind):
        try:
            if check_valence:
                skeleton.check_valences()
            if not skeleton.is_connected():
                continue
        except GraphError:
            continue
        yield skeleton


def permutation_invariant(skeleton):
    """暴力图同构不变量：所有顶点排列下的最小键列表。O(n!)，仅用于小规模。"""
    bonds = tuple(skeleton.bonds)
    best = None
    for perm in permutations(range(skeleton.n)):
        relabelled = tuple(
            sorted(
                (min(perm[u], perm[v]), max(perm[u], perm[v]), order)
                for u, v, order in bonds
            )
        )
        if best is None or relabelled < best:
            best = relabelled
    return best


def colour_invariant(skeleton):
    """与 :func:`permutation_invariant` 同义，但只排列"看起来一样"的顶点。

    先做颜色细化（反复用"自己的颜色 + 邻居的键级与颜色"重新分类），同构
    映射必然保持颜色，所以只需在每个颜色类内部取全排列。结果仍是精确的
    同构不变量，n = 8 也很快，且同样不依赖 ``isomer.canonical``。
    """
    adjacency = skeleton.adjacency()
    colours = [0] * skeleton.n
    while True:
        described = [
            (colours[i], tuple(sorted((o, colours[v]) for v, o in adjacency[i])))
            for i in range(skeleton.n)
        ]
        rank = {value: k for k, value in enumerate(sorted(set(described)))}
        refined = [rank[value] for value in described]
        if len(rank) == len(set(colours)):
            break
        colours = refined
    classes = [[i for i in range(skeleton.n) if refined[i] == c]
               for c in sorted(set(refined))]
    best = None
    for choice in product(*(permutations(group) for group in classes)):
        position = {vertex: k for k, vertex in enumerate(
            vertex for group in choice for vertex in group)}
        relabelled = tuple(sorted(
            (min(position[u], position[v]), max(position[u], position[v]), order)
            for u, v, order in skeleton.bonds))
        if best is None or relabelled < best:
            best = relabelled
    return best


def add_ring_bond(skeleton):
    """在骨架里任选两个不相邻、都还有氢的碳加一根单键，产出全部结果。"""
    valences = skeleton.valences()
    bonded = {(u, v) for u, v, _ in skeleton.bonds}
    for u, v in complete_graph_edges(skeleton.n):
        if (u, v) not in bonded and valences[u] < 4 and valences[v] < 4:
            yield Skeleton(skeleton.n, list(skeleton.bonds) + [(u, v, 1)])


def brute_force_unique(carbons, kind, invariant=None):
    """穷举后按给定不变量去重，返回骨架列表。"""
    from isomer.canonical import canonical

    if invariant is None:
        invariant = canonical
    seen = {}
    for skeleton in valid_skeletons(carbons, kind):
        seen.setdefault(invariant(skeleton), skeleton)
    return list(seen.values())


def count_labeled_trees(carbons):
    """K_n 的生成树个数，用于校验穷举器本身。Cayley 公式：n^(n-2)。

    这里**不能**加四价过滤，否则 K_{1,5} 这类星形树会被排除，结果就不等于
    Cayley 数了。这个函数的作用是验证"穷举 + 连通性过滤"这条独立路线本身
    没有 bug，之后再用它去复核带价键约束的主算法。
    """
    return sum(1 for _ in valid_skeletons(carbons, ALKANE, check_valence=False))
