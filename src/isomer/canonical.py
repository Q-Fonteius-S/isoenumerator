"""碳骨架的规范形（canonical form）：同构判定与去重的核心。

枚举会产出大量互相同构的骨架，必须有一个满足"同构 ⟺ 规范形相等"的函数，
才能用哈希集合去重。通用图同构是个难题，但本项目只涉及两类结构，都能精确求解。

**无环（树）** —— 以某个顶点为根做 DFS，把各子树的规范串连同键级排序后拼接，
得到"有根树规范串"。对全部 n 个顶点各做一次、取字典序最小者，即得无根树的
规范形：最小值取遍整个"换根"轨道，因此是同构类的完整不变量。

  正确性（归纳）：两棵有根树同构 ⟺ 根的孩子"键级 + 子树规范串"多重集相同
  ⟺ 排序后的序列相同 ⟺ 拼接结果相同。规范串可按"标记字符 + 配对括号"唯一
  切分，所以拼接不会把不同的多重集混成同一个串。

  复杂度：直接实现是 n 次完整 DFS，每次 O(n log n) 且要拼接 O(n) 长度的串，
  合计 O(n^3)。这里对**定向边** ``(node, parent)`` 做记忆化——一条定向边对应
  删去该边后 node 所在连通块的规范串，与从哪个根走过来无关，因此全树只需
  计算 2(n-1) 个定向边值，总代价降到 O(n^2)。这是纯粹的记忆化，不改变结果。

**单环** —— 唯一的环在同构映射下必然映到唯一的环，所以同构一定诱导环上
"珠子序列"的二面体对称（旋转 + 翻转）。先剥叶找到环，再对每个环上顶点求
悬挂树的规范串作为珠子，最后在二面体群的 2k 个作用中取最小序列
（项链最小表示法）。复杂度 O(n^2 + k^2)。

.. note::
   曾经尝试过一个"只在树中心取根"的优化（AHU 算法的经典做法，可把 n 次
   DFS 降到 2 次）。对 n ≤ 12 的全部 5624 棵候选有根树做穷举对照后发现
   **并不等价**：其中 4773 棵的指纹对不上。原因是 AHU 的结论针对整数标号
   编码，换成这里的字符串编码后，字典序最小的根会落在非中心顶点上——
   例如路径 P5 的中心是第 3 个顶点，但字典序最小的根是第 2 个：

       根 1: (-()-(-(-())))   ← 最小
       根 2: (-(-())-(-()))   ← 中心

   该优化已废弃，正确性优先。复现脚本见 docs/validation.md 第 5 节。
"""

from __future__ import annotations

from .graph import GraphError

BOND_MARK = {1: "-", 2: "="}


def _key_builder(adjacency, excluded=frozenset()):
    """构造一个带记忆化的 ``descend(node, parent)`` 函数。

    ``descend(node, parent)`` 返回"删去边 (node, parent) 后，node 所在连通块
    以 node 为根"的规范串。``excluded`` 中的边视为不存在（算悬挂树时用来
    屏蔽环边）。记忆化的键是定向边，因此每个值只算一次。
    """
    memo = {}

    def descend(node, parent):
        cached = memo.get((node, parent))
        if cached is not None:
            return cached
        parts = []
        for neighbour, order in adjacency[node]:
            if neighbour == parent:
                continue
            if (min(node, neighbour), max(node, neighbour)) in excluded:
                continue
            parts.append(BOND_MARK[order] + descend(neighbour, node))
        parts.sort()
        value = "(" + "".join(parts) + ")"
        memo[(node, parent)] = value
        return value

    return descend


def rooted_key(adjacency, root, excluded=frozenset()):
    """以 ``root`` 为根的（子）树规范串。"""
    return _key_builder(adjacency, excluded)(root, -1)


def acyclic_canonical_from_adjacency(adjacency):
    """无环骨架（树）的规范形：对所有可能的根取最小规范串。"""
    descend = _key_builder(adjacency)
    return min(descend(root, -1) for root in range(len(adjacency)))


def acyclic_canonical(skeleton):
    """:func:`acyclic_canonical_from_adjacency` 接受骨架对象的便捷封装。"""
    return acyclic_canonical_from_adjacency(skeleton.adjacency())


def necklace_min(beads):
    """二面体群作用下的项链最小表示。

    ``beads`` 是环上依次的珠子序列。旋转 ``start`` 步得到 k 个旋转；再对每个
    旋转结果翻转，得到 k 个翻转。二者合起来正好是二面体群 ``D_k`` 的全部
    2k 个元素，取字典序最小者作为该项链的代表元。
    """
    best = beads
    for start in range(len(beads)):
        rotated = beads[start:] + beads[:start]
        if rotated < best:
            best = rotated
        flipped = rotated[::-1]
        if flipped < best:
            best = flipped
    return best


def unicyclic_canonical(skeleton):
    """单环骨架的规范形：环长 + 悬挂树项链的最小表示。"""
    cycle = skeleton.find_cycle()
    if cycle is None:
        raise GraphError("骨架无环，不能按单环图求规范形")
    adjacency = skeleton.adjacency()
    size = len(cycle)
    ring_edges = set()
    for i in range(size):
        u, v = cycle[i], cycle[(i + 1) % size]
        ring_edges.add((min(u, v), max(u, v)))
    descend = _key_builder(adjacency, frozenset(ring_edges))
    beads = tuple(descend(vertex, -1) for vertex in cycle)
    return "{}|{}".format(size, ",".join(necklace_min(beads)))


def canonical(skeleton):
    """任意受支持骨架的规范形。同构的骨架返回相同字符串，反之亦然。"""
    if skeleton.is_tree():
        return "T:" + acyclic_canonical(skeleton)
    if skeleton.is_unicyclic():
        return "U:" + unicyclic_canonical(skeleton)
    raise GraphError(
        "骨架有 {} 个顶点和 {} 条键，既不是树也不是单环图".format(
            skeleton.n, skeleton.bond_count
        )
    )
