"""把碳骨架画到平面上：坐标布局。

不引入任何绘图库，坐标自己算，SVG 自己拼——这样仓库零依赖，也便于说明算法。

**无环（树）** 用经典的 tidy tree 布局：以最长碳链的一端为根，
横轴 = 到根的深度，纵轴 = "叶序"（叶子按遍历顺序编号，内部结点取子树叶序
的中点）。同一深度的两个结点叶序至少相差 0.5，因此纵向步长够大时**可证明
不重叠**。再叠加一个随深度奇偶交替的小位移，让主链呈现化学结构式常见的
锯齿形。

**单环** 把环画成正多边形（边长固定，外接圆半径 ``R = L / (2 sin(π/k))``），
每个环顶点的悬挂树沿"由环心指向该顶点"的方向向外做 tidy 布局。
"""

from __future__ import annotations

import math

from .descriptors import longest_chain
from .graph import GraphError

BOND_LENGTH = 46.0
X_STEP = 66.0
Y_STEP = 38.0
ZIGZAG = 0.3
SUBTREE_SPREAD = 34.0


def _ring_edges(cycle):
    size = len(cycle)
    return frozenset(
        (min(cycle[i], cycle[(i + 1) % size]), max(cycle[i], cycle[(i + 1) % size]))
        for i in range(size)
    )


def tidy(adjacency, root, excluded=frozenset()):
    """tidy tree 布局的第一步，返回 ``{顶点: (深度, 叶序)}``。

    ``excluded`` 中的边视为不存在——画单环分子时用它把环边排除在外，
    这样每个环顶点的悬挂树就是一棵独立的树。
    """
    positions = {}
    counter = [0]

    def visit(node, parent, depth):
        leaves = []
        for neighbour, _ in adjacency[node]:
            if neighbour == parent:
                continue
            if (min(node, neighbour), max(node, neighbour)) in excluded:
                continue
            visit(neighbour, node, depth + 1)
            leaves.append(positions[neighbour][1])
        if leaves:
            slot = (min(leaves) + max(leaves)) / 2.0
        else:
            slot = float(counter[0])
            counter[0] += 1
        positions[node] = (depth, slot)

    visit(root, -1, 0)
    return positions


def tree_layout(skeleton):
    """无环骨架的坐标：``{顶点: (x, y)}``。"""
    adjacency = skeleton.adjacency()
    root = longest_chain(skeleton)[0]
    raw = tidy(adjacency, root)
    return {
        node: (depth * X_STEP, (slot + ZIGZAG * (depth % 2)) * Y_STEP)
        for node, (depth, slot) in raw.items()
    }


def ring_layout(skeleton):
    """单环骨架的坐标：环是正多边形，取代基沿径向往外展开。"""
    cycle = skeleton.find_cycle()
    if cycle is None:
        raise GraphError("ring_layout 只能用于含环骨架")
    adjacency = skeleton.adjacency()
    size = len(cycle)
    radius = BOND_LENGTH / (2.0 * math.sin(math.pi / size))

    positions = {}
    for i, vertex in enumerate(cycle):
        angle = -math.pi / 2 + 2.0 * math.pi * i / size
        positions[vertex] = (radius * math.cos(angle), radius * math.sin(angle))

    excluded = _ring_edges(cycle)
    for vertex in cycle:
        outward_x, outward_y = positions[vertex]
        norm = math.hypot(outward_x, outward_y) or 1.0
        outward = (outward_x / norm, outward_y / norm)
        perpendicular = (-outward[1], outward[0])
        raw = tidy(adjacency, vertex, excluded)
        base_slot = raw[vertex][1]
        for node, (depth, slot) in raw.items():
            if node == vertex:
                continue
            offset = depth * BOND_LENGTH
            sideways = (slot - base_slot) * SUBTREE_SPREAD
            positions[node] = (
                positions[vertex][0] + outward[0] * offset + perpendicular[0] * sideways,
                positions[vertex][1] + outward[1] * offset + perpendicular[1] * sideways,
            )
    return positions


def layout(skeleton):
    """按骨架类型选择合适的布局，返回 ``{顶点: (x, y)}``。"""
    if skeleton.n == 1:
        return {0: (0.0, 0.0)}
    if skeleton.is_tree():
        return tree_layout(skeleton)
    if skeleton.is_unicyclic():
        return ring_layout(skeleton)
    raise GraphError("骨架既不是树也不是单环图，无法布局")


def frame(positions, padding):
    """把坐标平移到第一象限并留出边距，返回 ``(坐标, 宽, 高)``。"""
    xs = [x for x, _ in positions.values()]
    ys = [y for _, y in positions.values()]
    min_x, min_y = min(xs), min(ys)
    shifted = {
        node: (x - min_x + padding, y - min_y + padding)
        for node, (x, y) in positions.items()
    }
    width = max(x for x, _ in shifted.values()) + padding
    height = max(y for _, y in shifted.values()) + padding
    return shifted, width, height
