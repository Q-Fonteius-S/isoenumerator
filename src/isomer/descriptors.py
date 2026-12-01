"""化学描述符：把图论量翻译成有机化学里常用的说法。

这些量既用于命令行/网页的展示，也用于 SMILES 选主链，还是很好的自测抓手
——例如"所有异构体的氢原子总数都等于分子式里的 m"就是一条免费的正确性断言。
"""

from __future__ import annotations

from collections import deque

from .formula import format_formula
from .graph import MAX_VALENCE

#: 伯/仲/叔/季碳按"直接相连的碳原子数"划分，与键级无关
CARBON_TYPE_NAME = {0: "无邻碳", 1: "伯碳", 2: "仲碳", 3: "叔碳", 4: "季碳"}


def hydrogens(skeleton):
    """每个碳上的氢原子数 = 4 - 已占用价。"""
    return [MAX_VALENCE - used for used in skeleton.valences()]


def molecular_formula(skeleton):
    """由骨架反推分子式，用于校验枚举结果确实落在目标通式上。"""
    return format_formula(skeleton.n, sum(hydrogens(skeleton)))


def carbon_types(skeleton):
    """统计伯/仲/叔/季碳个数，返回 ``{相连碳数: 个数}``。"""
    counts = {key: 0 for key in CARBON_TYPE_NAME}
    for degree in skeleton.degrees():
        counts[degree] += 1
    return counts


def branch_points(skeleton):
    """支化点：直接连了 3 个及以上碳原子的碳（叔碳、季碳）。"""
    return [i for i, degree in enumerate(skeleton.degrees()) if degree >= 3]


def _girth(adjacency):
    """最短环长（围长）：对每个顶点 BFS，非树边闭合成环时更新最小值。

    单环图退化为唯一的环长；双环图给出最小环（如双环[1.1.0]丁烷的两个
    三元环 → 3）。树返回 0。BFS 里"非树边"满足两端都已发现且互不为父，
    且只会闭合成真环：BFS 距离保证非树边不可能连到严格祖先（否则违反
    最短性），环长 ``dist[u] + dist[v] + 1`` 恰好等于树路径 + 该边。
    """
    size = len(adjacency)
    best = size + 1
    for start in range(size):
        distance = [-1] * size
        parent = [-1] * size
        distance[start] = 0
        queue = deque([start])
        while queue:
            u = queue.popleft()
            for v, _ in adjacency[u]:
                if distance[v] < 0:
                    distance[v] = distance[u] + 1
                    parent[v] = u
                    queue.append(v)
                elif v != parent[u]:
                    best = min(best, distance[u] + distance[v] + 1)
    return 0 if best > size else best


def ring_size(skeleton):
    """环上的碳原子数；无环返回 0，双环骨架返回最小环长。"""
    if skeleton.is_unicyclic():
        return len(skeleton.find_cycle())
    if skeleton.bond_count == skeleton.n + 1:
        return _girth(skeleton.adjacency())
    return 0


def double_bond(skeleton):
    """唯一的碳碳双键 ``(u, v)``；没有双键返回 ``None``。"""
    found = [(u, v) for u, v, order in skeleton.bonds if order == 2]
    return found[0] if found else None


def is_terminal_double_bond(skeleton):
    """双键是否在链端（即 1-烯）。端烯双键碳只再连一个碳。"""
    bond = double_bond(skeleton)
    if bond is None:
        return False
    degrees = skeleton.degrees()
    return min(degrees[bond[0]], degrees[bond[1]]) <= 1


# ---------- 最长碳链 ----------

def _bfs_farthest(adjacency, start):
    """从 start 做 BFS，返回 (最远顶点, 距离, 父指针表)。"""
    size = len(adjacency)
    parent = [-1] * size
    distance = [-1] * size
    distance[start] = 0
    queue = deque([start])
    farthest = start
    while queue:
        node = queue.popleft()
        if distance[node] > distance[farthest]:
            farthest = node
        for neighbour, _ in adjacency[node]:
            if distance[neighbour] < 0:
                distance[neighbour] = distance[node] + 1
                parent[neighbour] = node
                queue.append(neighbour)
    return farthest, distance[farthest], parent


def _tree_diameter_path(adjacency):
    """树的最长路径（直径）：两次 BFS，O(n)。

    第一次从任意点出发找到最远点 a，第二次从 a 出发找到最远点 b，
    a–b 就是一条直径。这是树直径的经典算法，比枚举所有路径快得多。
    """
    if len(adjacency) == 1:
        return [0]
    anchor, _, _ = _bfs_farthest(adjacency, 0)
    end, _, parent = _bfs_farthest(adjacency, anchor)
    path = []
    node = end
    while node != -1:
        path.append(node)
        node = parent[node]
    path.reverse()
    return path


def _longest_simple_path(adjacency):
    """最长简单路径：DFS 穷举，仅用于含环骨架。

    含环时"两次 BFS 求直径"给出的是最长**最短**路径，不是最长简单路径，
    所以只能回溯穷举。碳数不大且每个碳最多 4 个邻居，实际规模可接受；
    这也是 README 里写明的适用范围限制之一。
    """
    size = len(adjacency)
    best = []
    visited = [False] * size

    def walk(node, path):
        nonlocal best
        if len(path) > len(best):
            best = list(path)
        visited[node] = True
        for neighbour, _ in adjacency[node]:
            if not visited[neighbour]:
                path.append(neighbour)
                walk(neighbour, path)
                path.pop()
        visited[node] = False

    for start in range(size):
        walk(start, [start])
    return best


def longest_chain(skeleton):
    """最长碳链上的顶点序列（IUPAC 命名里的"母链"）。"""
    adjacency = skeleton.adjacency()
    if skeleton.is_tree():
        return _tree_diameter_path(adjacency)
    return _longest_simple_path(adjacency)


def describe(skeleton):
    """把一个骨架汇总成便于展示/序列化的字典。"""
    bond = double_bond(skeleton)
    chain = longest_chain(skeleton)
    return {
        "formula": molecular_formula(skeleton),
        "carbons": skeleton.n,
        "hydrogens": sum(hydrogens(skeleton)),
        "longest_chain": len(chain),
        "longest_chain_vertices": chain,
        "branch_points": len(branch_points(skeleton)),
        "ring_size": ring_size(skeleton),
        "double_bond": list(bond) if bond else None,
        "terminal_double_bond": is_terminal_double_bond(skeleton),
        "carbon_types": {
            CARBON_TYPE_NAME[key]: value
            for key, value in sorted(carbon_types(skeleton).items())
            if value
        },
    }
