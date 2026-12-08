"""碳骨架的图表示与基础图算法。

一个碳骨架就是一个无向图：顶点是碳原子（编号 0..n-1），边是碳碳键，
边带一个"键级"（1 = 单键，2 = 双键，3 = 三键）。氢原子不入图——它们由碳的四价
规则唯一确定，画结构和输出 SMILES 时再补上。

这里刻意不用第三方图论库：课程里的邻接表、BFS、度数剥叶都是直接可实现的，
自己写一遍也便于在 README 里说明复杂度。
"""

from __future__ import annotations

from collections import deque

MAX_VALENCE = 4


class GraphError(ValueError):
    """碳骨架不满足化学或算法前提条件。"""


class Skeleton(object):
    """不可变、可哈希的碳骨架。"""

    __slots__ = ("n", "bonds", "_adj")

    def __init__(self, n, bonds):
        # type: (int, object) -> None
        if n < 1:
            raise GraphError("碳原子数必须 ≥ 1，收到 {}".format(n))
        normalized = set()
        for u, v, order in bonds:
            if not (0 <= u < n) or not (0 <= v < n):
                raise GraphError("键 ({}, {}) 的原子编号越界（n={}）".format(u, v, n))
            if u == v:
                raise GraphError("不允许自环：碳原子不能与自己成键（{}）".format(u))
            if order not in (1, 2, 3):
                raise GraphError("暂不支持键级 {}（只处理单键、双键和三键）".format(order))
            normalized.add((min(u, v), max(u, v), order))
        self.n = n
        self.bonds = frozenset(normalized)
        self._adj = None

    # ---------- 基本查询 ----------

    def adjacency(self):
        """返回邻接表 ``[[邻居, 键级), ...]``，每个列表按邻居编号排序。"""
        if self._adj is None:
            adj = [[] for _ in range(self.n)]
            for u, v, order in self.bonds:
                adj[u].append((v, order))
                adj[v].append((u, order))
            for row in adj:
                row.sort()
            self._adj = [tuple(row) for row in adj]
        return self._adj

    def valences(self):
        """每个碳的化合价占用（键级之和），氢原子数 = 4 - 该值。"""
        valence = [0] * self.n
        for u, v, order in self.bonds:
            valence[u] += order
            valence[v] += order
        return valence

    @property
    def bond_count(self):
        # type: () -> int
        return len(self.bonds)

    def degrees(self):
        """每个碳的成键数（不计键级），即图中的度数。"""
        return [len(row) for row in self.adjacency()]

    # ---------- 校验 ----------

    def is_connected(self):
        # type: () -> bool
        adj = self.adjacency()
        seen = [False] * self.n
        seen[0] = True
        queue = deque([0])
        reached = 1
        while queue:
            u = queue.popleft()
            for v, _ in adj[u]:
                if not seen[v]:
                    seen[v] = True
                    reached += 1
                    queue.append(v)
        return reached == self.n

    def check_valences(self):
        """碳必须四价且不超价；孤立的碳（价 0）只在 n=1 时合法。"""
        valence = self.valences()
        for i, used in enumerate(valence):
            if used > MAX_VALENCE:
                raise GraphError(
                    "碳 {} 的化合价为 {}，超过四价上限".format(i, used)
                )
            if used == 0 and self.n > 1:
                raise GraphError("碳 {} 没有成键，骨架不连通".format(i))
        return True

    def validate(self):
        """连通性 + 价键规则，返回自身便于链式调用。"""
        self.check_valences()
        if not self.is_connected():
            raise GraphError("碳骨架不连通，不是单一分子")
        return self

    # ---------- 结构判定 ----------

    def is_tree(self):
        # type: () -> bool
        return self.bond_count == self.n - 1 and self.is_connected()

    def is_unicyclic(self):
        # type: () -> bool
        return self.bond_count == self.n and self.is_connected()

    def find_cycle(self):
        """找出唯一环上的顶点，按环上相邻顺序返回；无环则返回 ``None``。

        做法是反复剥掉度数 ≤1 的顶点（叶子）。树会被剥空，单环图剩下的
        恰好是环——因为环上每个点在剥叶过程中始终保持 2 个环内邻居。
        时间复杂度 O(n + m)。
        """
        adj = self.adjacency()
        remaining = [len(row) for row in adj]
        alive = [True] * self.n
        queue = deque(i for i in range(self.n) if remaining[i] <= 1)
        while queue:
            u = queue.popleft()
            if not alive[u]:
                continue
            alive[u] = False
            for v, _ in adj[u]:
                if alive[v]:
                    remaining[v] -= 1
                    if remaining[v] <= 1:
                        queue.append(v)
        core = [i for i in range(self.n) if alive[i]]
        if not core:
            return None

        inside = set(core)
        ring_neighbours = {}
        for u in core:
            ring_neighbours[u] = [v for v, _ in adj[u] if v in inside]
        if any(len(nb) != 2 for nb in ring_neighbours.values()):
            raise GraphError("骨架含有不止一个环，超出单环枚举范围")

        # 从 core[0] 出发沿环走一圈，得到确定的循环顺序
        order = [core[0]]
        previous = None
        current = core[0]
        while True:
            a, b = ring_neighbours[current]
            nxt = b if previous == a else a
            if nxt == core[0]:
                break
            order.append(nxt)
            previous, current = current, nxt
        if len(order) != len(core):
            raise GraphError("环遍历未能覆盖全部环上顶点，内部逻辑有误")
        return tuple(order)
