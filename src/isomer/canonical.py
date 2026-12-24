"""碳骨架的规范形（canonical form）：同构判定与去重的核心。

枚举会产出大量互相同构的骨架，必须有一个满足"同构 ⟺ 规范形相等"的函数，
才能用哈希集合去重。通用图同构是个难题，但本项目只涉及圈秩 0、1、2 的
三类结构（树、单环图、双环图），都能精确求解。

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
悬挂树的规范串作珠子、每条环边的键级作隔珠，得到"树/键级"交替项链，在
二面体群的 2k 个作用中取最小。环边键级必须进规范形：否则"双键在环上不同
位置"的环烯烃（如 1-甲基环丁烯与 3-甲基环丁烯）会被误判为同构。
复杂度 O(n^2 + k^2)。

**双环** —— 圈秩 2 的图剥掉所有叶子（度数 ≤1）后得到"核心"，核心最小度
≥ 2 且度数和 = 2n+2，这恰好把核心限定为三种形态：

* **θ 图**：两个 3 度顶点 u、v 被三条内部不相交的路径连接。同构群 =
  S3（置换三条路径）× Z2（u↔v 整体反转三条路径的读出方向）。路径反转
  **不是**独立的：单独反转一条路径相当于把悬挂树错位，不是合法同构，
  所以规范形取 6×2 个拼接串的最小值。u、v 自己的悬挂树必须跟着读出方向
  一起交换，不能单独排序，否则"取代基靠近哪个桥头"的信息会丢失。
* **8 字形**：一个 4 度顶点连着两个环。公共顶点把每个环钉死，环上其余
  顶点排成一段**路径**而不是项链，合法对称只有翻转、没有旋转。同构群 =
  Z2（交换两环）× 各环的翻转 Z2，规范形 = 两段路径最小表示排序。
* **哑铃型**：两个 3 度顶点 a、b 各在一个环上，中间由桥路径连接（桥可以
  没有中间碳，即 a、b 直接成键，如联环丙烷）。
  同构群 = 各环"保附着点的二面体子群"（旋转 + 穿附着点翻转）×
  Z2（两环互换 + 桥反转同时发生），规范形取 2×2 种拼接的最小值。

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

from collections import deque
from itertools import permutations

from .graph import GraphError

BOND_MARK = {1: "-", 2: "=", 3: "#"}


def _key_builder(adjacency, excluded=frozenset(), labels=None):
    """构造一个带记忆化的 ``descend(node, parent)`` 函数。

    ``descend(node, parent)`` 返回"删去边 (node, parent) 后，node 所在连通块
    以 node 为根"的规范串。``excluded`` 中的边视为不存在（算悬挂树时用来
    屏蔽环边）。记忆化的键是定向边，因此每个值只算一次。

    ``labels`` 是可选的 ``{顶点: 标记字符}``，写在该顶点左括号之后，用来
    区分构造相同但构型不同的顶点（见 :mod:`isomer.stereo`）。
    """
    memo = {}
    labels = labels or {}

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
        value = "(" + labels.get(node, "") + "".join(parts) + ")"
        memo[(node, parent)] = value
        return value

    return descend


def rooted_key(adjacency, root, excluded=frozenset()):
    """以 ``root`` 为根的（子）树规范串。"""
    return _key_builder(adjacency, excluded)(root, -1)


def acyclic_canonical_from_adjacency(adjacency, labels=None):
    """无环骨架（树）的规范形：对所有可能的根取最小规范串。"""
    descend = _key_builder(adjacency, labels=labels)
    return min(descend(root, -1) for root in range(len(adjacency)))


def acyclic_canonical(skeleton, labels=None):
    """:func:`acyclic_canonical_from_adjacency` 接受骨架对象的便捷封装。"""
    return acyclic_canonical_from_adjacency(skeleton.adjacency(), labels)


def path_min(beads):
    """路径上珠子序列的最小表示：只允许整体翻转，不允许旋转。

    8 字形核心里，每个环去掉公共顶点后剩下的就是这样一段路径。
    """
    flipped = beads[::-1]
    return flipped if flipped < beads else beads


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


def ring_necklace_min(trees, marks):
    """环上"悬挂树 + 环边键级"交替项链的最小表示。

    ``trees[i]`` 是环顶点 ``c_i`` 的悬挂树规范串，``marks[i]`` 是环边
    ``(c_i, c_{i+1})`` 的键级标记（BOND_MARK）。旋转整体平移；翻转时顶点
    顺序反过来，环边也跟着换位——顶点 ``c_i`` 在反向遍历中接的是
    ``(c_{i-1}, c_i)`` 这条边，标记是 ``marks[i-1]``。返回长度 2k 的
    最小交替序列 ``[t0, m0, t1, m1, ...]``。
    """
    k = len(trees)
    seq = []
    for i in range(k):
        seq.append(trees[i])
        seq.append(marks[i])
    best = list(seq)
    for s in range(1, k):
        rotated = seq[2 * s:] + seq[:2 * s]
        if rotated < best:
            best = rotated
    flipped = [trees[0], marks[-1]]
    for i in range(k - 1, 0, -1):
        flipped.append(trees[i])
        flipped.append(marks[i - 1])
    for s in range(k):
        rotated = flipped[2 * s:] + flipped[:2 * s]
        if rotated < best:
            best = rotated
    return best


def unicyclic_canonical(skeleton, labels=None):
    """单环骨架的规范形：环长 + "悬挂树/环边键级"项链的最小表示。

    环边键级必须进规范形：否则"双键在环上不同位置"的环烯烃（如
    1-甲基环丁烯与 3-甲基环丁烯）会得到相同的悬挂树序列而被误判为同构。
    """
    cycle = skeleton.find_cycle()
    if cycle is None:
        raise GraphError("骨架无环，不能按单环图求规范形")
    adjacency = skeleton.adjacency()
    size = len(cycle)
    ring_edges = set()
    ring_order = {}
    for i in range(size):
        u, v = cycle[i], cycle[(i + 1) % size]
        ring_edges.add((min(u, v), max(u, v)))
        ring_order[(min(u, v), max(u, v))] = next(
            order for w, order in adjacency[u] if w == v
        )
    descend = _key_builder(adjacency, frozenset(ring_edges), labels)
    trees = [descend(vertex, -1) for vertex in cycle]
    marks = [
        BOND_MARK[ring_order[(min(cycle[i], cycle[(i + 1) % size]),
                              max(cycle[i], cycle[(i + 1) % size]))]]
        for i in range(size)
    ]
    return "{}|{}".format(size, ",".join(ring_necklace_min(trees, marks)))


def _peel_core(adjacency):
    """剥叶子得到"核心"：反复删除度数 ≤1 的顶点后剩下的顶点。

    对双环图（圈秩 2），核心的最小度 ≥ 2 且圈秩仍是 2；树会被剥空、
    单环图剩一个环。返回 ``(core 顶点列表, alive 标记)``。
    """
    n = len(adjacency)
    remaining = [len(row) for row in adjacency]
    alive = [True] * n
    queue = deque(i for i in range(n) if remaining[i] <= 1)
    while queue:
        u = queue.popleft()
        if not alive[u]:
            continue
        alive[u] = False
        for v, _ in adjacency[u]:
            if alive[v]:
                remaining[v] -= 1
                if remaining[v] <= 1:
                    queue.append(v)
    core = [i for i in range(n) if alive[i]]
    return core, alive


def _core_degree(adjacency, alive, u):
    return sum(1 for v, _ in adjacency[u] if alive[v])


def _marked_necklace_min(beads):
    """带一个标记珠（beads[0]）的项链最小表示。

    标记珠使旋转对称性被破坏，但"穿过标记珠的翻转"仍是合法对称。
    候选 = k 个旋转 + k 个旋转后的穿标记翻转，共 2k 个。
    """
    k = len(beads)
    best = list(beads)
    for s in range(1, k):
        rotated = beads[s:] + beads[:s]
        if rotated < best:
            best = rotated
    reflected = [beads[0]] + list(reversed(beads[1:]))
    for s in range(k):
        rotated = reflected[s:] + reflected[:s]
        if rotated < best:
            best = rotated
    return best


def _walk_path(adjacency, alive, start, prev, stop):
    """从 ``start`` 沿核心路径走到 ``stop``，返回中间顶点序列（不含 ``stop``）。

    ``start`` 是 ``prev`` 的邻居；到达与 ``stop`` 相邻的顶点后下一步进入
    ``stop``，循环结束。``start == stop`` 时返回空序列（直达边）。
    若路径上出现岔路（候选邻居不止一个），说明这不是到 ``stop`` 的简单
    核心路径，返回 ``None``。
    """
    path = []
    current = start
    while True:
        if current == stop:
            return path
        path.append(current)
        candidates = [
            v for v, _ in adjacency[current] if alive[v] and v != prev
        ]
        if len(candidates) != 1:
            return None
        prev, current = current, candidates[0]


def _theta_path_keys(adjacency, alive, u, v, descend):
    """θ 图中三条 u–v 路径的成分，返回 ``[(长度, [悬挂树规范串]), ...]``。

    任何一条路径走不通（说明这不是 θ 图）就整体返回 ``None``。
    """
    keys = []
    for neighbour, _ in adjacency[u]:
        if not alive[neighbour]:
            continue
        path = _walk_path(adjacency, alive, neighbour, u, v)
        if path is None:
            return None
        keys.append((len(path) + 1,
                     [descend(x, -1) for x in path]))
    return keys


def bicyclic_canonical(skeleton, labels=None):
    """双环骨架（圈秩 2）的规范形。

    剥叶后核心只有三种形态（度数和 = 2n+2 且最小度 ≥ 2 决定）：

    * **θ 图**：两个 3 度顶点 u、v 被三条内部不相交的路径连接。同构群 =
      S3（任意置换三条路径）× Z2（u↔v 整体反转三条路径的读出方向）。
      注意路径反转**不是**独立的：单独反转一条路径相当于把悬挂树错位，
      不是合法同构，所以规范形取 6×2 个拼接串的最小值；桥头 u、v 的
      悬挂树随读出方向一起交换。
    * **8 字形**：一个 4 度顶点连着两个环。同构群 = Z2（交换两环）×
      各环的翻转 Z2（公共顶点固定，不能旋转），规范形 = 两段路径最小
      表示排序。
    * **哑铃型**：两个 3 度顶点 a、b 各在一个环上，中间由桥路径连接。
      同构群 = 各环"保附着点的二面体子群"（旋转 + 穿附着点翻转）×
      Z2（两环互换 + 桥反转同时发生），规范形取 2×2 种拼接的最小值。
    """
    adjacency = skeleton.adjacency()
    n = skeleton.n
    if skeleton.bond_count != n + 1 or not skeleton.is_connected():
        raise GraphError("骨架不是双环图（需连通且边数 = 顶点数 + 1）")
    core, alive = _peel_core(adjacency)
    core_edges = set()
    for u in core:
        for v, _ in adjacency[u]:
            if alive[v] and u < v:
                core_edges.add((u, v))
    if len(core_edges) != len(core) + 1:
        raise GraphError("核心不是双环结构")
    descend = _key_builder(adjacency, frozenset(core_edges), labels)

    deg3 = [u for u in core if _core_degree(adjacency, alive, u) == 3]
    deg4 = [u for u in core if _core_degree(adjacency, alive, u) == 4]

    if len(deg4) == 1:
        w = deg4[0]
        cycles = []
        seen = set()
        for start, _ in adjacency[w]:
            if not alive[start] or start in seen:
                continue
            path = [start]
            prev, cur = w, start
            while cur != w:
                nxt = [x for x, _ in adjacency[cur]
                       if alive[x] and x != prev][0]
                prev, cur = cur, nxt
                if cur != w:
                    path.append(cur)
            seen.update(path)
            beads = [descend(x, -1) for x in path]
            cycles.append("{}:{}".format(len(path),
                                         ",".join(path_min(beads))))
        if len(cycles) != 2:
            raise GraphError("8 字形核心应有恰好两个环")
        # 公共顶点四个价全在环上，没有悬挂树，但可能带标记，所以也写进去
        return "B:8|" + descend(w, -1) + "|" + ",".join(sorted(cycles))

    if len(deg3) == 2:
        u, v = deg3
        keys = _theta_path_keys(adjacency, alive, u, v, descend)
        if keys is not None and len(keys) == 3:
            best = None
            ends = (descend(u, -1), descend(v, -1))
            for perm in permutations(range(3)):
                for flip in (False, True):
                    parts = []
                    for i in range(3):
                        length, seq = keys[perm[i]]
                        if flip:
                            seq = seq[::-1]
                        parts.append("{}:{}".format(length, ",".join(seq)))
                    # 桥头跟着读出方向走：正读是 u→v，反读是 v→u
                    near, far = ends[::-1] if flip else ends
                    candidate = near + "|" + ",".join(parts) + "|" + far
                    if best is None or candidate < best:
                        best = candidate
            return "B:θ|" + best
        # 不是 θ 图：哑铃型
        a, b = deg3
        return _dumbbell_canonical(adjacency, alive, a, b, descend)

    raise GraphError("无法识别双环核心（度分布不在三种形态内）")


def _dumbbell_canonical(adjacency, alive, a, b, descend):
    """哑铃型核心的规范形：两个带附着点标记的环 + 桥路径。"""
    a_neighbours = [x for x, _ in adjacency[a] if alive[x]]
    b_neighbours = [x for x, _ in adjacency[b] if alive[x]]

    bridge = None
    cycle_a = None
    cycle_b = None
    for start in a_neighbours:
        path = _walk_path(adjacency, alive, start, a, b)
        if path is not None:
            # 从 a 出发能走到 b 的邻居只可能是桥（环上的邻居走到 a 就会
            # 遇到岔路返回 None；a、b 直接成键时返回空序列，即桥长 0）。
            bridge = path
            continue
        cycle_path = _walk_path(adjacency, alive, start, a, a)
        if cycle_path is not None and cycle_a is None:
            cycle_a = cycle_path
    for start in b_neighbours:
        if start in a_neighbours or start == a:
            continue
        path = _walk_path(adjacency, alive, start, b, b)
        if path is not None and cycle_b is None:
            cycle_b = path
    if bridge is None or cycle_a is None or cycle_b is None:
        raise GraphError("哑铃型核心分解失败")

    def cycle_string(attachment, rest):
        beads = [descend(attachment, -1) + "*"] + \
                [descend(x, -1) for x in rest]
        return "{}:{}".format(len(beads),
                              ",".join(_marked_necklace_min(beads)))

    cyc_a = cycle_string(a, cycle_a)
    cyc_b = cycle_string(b, cycle_b)
    bridge_up = "{}:{}".format(len(bridge),
                               ",".join(descend(x, -1) for x in bridge))
    bridge_down = "{}:{}".format(len(bridge),
                                 ",".join(descend(x, -1)
                                          for x in reversed(bridge)))
    return "B:DB|" + min(
        cyc_a + "|" + bridge_up + "|" + cyc_b,
        cyc_b + "|" + bridge_down + "|" + cyc_a,
    )


def canonical(skeleton, labels=None):
    """任意受支持骨架的规范形。同构的骨架返回相同字符串，反之亦然。

    给出 ``labels``（``{顶点: 标记字符}``）时，判定的是"保持标记的同构"。
    """
    if skeleton.is_tree():
        return "T:" + acyclic_canonical(skeleton, labels)
    if skeleton.is_unicyclic():
        return "U:" + unicyclic_canonical(skeleton, labels)
    if skeleton.bond_count == skeleton.n + 1 and skeleton.is_connected():
        return bicyclic_canonical(skeleton, labels)
    raise GraphError(
        "骨架有 {} 个顶点和 {} 条键，圈秩超出支持范围（0、1 或 2）".format(
            skeleton.n, skeleton.bond_count
        )
    )
