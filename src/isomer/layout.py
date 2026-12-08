"""把碳骨架画到平面上：坐标布局。

不引入任何绘图库，坐标自己算，SVG 自己拼——这样仓库零依赖，也便于说明算法。

**布局目标**：为键线式（skeletal formula）提供几何。碳碳键只允许落在六边形
晶格的三个直线族上（方向为 60° 的整数倍），因此键角只会是 60° 或 120° 的
整数倍：链状骨架呈教科书式锯齿形，支链从主链折出，环是正多边形，环上取代
基沿径向展开。

**无环（树）**：

1. 以最长碳链（树的直径）的一个端点为根——直径端点必为叶子，所以根只有
   一个孩子，主链第一根键水平向右。
2. 自顶向下 DFS 放置。每个顶点的孩子按子树大小降序排列，方向规则：

   * 1 个孩子：与父边成 120° 夹角（方向相对父边转 ±60°），转动的符号沿链
     交替，于是直链自然呈现锯齿形；
   * 2 个孩子：父边两侧各 60°；
   * 3 个孩子：与父边同向（让最大的子树继续走直链）+ 两侧各 60°。
3. **sp 碳取直线**：三键端点和累积双键中间碳（如丙二烯的中间碳）是
   线型几何，它们唯一的孩子沿入射方向正前方放置，键角为 180°（60° 的
   三倍）；其邻接的 sp3 碳仍在轴上，但从它开始的下一根键照常折出。
3. **占用表**：晶格上每个原子点都登记。孩子的落点若被占用，就在 6 个
   方向里按"先取偏好、再按偏差从小到大轮转"的顺序找第一个空位；同一
   方向上的软冲突（如离环原子太近）则靠延长键长回避。方向只有 6 个、
   键长有上界，因此必然在有限次尝试内落子。三角晶格中任意两条晶格线段
   要么重合、要么只在晶格点相交，因此"所有原子点互不重合"就等价于
   "整张图没有交叉、原子互不重叠"。

**单环**：环画成正多边形（边长固定，外接圆半径 ``R = L / (2 sin(π/k))``）。
环顶点的悬挂子树用同一套晶格算法，晶格整体旋转到"由环心指向该顶点"的
径向角；占用表之外再登记环原子坐标与环键线段，子树落点离环原子太近或与
环键相交时，同样轮转方向重新落子。顶点按环序逐个放置；若某顶点无论如何
都放不下（先放的把它的楔形堵死了），就反转顶点顺序整体重试一次。

**双环**：剥叶后核心只有 θ 图、8 字形、哑铃型三种形态，各自有几何画法：

* θ 图：三条桥头间路径。最短路径画成直线，另两条画成**等键长圆弧**——
  弧上每个键均匀接近 BOND_LENGTH，弦长由最短路径定（两条路径等长时弦
  适当压缩、弧分居两侧；三条全等时画成教科书式"左右弧 + 竖直中桥"）。
* 8 字形：两个正多边形在公共顶点处相切，一侧一个。
* 哑铃型：两个正多边形由 30° 锯齿形桥相连，桥键长恒等于 BOND_LENGTH。

核心摆好后，各核心顶点的悬挂子树仍用晶格算法放置：晶格旋转到"背向核心
邻居"的径向角（桥原子取桥轴垂线，随桥的锯齿交替朝上/朝下），冲突检查
与单环相同。核心顶点按两种顺序各试一次，全部失败才报错。

复杂度：每个顶点至多 O(n) 次占用检查，合计 O(n²)；n ≤ 14 时开销可忽略。
"""

from __future__ import annotations

import math

from .canonical import _peel_core, _walk_path
from .descriptors import longest_chain
from .graph import GraphError

BOND_LENGTH = 46.0
EPS = 1e-9
_SQRT3_2 = math.sqrt(3.0) / 2.0

# 六边形晶格的 6 个方向（晶格坐标），相邻方向夹角 60°。
DIRECTIONS = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))
_DIRECTION_INDEX = {direction: index for index, direction in enumerate(DIRECTIONS)}
_FULL_TURN = len(DIRECTIONS)


def _rotate(direction, steps):
    return DIRECTIONS[(_DIRECTION_INDEX[direction] + steps) % _FULL_TURN]


def _basis_for(angle):
    """以 ``angle`` 方向为"东"的晶格基：两个相差 60° 的单位向量。"""
    return (
        (math.cos(angle), math.sin(angle)),
        (math.cos(angle + math.pi / 3.0), math.sin(angle + math.pi / 3.0)),
    )


def _lattice_to_xy(point, basis):
    """晶格坐标 (a, b) → 平面坐标：a·u + b·v，再乘键长。"""
    a, b = point
    ux, uy = basis[0]
    vx, vy = basis[1]
    return ((a * ux + b * vx) * BOND_LENGTH, (a * uy + b * vy) * BOND_LENGTH)


def _ring_edges(cycle):
    size = len(cycle)
    return frozenset(
        (min(cycle[i], cycle[(i + 1) % size]), max(cycle[i], cycle[(i + 1) % size]))
        for i in range(size)
    )


def _subtree_sizes(adjacency, root, excluded=frozenset()):
    sizes = {}

    def measure(node, parent):
        total = 1
        for neighbour, _ in adjacency[node]:
            if neighbour == parent:
                continue
            if (min(node, neighbour), max(node, neighbour)) in excluded:
                continue
            total += measure(neighbour, node)
        sizes[node] = total
        return total

    measure(root, -1)
    return sizes


def _span_points(base, direction, distance):
    """从 ``base`` 沿 ``direction`` 走 ``distance`` 步经过的全部晶格点。"""
    return tuple(
        (base[0] + i * direction[0], base[1] + i * direction[1])
        for i in range(1, distance + 1)
    )


def _sp_vertices(skeleton):
    """sp 杂化碳：三键端点和累积双键的中间碳，画布上必须取 180° 直线。

    这些碳的几何是线型的，它们把两条邻接键掰成同一直线；sp 碳在枚举里
    度数至多为 2（三键端点除三键外至多一个邻居，累积中间碳恰有两个
    双键邻居），晶格放置时把唯一的孩子放在入射方向的正前方即可。
    """
    result = set()
    for u, v, order in skeleton.bonds:
        if order == 3:
            result.update((u, v))
    adjacency = skeleton.adjacency()
    for vertex, row in enumerate(adjacency):
        if sum(1 for _, order in row if order == 2) >= 2:
            result.add(vertex)
    return result


def _child_steps(incoming, zig, child_count):
    """每个孩子相对父边的偏好转动步数（+1 = 逆时针 60°）。

    ``zig`` 是父边"到达本结点的转动符号"：主链沿它翻转，锯齿就沿整条
    主链交替，梳子形支链的甲基自然落在主链两侧，而不是全挤在同一边。
    """
    if incoming is None:
        return (0, 1, -1)[:child_count]
    if child_count == 1:
        return (-zig if zig else 1,)
    if child_count == 2:
        return (-zig if zig else 1, zig if zig else -1)
    return (0, 1, -1)


def _step_order(preferred):
    """某个孩子尝试落点的转动步数顺序：先偏好，再按偏差从小到大轮转。"""
    return (
        preferred,
        preferred + 1,
        preferred - 1,
        preferred + 2,
        preferred - 2,
        preferred + 3,
    )


def _place_on_lattice(adjacency, root, excluded, occupied, conflicts=None,
                      straight=frozenset()):
    """把以 ``root`` 为根的森林放到晶格上，返回 ``({顶点: 晶格坐标}, {顶点: 父})``。

    ``occupied`` 是"已占用晶格点"集合，由调用方提供并共享——
    树布局用它防自交，环布局里每个悬挂子树各用自己的集合。
    ``conflicts(base, span, strict)`` 若给出，还需对新线段做额外检查（环布局
    用它在世界坐标里查"离环原子太近 / 与既有键相交"）。``strict`` 为 False
    时放宽对线段内部点的检查——拥挤处允许用一根加长的键从别的原子旁绕过去，
    但键的端点（新原子）始终严格要求。返回 True 表示该落点不行。
    ``straight`` 里的顶点（sp 碳）必须取 180° 直线：它们的孩子沿入射方向
    正前方放置，不参与锯齿交替。

    每个孩子的落点搜索顺序：先试偏好方向，再按偏差从小到大轮转方向；同一
    方向上先试 1 个单位键长，若因软冲突被拒就延长键长重试。占用表硬冲突
    （落点已有原子）无法靠延长解决，直接换方向。方向只有 6 个、键长有上界，
    因此单个孩子的搜索一定终止。搜索是**带回溯的 DFS**：某个孩子的全部
    落点都失败时，撤销这个孩子并让父结点换方向重放；若兄弟子树之前已经
    放好，也会被撤销后重新放置——先放的大子树把空间占满时，回溯会自动
    给后来的小树腾位置。贪心顺序通常一步到位，回溯只在极拥挤的骨架里
    （如季碳上挂叔丁基）才会多走几步。
    """
    sizes = _subtree_sizes(adjacency, root, excluded)
    max_distance = 2 * len(adjacency) + 2
    lattice = {}
    parents = {}
    spans = {}
    occupied.add((0, 0))

    def remove_subtree(node):
        """后序撤销以 ``node`` 为根的已放置子树（含全部占用点）。"""
        for child, parent in list(parents.items()):
            if parent == node:
                remove_subtree(child)
        for point in spans.get(node, ()):
            occupied.discard(point)
        spans.pop(node, None)
        lattice.pop(node, None)
        parents.pop(node, None)

    def place(node, parent, incoming, zig, sort_key):
        children = sorted(
            (
                neighbour
                for neighbour, _ in adjacency[node]
                if neighbour != parent
                and (min(node, neighbour), max(node, neighbour)) not in excluded
            ),
            key=sort_key,
        )
        if not children:
            return True
        steps = _child_steps(incoming, zig, len(children))
        if node in straight:
            steps = (0,) * len(children)

        def children_from(index):
            if index == len(children):
                return True
            child, step = children[index], steps[index]
            base = lattice[node]
            for candidate in _step_order(step):
                if incoming is None:
                    direction = DIRECTIONS[candidate % _FULL_TURN]
                else:
                    direction = _rotate(incoming, candidate)
                chosen = None
                for distance in range(1, max_distance + 1):
                    span = _span_points(base, direction, distance)
                    if not all(point not in occupied for point in span):
                        break
                    if conflicts is not None and conflicts(base, span, distance == 1):
                        continue
                    chosen = span
                    break
                if chosen is None:
                    continue
                occupied.update(chosen)
                spans[child] = chosen
                lattice[child] = chosen[-1]
                parents[child] = node
                if len(children) == 1:
                    child_zig = step
                elif index == 0:
                    child_zig = step if step else (-zig if zig else 1)
                else:
                    child_zig = 0
                if place(child, node, direction, child_zig, sort_key) and children_from(
                    index + 1
                ):
                    return True
                remove_subtree(child)
            return False

        return children_from(0)

    lattice[root] = (0, 0)
    parents[root] = None
    for sort_key in (
        (lambda child: -sizes[child]),
        (lambda child: sizes[child]),
    ):
        if place(root, -1, None, 0, sort_key):
            return lattice, parents
    raise GraphError("晶格布局失败：该骨架在两种子树顺序下都无法完全展开")


    place(root, -1, None, 0)
    return lattice, parents


def tree_layout(skeleton):
    """无环骨架的坐标：``{顶点: (x, y)}``，键角为 60° 的整数倍。

    sp 碳（三键端点、累积双键中间碳）取 180° 直线，见 :func:`_sp_vertices`。
    """
    adjacency = skeleton.adjacency()
    chain = longest_chain(skeleton)
    straight = _sp_vertices(skeleton)
    for root in (chain[0], chain[-1]):
        try:
            lattice, _ = _place_on_lattice(
                adjacency, root, frozenset(), {(0, 0)}, straight=straight,
            )
            break
        except GraphError:
            continue
    else:
        raise GraphError("树布局失败：从直径两端都无法完全展开")
    basis = _basis_for(0.0)
    return {node: _lattice_to_xy(point, basis) for node, point in lattice.items()}


def _squared_distance(p, q):
    dx = p[0] - q[0]
    dy = p[1] - q[1]
    return dx * dx + dy * dy


def _orientation(p, q, r):
    return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])


def _on_segment(p, q, r):
    """三点共线时，``r`` 是否落在闭线段 ``pq`` 上。"""
    return (
        min(p[0], q[0]) - EPS <= r[0] <= max(p[0], q[0]) + EPS
        and min(p[1], q[1]) - EPS <= r[1] <= max(p[1], q[1]) + EPS
    )


def _segments_cross(p1, p2, q1, q2):
    """两条线段是否交叉（共享端点不算，共线重叠算）。"""
    if p1 == q1 or p1 == q2 or p2 == q1 or p2 == q2:
        return False
    o1 = _orientation(p1, p2, q1)
    o2 = _orientation(p1, p2, q2)
    o3 = _orientation(q1, q2, p1)
    o4 = _orientation(q1, q2, p2)
    if o1 * o2 < -EPS and o3 * o4 < -EPS:
        return True
    if abs(o1) <= EPS and _on_segment(p1, p2, q1):
        return True
    if abs(o2) <= EPS and _on_segment(p1, p2, q2):
        return True
    if abs(o3) <= EPS and _on_segment(q1, q2, p1):
        return True
    if abs(o4) <= EPS and _on_segment(q1, q2, p2):
        return True
    return False


def ring_layout(skeleton):
    """单环骨架的坐标：环是正多边形，取代基沿径向按晶格规则展开。"""
    cycle = skeleton.find_cycle()
    if cycle is None:
        raise GraphError("ring_layout 只能用于含环骨架")
    adjacency = skeleton.adjacency()
    size = len(cycle)
    radius = BOND_LENGTH / (2.0 * math.sin(math.pi / size))

    positions = {}
    for i, vertex in enumerate(cycle):
        angle = -math.pi / 2.0 + 2.0 * math.pi * i / size
        positions[vertex] = (radius * math.cos(angle), radius * math.sin(angle))

    excluded = _ring_edges(cycle)
    straight = _sp_vertices(skeleton)

    def place_in_order(order):
        """按 ``order`` 逐个顶点放置悬挂子树；任一顶点失败即放弃本次尝试。

        在独立副本上工作，失败的尝试不会污染 ``positions``。
        """
        attempt = dict(positions)
        atoms = [attempt[vertex] for vertex in cycle]
        segments = [
            (attempt[cycle[i]], attempt[cycle[(i + 1) % size]]) for i in range(size)
        ]
        for vertex in order:
            outward_x, outward_y = attempt[vertex]
            basis = _basis_for(math.atan2(outward_y, outward_x))

            def to_world(point):
                x, y = _lattice_to_xy(point, basis)
                return (outward_x + x, outward_y + y)

            def conflicts(base, span, strict):
                """新线段与既有原子太近，或与既有键相交。"""
                start = to_world(base)
                for index, point in enumerate(span):
                    if not strict and index < len(span) - 1:
                        continue
                    px, py = to_world(point)
                    for atom in atoms:
                        if _squared_distance(atom, (px, py)) < BOND_LENGTH * BOND_LENGTH - EPS:
                            return True
                end = to_world(span[-1])
                for other in segments:
                    if _segments_cross(start, end, other[0], other[1]):
                        return True
                return False

            occupied = set()
            lattice, parents = _place_on_lattice(
                adjacency, vertex, excluded, occupied, conflicts, straight=straight,
            )
            for node, point in lattice.items():
                if node == vertex:
                    continue
                world = to_world(point)
                attempt[node] = world
                atoms.append(world)
                parent = parents[node]
                if parent is not None and parent in attempt:
                    segments.append((attempt[parent], world))
        return attempt

    # 先放者占满自己的楔形后，可能把后放顶点的径向往外全部堵死（贪心无远见，
    # 例如两个相邻顶点各挂两个异丙基时）。失败就反过来放——拥挤顶点先摆好，
    # 后放的被迫改走 60° 方向避让。
    for order in (cycle, tuple(reversed(cycle))):
        try:
            return place_in_order(order)
        except GraphError:
            continue
    raise GraphError("环布局失败：正反两种顶点顺序都无法完全展开")


def _core_degree_of(adjacency, alive, vertex):
    return sum(1 for neighbour, _ in adjacency[vertex] if alive[neighbour])


def _arc_points(chord, steps, above):
    """把 ``steps`` 个键铺成一段圆弧：从 (0,0) 到 (chord, 0)，弧长 = steps·d。

    半张角 θ 满足 θ/sin θ = (steps·BOND_LENGTH)/chord（弧长 = 弦长 ×
    θ/sin θ），二分求解；圆上均匀取样，每个键长都是同一根弦，接近
    BOND_LENGTH。``above`` 为 False 时弧关于弦镜像到下方。
    """
    ratio = steps * BOND_LENGTH / chord
    low, high = 0.0, math.pi
    for _ in range(60):
        mid = (low + high) / 2.0
        if mid / math.sin(mid) > ratio:
            high = mid
        else:
            low = mid
    theta = (low + high) / 2.0
    radius = chord / (2.0 * math.sin(theta))
    centre_y = -radius * math.cos(theta)
    points = []
    for i in range(steps + 1):
        phi = math.pi / 2.0 - theta + 2.0 * theta * i / steps
        x = chord / 2.0 + radius * math.cos(phi)
        y = centre_y + radius * math.sin(phi)
        points.append((x, y if above else -y))
    return points


def _theta_paths(adjacency, alive, deg3):
    """θ 核心：桥头 u、v 之间三条路径的顶点序列，按长度升序。

    任一方向走不通（中途遇岔路）说明核心不是 θ 图，返回 ``None``。
    """
    u, v = deg3
    paths = []
    for neighbour, _ in adjacency[u]:
        if not alive[neighbour]:
            continue
        middle = _walk_path(adjacency, alive, neighbour, u, v)
        if middle is None:
            return None
        paths.append((len(middle) + 1, [u] + middle + [v]))
    paths.sort(key=lambda pair: pair[0])
    return paths


def _theta_positions(paths, long_below=False):
    """θ 核心的三条路径坐标。

    两短一长（p1==p2<p3）时两条短路径画圆弧分居弦两侧，长路径与其中
    一条同侧画更大的弧；``long_below`` 决定长路径在下还是在上，两种
    镜像变体在悬挂摆放失败时互相兜底（被长弧包住的那条短路径中间点
    没有悬挂走廊，镜像后换另一条短路径受害）。三条全等时：p==2 的
    K2,3 画成风筝形——两桥头间距 d，两个中间碳在桥两侧构成等边
    三角形，第三个中间碳放在侧下方 (1.9d, -0.35d) 处，用两条拉长的
    键换来全部中间碳的悬挂走廊；p>=3 保持"左右弧 + 竖直中桥"。
    """
    d = BOND_LENGTH
    p1, p2, p3 = (length for length, _ in paths)
    positions = {}
    if p1 == p2 == p3:
        if p1 == 2:
            u, v = paths[0][1][0], paths[0][1][-1]
            positions[u] = (0.0, 0.0)
            positions[v] = (d, 0.0)
            positions[paths[0][1][1]] = (0.5 * d, _SQRT3_2 * d)
            positions[paths[1][1][1]] = (0.5 * d, -_SQRT3_2 * d)
            positions[paths[2][1][1]] = (1.9 * d, -0.35 * d)
        else:
            chord = 0.85 * p1 * d
            for vertex, (x, y) in zip(paths[0][1], _arc_points(chord, p1, True)):
                positions[vertex] = (-y, -x)
            for vertex, (x, y) in zip(paths[1][1], _arc_points(chord, p1, True)):
                positions[vertex] = (y, -x)
            for i, vertex in enumerate(paths[2][1]):
                positions[vertex] = (0.0, -chord * i / p1)
    elif p1 < p2:
        chord = p1 * d
        for i, vertex in enumerate(paths[0][1]):
            positions[vertex] = (i * d, 0.0)
        for vertex, point in zip(paths[1][1], _arc_points(chord, p2, True)):
            positions[vertex] = point
        for vertex, point in zip(paths[2][1], _arc_points(chord, p3, False)):
            positions[vertex] = point
    else:
        chord = 0.85 * p1 * d
        for vertex, point in zip(paths[0][1], _arc_points(chord, p1, False)):
            positions[vertex] = point
        for vertex, point in zip(paths[1][1], _arc_points(chord, p1, True)):
            positions[vertex] = point
        for vertex, point in zip(
            paths[2][1], _arc_points(chord, p3, not long_below)
        ):
            positions[vertex] = point
    return positions


# 星形兜底基座，单位 = 一根键长 d，(p1, p2, p3) → 基座元组，每个基座
# 是 (顶脊, 左环, 右环) 三条路径的中间点坐标，可选第 4 元为桥头 v 的
# 坐标（缺省 (1.0, 0.0)，即 v=(d, 0)；个别组合挂链拥挤时可放宽到晶格
# 长度 √3/2/√7）。由 tools/star_search.py 在
# 六边形晶格上按约束搜索生成：键长取晶格长度 ∈ [1, 2.8]d，核心键互不
# 交叉、无键穿过原子，原子离非相邻键 ≥ 0.45d（(2,2,2) 与 (3,3,3) 受晶格
# 限制放宽到 0.30d，这两个组合是休眠组合，弦式总能摆下），原子间距
# ≥ 0.9d。挂链可行性按真实挂链算法验收：每个基座都必须让该模式 n ≤ 12
# 的一部分"弦式失败"真实骨架用 _attach_pendants 摆下全部悬挂子树，多个
# 基座贪心覆盖直到全部覆盖；DFS 剪枝用"单原子精确走廊"（6 方向 × 键长
# 1..26d，与真实第一根键的落点语义一致）。桥头 u 恒为 (0, 0)。
_STAR_BASES = {
    (2, 2, 2): (
        (((0.5, 0.866025403784),), ((-0.5, -0.866025403784),), ((0.5, 2.598076211353),)),
    ),
    (2, 2, 3): (
        (((0.5, 0.866025403784),), ((-0.5, -0.866025403784),), ((-0.5, 0.866025403784), (1.5, 2.598076211353))),
        (((0.5, 0.866025403784),), ((-0.5, -0.866025403784),), ((-1.5, -0.866025403784), (0.5, -2.598076211353))),
        (((0.5, 0.866025403784),), ((-0.5, -0.866025403784),), ((-1.0, 1.732050807569), (1.5, 2.598076211353))),
        (((0.5, 0.866025403784),), ((0.5, -2.598076211353),), ((-1.0, 1.732050807569), (1.5, 2.598076211353))),
        (((0.5, 0.866025403784),), ((-0.5, -0.866025403784),), ((-1.0, 1.732050807569), (1.5, 2.598076211353)), (1.732050807569, 0.0)),
        (((0.5, 0.866025403784),), ((1.0, 0.0),), ((0.0, -1.732050807569), (2.5, -2.598076211353)), (2.0, 0.0)),
        (((0.5, 0.866025403784),), ((0.5, -0.866025403784),), ((0.0, -1.732050807569), (2.5, -2.598076211353)), (2.645751311065, 0.0)),
    ),
    (2, 2, 4): (
        (((0.5, 0.866025403784),), ((-0.5, -0.866025403784),), ((-1.0, 0.0), (-1.5, -0.866025403784), (0.5, -2.598076211353))),
        (((0.5, 0.866025403784),), ((-0.5, -0.866025403784),), ((-1.0, 0.0), (-1.0, 1.732050807569), (1.5, 2.598076211353))),
        (((0.5, 0.866025403784),), ((-0.5, -0.866025403784),), ((-1.0, 0.0), (-1.5, -2.598076211353), (0.5, -2.598076211353))),
    ),
    (2, 2, 5): (
        (((0.5, 0.866025403784),), ((-0.5, -0.866025403784),), ((-1.0, 0.0), (-2.0, 0.0), (-1.5, -0.866025403784), (0.5, -2.598076211353))),
        (((0.5, 0.866025403784),), ((-0.5, -0.866025403784),), ((-1.0, 0.0), (-2.0, 0.0), (-1.0, 1.732050807569), (1.5, 2.598076211353))),
    ),
    (2, 2, 6): (
        (((0.5, 0.866025403784),), ((-0.5, -0.866025403784),), ((-1.0, 0.0), (-2.0, 0.0), (-3.0, 0.0), (-1.5, -0.866025403784), (0.5, -2.598076211353))),
    ),
    (2, 3, 3): (
        (((0.5, 0.866025403784),), ((-1.0, 0.0), (-0.5, -0.866025403784)), ((-1.0, 1.732050807569), (1.5, 2.598076211353))),
        (((0.5, 0.866025403784),), ((-1.0, 0.0), (-0.5, -0.866025403784)), ((-0.5, 2.598076211353), (1.5, 2.598076211353))),
        (((0.5, 0.866025403784),), ((-0.5, -0.866025403784), (0.5, -2.598076211353)), ((-1.0, 1.732050807569), (1.5, 2.598076211353))),
        (((0.5, 0.866025403784),), ((-0.5, 0.866025403784), (1.0, 1.732050807569)), ((-1.5, -0.866025403784), (0.5, -2.598076211353))),
        (((0.5, 0.866025403784),), ((-1.5, -0.866025403784), (0.5, -2.598076211353)), ((-1.0, 1.732050807569), (1.5, 2.598076211353))),
        (((0.5, 0.866025403784),), ((-0.5, 0.866025403784), (1.0, 1.732050807569)), ((0.0, -1.732050807569), (2.5, -2.598076211353)), (1.732050807569, 0.0)),
        (((0.5, 0.866025403784),), ((-0.5, 0.866025403784), (1.5, 2.598076211353)), ((0.0, -1.732050807569), (2.5, -2.598076211353)), (1.732050807569, 0.0)),
        (((0.5, 0.866025403784),), ((0.5, -0.866025403784), (1.0, -1.732050807569)), ((0.0, -1.732050807569), (1.5, -2.598076211353)), (1.732050807569, 0.0)),
    ),
    (2, 3, 4): (
        (((0.5, 0.866025403784),), ((-1.0, 0.0), (-0.5, -0.866025403784)), ((-0.5, 0.866025403784), (-1.0, 1.732050807569), (1.5, 2.598076211353))),
        (((0.5, 0.866025403784),), ((-1.0, 0.0), (-0.5, -0.866025403784)), ((-1.5, 0.866025403784), (-0.5, 2.598076211353), (1.5, 2.598076211353))),
        (((0.5, 0.866025403784),), ((-1.0, 0.0), (-0.5, -0.866025403784)), ((-1.5, 0.866025403784), (-1.5, -0.866025403784), (0.5, -2.598076211353))),
    ),
    (2, 3, 5): (
        (((0.5, 0.866025403784),), ((-1.0, 0.0), (-0.5, -0.866025403784)), ((-0.5, 0.866025403784), (-1.5, 0.866025403784), (-1.0, 1.732050807569), (1.5, 2.598076211353))),
        (((0.5, 0.866025403784),), ((-1.0, 0.0), (-0.5, -0.866025403784)), ((-1.5, 0.866025403784), (-2.5, 0.866025403784), (-2.5, -0.866025403784), (0.0, -1.732050807569))),
    ),
    (2, 3, 6): (
        (((0.5, 0.866025403784),), ((-1.0, 0.0), (-0.5, -0.866025403784)), ((-0.5, 0.866025403784), (-1.5, 0.866025403784), (-2.5, 0.866025403784), (-2.5, -0.866025403784), (0.0, -1.732050807569))),
    ),
    (2, 4, 4): (
        (((0.5, 0.866025403784),), ((-1.0, 0.0), (-2.0, 0.0), (-0.5, -0.866025403784)), ((-0.5, 0.866025403784), (-1.0, 1.732050807569), (1.5, 2.598076211353))),
        (((0.5, 0.866025403784),), ((-1.0, 0.0), (-2.0, 0.0), (-0.5, -0.866025403784)), ((-1.5, 0.866025403784), (-0.5, 2.598076211353), (1.5, 2.598076211353))),
        (((0.5, 0.866025403784),), ((-1.0, 0.0), (-2.0, 0.0), (-0.5, -0.866025403784)), ((-1.5, 0.866025403784), (-1.0, 3.464101615138), (1.5, 2.598076211353))),
        (((0.5, 0.866025403784),), ((-1.0, 0.0), (-2.0, 0.0), (-0.5, -0.866025403784)), ((0.0, 1.732050807569), (0.5, 2.598076211353), (3.0, 1.732050807569))),
    ),
    (2, 4, 5): (
        (((0.5, 0.866025403784),), ((-1.0, 0.0), (-2.0, 0.0), (-0.5, -0.866025403784)), ((-0.5, 0.866025403784), (-1.5, 0.866025403784), (-1.0, 1.732050807569), (1.5, 2.598076211353))),
        (((0.5, 0.866025403784),), ((-1.0, 0.0), (-2.0, 0.0), (-0.5, -0.866025403784)), ((-0.5, 0.866025403784), (-1.5, 0.866025403784), (-1.0, 3.464101615138), (1.5, 2.598076211353))),
    ),
    (2, 4, 6): (
        (((0.5, 0.866025403784),), ((-1.0, 0.0), (-2.0, 0.0), (-0.5, -0.866025403784)), ((-0.5, 0.866025403784), (-1.5, 0.866025403784), (-2.5, 0.866025403784), (-2.5, -0.866025403784), (0.0, -1.732050807569))),
    ),
    (2, 5, 5): (
        (((0.5, 0.866025403784),), ((-1.0, 0.0), (-2.0, 0.0), (-3.0, 0.0), (-1.0, -1.732050807569)), ((-0.5, 0.866025403784), (-1.5, 0.866025403784), (-1.0, 1.732050807569), (1.5, 2.598076211353))),
    ),
    (2, 5, 6): (
        (((0.5, 0.866025403784),), ((-1.0, 0.0), (-2.0, 0.0), (-3.0, 0.0), (-1.0, -1.732050807569)), ((-0.5, 0.866025403784), (-1.5, 0.866025403784), (-2.5, 0.866025403784), (-1.0, 1.732050807569), (1.0, 1.732050807569))),
    ),
    (2, 6, 6): (
        (((0.5, 0.866025403784),), ((-1.0, 0.0), (-2.0, 0.0), (-3.0, 0.0), (-3.5, -0.866025403784), (-1.0, -1.732050807569)), ((-0.5, 0.866025403784), (-1.5, 0.866025403784), (-2.5, 0.866025403784), (-1.0, 1.732050807569), (1.0, 1.732050807569))),
    ),
    (3, 3, 3): (
        (((0.5, 0.866025403784), (1.5, 0.866025403784)), ((-1.0, 0.0), (-1.5, -0.866025403784)), ((0.5, 2.598076211353), (3.0, 1.732050807569))),
    ),
    (3, 3, 4): (
        (((0.5, 0.866025403784), (1.5, 0.866025403784)), ((-1.0, 0.0), (-0.5, -0.866025403784)), ((-0.5, 0.866025403784), (1.5, 2.598076211353), (3.5, 0.866025403784))),
    ),
    (3, 3, 5): (
        (((0.5, 0.866025403784), (1.5, 0.866025403784)), ((-1.0, 0.0), (-0.5, -0.866025403784)), ((-0.5, 0.866025403784), (-1.5, 0.866025403784), (-1.5, -0.866025403784), (0.5, -2.598076211353))),
        (((0.5, 0.866025403784), (1.5, 0.866025403784)), ((-1.0, 0.0), (-0.5, -0.866025403784)), ((-0.5, 0.866025403784), (-1.5, 0.866025403784), (0.5, 2.598076211353), (2.5, 0.866025403784))),
    ),
    (3, 3, 6): (
        (((0.5, 0.866025403784), (1.5, 0.866025403784)), ((-1.0, 0.0), (-0.5, -0.866025403784)), ((-0.5, 0.866025403784), (-1.5, 0.866025403784), (-2.5, 0.866025403784), (-2.5, -0.866025403784), (0.0, -1.732050807569))),
    ),
    (3, 4, 4): (
        (((0.5, 0.866025403784), (1.5, 0.866025403784)), ((-1.0, 0.0), (-2.0, 0.0), (-0.5, -0.866025403784)), ((-0.5, 0.866025403784), (1.5, 2.598076211353), (3.5, 0.866025403784))),
        (((0.5, 0.866025403784), (1.5, 0.866025403784)), ((-1.0, 0.0), (-2.0, 0.0), (-0.5, -0.866025403784)), ((0.0, 1.732050807569), (2.5, 2.598076211353), (3.5, 0.866025403784))),
    ),
    (3, 4, 5): (
        (((0.5, 0.866025403784), (1.5, 0.866025403784)), ((-1.0, 0.0), (-2.0, 0.0), (-0.5, -0.866025403784)), ((-0.5, 0.866025403784), (-1.5, 0.866025403784), (0.5, 2.598076211353), (2.5, 0.866025403784))),
    ),
    (3, 4, 6): (
        (((0.5, 0.866025403784), (1.5, 0.866025403784)), ((-1.0, 0.0), (-2.0, 0.0), (-0.5, -0.866025403784)), ((-0.5, 0.866025403784), (-1.5, 0.866025403784), (-2.5, 0.866025403784), (-2.5, -0.866025403784), (0.0, -1.732050807569))),
    ),
    (3, 5, 5): (
        (((0.5, 0.866025403784), (1.5, 0.866025403784)), ((-1.0, 0.0), (-2.0, 0.0), (-3.0, 0.0), (-1.0, -1.732050807569)), ((-0.5, 0.866025403784), (-1.5, 0.866025403784), (0.5, 2.598076211353), (2.5, 0.866025403784))),
    ),
    (3, 5, 6): (
        (((0.5, 0.866025403784), (1.5, 0.866025403784)), ((-1.0, 0.0), (-2.0, 0.0), (-3.0, 0.0), (-1.0, -1.732050807569)), ((-0.5, 0.866025403784), (-1.5, 0.866025403784), (-2.0, 1.732050807569), (0.5, 2.598076211353), (2.5, 0.866025403784))),
    ),
    (3, 6, 6): (
        (((0.5, 0.866025403784), (1.5, 0.866025403784)), ((-1.0, 0.0), (-2.0, 0.0), (-3.0, 0.0), (-3.5, -0.866025403784), (-1.0, -1.732050807569)), ((-0.5, 0.866025403784), (-1.5, 0.866025403784), (-2.0, 1.732050807569), (0.5, 2.598076211353), (2.5, 0.866025403784))),
    ),
    (4, 4, 4): (
        (((0.5, 0.866025403784), (1.0, 1.732050807569), (1.5, 0.866025403784)), ((-1.0, 0.0), (-2.0, 0.0), (-0.5, -0.866025403784)), ((0.0, 1.732050807569), (1.5, 2.598076211353), (2.5, 0.866025403784))),
    ),
    (4, 4, 5): (
        (((0.5, 0.866025403784), (1.0, 1.732050807569), (1.5, 0.866025403784)), ((-1.0, 0.0), (-2.0, 0.0), (-0.5, -0.866025403784)), ((-0.5, 0.866025403784), (-1.0, 1.732050807569), (1.5, 2.598076211353), (2.5, 0.866025403784))),
    ),
    (4, 4, 6): (
        (((0.5, 0.866025403784), (1.0, 1.732050807569), (1.5, 0.866025403784)), ((-1.0, 0.0), (-2.0, 0.0), (-0.5, -0.866025403784)), ((-0.5, 0.866025403784), (-1.5, 0.866025403784), (-2.5, 0.866025403784), (-2.5, -0.866025403784), (0.0, -1.732050807569))),
    ),
    (4, 5, 5): (
        (((0.5, 0.866025403784), (1.0, 1.732050807569), (1.5, 0.866025403784)), ((-1.0, 0.0), (-2.0, 0.0), (-3.0, 0.0), (-1.0, -1.732050807569)), ((-0.5, 0.866025403784), (-1.0, 1.732050807569), (1.5, 2.598076211353), (2.5, 0.866025403784))),
    ),
    (4, 5, 6): (
        (((0.5, 0.866025403784), (1.0, 1.732050807569), (1.5, 0.866025403784)), ((-1.0, 0.0), (-2.0, 0.0), (-3.0, 0.0), (-1.0, -1.732050807569)), ((-0.5, 0.866025403784), (-1.5, 0.866025403784), (-1.0, 1.732050807569), (1.5, 2.598076211353), (2.5, 0.866025403784))),
    ),
    (4, 6, 6): (
        (((0.5, 0.866025403784), (1.0, 1.732050807569), (1.5, 0.866025403784)), ((-1.0, 0.0), (-2.0, 0.0), (-3.0, 0.0), (-3.5, -0.866025403784), (-1.0, -1.732050807569)), ((-0.5, 0.866025403784), (-1.5, 0.866025403784), (-1.0, 1.732050807569), (1.5, 2.598076211353), (2.5, 0.866025403784))),
    ),
}


def _theta_star_positions(paths):
    """θ 核心的星形兜底坐标：返回全部基座的四个镜像变体列表。

    弦式布局（直弦 + 上下弧）会把弦上的中间碳几何包围——六个晶格方向
    全被桥头或弧键挡住，镜像换边也救不了"两边都有挂链"或"弦中间被
    上下弧夹死"的骨架。星形把桥头摆成一根键长，三条路径的中间碳按
    :data:`_STAR_BASES` 里预搜索的晶格坐标摆放：核心键不交叉、键不穿
    过原子、原子离非相邻键有净空。每个模式可能登记多个基座——它们由
    约束搜索逐个覆盖该模式全部"弦式失败"骨架生成（挂链可行性用真实
    的挂链算法验收），布局时按顺序尝试，任一基座的某一镜像变体能摆下
    全部悬挂子树即成功。
    """
    d = BOND_LENGTH
    p1, p2, p3 = (length for length, _ in paths)
    bases = _STAR_BASES.get((p1, p2, p3))
    if bases is None:
        raise GraphError("星形兜底只支持最短路径 2..4、其余路径 2..6")
    # 兼容"单个基座"与"基座元组"两种登记格式（手工增删基座时容易写成前者）；
    # 基座第 4 元（可选）是桥头 v 的坐标（单位 d），缺省为 (1.0, 0.0)
    if not (
        isinstance(bases[0], tuple)
        and len(bases[0]) in (3, 4)
        and all(
            isinstance(side, tuple)
            and all(isinstance(pt, tuple) and len(pt) == 2 for pt in side)
            for side in bases[0][:3]
        )
    ):
        bases = (bases,)
    u, v = paths[0][1][0], paths[0][1][-1]
    variants = []
    for base in bases:
        roof, left, right = base[:3]
        vx, vy = base[3] if len(base) == 4 else (1.0, 0.0)
        positions = {u: (0.0, 0.0), v: (vx * d, vy * d)}
        for vertex, (x, y) in zip(paths[0][1][1:-1], roof):
            positions[vertex] = (x * d, y * d)
        for vertex, (x, y) in zip(paths[1][1][1:-1], left):
            positions[vertex] = (x * d, y * d)
        for vertex, (x, y) in zip(paths[2][1][1:-1], right):
            positions[vertex] = (x * d, y * d)
        for flip_x, flip_y in (
            (False, False), (False, True), (True, False), (True, True),
        ):
            variant = {}
            for vertex, (x, y) in positions.items():
                if flip_x:
                    x = vx * d - x
                if flip_y:
                    y = -y
                variant[vertex] = (x, y)
            variants.append(variant)
    return variants


def _figure8_positions(adjacency, alive, shared):
    """8 字形核心：两个正多边形在公共顶点相切（左环右侧、右环左侧）。"""
    d = BOND_LENGTH
    cycles = []
    seen = set()
    for start, _ in adjacency[shared]:
        if not alive[start] or start in seen:
            continue
        path = [start]
        previous, current = shared, start
        while current != shared:
            nxt = [x for x, _ in adjacency[current] if alive[x] and x != previous][0]
            previous, current = current, nxt
            if current != shared:
                path.append(current)
        seen.update(path)
        cycles.append(path)
    cycles.sort(key=len)
    radii = [
        d / (2.0 * math.sin(math.pi / (len(cycle) + 1))) for cycle in cycles
    ]
    positions = {shared: (radii[0], 0.0)}
    for i, vertex in enumerate(cycles[0]):
        angle = 2.0 * math.pi * (i + 1) / (len(cycles[0]) + 1)
        positions[vertex] = (
            radii[0] * math.cos(angle), radii[0] * math.sin(angle),
        )
    centre = (radii[0] + radii[1], 0.0)
    for i, vertex in enumerate(cycles[1]):
        angle = math.pi + 2.0 * math.pi * (i + 1) / (len(cycles[1]) + 1)
        positions[vertex] = (
            centre[0] + radii[1] * math.cos(angle),
            centre[1] + radii[1] * math.sin(angle),
        )
    return positions


def _dumbbell_positions(adjacency, alive, deg3):
    """哑铃型核心：两个正多边形 + 30° 锯齿形桥。"""
    a, b = deg3
    a_neighbours = [x for x, _ in adjacency[a] if alive[x]]
    b_neighbours = [x for x, _ in adjacency[b] if alive[x]]
    bridge = None
    cycle_a = None
    cycle_b = None
    for start in a_neighbours:
        path = _walk_path(adjacency, alive, start, a, b)
        if path is not None:
            bridge = path
            continue
        if cycle_a is None:
            cycle_path = _walk_path(adjacency, alive, start, a, a)
            if cycle_path is not None:
                cycle_a = cycle_path
    for start in b_neighbours:
        if start in a_neighbours or start == a:
            continue
        if cycle_b is None:
            cycle_path = _walk_path(adjacency, alive, start, b, b)
            if cycle_path is not None:
                cycle_b = cycle_path
    if bridge is None or cycle_a is None or cycle_b is None:
        raise GraphError("哑铃型核心分解失败")

    d = BOND_LENGTH
    radii = [
        d / (2.0 * math.sin(math.pi / (len(cycle) + 1)))
        for cycle in (cycle_a, cycle_b)
    ]
    positions = {a: (radii[0], 0.0)}
    for i, vertex in enumerate(cycle_a):
        angle = 2.0 * math.pi * (i + 1) / (len(cycle_a) + 1)
        positions[vertex] = (
            radii[0] * math.cos(angle), radii[0] * math.sin(angle),
        )
    step_x = d * math.cos(math.pi / 6.0)
    x = radii[0]
    for j, vertex in enumerate(bridge):
        x += step_x
        positions[vertex] = (x, (d / 2.0) * ((j + 1) % 2))
    if bridge:
        x += step_x
        positions[b] = (x, (d / 2.0) * ((len(bridge) + 1) % 2))
    else:
        # L = 0：a、b 直达，桥就是一根直键（枚举里不会出现，防御分支）
        positions[b] = (radii[0] + d, 0.0)
    centre = (x + radii[1], positions[b][1])
    for i, vertex in enumerate(cycle_b):
        angle = math.pi + 2.0 * math.pi * (i + 1) / (len(cycle_b) + 1)
        positions[vertex] = (
            centre[0] + radii[1] * math.cos(angle),
            centre[1] + radii[1] * math.sin(angle),
        )
    return positions


def _outward_direction(positions, vertex, adjacency, alive):
    """核心顶点"向外"的方向：背向全部核心邻居的合成方向。

    邻居对称抵消时（如直线桥上的原子）取桥轴的垂线，取朝上的一侧；
    晶格搜索会自行轮转，方向只是偏好，不必精确。
    """
    sx = sy = 0.0
    for neighbour, _ in adjacency[vertex]:
        if not alive[neighbour]:
            continue
        dx = positions[vertex][0] - positions[neighbour][0]
        dy = positions[vertex][1] - positions[neighbour][1]
        length = math.hypot(dx, dy)
        if length > EPS:
            sx += dx / length
            sy += dy / length
    if math.hypot(sx, sy) > EPS:
        return (sx / math.hypot(sx, sy), sy / math.hypot(sx, sy))
    neighbours = [v for v, _ in adjacency[vertex] if alive[v]]
    if len(neighbours) >= 2:
        dx = positions[neighbours[0]][0] - positions[neighbours[1]][0]
        dy = positions[neighbours[0]][1] - positions[neighbours[1]][1]
        length = math.hypot(dx, dy)
        if length > EPS:
            perpendicular = (dy / length, -dx / length)
            if perpendicular[1] < 0:
                perpendicular = (-perpendicular[0], -perpendicular[1])
            return perpendicular
    return (0.0, 1.0)


def _attach_pendants(skeleton, core_positions, core_edges, alive, order,
                     straight=frozenset()):
    """把核心顶点上的悬挂子树按 ``order`` 逐个摆到核心周围。

    与 :func:`ring_layout` 相同的策略：每个悬挂子树用独立的晶格与占用表，
    冲突检查针对"全部已放置原子与键"；任一顶点失败即放弃本次顺序。
    """
    adjacency = skeleton.adjacency()
    attempt = dict(core_positions)
    atoms = [attempt[vertex] for vertex in core_positions]
    segments = [
        (core_positions[u], core_positions[v]) for u, v in core_edges
    ]
    for vertex in order:
        outward = _outward_direction(attempt, vertex, adjacency, alive)
        basis = _basis_for(math.atan2(outward[1], outward[0]))

        def to_world(point):
            x, y = _lattice_to_xy(point, basis)
            return (attempt[vertex][0] + x, attempt[vertex][1] + y)

        def conflicts(base, span, strict):
            start = to_world(base)
            for index, point in enumerate(span):
                if not strict and index < len(span) - 1:
                    continue
                px, py = to_world(point)
                for atom in atoms:
                    if _squared_distance(atom, (px, py)) < BOND_LENGTH * BOND_LENGTH - EPS:
                        return True
            end = to_world(span[-1])
            for other in segments:
                if _segments_cross(start, end, other[0], other[1]):
                    return True
            return False

        occupied = set()
        lattice, parents = _place_on_lattice(
            adjacency, vertex, core_edges, occupied, conflicts, straight=straight,
        )
        for node, point in lattice.items():
            if node == vertex:
                continue
            world = to_world(point)
            attempt[node] = world
            atoms.append(world)
            parent = parents[node]
            if parent is not None:
                segments.append((attempt[parent], world))
    return attempt


def bicyclic_layout(skeleton):
    """双环骨架的坐标：核心（θ/8 字形/哑铃）+ 晶格悬挂子树。"""
    if skeleton.bond_count != skeleton.n + 1 or not skeleton.is_connected():
        raise GraphError("bicyclic_layout 只能用于双环骨架")
    adjacency = skeleton.adjacency()
    core, alive = _peel_core(adjacency)
    core_edges = frozenset(
        (min(u, v), max(u, v))
        for u in core
        for v, _ in adjacency[u]
        if alive[v] and u < v
    )
    deg3 = [u for u in core if _core_degree_of(adjacency, alive, u) == 3]
    deg4 = [u for u in core if _core_degree_of(adjacency, alive, u) == 4]
    if len(deg4) == 1:
        variants = [_figure8_positions(adjacency, alive, deg4[0])]
    elif len(deg3) == 2:
        paths = _theta_paths(adjacency, alive, deg3)
        if paths is not None:
            variants = [
                _theta_positions(paths, long_below=variant)
                for variant in (False, True)
            ]
            try:
                variants.extend(_theta_star_positions(paths))
            except GraphError:
                pass
        else:
            variants = [_dumbbell_positions(adjacency, alive, deg3)]
    else:
        raise GraphError("双环核心分解失败：度分布不在三种形态内")
    straight = _sp_vertices(skeleton)
    for order in (core, tuple(reversed(core))):
        for core_positions in variants:
            try:
                return _attach_pendants(
                    skeleton, core_positions, core_edges, alive, order,
                    straight=straight,
                )
            except GraphError:
                continue
    raise GraphError("双环布局失败：正反两种顶点顺序与镜像变体都无法完全展开")


def layout(skeleton):
    """按骨架类型选择合适的布局，返回 ``{顶点: (x, y)}``。"""
    if skeleton.n == 1:
        return {0: (0.0, 0.0)}
    if skeleton.is_tree():
        return tree_layout(skeleton)
    if skeleton.is_unicyclic():
        return ring_layout(skeleton)
    if skeleton.bond_count == skeleton.n + 1 and skeleton.is_connected():
        return bicyclic_layout(skeleton)
    raise GraphError("骨架既不是树、单环图也不是双环图，无法布局")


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
