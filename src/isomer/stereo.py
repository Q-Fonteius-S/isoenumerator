"""R/S 与 Z/E 立体化学：手性中心与顺反双键的识别、计数和 2D 标注。

**CIP 优先级（层级有向图）**

配体之间比大小是 R/S、Z/E 的地基。从手性中心（或双键一端）出发，把配体
展开成一棵树：每个碳补足三个后继——真实邻居、双键/三键与环闭合处的
**复制碳**（其后继是三个幻原子）、隐式氢。同一父亲的后继按各自的完整
签名降序排列，再逐球层比较原子序数。两点不能省：

* 双键要写成"多一个复制碳"，不能直接比键级：叔丁基 ``{C,C,C}`` 高于
  乙烯基 ``{C,C,H}``，直接比键级会得出相反的结论；
* 每个球层按分支分组排列，不能混成一个多重集：3-戊基与 1,2-二甲基丙基
  各层的键数完全相同，混在一起就分不开。

**手性中心**：四价、全单键、四个配体两两 CIP 可区分的碳。环上碳的
两个"环路径"天然作为两个配体参与比较（如 1,2-二甲基环丙烷的两个取代
碳都是手性中心，而甲基环己烷的取代碳不是）。

**顺反双键**：

* 无环 C=C：两端各有两个 CIP 可区分的取代基才是立体源；累积双键
  （任一端还连着别的双键，如丙二烯）两端共面性被破坏，无顺反异构；
* 环内 C=C：≤7 元环被环锁死为顺式，不算立体源；环辛烯起顺反异构
  存在，恒算。

**计数**：每个立体单元取 ± 两种符号，2^k 种组合用**带立体标注的规范形**
去重：把符号写到对应顶点上（手性中心写 R/S，双键两端写 Z/E），再求整个
骨架的规范形。这样两个构型相同 ⟺ 存在保持全部标记的骨架自同构——联动
的单元会一起交换，而不是各换各的。手性中心符号取反对应镜像（meso 构型
即"符号全反后规范形不变"）；双键符号在镜像下不变。

**2D 标注约定**（与 :mod:`isomer.layout` 的画布配合）：

* R/S：优先级最低的配体（通常是隐式氢）视为朝向纸面后方；前三个配体
  按 CIP 序在画布上顺时针为 R、逆时针为 S。这是骨架式画法（隐氢在纸面
  后）的标准约定。坐标原样写进 SVG，而 SVG 的 y 轴**向下**，所以有向
  面积为**正**才是看到的顺时针。
* Z/E：两端优先级较高的取代基位于双键轴同侧为 Z。环内双键在凸多边形
  画法里恒为顺式，不再重复标注，其顺反体现在计数里。

**已知局限**：

* 累积二烯的轴手性、反式环辛烯的平面手性不在本模块范围（用户只要求
  R/S 与 Z/E），文档中已说明；
* 只识别四个配体**构造上**两两不同的中心。要靠别的中心的构型才能区分
  的"假不对称"中心不计，所以 1,3-二甲基环丁烷、1,4-二甲基环己烷的
  顺反异构体，以及 3,4,5-三甲基庚烷的两个 meso 体会少算；
* 双环骨架的 2^k 种组合没有剔除小环上张力过大、实际不存在的桥头构型，
  例如 2-甲基降冰片烷给出 8 种，实际只有 4 种。
"""

from __future__ import annotations

import math
from itertools import product

from .canonical import canonical
from .graph import MAX_VALENCE
from .layout import BOND_LENGTH, _segments_cross, layout

#: 签名里的原子序数：碳（含复制碳）、氢、幻原子
_CARBON, _HYDROGEN, _PHANTOM = 6, 1, 0

#: 隐式氢的 CIP 签名：低于任何碳配体
H_KEY = ((_HYDROGEN,),)

#: 复制碳的 CIP 签名：碳原子，后继是三个幻原子
_DUPLICATE_KEY = ((_CARBON,), (_PHANTOM,) * 3)


def _ligand_key(adjacency, start, parent):
    """从 ``parent`` 经单键到达的配体 ``start`` 的 CIP 签名。

    返回逐球层的原子序数 ``((6,), (第 1 层), (第 2 层), ...)``，元组的
    字典序就是 CIP 的优先顺序。环在回到路径上已有的原子时以复制碳收尾，
    所以展开总会终止。
    """
    def expand(node, previous, path):
        children = []
        for neighbour, order in adjacency[node]:
            if neighbour != previous:
                children.append(
                    _DUPLICATE_KEY if neighbour in path
                    else expand(neighbour, node, path | {neighbour})
                )
            children.extend([_DUPLICATE_KEY] * (order - 1))
        children.extend([H_KEY] * (MAX_VALENCE - 1 - len(children)))
        children.sort(reverse=True)
        layers = [(_CARBON,)]
        for depth in range(max(len(child) for child in children)):
            layers.append(tuple(
                atom for child in children if depth < len(child)
                for atom in child[depth]
            ))
        return tuple(layers)

    return expand(start, parent, frozenset((parent, start)))


def stereocenters(skeleton):
    """全部四面体手性中心：``[(中心顶点, 配体列表), ...]``。

    配体按 CIP 优先级降序，每个元素是 ``(签名, 邻居顶点或 None)``，
    ``None`` 表示隐式氢。判定：四价、全单键、四个配体两两签名不同。
    """
    adjacency = skeleton.adjacency()
    result = []
    for center in range(skeleton.n):
        if len(adjacency[center]) < 3:
            continue
        ligands = []
        saturated = True
        for neighbour, order in adjacency[center]:
            if order != 1:
                saturated = False
                break
            ligands.append((_ligand_key(adjacency, neighbour, center),
                            neighbour))
        if not saturated:
            continue
        for _ in range(MAX_VALENCE - len(adjacency[center])):
            ligands.append((H_KEY, None))
        ligands.sort(key=lambda pair: pair[0], reverse=True)
        if len(ligands) == 4 and len({sig for sig, _ in ligands}) == 4:
            result.append((center, tuple(ligands)))
    return result


def _end_substituents(adjacency, end, other):
    """双键 ``end`` 端除 ``other`` 外的两个取代基（CIP 降序），缺的补隐式氢。"""
    subs = [(_ligand_key(adjacency, neighbour, end), neighbour)
            for neighbour, _ in adjacency[end] if neighbour != other]
    for _ in range(2 - len(subs)):
        subs.append((H_KEY, None))
    subs.sort(key=lambda pair: pair[0], reverse=True)
    return tuple(subs)


def _ring_edge_size(skeleton, u, v):
    """若 ``(u, v)`` 是（唯一）环的边，返回环长；否则返回 ``None``。"""
    if not skeleton.is_unicyclic():
        return None
    cycle = skeleton.find_cycle()
    size = len(cycle)
    edges = {
        (min(cycle[i], cycle[(i + 1) % size]), max(cycle[i], cycle[(i + 1) % size]))
        for i in range(size)
    }
    return size if (min(u, v), max(u, v)) in edges else None


def stereogenic_double_bonds(skeleton):
    """可能产生顺反异构的 C=C：``[(u, v), ...]``（按键表顺序）。

    无环 C=C 需两端各有两两可区分的取代基；累积双键排除；环内 C=C
    按环长分（≤7 锁死为顺式，≥8 恒算，见模块文档）。
    """
    adjacency = skeleton.adjacency()
    result = []
    for u, v, order in skeleton.bonds:
        if order != 2:
            continue
        if any(o == 2 for neighbour, o in adjacency[u] if neighbour != v):
            continue
        if any(o == 2 for neighbour, o in adjacency[v] if neighbour != u):
            continue
        ring_size = _ring_edge_size(skeleton, u, v)
        if ring_size is not None:
            if ring_size >= 8:
                result.append((u, v))
            continue
        subs_u = _end_substituents(adjacency, u, v)
        subs_v = _end_substituents(adjacency, v, u)
        if subs_u[0][0] != subs_u[1][0] and subs_v[0][0] != subs_v[1][0]:
            result.append((u, v))
    return result


def _stereo_units(skeleton):
    """``[(顶点元组, 类型), ...]``：全部立体单元，先手性中心后双键。

    ``类型`` 是 ``"center"``（一个顶点）或 ``"bond"``（双键的两端）。
    """
    units = [((center,), "center") for center, _ in stereocenters(skeleton)]
    units.extend((bond, "bond") for bond in stereogenic_double_bonds(skeleton))
    return units


def _annotated_key(skeleton, units, bits):
    """把各单元的符号写到对应顶点上，再求整个骨架的规范形。"""
    labels = {}
    for (vertices, kind), bit in zip(units, bits):
        mark = ("RS" if kind == "center" else "ZE")[0 if bit == 1 else 1]
        for vertex in vertices:
            labels[vertex] = mark
    return canonical(skeleton, labels)


def _mirror(units, bits):
    return tuple(-bit if kind == "center" else bit
                 for (_, kind), bit in zip(units, bits))


def mirror_bits(skeleton, bits):
    """把构型符号向量镜面翻转：手性中心取反，双键顺反不变。"""
    return _mirror(_stereo_units(skeleton), bits)


def stereoisomer_count(skeleton):
    """该构造的立体异构体总数（含自身）。

    全部 2^k 种符号组合经带立体标注的规范形去重后计数；k = 0 时为 1。
    同分异构的镜像对（对映体）计为两种，meso 构型只计一种。
    """
    return len(stereoisomer_bits(skeleton))


def is_meso_configuration(skeleton, bits):
    """该构型是否非手性：镜像的标注规范形与自身相同。"""
    units = _stereo_units(skeleton)
    return _annotated_key(skeleton, units, _mirror(units, bits)) == \
        _annotated_key(skeleton, units, bits)


def rs_labels(skeleton, positions):
    """给 2D 画布上的实现标 R/S：``{顶点: "R"/"S"}``。

    最低优先配体（通常是隐式氢）视为朝向纸面后方；前三个配体按 CIP 序
    在画布上顺时针为 R、逆时针为 S。``positions`` 是 SVG 坐标（y 轴向下），
    所以有向面积为正对应看到的顺时针。
    """
    labels = {}
    for center, ligands in stereocenters(skeleton):
        p1 = positions[ligands[0][1]]
        p2 = positions[ligands[1][1]]
        p3 = positions[ligands[2][1]]
        area = ((p2[0] - p1[0]) * (p3[1] - p1[1])
                - (p2[1] - p1[1]) * (p3[0] - p1[0]))
        labels[center] = "R" if area > 0 else "S"
    return labels


def ze_labels(skeleton, positions):
    """给 2D 画布上的实现标 Z/E：``{(u, v): "Z"/"E"}``，只标无环双键。

    环内双键在凸多边形画法里恒为顺式，不再重复标注；其顺反体现在
    :func:`stereoisomer_count` 里。Z ⟺ 两端优先级较高的取代基在双键轴
    同侧。
    """
    adjacency = skeleton.adjacency()
    labels = {}
    for u, v in stereogenic_double_bonds(skeleton):
        if _ring_edge_size(skeleton, u, v) is not None:
            continue
        subs_u = _end_substituents(adjacency, u, v)
        subs_v = _end_substituents(adjacency, v, u)
        a, b = subs_u[0][1], subs_v[0][1]
        axis = (positions[v][0] - positions[u][0],
                positions[v][1] - positions[u][1])

        def side(vertex, base):
            dx = positions[vertex][0] - positions[base][0]
            dy = positions[vertex][1] - positions[base][1]
            return dx * axis[1] - dy * axis[0]

        labels[(u, v)] = "Z" if side(a, u) * side(b, v) > 0 else "E"
    return labels


def stereoisomer_bits(skeleton):
    """全部两两不同的构型符号向量，按带立体标注规范形排序。

    向量与 :func:`_stereo_units` 一一对应：手性中心 +1 表示 R、
    -1 表示 S；双键 +1 表示 Z、-1 表示 E。构造无立体单元时返回 ``[()]``。
    """
    units = _stereo_units(skeleton)
    if not units:
        return [()]
    unique = {}
    for bits in product((1, -1), repeat=len(units)):
        unique.setdefault(_annotated_key(skeleton, units, bits), bits)
    return [unique[key] for key in sorted(unique)]


def _side_nodes(adjacency, root, excluded):
    """从 ``root`` 出发、不经过 ``excluded`` 可达的顶点集合。"""
    seen = {excluded}
    stack = [root]
    result = []
    while stack:
        node = stack.pop()
        if node in seen:
            continue
        seen.add(node)
        result.append(node)
        stack.extend(neighbour for neighbour, _ in adjacency[node])
    return result


def _positions_valid(skeleton, positions):
    """坐标是否仍可画：原子互不重合（≥0.6 键长）、键段互不交叉。

    晶格上的反射仍是晶格（距离要么 ≥ 键长要么重合），0.6 键长只是
    浮点容差；环布局里非晶格片段反射后距离任意，用同一阈值兜底。
    """
    nodes = list(positions)
    limit = 0.6 * BOND_LENGTH
    for i in range(len(nodes)):
        for j in range(i + 1, len(nodes)):
            dx = positions[nodes[i]][0] - positions[nodes[j]][0]
            dy = positions[nodes[i]][1] - positions[nodes[j]][1]
            if dx * dx + dy * dy < limit * limit:
                return False
    segments = [(positions[u], positions[v]) for u, v, _ in skeleton.bonds]
    for i in range(len(segments)):
        for j in range(i + 1, len(segments)):
            if _segments_cross(segments[i][0], segments[i][1],
                               segments[j][0], segments[j][1]):
                return False
    return True


def _reflect_across(positions, axis, nodes):
    """把 ``nodes`` 的坐标就地反射到过 ``axis`` 两端点的直线另一侧。

    晶格对自身三个直线族都镜像对称，所以晶格骨架的反射仍在晶格上，
    键长与键角不变。
    """
    ux, uy = positions[axis[0]]
    vx, vy = positions[axis[1]]
    dx, dy = vx - ux, vy - uy
    length = math.hypot(dx, dy)
    if length < 1e-9:
        return
    nx, ny = -dy / length, dx / length
    for node in nodes:
        x, y = positions[node]
        t = (x - ux) * nx + (y - uy) * ny
        positions[node] = (x - 2.0 * t * nx, y - 2.0 * t * ny)


def _bond_ze_bit(positions, adjacency, u, v):
    """当前坐标下双键 ``(u, v)`` 是 Z(+1) 还是 E(-1)。"""
    subs_u = _end_substituents(adjacency, u, v)
    subs_v = _end_substituents(adjacency, v, u)
    a, b = subs_u[0][1], subs_v[0][1]
    if a is None or b is None:
        return 0
    axis_x = positions[v][0] - positions[u][0]
    axis_y = positions[v][1] - positions[u][1]

    def side(vertex, base):
        return ((positions[vertex][0] - positions[base][0]) * axis_y
                - (positions[vertex][1] - positions[base][1]) * axis_x)

    return 1 if side(a, u) * side(b, v) > 0 else -1


def _center_reading(positions, ligands, indices):
    """按屏幕顺序读三个配体的手性：看到顺时针为 R(+1)。坐标是 SVG 坐标
    （y 轴向下），顺时针对应有向面积为正。"""
    p = [positions[ligands[i][1]] for i in indices]
    area = ((p[1][0] - p[0][0]) * (p[2][1] - p[0][1])
            - (p[1][1] - p[0][1]) * (p[2][0] - p[0][0]))
    return 1 if area > 0 else -1


def _center_options(positions, center, ligands, desired):
    """实现单个手性中心的全部合法画法，按偏好排序。

    配体 CIP 秩为 k（1 起）的配体画散列（纸面后方）时，其余三者的
    屏幕读数乘 ``(-1)^k`` 就是真实构型；画楔形（纸面前方）再乘 -1。
    隐式氢（秩 4）的散列就是"不画任何标记"的默认画法。无氢时每个
    配体 ``index`` 恰好有一种风格（散列或楔形）能实现目标构型，共 4
    条候选；有氢时其余三个配体的屏幕读数含无坐标的氢，只能取氢的
    两条（"none"/"h"）。返回 ``(style, target)`` 列表：style 是
    ``"none"``/``"h"``/``"hash"``/``"wedge"``，target 对 ``"h"`` 是
    中心顶点、其余是 ``(中心, 配体)``。
    """
    def try_style(index, style):
        others = [i for i in range(4) if i != index]
        sign = _center_reading(positions, ligands, others)
        rank = index + 1
        flip = (-1) ** rank if style == "hash" else (-1) ** (rank + 1)
        if sign * flip != desired:
            return None
        if ligands[index][1] is None:
            return ("h", center) if style == "wedge" else ("none", None)
        return (style, (center, ligands[index][1]))

    options = []
    if ligands[3][1] is None:
        for style in ("hash", "wedge"):
            choice = try_style(3, style)
            if choice is not None:
                options.append(choice)
        return options
    for index in range(4):
        for style in ("hash", "wedge"):
            choice = try_style(index, style)
            if choice is not None and choice not in options:
                options.append(choice)
    return options


def _pick_marks(option_sets):
    """为每个手性中心挑一种画法，避免同一根键被两端重复标记。

    两个相邻中心若都选了两者之间的键（一端楔形、一端散列），两种
    标记会在键的中间段叠在一起。逐中心回溯挑选：优先各中心的偏好
    顺序，冲突时换次优项；确实无解（极罕见）时退回各取最偏好项，
    至少把构型标出来。
    """
    def bond_key(choice):
        style, target = choice
        if style in ("hash", "wedge") and target is not None:
            a, b = target
            return (min(a, b), max(a, b))
        return None

    count = len(option_sets)
    picked = [None] * count
    used = set()

    def search(index):
        if index == count:
            return True
        _, options = option_sets[index]
        for choice in options:
            key = bond_key(choice)
            if key is not None and key in used:
                continue
            if key is not None:
                used.add(key)
            picked[index] = choice
            if search(index + 1):
                return True
            if key is not None:
                used.discard(key)
        picked[index] = None
        return False

    if search(0):
        return picked
    return [options[0] if options else None for _, options in option_sets]


def _distance_to_segment(point, a, b):
    """``point`` 到线段 ``ab`` 的距离。"""
    px, py = point
    ax, ay = a
    bx, by = b
    dx, dy = bx - ax, by - ay
    length_sq = dx * dx + dy * dy
    if length_sq < 1e-9:
        return math.hypot(px - ax, py - ay)
    t = max(0.0, min(1.0, ((px - ax) * dx + (py - ay) * dy) / length_sq))
    return math.hypot(px - (ax + t * dx), py - (ay + t * dy))


def _h_wedge_tip(positions, center, ligands, atoms, segments):
    """隐式氢楔形的尖端：候选方向里挑与骨架最宽敞的一个。

    四面体第 4 个位置的投影方向不唯一（三个碳配体围出的任意扇区的
    角平分线都合法），于是把方向均匀采样 12 个，逐个量尖端到既有
    原子、既有键段的最小距离，取最宽敞者——避免楔形戳进骨架、把
    尖端挤在邻键旁边。键长优先取满一格（与其余键等长），太挤时
    退回 0.6 键长。
    """
    cx, cy = positions[center]
    others = [point for point in atoms if point != (cx, cy)]
    best = None
    for length in (BOND_LENGTH, 0.6 * BOND_LENGTH):
        for step in range(12):
            angle = math.pi * step / 6.0
            tip = (cx + length * math.cos(angle),
                   cy + length * math.sin(angle))
            clearance = min(
                [math.hypot(tip[0] - x, tip[1] - y) for x, y in others]
                + [_distance_to_segment(tip, a, b) for a, b in segments]
            )
            if best is None or clearance > best[0]:
                best = (clearance, tip)
        if best[0] >= 0.5 * BOND_LENGTH:
            break
    return best[1]


def stereo_draw(skeleton, bits):
    """按构型符号向量实现一份 2D 画法。

    返回 ``{"positions", "wedges", "hashes", "h_wedges", "rs", "ze",
    "notes"}``：``positions`` 是世界坐标（尚未平移装框），``wedges``/
    ``hashes`` 是 ``(中心, 配体)`` 键的实心楔形/散列键，``h_wedges``
    是 ``(中心, 尖端)`` 的隐式氢楔形；``rs``/``ze`` 只收录**确实实现
    出来**的单元（键的 Z/E 与坐标一致、中心的画法与构型一致），实现
    不出来的写进 ``notes``。

    步骤：先逐双键把一端取代基反射到轴的另一侧实现 Z/E——晶格对自身
    直线族镜像对称，键长键角不变；环内双键反射一侧等于整环镜像，翻
    不过去，记入 notes。再逐手性中心从合法画法里挑楔形/散列（见
    :func:`_center_options`），相邻中心不得重复标记同一根键（见
    :func:`_pick_marks`）；各中心不必镜像整分子。
    """
    adjacency = skeleton.adjacency()
    centers = stereocenters(skeleton)
    dbonds = stereogenic_double_bonds(skeleton)
    positions = layout(skeleton)
    notes = []

    bits_centers = bits[:len(centers)]
    bits_bonds = bits[len(centers):]

    for (u, v), bit in zip(dbonds, bits_bonds):
        if _bond_ze_bit(positions, adjacency, u, v) == bit:
            continue
        for end, other in ((u, v), (v, u)):
            candidate = dict(positions)
            _reflect_across(candidate, (u, v),
                            _side_nodes(adjacency, end, other))
            if _positions_valid(skeleton, candidate) and \
                    _bond_ze_bit(candidate, adjacency, u, v) == bit:
                positions = candidate
                break

    wedges, hashes, h_wedges = [], [], []
    rs, ze = {}, {}
    atoms = list(positions.values())
    segments = [(positions[u], positions[v]) for u, v, _ in skeleton.bonds]
    centers_data = [(center, ligands, bit)
                    for (center, ligands), bit in zip(centers, bits_centers)]
    option_sets = [(center, _center_options(positions, center, ligands, bit))
                   for center, ligands, bit in centers_data]
    picked = _pick_marks(option_sets)
    for (center, ligands, bit), (_, options), choice in zip(
            centers_data, option_sets, picked):
        if choice is None:
            notes.append("手性中心 R/S 无法在平面画法下表达")
            continue
        style, target = choice
        if style == "none":
            pass
        elif style == "h":
            h_wedges.append(
                (center, _h_wedge_tip(positions, center, ligands, atoms, segments))
            )
        elif style == "wedge":
            wedges.append(target)
        else:
            hashes.append(target)
        rs[center] = "R" if bit == 1 else "S"

    for (u, v), bit in zip(dbonds, bits_bonds):
        if _bond_ze_bit(positions, adjacency, u, v) == bit:
            ze[(u, v)] = "Z" if bit == 1 else "E"
        else:
            notes.append("双键 Z/E 无法在平面画法下表达（环内双键）")

    return {
        "positions": positions,
        "wedges": wedges,
        "hashes": hashes,
        "h_wedges": h_wedges,
        "rs": rs,
        "ze": ze,
        "notes": notes,
    }


def stereoisomer_draws(skeleton):
    """每个立体异构体一份画法：``[(bits, draw, label, meso), ...]``。

    ``label`` 按单元顺序拼接（如 ``(R,S)``、``(Z)``、``(R,E)``——未给
    原子编号，只按单元出现顺序区分），``meso`` 表示该构型与镜像相同。
    """
    units = _stereo_units(skeleton)
    result = []
    for bits in stereoisomer_bits(skeleton):
        label = ""
        if units:
            label = "(" + ",".join(
                ("R" if bit == 1 else "S") if kind == "center"
                else ("Z" if bit == 1 else "E")
                for (_, kind), bit in zip(units, bits)
            ) + ")"
        result.append((bits, stereo_draw(skeleton, bits), label,
                       is_meso_configuration(skeleton, bits)))
    return result
