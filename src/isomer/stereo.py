"""R/S 与 Z/E 立体化学：手性中心与顺反双键的识别、计数和 2D 标注。

**CIP 优先级（球层展开法）**

配体之间比大小是 R/S、Z/E 的地基。全部原子都是碳，唯一需要区分的是
"沿哪条键级到达"，于是配体签名 = ``(到达键级, 第 1 球层, 第 2 球层, ...)``，
每个球层是从上一球层新到达的顶点所用键级的**降序多重集**。双键/三键按
幻原子规则处理：键级越高，等效于该邻居出现次数越多，优先级越高。逐球层
比较与 CIP 的逐球规则一致；所有球层都相同 ⟺ 两配体对 CIP 不可区分。
隐式氢是优先级最低的配体，签名为 ``(0,)``。

**手性中心**：四价、全单键、四个配体两两 CIP 可区分的碳。环上碳的
两个"环路径"天然作为两个配体参与比较（如 1,2-二甲基环丙烷的两个取代
碳都是手性中心，而甲基环己烷的取代碳不是）。

**顺反双键**：

* 无环 C=C：两端各有两个 CIP 可区分的取代基才是立体源；累积双键
  （任一端还连着别的双键，如丙二烯）两端共面性被破坏，无顺反异构；
* 环内 C=C：≤7 元环被环锁死为顺式，不算立体源；环辛烯起顺反异构
  存在，恒算。

**计数**：每个立体单元取 ± 两种符号，2^k 种组合用**带立体标注的规范形**
去重：单元按"描述 + 符号"排序后拼在构造规范形后面。可互换单元的描述
相同，交换它们的符号不改变字符串——这正是去重想要的。手性中心符号取反
对应镜像（meso 构型即"符号全反后规范形不变"）；双键符号在镜像下不变。

**2D 标注约定**（与 :mod:`isomer.layout` 的画布配合）：

* R/S：优先级最低的配体（通常是隐式氢）视为朝向纸面后方；前三个配体
  按 CIP 序在画布上顺时针为 R、逆时针为 S。这是骨架式画法（隐氢在纸面
  后）的标准约定。
* Z/E：两端优先级较高的取代基位于双键轴同侧为 Z。环内双键在凸多边形
  画法里恒为顺式，不再重复标注，其顺反体现在计数里。

**已知局限**：累积二烯的轴手性、反式环辛烯的平面手性不在本模块范围
（用户只要求 R/S 与 Z/E），文档中已说明。
"""

from __future__ import annotations

from itertools import product

from .canonical import canonical
from .graph import MAX_VALENCE

#: 隐式氢的 CIP 签名：低于任何碳配体（碳配体第一元素是到达键级 ≥ 1）
H_KEY = (0,)


def _fragment_signature(adjacency, start, parent):
    """以 ``start`` 为根、父为 ``parent`` 的片段的 CIP 签名：逐球层键级多重集。

    球层内只需比较"到达键级"（所有原子都是碳；键级 2/3 相当于幻原子
    复制）。同一球层的顶点先全部登记，再展开下一层——环上"同一层内部
    互连"的边不会被误算到更深层。
    """
    layers = []
    seen = {parent}
    frontier = {start}
    while frontier:
        for node in frontier:
            seen.add(node)
        orders = []
        nxt = set()
        for node in frontier:
            for neighbour, order in adjacency[node]:
                if neighbour in seen:
                    continue
                orders.append(order)
                nxt.add(neighbour)
        layers.append(tuple(sorted(orders, reverse=True)))
        frontier = nxt
    return tuple(layers)


def _ligand_key(adjacency, start, parent, order):
    """经键级 ``order`` 到达 ``start`` 的配体签名（含到达键级）。"""
    return (order,) + _fragment_signature(adjacency, start, parent)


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
            ligands.append((_ligand_key(adjacency, neighbour, center, 1),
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
    subs = [(_ligand_key(adjacency, neighbour, end, order), neighbour)
            for neighbour, order in adjacency[end] if neighbour != other]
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


def _unit_descriptions(skeleton):
    """``[(描述, 类型), ...]``：每个立体单元的规范描述。

    描述只由单元的局部结构（配体签名多重集）组成：两个单元描述相同 ⟺
    它们在构造的自同构下可互换——带立体标注的规范形靠这一点去重。
    ``类型`` 是 ``"center"`` 或 ``"bond"``。
    """
    units = []
    for _, ligands in stereocenters(skeleton):
        units.append((tuple(sig for sig, _ in ligands), "center"))
    adjacency = skeleton.adjacency()
    for u, v in stereogenic_double_bonds(skeleton):
        subs_u = _end_substituents(adjacency, u, v)
        subs_v = _end_substituents(adjacency, v, u)
        desc = tuple(sorted((tuple(sig for sig, _ in subs_u),
                             tuple(sig for sig, _ in subs_v))))
        units.append((desc, "bond"))
    return units


def _annotated_key(skeleton, bits):
    """构造规范形 + 各单元"描述:符号"的排序拼接。"""
    units = _unit_descriptions(skeleton)
    if not units:
        return canonical(skeleton)
    parts = sorted("{}:{}".format(desc, bit)
                   for (desc, _), bit in zip(units, bits))
    return canonical(skeleton) + "#" + ",".join(parts)


def mirror_bits(skeleton, bits):
    """把构型符号向量镜面翻转：手性中心取反，双键顺反不变。"""
    return tuple(-bit if kind == "center" else bit
                 for (_, kind), bit in zip(_unit_descriptions(skeleton), bits))


def stereoisomer_count(skeleton):
    """该构造的立体异构体总数（含自身）。

    全部 2^k 种符号组合经带立体标注的规范形去重后计数；k = 0 时为 1。
    同分异构的镜像对（对映体）计为两种，meso 构型只计一种。
    """
    units = _unit_descriptions(skeleton)
    seen = set()
    for bits in product((1, -1), repeat=len(units)):
        seen.add(_annotated_key(skeleton, bits))
    return len(seen)


def is_meso_configuration(skeleton, bits):
    """该构型是否非手性：镜像的标注规范形与自身相同。"""
    return _annotated_key(skeleton, mirror_bits(skeleton, bits)) == \
        _annotated_key(skeleton, bits)


def rs_labels(skeleton, positions):
    """给 2D 画布上的实现标 R/S：``{顶点: "R"/"S"}``。

    最低优先配体（通常是隐式氢）视为朝向纸面后方；前三个配体按 CIP 序
    在画布上顺时针为 R、逆时针为 S。
    """
    labels = {}
    for center, ligands in stereocenters(skeleton):
        p1 = positions[ligands[0][1]]
        p2 = positions[ligands[1][1]]
        p3 = positions[ligands[2][1]]
        area = ((p2[0] - p1[0]) * (p3[1] - p1[1])
                - (p2[1] - p1[1]) * (p3[0] - p1[0]))
        labels[center] = "R" if area < 0 else "S"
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
