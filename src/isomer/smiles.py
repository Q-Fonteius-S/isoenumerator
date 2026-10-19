"""SMILES 输出与解析。

**输出**：生成一个合法但不保证"规范（canonical）"的 SMILES。规范 SMILES
需要完整的 Morgan/Daylight 原子排序算法，超出本项目范围；这里做的是选一条
化学上有意义的主链（最长碳链）作为主干，其余作为支链，这样人读起来自然，
机器也能正确解析。

**解析**：本模块还实现了一个只覆盖上述输出所用子集的 SMILES 解析器
（``C``、``=``、括号支链、单位数字环闭合）。有了解析器就能做**回环验证**：
``parse(to_smiles(skeleton))`` 必须与原骨架同构。这是对 SMILES 生成正确性
最有力的独立检验，比人工盯几个例子可靠得多。
"""

from __future__ import annotations

from .canonical import canonical
from .descriptors import longest_chain
from .graph import GraphError, Skeleton

MARK = {1: "", 2: "="}
ORDER_OF = {"": 1, "=": 2, "-": 1}


def _ring_edges(cycle):
    size = len(cycle)
    return frozenset(
        (min(cycle[i], cycle[(i + 1) % size]), max(cycle[i], cycle[(i + 1) % size]))
        for i in range(size)
    )


def _order_between(adjacency, u, v):
    for neighbour, order in adjacency[u]:
        if neighbour == v:
            return order
    raise GraphError("邻接表中找不到键 ({}, {})".format(u, v))


def _subtree(adjacency, node, parent):
    """node 的子树（不含 node 自己）作为若干支链输出，每条支链带一对括号。"""
    out = []
    for neighbour, order in adjacency[node]:
        if neighbour == parent:
            continue
        out.append("(" + MARK[order] + "C" + _subtree(adjacency, neighbour, node) + ")")
    return "".join(out)


def _acyclic_smiles(adjacency, chain):
    """沿最长碳链走，链上原子内联输出，其余邻居作为支链。"""
    out = []
    last = len(chain) - 1
    for i, node in enumerate(chain):
        parent = chain[i - 1] if i > 0 else -1
        nxt = chain[i + 1] if i < last else -1
        out.append("C")
        for neighbour, order in adjacency[node]:
            if neighbour == parent or neighbour == nxt:
                continue
            out.append(
                "(" + MARK[order] + "C" + _subtree(adjacency, neighbour, node) + ")"
            )
        if nxt != -1:
            out.append(MARK[_order_between(adjacency, node, nxt)])
    return "".join(out)


def _unicyclic_smiles(skeleton, cycle):
    """环写成 ``C1...C1``，环上顶点的取代基全部作为支链。"""
    adjacency = skeleton.adjacency()
    excluded = _ring_edges(cycle)
    last = len(cycle) - 1
    parts = []
    for i, node in enumerate(cycle):
        token = "C" + ("1" if i in (0, last) else "")
        for neighbour, order in adjacency[node]:
            if (min(node, neighbour), max(node, neighbour)) in excluded:
                continue
            token += "(" + MARK[order] + "C" + _subtree(adjacency, neighbour, node) + ")"
        parts.append(token)
    return "".join(parts)


def to_smiles(skeleton):
    """把碳骨架转成 SMILES 字符串。"""
    if skeleton.is_tree():
        return _acyclic_smiles(skeleton.adjacency(), longest_chain(skeleton))
    if skeleton.is_unicyclic():
        return _unicyclic_smiles(skeleton, skeleton.find_cycle())
    raise GraphError(
        "骨架有 {} 条键、{} 个顶点，既不是树也不是单环图".format(
            skeleton.bond_count, skeleton.n
        )
    )


def parse_smiles(text):
    """解析本项目输出所用的 SMILES 子集，返回 :class:`~isomer.graph.Skeleton`。

    支持：碳原子 ``C``、双键 ``=``、单键 ``-``、括号支链、单位数字环闭合。
    遇到其它内容（杂原子、``%nn`` 环编号、芳香小写原子、立体符号）直接报错，
    因为本项目不会生成它们，静默跳过只会掩盖 bug。
    """
    bonds = []
    branch_stack = []
    open_rings = {}
    previous = None
    pending = 1
    atoms = 0

    for position, char in enumerate(text):
        if char == "C":
            index = atoms
            atoms += 1
            if previous is not None:
                bonds.append((previous, index, pending))
            pending = 1
            previous = index
        elif char in ORDER_OF:
            pending = ORDER_OF[char]
        elif char == "(":
            if previous is None:
                raise ValueError("位置 {} 处出现孤立的 '('".format(position + 1))
            branch_stack.append(previous)
        elif char == ")":
            if not branch_stack:
                raise ValueError("位置 {} 处的 ')' 没有匹配的 '('".format(position + 1))
            previous = branch_stack.pop()
        elif char.isdigit():
            label = int(char)
            if label in open_rings:
                atom, order = open_rings.pop(label)
                bonds.append((atom, previous, order))
            else:
                open_rings[label] = (previous, pending)
            pending = 1
        else:
            raise ValueError(
                "位置 {} 处的 {!r} 不在支持的 SMILES 子集内"
                "（只支持 C、=、-、括号和单位数字环闭合）".format(position + 1, char)
            )

    if branch_stack:
        raise ValueError("SMILES 中有 {} 个未闭合的 '('".format(len(branch_stack)))
    if open_rings:
        raise ValueError("SMILES 中有未闭合的环标记 {}".format(sorted(open_rings)))
    if atoms == 0:
        raise ValueError("SMILES 中没有碳原子")
    return Skeleton(atoms, bonds)


def round_trip_is_consistent(skeleton):
    """自检：``parse_smiles(to_smiles(s))`` 与原骨架同构。"""
    return canonical(parse_smiles(to_smiles(skeleton))) == canonical(skeleton)
