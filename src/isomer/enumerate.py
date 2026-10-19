"""对外统一入口：给一个分子式，返回它的全部构造异构体。

按不饱和度分派到不同的枚举策略：

===========  =====================================  =========================
不饱和度     结构类型                                调用
===========  =====================================  =========================
0            烷烃（无环、全单键）                    :func:`~isomer.trees.alkanes`
1            单烯烃（一个 C=C、无环）                :func:`~isomer.trees.alkenes`
1            环烷烃（一个环、全单键）                :func:`~isomer.rings.cycloalkanes`
===========  =====================================  =========================

不饱和度 1 时两类都要枚举，因为它们是**互不重叠**的两个家族：一个把不饱和度
用在双键上，一个用在环上。
"""

from __future__ import annotations

from .canonical import canonical
from .formula import Formula, FormulaError, parse
from .rings import cycloalkanes
from .trees import alkanes, alkenes

ALKANE = "alkane"
ALKENE = "alkene"
CYCLOALKANE = "cycloalkane"

KIND_LABEL = {
    ALKANE: "烷烃（无环、全单键）",
    ALKENE: "单烯烃（一个 C=C、无环）",
    CYCLOALKANE: "环烷烃（一个环、全单键）",
}

#: 碳数上限。异构体数量随 n 指数增长（烷烃 n=20 已有 366319 种），实测
#: C14 全量枚举约 1 分钟，再往上就不适合交互式使用了。需要更大规模时
#: 可以用 ``enumerate_isomers(formula, limit=...)`` 或 CLI 的 ``--limit`` 放开。
SUPPORTED_MAX_CARBONS = 14


class Isomer(object):
    """一个构造异构体：碳骨架 + 它属于哪一类。"""

    __slots__ = ("skeleton", "kind", "_canonical")

    def __init__(self, skeleton, kind):
        # type: (object, str) -> None
        self.skeleton = skeleton
        self.kind = kind
        self._canonical = canonical(skeleton)

    @property
    def canonical_form(self):
        # type: () -> str
        return self._canonical

    @property
    def label(self):
        # type: () -> str
        return KIND_LABEL[self.kind]

    def __repr__(self):
        return "Isomer({}, {})".format(self.kind, self._canonical)


class IsomerSet(object):
    """某个分子式下的全部构造异构体，按类别分组。"""

    __slots__ = ("formula", "groups")

    def __init__(self, formula, groups):
        # type: (Formula, list) -> None
        self.formula = formula
        self.groups = groups  # [(kind, [Isomer, ...]), ...]

    def __iter__(self):
        for _, isomers in self.groups:
            for isomer in isomers:
                yield isomer

    def __len__(self):
        return sum(len(isomers) for _, isomers in self.groups)

    def by_kind(self, kind):
        for candidate, isomers in self.groups:
            if candidate == kind:
                return isomers
        return []

    def all(self):
        return list(self)

    def counts(self):
        """``[(类别, 数量), ...]``，只包含非空的类别。"""
        return [(kind, len(isomers)) for kind, isomers in self.groups if isomers]

    def canonical_forms(self):
        """全部规范形的集合，供测试做"无重复"断言。"""
        return set(isomer.canonical_form for isomer in self)


def enumerate_isomers(formula, limit=SUPPORTED_MAX_CARBONS):
    """枚举 ``formula`` 的全部构造异构体。

    :param formula: ``Formula`` 实例或 ``"C6H14"`` 这样的字符串
    :param limit: 允许的最大碳原子数，超出则抛 :class:`FormulaError`
    :returns: :class:`IsomerSet`
    """
    if isinstance(formula, str):
        formula = parse(formula)
    if not isinstance(formula, Formula):
        raise FormulaError("formula 必须是字符串或 Formula 实例，收到 {!r}".format(formula))
    if formula.carbons > limit:
        raise FormulaError(
            "碳原子数 {} 超过上限 {}：异构体数量随 n 指数增长"
            "（烷烃 n=20 已有 366319 种），请先调小规模".format(formula.carbons, limit)
        )

    n = formula.carbons
    if formula.unsaturation == 0:
        groups = [(ALKANE, [Isomer(s, ALKANE) for s in alkanes(n)])]
    else:
        groups = [
            (ALKENE, [Isomer(s, ALKENE) for s in alkenes(n)]),
            (CYCLOALKANE, [Isomer(s, CYCLOALKANE) for s in cycloalkanes(n)]),
        ]
    return IsomerSet(formula, groups)
