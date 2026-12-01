"""分子式解析与不饱和度判定。

本项目只处理碳氢化合物 ``CnHm``。碳是四价的，氢是一价的，因此给定碳原子数
后氢原子数就唯一确定了"不饱和度"（缺氢对数），而不饱和度决定了枚举策略：

* 不饱和度 0 —— 饱和无环，即烷烃，碳骨架是一棵树；
* 不饱和度 1 —— 要么含一个碳碳双键（单烯烃），要么含一个环（环烷烃）；
* 不饱和度 2 —— 炔烃、二烯烃（一个环 + 一个双键的环烯烃）、双环烷烃四类，
  圈秩最多 2、键级最多 3，规范化去重仍然有精确算法；
* 不饱和度 ≥3 —— 圈秩与多键的组合超出当前实现范围，解析阶段直接拒绝。
"""

from __future__ import annotations

import re

_ATOM = re.compile(r"([A-Z][a-z]?)(\d*)")
_SUPPORTED = ("C", "H")


class FormulaError(ValueError):
    """分子式无法解析，或超出当前支持的枚举范围。"""


def format_formula(carbons, hydrogens):
    # type: (int, int) -> str
    """按化学惯例排版分子式：下标为 1 时省略，所以甲烷是 ``CH4`` 而非 ``C1H4``。"""
    def part(symbol, count):
        return symbol if count == 1 else "{}{}".format(symbol, count)

    return part("C", carbons) + part("H", hydrogens)


class Formula(object):
    """一个已经通过合法性校验的碳氢分子式。"""

    __slots__ = ("carbons", "hydrogens")

    def __init__(self, carbons, hydrogens):
        # type: (int, int) -> None
        self.carbons = carbons
        self.hydrogens = hydrogens

    @property
    def unsaturation(self):
        # type: () -> int
        """不饱和度 = (2n + 2 - m) / 2，即相对于烷烃缺少的氢对数。"""
        return (2 * self.carbons + 2 - self.hydrogens) // 2

    def __str__(self):
        # type: () -> str
        return format_formula(self.carbons, self.hydrogens)

    def __repr__(self):
        # type: () -> str
        return "Formula({!r})".format(str(self))

    def __eq__(self, other):
        if not isinstance(other, Formula):
            return NotImplemented
        return (self.carbons, self.hydrogens) == (other.carbons, other.hydrogens)

    def __hash__(self):
        return hash((self.carbons, self.hydrogens))


def parse(text):
    # type: (str) -> Formula
    """把 ``"C6H14"`` 这样的字符串解析成 :class:`Formula`。

    任何不符合碳氢化合物规则、或超出支持范围的输入都抛出
    :class:`FormulaError`，错误信息面向使用者，会说明具体原因。
    """
    if text is None:
        raise FormulaError("分子式不能为空")
    raw = text.strip()
    if not raw:
        raise FormulaError("分子式不能为空")

    counts = {}
    pos = 0
    while pos < len(raw):
        match = _ATOM.match(raw, pos)
        if not match:
            raise FormulaError(
                "无法解析分子式 {!r}：位置 {} 处的 {!r} 不是合法的元素符号".format(
                    raw, pos + 1, raw[pos]
                )
            )
        symbol, digits = match.group(1), match.group(2)
        counts[symbol] = counts.get(symbol, 0) + (int(digits) if digits else 1)
        pos = match.end()

    unknown = sorted(set(counts) - set(_SUPPORTED))
    if unknown:
        raise FormulaError(
            "暂不支持元素 {}：当前只处理碳氢化合物（C、H），"
            "杂原子会引入价键规则和立体化学的额外分支".format("、".join(unknown))
        )

    carbons = counts.get("C", 0)
    hydrogens = counts.get("H", 0)
    if carbons == 0:
        raise FormulaError("分子式 {!r} 中没有碳原子".format(raw))
    if hydrogens == 0:
        raise FormulaError("分子式 {!r} 中没有氢原子，不是碳氢化合物".format(raw))
    if hydrogens > 2 * carbons + 2:
        raise FormulaError(
            "分子式 {} 中氢原子过多：{} 个碳最多只能结合 {} 个氢".format(
                raw, carbons, 2 * carbons + 2
            )
        )
    if (2 * carbons + 2 - hydrogens) % 2 != 0:
        raise FormulaError(
            "分子式 {} 的氢原子数不合法：碳氢化合物的氢数必须与 2n+2 同奇偶".format(raw)
        )

    formula = Formula(carbons, hydrogens)
    unsat = formula.unsaturation
    if unsat > 2:
        raise FormulaError(
            "分子式 {} 的不饱和度为 {}，超出当前支持范围（0、1 或 2）。"
            "不饱和度 ≥3 时圈秩与多键的组合需要通用图同构算法，"
            "详见 README 的局限说明".format(raw, unsat)
        )
    if unsat == 1 and carbons < 2:
        raise FormulaError(
            "分子式 {} 不合法：一个碳原子既无法成环也无法形成碳碳双键".format(raw)
        )
    if unsat == 2 and carbons < 2:
        raise FormulaError(
            "分子式 {} 不合法：不饱和度为 2 至少需要两个碳原子（如 C2H2 乙炔）".format(raw)
        )
    return formula
