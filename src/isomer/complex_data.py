# -*- coding: utf-8 -*-
"""配合物磁化率数据卡片: 读取 data/complexes.json 并按配体组成匹配。

数据摘自 Landolt-Börnstein II/27A（Springer, 2007）的章节数据页，每张卡片
标注章节号与 DOI。本模块只负责读取与匹配，卡片正文见 data/complexes.json。
"""

import json
import os

_cache = {}


def default_path():
    """返回 data/complexes.json 的候选路径（项目根或包目录）。"""
    here = os.path.dirname(os.path.abspath(__file__))
    candidates = [
        os.path.join(here, "..", "..", "data", "complexes.json"),  # 源码树
        os.path.join(here, "data", "complexes.json"),               # 包内
    ]
    for path in candidates:
        if os.path.isfile(path):
            return path
    return candidates[0]


def load(path=None):
    """读取卡片数据库（带缓存）。文件不存在时返回空库。"""
    path = path or default_path()
    if path not in _cache:
        if not os.path.isfile(path):
            _cache[path] = {"meta": {}, "cards": []}
        else:
            with open(path, encoding="utf-8") as handle:
                _cache[path] = json.load(handle)
    return _cache[path]


def all_cards(path=None):
    return list(load(path).get("cards", []))


def match_cards(geometry, ligands, bidentate=None, path=None):
    """按构型 + 单齿/双齿配体组成精确匹配卡片，返回卡片列表。

    ligands/bidentate 为 {名称: 个数} 字典，与卡片字段逐键相等才命中；
    同一组成可能对应多张卡片（如 CN:6 对应 K3[Co(CN)6] 与 K4[Fe(CN)6]）。
    """
    bidentate = bidentate or {}
    found = []
    for card in all_cards(path):
        if card.get("geometry") != geometry:
            continue
        if dict(card.get("ligands", {})) != dict(ligands):
            continue
        if dict(card.get("bidentate", {})) != dict(bidentate):
            continue
        found.append(card)
    return found


def format_card(card, units=None):
    """把一张卡片格式化成 CLI 展示行（不含表头），返回字符串列表。"""
    units = units or ("10⁻⁶ cm³ mol⁻¹", "10⁻⁶ m³ mol⁻¹")
    unit_cgs, unit_si = units
    lines = []
    head = "{} {}（章节 {}，DOI {}）".format(
        card.get("formula", ""), card.get("name_zh", ""),
        card.get("chapter", "?"), card.get("doi", "?"))
    if card.get("isomer_note"):
        head += " " + card["isomer_note"]
    lines.append(head)
    for value in card.get("values", []):
        text = "    实测 χm = {}（cgs, {}）/ {}（SI, {}）".format(
            value.get("cgs"), unit_cgs, value.get("si"), unit_si)
        if value.get("condition"):
            text += "；" + value["condition"]
        refs = value.get("refs", [])
        if refs:
            text += "；文献 {}".format(", ".join(str(r) for r in refs))
        lines.append(text)
    if card.get("remark"):
        lines.append("    备注：" + card["remark"])
    return lines
