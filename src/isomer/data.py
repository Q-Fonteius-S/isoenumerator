# -*- coding: utf-8 -*-
"""内置化合物数据库: 常见烷烃 / 烯烃 / 环烷烃的物性与谱图峰值数据。

数据文件 data/compounds.json 由 tools/fetch_compound_data.py 从公开数据库
(NIST Chemistry WebBook、PubChem) 生成, 键是本项目枚举器输出的 SMILES。
本模块只负责读取、按 SMILES 匹配, 以及用峰值数据自绘谱图 SVG。
"""

import json
import os

_cache = {}


def default_path():
    """返回 data/compounds.json 的候选路径（项目根或包目录）。"""
    here = os.path.dirname(os.path.abspath(__file__))
    candidates = [
        os.path.join(here, "..", "..", "data", "compounds.json"),  # 源码树
        os.path.join(here, "data", "compounds.json"),               # 包内
    ]
    for path in candidates:
        if os.path.isfile(path):
            return path
    return candidates[0]


def load(path=None):
    """读取化合物数据（带缓存）。文件不存在时返回空数据库。"""
    path = path or default_path()
    if path not in _cache:
        if not os.path.isfile(path):
            _cache[path] = {"meta": {}, "compounds": {}}
        else:
            with open(path, encoding="utf-8") as handle:
                _cache[path] = json.load(handle)
    return _cache[path]


def lookup(smiles, path=None):
    """按 SMILES 查化合物记录; 没有数据返回 None。"""
    return load(path).get("compounds", {}).get(smiles)


def available_smiles(path=None):
    return set(load(path).get("compounds", {}))


def _property_lines(record):
    lines = []
    if record.get("boiling_point"):
        bp = record["boiling_point"]
        text = "{:.1f} K".format(bp["value_K"])
        if bp.get("uncertainty"):
            text += " ± {}".format(bp["uncertainty"])
        lines.append("沸点 " + text)
    if record.get("melting_point"):
        mp = record["melting_point"]
        text = "{:.1f} K".format(mp["value_K"])
        if mp.get("uncertainty"):
            text += " ± {}".format(mp["uncertainty"])
        if mp.get("quantity") == "Ttriple":
            lines.append("熔点（三相点） " + text)
        else:
            lines.append("熔点 " + text)
    if record.get("critical_temperature"):
        tc = record["critical_temperature"]
        text = "{:.1f} K".format(tc["value_K"])
        if tc.get("uncertainty"):
            text += " ± {}".format(tc["uncertainty"])
        lines.append("临界温度 " + text)
    if record.get("critical_pressure"):
        pc = record["critical_pressure"]
        value = ("%.4f" % pc.get("value_mpa", pc["value_K"])).rstrip("0").rstrip(".")
        lines.append("临界压力 " + value + " " + pc.get("unit", "MPa"))
    if record.get("vaporization_enthalpy"):
        dv = record["vaporization_enthalpy"]
        text = "{} kJ/mol".format(
            ("%.3f" % dv["value_kj_mol"]).rstrip("0").rstrip("."))
        if dv.get("uncertainty"):
            text += " ± {}".format(dv["uncertainty"])
        text += "（{:.1f} K）".format(dv["temperature_K"])
        lines.append("汽化焓 " + text)
    if record.get("density"):
        lines.append("密度 " + record["density"]["text"])
    if record.get("molecular_weight") is not None:
        lines.append("分子量 " + str(record["molecular_weight"]))
    if record.get("xlogp") is not None:
        lines.append("XLogP " + str(record["xlogp"]))
    if record.get("exact_mass") is not None:
        lines.append("精确质量 " + str(record["exact_mass"]))
    if record.get("cas"):
        lines.append("CAS " + record["cas"])
    if record.get("iupac_name"):
        lines.append("IUPAC 名 " + record["iupac_name"])
    return lines


def property_text(record):
    """物性摘要: 一行中文文本（用于 CLI 详情与网页卡片）。"""
    return " · ".join(_property_lines(record))


def property_summary(record):
    """精简摘要: 只取沸点 / 熔点 / 汽化焓（用于 CLI 列表标注）。"""
    lines = []
    if record.get("boiling_point"):
        lines.append("沸点 {:.1f} K".format(record["boiling_point"]["value_K"]))
    if record.get("melting_point"):
        mp = record["melting_point"]
        label = "熔点" if mp.get("quantity") != "Ttriple" else "熔点（三相点）"
        lines.append(label + " {:.1f} K".format(mp["value_K"]))
    if record.get("vaporization_enthalpy"):
        dv = record["vaporization_enthalpy"]
        lines.append("汽化焓 {} kJ/mol".format(
            ("%.3f" % dv["value_kj_mol"]).rstrip("0").rstrip(".")))
    return " · ".join(lines)


# ---------- 谱图自绘 ----------

MS_W, MS_H = 340, 180
IR_W, IR_H = 340, 160
_INK = "#0f172a"
_AXIS = "#64748b"


def _esc(text):
    return str(text)


def ms_spectrum_svg(record):
    """质谱棒状图（m/z 对相对强度, 最高峰归一到 100）。"""
    peaks = [tuple(p) for p in record.get("ms", {}).get("peaks", [])]
    if not peaks:
        return ""
    max_y = max(y for _, y in peaks) or 1
    max_x = max(x for x, _ in peaks)
    ml, mr, mt, mb = 36.0, 8.0, 12.0, 24.0
    pw, ph = MS_W - ml - mr, MS_H - mt - mb
    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" '
        'role="img" aria-label="质谱棒状图">' % (MS_W, MS_H),
        '<rect x="0" y="0" width="%d" height="%d" fill="white"/>' % (MS_W, MS_H),
        '<line x1="{0}" y1="{1}" x2="{0}" y2="{2}" stroke="{3}" stroke-width="1"/>'.format(
            ml, mt, mt + ph, _AXIS),
        '<line x1="{0}" y1="{1}" x2="{2}" y2="{1}" stroke="{3}" stroke-width="1"/>'.format(
            ml, mt + ph, ml + pw, _AXIS),
    ]
    for x, y in peaks:
        px = ml + (x / max_x) * pw
        height = (y / max_y) * ph
        parts.append(
            '<line x1="{0:.2f}" y1="{1:.2f}" x2="{0:.2f}" y2="{2:.2f}" '
            'stroke="{3}" stroke-width="1.6"/>'.format(px, mt + ph, mt + ph - height, _INK))
    for tick in (0, max_y, max_y // 2):
        parts.append(
            '<text x="{0}" y="{1}" font-size="8" fill="{2}" text-anchor="end">{3}</text>'.format(
                ml - 4, mt + ph - (tick / max_y) * ph + 3, _AXIS, _esc(tick)))
    for tick in (0, max_x, max_x // 2):
        parts.append(
            '<text x="{0:.1f}" y="{1}" font-size="8" fill="{2}" text-anchor="middle">{3}</text>'.format(
                ml + (tick / max_x) * pw, mt + ph + 10, _AXIS, _esc(tick)))
    parts.append(
        '<text x="{0}" y="{1}" font-size="8" fill="{2}">m/z</text>'.format(
            ml + pw - 10, mt + ph + 20, _AXIS))
    parts.append(
        '<text x="{0}" y="{1}" font-size="8" fill="{2}" text-anchor="end">相对强度</text>'.format(
            ml + pw, mt + 6, _AXIS))
    parts.append("</svg>")
    return "".join(parts)


def ir_spectrum_svg(record):
    """红外吸收曲线（波数横轴按习惯从高到低）。"""
    points = [tuple(p) for p in record.get("ir", {}).get("points", [])]
    if len(points) < 2:
        return ""
    xs = [p[0] for p in points]
    ys = [p[1] for p in points]
    x_min, x_max = min(xs), max(xs)
    y_max = max(ys) or 1.0
    y_min = min(min(ys), 0.0)
    ml, mr, mt, mb = 36.0, 8.0, 12.0, 24.0
    pw, ph = IR_W - ml - mr, IR_H - mt - mb
    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" '
        'role="img" aria-label="红外吸收曲线">' % (IR_W, IR_H),
        '<rect x="0" y="0" width="%d" height="%d" fill="white"/>' % (IR_W, IR_H),
        '<line x1="{0}" y1="{1}" x2="{0}" y2="{2}" stroke="{3}" stroke-width="1"/>'.format(
            ml, mt, mt + ph, _AXIS),
        '<line x1="{0}" y1="{1}" x2="{2}" y2="{1}" stroke="{3}" stroke-width="1"/>'.format(
            ml, mt + ph, ml + pw, _AXIS),
    ]
    coords = []
    for x, y in points:
        px = ml + (x_max - x) / (x_max - x_min) * pw if x_max > x_min else ml
        py = mt + ph - (y - y_min) / (y_max - y_min) * ph if y_max > y_min else mt + ph
        coords.append("{0:.2f},{1:.2f}".format(px, py))
    parts.append(
        '<polyline points="{}" fill="none" stroke="{}" stroke-width="1.2"/>'.format(
            " ".join(coords), _INK))
    for tick in (y_min, y_max, (y_min + y_max) / 2):
        parts.append(
            '<text x="{0}" y="{1}" font-size="8" fill="{2}" text-anchor="end">{3:.2f}</text>'.format(
                ml - 4, mt + ph - (tick - y_min) / (y_max - y_min) * ph + 3, _AXIS, tick))
    step = 1000 if x_max - x_min > 2000 else 500
    for tick in range(int(x_min // step) * step, int(x_max) + 1, step):
        if tick < x_min or tick > x_max:
            continue
        px = ml + (x_max - tick) / (x_max - x_min) * pw
        parts.append(
            '<text x="{0:.1f}" y="{1}" font-size="8" fill="{2}" text-anchor="middle">{3}</text>'.format(
                px, mt + ph + 10, _AXIS, _esc(tick)))
    parts.append(
        '<text x="{0}" y="{1}" font-size="8" fill="{2}">cm\u207b\u00b9</text>'.format(
            ml + pw - 12, mt + ph + 20, _AXIS))
    parts.append("</svg>")
    return "".join(parts)


def spectra_svg(record):
    """返回 {"ms": svg, "ir": svg}; 缺失谱图时键不存在。"""
    out = {}
    if record.get("ms"):
        out["ms"] = ms_spectrum_svg(record)
    if record.get("ir"):
        out["ir"] = ir_spectrum_svg(record)
    return out
