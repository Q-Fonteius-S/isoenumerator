"""把布局好的碳骨架拼成 SVG 字符串。

刻意手写 SVG 而不用 D3/Matplotlib：

* 仓库零依赖，评阅者克隆下来 ``py -m isomer`` 就能出图；
* 前端不依赖 CDN，断网也能正常显示；
* 化学结构式的画法（单键一条线、双键两条平行线、碳上标氢数）逻辑很简单，
  自己写反而比配置绘图库更清楚。

坐标来自 :mod:`isomer.layout`，本模块只负责"怎么画"。
"""

from __future__ import annotations

from html import escape

from .descriptors import hydrogens
from .layout import frame, layout

PADDING = 26.0
ATOM_RADIUS = 12.0
DOT_RADIUS = 3.6
DOUBLE_BOND_GAP = 3.2
BOND_COLOR = "#475569"
ATOM_COLOR = "#0f172a"
HALO_COLOR = "#ffffff"


def _bond_geometry(start, end):
    """返回与键垂直的单位向量，用于把双键画成两条平行线。"""
    dx = end[0] - start[0]
    dy = end[1] - start[1]
    length = (dx * dx + dy * dy) ** 0.5
    if length == 0:
        return (0.0, 0.0)
    return (-dy / length, dx / length)


def _line(x1, y1, x2, y2, width=2.2):
    return (
        '<line x1="{:.2f}" y1="{:.2f}" x2="{:.2f}" y2="{:.2f}" '
        'stroke="{}" stroke-width="{}" stroke-linecap="round"/>'.format(
            x1, y1, x2, y2, BOND_COLOR, width
        )
    )


def _hydrogen_label(count):
    """碳上的氢数写成 ``CH3`` 这样的形式，下标用 tspan 实现。"""
    if count <= 0:
        return "C"
    if count == 1:
        return "CH"
    return 'CH<tspan font-size="9" dy="3">{}</tspan>'.format(count)


def _atom(node, point, hydrogen_count, show_hydrogens):
    x, y = point
    if not show_hydrogens:
        return '<circle cx="{:.2f}" cy="{:.2f}" r="{}" fill="{}"/>'.format(
            x, y, DOT_RADIUS, ATOM_COLOR
        )
    return (
        '<circle cx="{:.2f}" cy="{:.2f}" r="{}" fill="{}"/>'
        '<text x="{:.2f}" y="{:.2f}" text-anchor="middle" dominant-baseline="central" '
        'font-family="-apple-system,Segoe UI,Helvetica,Arial,sans-serif" '
        'font-size="12" fill="{}">{}</text>'
    ).format(
        x, y, ATOM_RADIUS, HALO_COLOR,
        x, y, ATOM_COLOR, _hydrogen_label(hydrogen_count),
    )


def render(skeleton, show_hydrogens=True):
    """渲染成一段独立的 ``<svg>`` 字符串。"""
    positions, width, height = frame(layout(skeleton), PADDING)
    counts = hydrogens(skeleton)
    body = []

    for u, v, order in sorted(skeleton.bonds):
        start, end = positions[u], positions[v]
        if order == 1:
            body.append(_line(start[0], start[1], end[0], end[1]))
        else:
            nx, ny = _bond_geometry(start, end)
            for sign in (-1, 1):
                body.append(
                    _line(
                        start[0] + sign * nx * DOUBLE_BOND_GAP,
                        start[1] + sign * ny * DOUBLE_BOND_GAP,
                        end[0] + sign * nx * DOUBLE_BOND_GAP,
                        end[1] + sign * ny * DOUBLE_BOND_GAP,
                        width=1.8,
                    )
                )

    for node in sorted(positions):
        body.append(_atom(node, positions[node], counts[node], show_hydrogens))

    return (
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {:.1f} {:.1f}" '
        'width="{:.1f}" height="{:.1f}" role="img">{}</svg>'
    ).format(width, height, width, height, "".join(body))


def document(skeleton, title=None, show_hydrogens=True):
    """渲染成一个可直接用浏览器打开的完整 HTML 文档。"""
    heading = escape(title) if title else "碳骨架"
    return (
        "<!DOCTYPE html>\n<html lang=\"zh-CN\">\n<head>\n<meta charset=\"utf-8\">\n"
        "<title>{}</title>\n<style>body{{margin:24px;font-family:-apple-system,"
        "Segoe UI,Helvetica,Arial,sans-serif;color:#0f172a}}h1{{font-size:18px}}"
        "</style>\n</head>\n<body>\n<h1>{}</h1>\n{}\n</body>\n</html>\n"
    ).format(heading, heading, render(skeleton, show_hydrogens))
