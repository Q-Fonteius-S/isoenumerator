"""把布局好的碳骨架拼成 SVG 字符串。

默认画键线式（skeletal formula）：只画键的线段，碳原子隐含在线段的
端点和拐角处，氢原子全部省略。单键画一条线，双键画两条平行短线，
三键画三条平行短线；孤立的单原子骨架（如 CH4）没有键可画，退化为
标出原子的简式。

``show_rs``/``show_ze`` 打开时，在手性中心和顺反双键旁标注 R/S 与 Z/E
（见 :mod:`isomer.stereo` 的标注约定）。标签放在背向配体的一侧，白描边
保证压在键线上也可读。

刻意手写 SVG 而不用 D3/Matplotlib：

* 仓库零依赖，评阅者克隆下来 ``py -m isomer`` 就能出图；
* 前端不依赖 CDN，断网也能正常显示；
* 键线式的画法逻辑很简单，自己写反而比配置绘图库更清楚。

坐标来自 :mod:`isomer.layout`（键都落在 60 度晶格上，键角天然合理），
本模块只负责"怎么画"。
"""

from __future__ import annotations

from html import escape

from .descriptors import hydrogens
from .layout import frame, layout
from .stereo import _end_substituents, rs_labels, stereocenters, ze_labels

PADDING = 26.0
ATOM_RADIUS = 12.0
BOND_WIDTH = 2.2
MULTI_BOND_WIDTH = 1.2
MULTI_BOND_OFFSET = 1.6
BOND_COLOR = "#0f172a"
HALO_COLOR = "#ffffff"
LABEL_OFFSET = 11.0


def _bond_geometry(start, end):
    """返回与键垂直的单位向量，用于把双键画成两条平行线。"""
    dx = end[0] - start[0]
    dy = end[1] - start[1]
    length = (dx * dx + dy * dy) ** 0.5
    if length == 0:
        return (0.0, 0.0)
    return (-dy / length, dx / length)


def _line(x1, y1, x2, y2, width):
    return (
        '<line x1="{:.2f}" y1="{:.2f}" x2="{:.2f}" y2="{:.2f}" '
        'stroke="{}" stroke-width="{}" stroke-linecap="butt"/>'.format(
            x1, y1, x2, y2, BOND_COLOR, width
        )
    )


def _bond(start, end, order):
    """一条键：单键一条线，双键两条平行线，三键三条平行线。"""
    if order == 1:
        return _line(start[0], start[1], end[0], end[1], BOND_WIDTH)
    nx, ny = _bond_geometry(start, end)
    signs = (-1, 1) if order == 2 else (-1, 0, 1)
    return "".join(
        _line(
            start[0] + sign * nx * MULTI_BOND_OFFSET,
            start[1] + sign * ny * MULTI_BOND_OFFSET,
            end[0] + sign * nx * MULTI_BOND_OFFSET,
            end[1] + sign * ny * MULTI_BOND_OFFSET,
            MULTI_BOND_WIDTH,
        )
        for sign in signs
    )


def _hydrogen_label(count):
    """碳上的氢数写成 ``CH3`` 这样的形式，下标用 tspan 实现。"""
    if count <= 0:
        return "C"
    if count == 1:
        return "CH"
    return 'CH<tspan font-size="9" dy="3">{}</tspan>'.format(count)


def _labeled_atom(node, point, hydrogen_count):
    """白底圆加 ``CH3`` 标签，用于标注模式或孤原子（如 CH4）。"""
    x, y = point
    return (
        '<circle cx="{:.2f}" cy="{:.2f}" r="{}" fill="{}"/>'
        '<text x="{:.2f}" y="{:.2f}" text-anchor="middle" dominant-baseline="central" '
        'font-family="-apple-system,Segoe UI,Helvetica,Arial,sans-serif" '
        'font-size="12" fill="{}">{}</text>'
    ).format(
        x, y, ATOM_RADIUS, HALO_COLOR,
        x, y, BOND_COLOR, _hydrogen_label(hydrogen_count),
    )


def _stereo_label(point, text):
    """带白描边的立体化学标注（R/S、Z/E），压在键线上也保持可读。"""
    x, y = point
    return (
        '<text x="{:.2f}" y="{:.2f}" text-anchor="middle" dominant-baseline="central" '
        'font-family="-apple-system,Segoe UI,Helvetica,Arial,sans-serif" font-size="11" '
        'font-weight="600" fill="{}" stroke="{}" stroke-width="3" '
        'paint-order="stroke">{}</text>'
    ).format(x, y, BOND_COLOR, HALO_COLOR, text)


def _away_offset(positions, anchors, base):
    """从 ``base`` 出发、背向 ``anchors`` 各点的偏移向量（长 LABEL_OFFSET）。"""
    sx = sy = 0.0
    for anchor in anchors:
        dx = positions[base][0] - positions[anchor][0]
        dy = positions[base][1] - positions[anchor][1]
        length = (dx * dx + dy * dy) ** 0.5
        if length > 0:
            sx += dx / length
            sy += dy / length
    norm = (sx * sx + sy * sy) ** 0.5
    if norm < 1e-6:
        return (0.0, -LABEL_OFFSET)
    return (sx / norm * LABEL_OFFSET, sy / norm * LABEL_OFFSET)


def _stereo_bodies(positions, skeleton, show_rs, show_ze):
    """R/S 与 Z/E 标签的 SVG 片段。"""
    adjacency = skeleton.adjacency()
    bodies = []
    if show_rs:
        centres = {centre: ligands for centre, ligands in stereocenters(skeleton)}
        for node, label in sorted(rs_labels(skeleton, positions).items()):
            anchors = [
                neighbour
                for _, neighbour in centres[node][:3]
                if neighbour is not None
            ]
            dx, dy = _away_offset(positions, anchors, node)
            bodies.append(_stereo_label(
                (positions[node][0] + dx, positions[node][1] + dy), label,
            ))
    if show_ze:
        for (u, v), label in sorted(ze_labels(skeleton, positions).items()):
            subs_u = _end_substituents(adjacency, u, v)
            subs_v = _end_substituents(adjacency, v, u)
            high_u, high_v = subs_u[0][1], subs_v[0][1]
            if high_u is None or high_v is None:
                continue
            mid = (
                (positions[u][0] + positions[v][0]) / 2.0,
                (positions[u][1] + positions[v][1]) / 2.0,
            )
            ax = positions[v][0] - positions[u][0]
            ay = positions[v][1] - positions[u][1]
            length = (ax * ax + ay * ay) ** 0.5
            if length == 0:
                continue
            nx, ny = -ay / length, ax / length
            sx = mid[0] - positions[high_u][0] + mid[0] - positions[high_v][0]
            sy = mid[1] - positions[high_u][1] + mid[1] - positions[high_v][1]
            if nx * sx + ny * sy > 0:
                nx, ny = -nx, -ny
            bodies.append(_stereo_label(
                (mid[0] + nx * LABEL_OFFSET, mid[1] + ny * LABEL_OFFSET), label,
            ))
    return bodies


def render(skeleton, show_hydrogens=False, show_rs=False, show_ze=False):
    """渲染成一段独立的 ``<svg>`` 字符串，默认键线式。

    ``show_hydrogens=True`` 时额外在每个碳上画出白底圆和氢数标签，
    方便对照原子个数；``show_rs``/``show_ze`` 打开时标注 R/S 与 Z/E。
    键线式下碳都隐含在键端，不再画点或标签。
    """
    positions, width, height = frame(layout(skeleton), PADDING)
    counts = hydrogens(skeleton)
    body = []

    for u, v, order in sorted(skeleton.bonds):
        body.append(_bond(positions[u], positions[v], order))

    if show_hydrogens or not skeleton.bonds:
        for node in sorted(positions):
            body.append(_labeled_atom(node, positions[node], counts[node]))

    body.extend(_stereo_bodies(positions, skeleton, show_rs, show_ze))

    return (
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {:.1f} {:.1f}" '
        'width="{:.1f}" height="{:.1f}" role="img">{}</svg>'
    ).format(width, height, width, height, "".join(body))


def document(skeleton, title=None, show_hydrogens=False, show_rs=False, show_ze=False):
    """渲染成一个可直接用浏览器打开的完整 HTML 文档。"""
    heading = escape(title) if title else "碳骨架"
    return (
        "<!DOCTYPE html>\n<html lang=\"zh-CN\">\n<head>\n<meta charset=\"utf-8\">\n"
        "<title>{}</title>\n<style>body{{margin:24px;font-family:-apple-system,"
        "Segoe UI,Helvetica,Arial,sans-serif;color:#0f172a}}h1{{font-size:18px}}"
        "</style>\n</head>\n<body>\n<h1>{}</h1>\n{}\n</body>\n</html>\n"
    ).format(
        heading, heading, render(skeleton, show_hydrogens, show_rs, show_ze)
    )
