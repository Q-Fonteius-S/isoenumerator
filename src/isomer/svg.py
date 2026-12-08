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

import math
from html import escape

from .descriptors import hydrogens
from .layout import frame, layout
from .stereo import _end_substituents, rs_labels, ze_labels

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


def _wedge_bond(start, end, filled):
    """楔形键：实心三角（指向观察者）或渐宽虚线散列键（背向观察者）。

    中心端窄、配体端宽，配体端半宽约 6.5px。散列键画 4 根与键轴
    垂直的短横线，长度从中心向配体线性加宽。
    """
    dx = end[0] - start[0]
    dy = end[1] - start[1]
    length = (dx * dx + dy * dy) ** 0.5
    if length < 1e-6:
        return ""
    ux, uy = dx / length, dy / length
    nx, ny = -uy, ux
    half = 6.5
    if filled:
        return (
            '<polygon points="{:.2f},{:.2f} {:.2f},{:.2f} {:.2f},{:.2f}" '
            'fill="{}"/>'.format(
                start[0], start[1],
                end[0] + nx * half, end[1] + ny * half,
                end[0] - nx * half, end[1] - ny * half,
                BOND_COLOR,
            )
        )
    lines = []
    for t in (0.2, 0.4, 0.6, 0.8):
        px = start[0] + t * dx
        py = start[1] + t * dy
        w = half * t
        lines.append(
            '<line x1="{:.2f}" y1="{:.2f}" x2="{:.2f}" y2="{:.2f}" '
            'stroke="{}" stroke-width="1.4" stroke-linecap="round"/>'.format(
                px + nx * w, py + ny * w, px - nx * w, py - ny * w, BOND_COLOR,
            )
        )
    return "".join(lines)


def _h_label(tip):
    """楔形氢尖端的小 H 标注。"""
    x, y = tip
    return (
        '<text x="{:.2f}" y="{:.2f}" text-anchor="middle" dominant-baseline="central" '
        'font-family="-apple-system,Segoe UI,Helvetica,Arial,sans-serif" font-size="10" '
        'font-weight="600" fill="{}" stroke="{}" stroke-width="3" '
        'paint-order="stroke">H</text>'
    ).format(x, y, BOND_COLOR, HALO_COLOR)


def _segment_distance(point, a, b):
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


def _label_offset(positions, base, segments, extra_points=()):
    """R/S 标签的落点：12 个候选方向里挑离原子、键段最远的一个。

    距中心的半径取 LABEL_OFFSET。``extra_points`` 是额外要避开的点
    （楔形氢的尖端），楔形氢线段由调用方并入 ``segments``。
    """
    bx, by = positions[base]
    atoms = [point for point in positions.values() if point != (bx, by)]
    avoid = [point for point in extra_points if point != (bx, by)]
    best = None
    for step in range(12):
        angle = math.pi * step / 6.0
        point = (bx + LABEL_OFFSET * math.cos(angle),
                 by + LABEL_OFFSET * math.sin(angle))
        clearance = min(
            [math.hypot(point[0] - x, point[1] - y) for x, y in atoms + avoid]
            + [_segment_distance(point, a, b) for a, b in segments]
        )
        if best is None or clearance > best[0]:
            best = (clearance, point)
    return best[1]


def _stereo_bodies(positions, skeleton, show_rs, show_ze, rs_map=None,
                   ze_map=None, h_wedges=()):
    """R/S 与 Z/E 标签的 SVG 片段；``rs_map``/``ze_map`` 给定时直接用。

    分别显示立体异构体时，标签来自 :func:`isomer.stereo.stereo_draw`
    的 ``rs``/``ze``（只含真正实现出来的单元）；默认画法里由
    :func:`rs_labels`/:func:`ze_labels` 现场读取。手性中心带隐式氢
    楔形时，R/S 标签还要避开楔形氢的尖端。
    """
    adjacency = skeleton.adjacency()
    bodies = []
    if show_rs:
        if rs_map is None:
            rs_map = rs_labels(skeleton, positions)
        segments = [(positions[u], positions[v]) for u, v, _ in skeleton.bonds]
        segments += [(positions[center], tip) for center, tip in h_wedges]
        tips = [tip for _, tip in h_wedges]
        for node, label in sorted(rs_map.items()):
            point = _label_offset(positions, node, segments, tips)
            bodies.append(_stereo_label(point, label))
    if show_ze:
        if ze_map is None:
            ze_map = ze_labels(skeleton, positions)
        for (u, v), label in sorted(ze_map.items()):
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


def render(skeleton, show_hydrogens=False, show_rs=False, show_ze=False,
           draw=None):
    """渲染成一段独立的 ``<svg>`` 字符串，默认键线式。

    ``show_hydrogens=True`` 时额外在每个碳上画出白底圆和氢数标签，
    方便对照原子个数；``show_rs``/``show_ze`` 打开时标注 R/S 与 Z/E。
    键线式下碳都隐含在键端，不再画点或标签。

    ``draw`` 是 :func:`isomer.stereo.stereo_draw` 的输出：给定后使用
    其坐标，并画出手性中心的楔形/散列键与楔形氢（楔形/散列键本身
    就是构型的一部分，与开关无关）；R/S、Z/E 标注只在开关打开时画。
    """
    if draw is None:
        positions, width, height = frame(layout(skeleton), PADDING)
        wedge_pairs = ()
        hash_pairs = ()
        h_wedges = ()
        rs_map = None
        ze_map = None
    else:
        tips = [tip for _, tip in draw["h_wedges"]]
        points = list(draw["positions"].values()) + tips
        min_x = min(x for x, _ in points)
        min_y = min(y for _, y in points)
        dx, dy = PADDING - min_x, PADDING - min_y
        positions = {
            node: (x + dx, y + dy)
            for node, (x, y) in draw["positions"].items()
        }
        h_wedges = [(center, (x + dx, y + dy))
                    for center, (x, y) in draw["h_wedges"]]
        wedge_pairs = draw["wedges"]
        hash_pairs = draw["hashes"]
        rs_map = draw["rs"] if show_rs else None
        ze_map = draw["ze"] if show_ze else None
        width = max(x + dx for x, _ in points) + PADDING
        height = max(y + dy for _, y in points) + PADDING

    counts = hydrogens(skeleton)
    body = []
    special = {
        (min(a, b), max(a, b))
        for a, b in list(wedge_pairs) + list(hash_pairs)
    }
    for u, v, order in sorted(skeleton.bonds):
        if (min(u, v), max(u, v)) in special:
            continue
        body.append(_bond(positions[u], positions[v], order))
    for center, ligand in wedge_pairs:
        body.append(_wedge_bond(positions[center], positions[ligand], True))
    for center, ligand in hash_pairs:
        body.append(_wedge_bond(positions[center], positions[ligand], False))
    for center, tip in h_wedges:
        body.append(_wedge_bond(positions[center], tip, True))
        body.append(_h_label(tip))

    if show_hydrogens or not skeleton.bonds:
        for node in sorted(positions):
            body.append(_labeled_atom(node, positions[node], counts[node]))

    body.extend(_stereo_bodies(positions, skeleton, show_rs, show_ze,
                               rs_map, ze_map, h_wedges))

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
