# -*- coding: utf-8 -*-
"""配合物异构体的 3D 球棍模型渲染（零依赖手写 SVG）。

画法约定：

* 每个构型的配位点放在**真实三维坐标**上（配位多面体顶点，中心金属在
  原点），渲染时先绕竖直轴旋转（偏航）再绕水平轴俯仰，最后作**透视
  投影**——近大远小、深度遮挡，是一张真 3D 图而不是平面示意图；
* 所有球体（金属与配体）用径向渐变着色（光源固定在左上），球半径与
  整体明暗随深度缩放（远处的球更小、更暗）；
* 中心金属原子画灰色球，内写 "M"；
* 键画成**棍状**：深色底杆 + 向光源偏移的高光细线，棍的粗细也随深度
  缩放；M–L 键为深灰棍，不画楔形/虚线立体键；
* 双齿螯合配体：两个配位点各画一个配体色供体球，两球之间用一段
  向外拱起的同色棍状弧管相连（拱起方向在 3D 中计算，指向远离金属
  一侧），弧外侧标注配体名；
* 所有元素按深度用**画家算法**排序（远的先画、近的后画），实现遮挡；
* 手性异构体渲染成**左右并排的镜像对**：右图是左图的 3D 镜像
  （x 坐标取反后作同一视角投影），下方标注对映体编号；
* 网页端可旋转：:func:`render_isomer_frames_all` 预渲染 16 帧绕竖直轴
  旋转的视图（每帧一张完整 SVG，第 0 帧即主图），前端按帧切换。
"""

from __future__ import annotations

import math
from html import escape

from .complexes import GEOMETRIES

BOND_COLOR = "#0f172a"
METAL_FILL = "#cbd5e1"
METAL_LABEL = "M"
R = 52.0
FIG_W = 168.0
FIG_H = 168.0
CENTER = (FIG_W / 2.0, FIG_H / 2.0)
METAL_R = 14.5
SPHERE_R = 12.5
FONT = "-apple-system,Segoe UI,Helvetica,Arial,sans-serif"
# 教科书常见配色：红、黄、蓝、绿在前，其余按需顺延
PALETTE = (
    "#dc2626",  # 红
    "#eab308",  # 黄
    "#2563eb",  # 蓝
    "#16a34a",  # 绿
    "#7c3aed",  # 紫
    "#ea580c",  # 橙
    "#0891b2",  # 青
    "#db2777",  # 粉
)
METAL_GRAD = "g-m"

# 3D 视图参数
VIEW_YAW = 25.0        # 默认绕竖直轴（y）转角，度
VIEW_PITCH = 20.0      # 默认绕水平轴（x）俯仰角，度
CAMERA_D = 6.0         # 相机到原点的距离（配位点半径 ≈ 1）
FRAME_COUNT = 16       # 网页旋转帧数（每帧转 360/FRAME_COUNT 度）

# 各构型配位点的 3D 坐标（中心金属在原点；y 轴朝屏幕下方，
# z 轴朝向观察者，"上" = +z）。编号与 complexes.py 的约定一致：
#   三角双锥: 0/1 轴向, 2/3/4 赤道
#   四方锥:   0 顶点(轴向), 1/2/3/4 底面正方形
#   八面体:   0/1 = ±x, 2/3 = ±y, 4/5 = ±z
#   三棱柱:   0/1/2 上三角, 3/4/5 下三角（3 在 0 正下方）
_T = 1.0 / math.sqrt(3.0)   # 正四面体内接立方体的角坐标
_MODEL3D = {
    "tetrahedral": {
        0: (_T, _T, _T), 1: (_T, -_T, -_T),
        2: (-_T, _T, -_T), 3: (-_T, -_T, _T),
    },
    "square_planar": {
        0: (1.0, 0.0, 0.0), 1: (0.0, 1.0, 0.0),
        2: (-1.0, 0.0, 0.0), 3: (0.0, -1.0, 0.0),
    },
    "trigonal_bipyramidal": {
        0: (0.0, 0.0, 1.0), 1: (0.0, 0.0, -1.0),
        2: (1.0, 0.0, 0.0), 3: (-0.5, 0.866, 0.0), 4: (-0.5, -0.866, 0.0),
    },
    "square_pyramidal": {
        0: (0.0, 0.0, 1.15),
        1: (1.0, 0.0, -0.4), 2: (0.0, 1.0, -0.4),
        3: (-1.0, 0.0, -0.4), 4: (0.0, -1.0, -0.4),
    },
    "octahedral": {
        0: (1.0, 0.0, 0.0), 1: (-1.0, 0.0, 0.0),
        2: (0.0, 1.0, 0.0), 3: (0.0, -1.0, 0.0),
        4: (0.0, 0.0, 1.0), 5: (0.0, 0.0, -1.0),
    },
    "trigonal_prismatic": {
        # 上三角（z=+h）与下三角（z=−h）是全等三角形沿 z 平移：
        # 3 在 0 正下方（重叠式三棱柱，与 complexes.py 的编号约定一致）
        0: (-0.866, -0.5, 0.45), 1: (0.866, -0.5, 0.45), 2: (0.0, 1.0, 0.45),
        3: (-0.866, -0.5, -0.45), 4: (0.866, -0.5, -0.45), 5: (0.0, 1.0, -0.45),
    },
}


def ligand_colors(labels):
    """给每种配体分配一个稳定的颜色（按名称排序）。"""
    return {label: PALETTE[i % len(PALETTE)]
            for i, label in enumerate(sorted(labels))}


def _gradient_ids(colors):
    """配体名 → 渐变 id（id 只含序号，配体名不进 id，避免 XML 问题）。"""
    return {label: "g-l{}".format(i)
            for i, label in enumerate(sorted(colors))}


def _shade(color, t):
    """t>0 向白色混合（高光），t<0 向黑色混合（暗部）。"""
    r = int(color[1:3], 16)
    g = int(color[3:5], 16)
    b = int(color[5:7], 16)
    if t >= 0:
        r += int((255 - r) * t)
        g += int((255 - g) * t)
        b += int((255 - b) * t)
    else:
        r += int(r * t)
        g += int(g * t)
        b += int(b * t)
    return "#{:02x}{:02x}{:02x}".format(r, g, b)


def _gradient(gid, base):
    """一个径向渐变：光源在左上（35%, 30%），高光 → 本色 → 暗部。"""
    return (
        '<radialGradient id="{}" cx="35%" cy="30%" r="85%">'
        '<stop offset="0%" stop-color="{}"/>'
        '<stop offset="45%" stop-color="{}"/>'
        '<stop offset="100%" stop-color="{}"/>'
        '</radialGradient>'
    ).format(gid, _shade(base, 0.55), base, _shade(base, -0.45))


def _gradient_defs(colors):
    """整张 SVG 的渐变定义：金属 + 每种配体各一个。"""
    defs = [_gradient(METAL_GRAD, METAL_FILL)]
    for i, label in enumerate(sorted(colors)):
        defs.append(_gradient("g-l{}".format(i), colors[label]))
    return "<defs>{}</defs>".format("".join(defs))


# ---------- 3D 几何：旋转 / 透视投影 / 深度 ----------

def _rotate(point, mirror, yaw, pitch):
    """3D 点先镜像（x 取反）再绕 y 轴转 yaw、绕 x 轴转 pitch（度）。"""
    x, y, z = point
    if mirror:
        x = -x
    # 角度规约到一圈内，保证转满 360° 与不转逐位一致（旋转帧循环闭合）
    yaw %= 360.0
    pitch %= 360.0
    cy, sy = math.cos(math.radians(yaw)), math.sin(math.radians(yaw))
    cp, sp = math.cos(math.radians(pitch)), math.sin(math.radians(pitch))
    x1 = x * cy + z * sy
    z1 = -x * sy + z * cy
    y2 = y * cp - z1 * sp
    z2 = y * sp + z1 * cp
    return (x1, y2, z2)


def _project(point3, center, radius):
    """3D 点 → 屏幕坐标。返回 (x, y, scale, depth)。

    z 朝向观察者：depth = 相机距离 − z，scale = 相机距离 / depth，
    透视表现为近大远小。
    """
    x, y, z = point3
    depth = CAMERA_D - z
    scale = CAMERA_D / depth
    return (center[0] + x * radius * scale, center[1] + y * radius * scale,
            scale, depth)


def _project_vertices(geometry, mirror, yaw, pitch):
    """构型全部配位点 → 屏幕投影 {顶点号: (x, y, scale, depth)}。"""
    model = _MODEL3D[geometry]
    return {vertex: _project(_rotate(p3, mirror, yaw, pitch), CENTER, R)
            for vertex, p3 in model.items()}


def _depth_norm(scale, s_min, s_max):
    """把深度比例归一到 0(最远)…1(最近)，用于半径/粗细/明暗缩放。"""
    if s_max <= s_min + 1e-9:
        return 0.5
    return min(1.0, max(0.0, (scale - s_min) / (s_max - s_min)))


def _sphere(point, radius, gid, opacity):
    return (
        '<circle cx="{:.2f}" cy="{:.2f}" r="{:.1f}" fill="url(#{})" '
        'stroke="{}" stroke-width="1.4" opacity="{:.2f}"/>'
    ).format(point[0], point[1], radius, gid, BOND_COLOR, opacity)


def _metal_text():
    return (
        _sphere(CENTER, METAL_R, METAL_GRAD, 1.0)
        + '<text x="{:.1f}" y="{:.1f}" text-anchor="middle" '
          'dominant-baseline="central" font-family="{}" font-size="13" '
          'font-weight="600" fill="{}">{}</text>'
    ).format(CENTER[0], CENTER[1] + 0.5, FONT, "#1f2937", METAL_LABEL)


def _highlight_offset(p1, p2):
    """高光细线的偏移量：光方向（左上）在键轴垂线上的分量。"""
    dx, dy = p2[0] - p1[0], p2[1] - p1[1]
    length = (dx * dx + dy * dy) ** 0.5 or 1.0
    ux, uy = dx / length, dy / length
    lx, ly = -0.7071, -0.7071
    dot = lx * ux + ly * uy
    nx, ny = lx - dot * ux, ly - dot * uy
    norm = (nx * nx + ny * ny) ** 0.5
    if norm < 0.25:
        nx, ny = -uy, ux
        norm = 1.0
    scale = 1.5 / norm
    return nx * scale, ny * scale


def _stick_line(p1, p2, base, highlight, width):
    """棍状键：深色底杆 + 偏向光源的细高光线。"""
    ox, oy = _highlight_offset(p1, p2)
    return (
        '<line x1="{:.2f}" y1="{:.2f}" x2="{:.2f}" y2="{:.2f}" '
        'stroke="{}" stroke-width="{:.1f}" stroke-linecap="round"/>'
        '<line x1="{:.2f}" y1="{:.2f}" x2="{:.2f}" y2="{:.2f}" '
        'stroke="{}" stroke-width="{:.1f}" stroke-linecap="round"/>'
    ).format(p1[0], p1[1], p2[0], p2[1], base, width,
             p1[0] + ox, p1[1] + oy, p2[0] + ox, p2[1] + oy,
             highlight, width * 0.42)


def _stick_path(pa, pb, control, base, highlight, width):
    """棍状弧管：底弧 + 偏向光源的细高光弧（二次贝塞尔）。"""
    ox, oy = _highlight_offset(pa, pb)
    return (
        '<path d="M {:.2f} {:.2f} Q {:.2f} {:.2f} {:.2f} {:.2f}" fill="none" '
        'stroke="{}" stroke-width="{:.1f}" stroke-linecap="round"/>'
        '<path d="M {:.2f} {:.2f} Q {:.2f} {:.2f} {:.2f} {:.2f}" fill="none" '
        'stroke="{}" stroke-width="{:.1f}" stroke-linecap="round"/>'
    ).format(pa[0], pa[1], control[0], control[1], pb[0], pb[1], base, width,
             pa[0] + ox, pa[1] + oy, control[0] + ox, control[1] + oy,
             pb[0] + ox, pb[1] + oy, highlight, width * 0.42)


def _bond_stick(proj, s_min, s_max):
    """中心金属到某个配位点的棍状键（按平均深度缩放粗细）。"""
    px, py, scale, depth = proj
    dx, dy = px - CENTER[0], py - CENTER[1]
    length = (dx * dx + dy * dy) ** 0.5 or 1.0
    ux, uy = dx / length, dy / length
    radius = SPHERE_R * scale
    start = (CENTER[0] + ux * (METAL_R + 0.8), CENTER[1] + uy * (METAL_R + 0.8))
    end = (px - ux * (radius + 0.8), py - uy * (radius + 0.8))
    width = 3.4 * (0.6 + 0.4 * _depth_norm((scale + 1.0) / 2.0, s_min, s_max))
    return (depth + CAMERA_D) / 2.0, _stick_line(
        start, end, BOND_COLOR, "#64748b", width)


def _ligand_text(proj, label, color, gid, s_min, s_max):
    """单齿配体：彩色球 + 球外侧的配体名标签（随深度缩放）。"""
    px, py, scale, depth = proj
    dx, dy = px - CENTER[0], py - CENTER[1]
    length = (dx * dx + dy * dy) ** 0.5 or 1.0
    ux, uy = dx / length, dy / length
    radius = SPHERE_R * scale
    lx = px + ux * (radius + 8.0)
    ly = py + uy * (radius + 8.0)
    opacity = 0.62 + 0.38 * _depth_norm(scale, s_min, s_max)
    return (
        _sphere((px, py), radius, gid, opacity)
        + '<text x="{:.2f}" y="{:.2f}" text-anchor="middle" '
          'dominant-baseline="central" font-family="{}" font-size="10.5" '
          'font-weight="600" fill="{}">{}</text>'
    ).format(lx, ly + 0.5, FONT, "#0f172a", escape(label))


def _chelate_text(model, proj, pair, label, color, gid, mirror, yaw, pitch,
                  s_min, s_max):
    """双齿配体：两个供体球之间一段向外拱起的同色棍状弧管 + 弧外侧配体名。

    弧管两端画到供体球球心，深度取两球更远者的外侧，使两球在画家算法
    里覆盖弧管端点（线"插进球里"）。拱起方向在 3D 里计算：取两配位点
    中点指向金属外侧（远离原点）的方向，去掉沿弦的分量，再投影回屏幕。
    """
    pa3 = _rotate(model[pair[0]], mirror, yaw, pitch)
    pb3 = _rotate(model[pair[1]], mirror, yaw, pitch)
    dx, dy, dz = pb3[0] - pa3[0], pb3[1] - pa3[1], pb3[2] - pa3[2]
    length = (dx * dx + dy * dy + dz * dz) ** 0.5
    if length == 0:
        return 0.0, ""
    ux3, uy3, uz3 = dx / length, dy / length, dz / length
    mx3, my3, mz3 = (pa3[0] + pb3[0]) / 2.0, (pa3[1] + pb3[1]) / 2.0, \
        (pa3[2] + pb3[2]) / 2.0
    dot = mx3 * ux3 + my3 * uy3 + mz3 * uz3
    px3, py3, pz3 = mx3 - dot * ux3, my3 - dot * uy3, mz3 - dot * uz3
    plen = (px3 * px3 + py3 * py3 + pz3 * pz3) ** 0.5
    if plen < 1e-6:  # 三点共线（如三棱柱竖直棱边）：任取垂直方向
        px3, py3, pz3 = -uy3, ux3, 0.0
        plen = (px3 * px3 + py3 * py3 + pz3 * pz3) ** 0.5 or 1.0
    px3, py3, pz3 = px3 / plen, py3 / plen, pz3 / plen
    cx3 = mx3 + px3 * 0.55
    cy3 = my3 + py3 * 0.55
    cz3 = mz3 + pz3 * 0.55
    cx, cy, cscale, cdepth = _project((cx3, cy3, cz3), CENTER, R)

    pa, pb = proj[pair[0]], proj[pair[1]]
    start = (pa[0], pa[1])
    end = (pb[0], pb[1])
    control = (cx, cy)
    mid = ((pa[0] + pb[0]) / 2.0, (pa[1] + pb[1]) / 2.0)
    odx, ody = control[0] - mid[0], control[1] - mid[1]
    olen = (odx * odx + ody * ody) ** 0.5 or 1.0
    label_pos = (control[0] + odx / olen * 17.0, control[1] + ody / olen * 17.0)
    avg_scale = (pa[2] + pb[2]) / 2.0
    width = 5.5 * (0.6 + 0.4 * _depth_norm(avg_scale, s_min, s_max))
    # 深度取两球中更远者再 +ε：画家算法远的先画，弧管于是先于两球绘制，
    # 两球的填充覆盖弧管端点，线看起来插进球心。
    depth = max(pa[3], pb[3]) + 0.01
    parts = _stick_path(start, end, control, _shade(color, -0.30),
                        _shade(color, 0.45), width)
    parts += (
        '<text x="{:.2f}" y="{:.2f}" text-anchor="middle" dominant-baseline="central" '
        'font-family="{}" font-size="10" font-weight="600" fill="#334155">{}</text>'
    ).format(label_pos[0], label_pos[1] + 0.5, FONT, escape(label))
    return depth, parts


def _view_items(geometry, arrangement, colors, gids, mirror, yaw, pitch):
    """按深度排序（远的在前）的绘制元素列表 [(tag, depth, svg_text)]。"""
    model = _MODEL3D[geometry]
    proj = _project_vertices(geometry, mirror, yaw, pitch)
    scales = [1.0] + [p[2] for p in proj.values()]
    s_min, s_max = min(scales), max(scales)
    pairs, mono = arrangement
    items = []
    for vertex in model:
        items.append(("bond",) + _bond_stick(proj[vertex], s_min, s_max))
    for pair, label in pairs:
        for vertex in pair:
            px, py, scale, depth = proj[vertex]
            opacity = 0.62 + 0.38 * _depth_norm(scale, s_min, s_max)
            items.append(("sphere", depth,
                          _sphere((px, py), SPHERE_R * scale, gids[label],
                                  opacity)))
        depth, parts = _chelate_text(model, proj, pair, label, colors[label],
                                     gids[label], mirror, yaw, pitch,
                                     s_min, s_max)
        items.append(("chelate", depth, parts))
    for vertex, label in enumerate(mono):
        if label:
            depth = proj[vertex][3]
            items.append(("sphere", depth,
                          _ligand_text(proj[vertex], label, colors[label],
                                       gids[label], s_min, s_max)))
    items.append(("metal", CAMERA_D, _metal_text()))
    items.sort(key=lambda item: item[1], reverse=True)
    return items


def _draw_view(geometry, arrangement, colors, gids, mirror, yaw, pitch):
    return "".join(item[2] for item in
                   _view_items(geometry, arrangement, colors, gids,
                               mirror, yaw, pitch))


def render_figure(geometry, arrangement, colors, mirror=False, gids=None,
                  yaw=VIEW_YAW, pitch=VIEW_PITCH):
    """画单个构型图（不含标题与 defs）。arrangement 为 (螯合对元组, 单齿元组)。"""
    if gids is None:
        gids = _gradient_ids(colors)
    return _draw_view(geometry, arrangement, colors, gids, mirror, yaw, pitch)


def _caption_text(lines, width, y):
    rows = []
    for i, line in enumerate(lines):
        rows.append(
            '<text x="{:.1f}" y="{:.1f}" text-anchor="middle" font-family="{}" '
            'font-size="10.5" fill="#334155">{}</text>'
            .format(width / 2.0, y + i * 14.5, FONT, escape(line)))
    return "".join(rows)


def _svg_body(figures, captions, fig_width, extra_lines=(), defs=""):
    """把若干小图并排拼进一个 SVG，底部可加文字行。"""
    caption_lines = list(extra_lines)
    height = FIG_H + 10.0 + len(caption_lines) * 14.5 + 8.0
    width = fig_width
    body = []
    for (figure, caption), offset in zip(figures, range(len(figures))):
        gx = offset * FIG_W
        body.append('<g transform="translate({:.1f} 0)">{}</g>'.format(gx, figure))
        if caption:
            body.append(
                '<text x="{:.1f}" y="{:.1f}" text-anchor="middle" '
                'font-family="{}" font-size="10" fill="#64748b">{}</text>'
                .format(gx + FIG_W / 2.0, FIG_H - 4.0, FONT, escape(caption)))
    if caption_lines:
        body.append(_caption_text(caption_lines, width, FIG_H + 8.0))
    return (
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {:.1f} {:.1f}" '
        'width="{:.1f}" height="{:.1f}" role="img">{}{}</svg>'
    ).format(width, height, width, height, defs, "".join(body))


def render_isomer(geometry, arrangement, colors, mirror=False,
                  description=None, enantiomer_label=None,
                  yaw=VIEW_YAW, pitch=VIEW_PITCH):
    """单个异构体（非手性或已拆开的对映体之一）的完整 SVG。"""
    figure = render_figure(geometry, arrangement, colors, mirror,
                           yaw=yaw, pitch=pitch)
    return _svg_body([(figure, enantiomer_label)], [], FIG_W,
                     extra_lines=([description] if description else []),
                     defs=_gradient_defs(colors))


def render_pair(geometry, arrangement, colors, description=None,
                yaw=VIEW_YAW, pitch=VIEW_PITCH):
    """手性异构体：左右并排的 3D 镜像对。"""
    first = render_figure(geometry, arrangement, colors, mirror=False,
                          yaw=yaw, pitch=pitch)
    second = render_figure(geometry, arrangement, colors, mirror=True,
                           yaw=yaw, pitch=pitch)
    captions = ["对映体①", "对映体②（镜像）"]
    return _svg_body([(first, captions[0]), (second, captions[1])], [],
                     FIG_W * 2.0,
                     extra_lines=([description] if description else []),
                     defs=_gradient_defs(colors))


def render_isomers(res):
    """把 enumerate_complexes 的整个结果渲染成 SVG 列表。

    非手性异构体一张图；手性异构体一张镜像对图（两张图共享同一个
    arrangement，第二张是 3D 镜像，这正是"对映体"的含义）。
    """
    labels = set(res["ligands"]) | set(res["bidentate"])
    colors = ligand_colors(labels)
    output = []
    for item in res["isomers"]:
        if item["chiral"]:
            output.append(render_pair(res["geometry"], item["arrangement"],
                                      colors, item["description"]))
        else:
            output.append(render_isomer(res["geometry"], item["arrangement"],
                                        colors, description=item["description"]))
    return output


def render_isomer_frames_all(res, frames=FRAME_COUNT):
    """整个结果集的旋转帧序列（与 res["isomers"] 对齐）。

    每个异构体得到 frames 张完整 SVG，第 0 帧与 render_isomers 的主图
    完全相同，之后每帧绕竖直轴多转 360/frames 度，供网页端旋转。
    """
    labels = set(res["ligands"]) | set(res["bidentate"])
    colors = ligand_colors(labels)
    output = []
    for item in res["isomers"]:
        item_frames = []
        for i in range(frames):
            yaw = VIEW_YAW + 360.0 * i / frames
            if item["chiral"]:
                item_frames.append(render_pair(
                    res["geometry"], item["arrangement"], colors,
                    item["description"], yaw=yaw))
            else:
                item_frames.append(render_isomer(
                    res["geometry"], item["arrangement"], colors,
                    description=item["description"], yaw=yaw))
        output.append(item_frames)
    return output
