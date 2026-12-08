"""在六边形晶格上搜索 θ 核心星形兜底基座（真实挂链验证版）。

几何约束：键长 ∈ [1, 2.8]d 且为晶格长度；核心键互不交叉；键不穿过原子；
非键原子间距 ≥ 0.9d；原子离非相邻键 ≥ 0.45d（(2,2,2)/(3,3,3) 放宽到
0.30d，这两个组合是休眠组合，弦式布局总能摆下，星形不会真正被用到）。

挂链可行性分两层，全部对准 :func:`isomer.layout._attach_pendants` 的真实
语义，不再用 4° 采样射线代理（代理曾漏掉"顶脊碳被右侧路径几何包围"的
死局，导致基座几何合法但挂链必然失败）：

* DFS 剪枝用"单原子精确走廊"——对每个需要挂链的角色，按
  :func:`isomer.layout._outward_direction` 的同款公式算 outward，在 outward
  定出的晶格上检查 6 个方向 × 距离 1..26d 的落点：端点离全部已放核心原子
  ≥ d、挂链键不与任何已放核心键相交，与真实冲突检查一致；
* 最终验收对每个模式的全部"弦式失败"真实骨架跑真正的
  :func:`isomer.layout._attach_pendants`（4 个镜像变体 × 正反顶点顺序），
  覆盖所有挂链子树形状与挂链间互相冲突。

一个模式可能搜出多个基座：每次搜索接受第一个"覆盖 ≥1 个剩余骨架"的解，
从未覆盖骨架的并集重算所需走廊角色后继续，直到全部覆盖。搜索树本身很小
（强剪枝下每个模式只有几十到几百节点），验收成本才是大头。
"""
import math
import sys
import time
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from isomer.bicyclic import bicyclics
from isomer.graph import GraphError
from isomer.layout import (
    BOND_LENGTH,
    DIRECTIONS,
    _attach_pendants,
    _basis_for,
    _peel_core,
    _sp_vertices,
    _theta_paths,
    _theta_positions,
)

EPS = 1e-9
SQ3_2 = math.sqrt(3.0) / 2.0
# 距离集合必须覆盖真实挂链算法的全部键长选项（1..2n+2 ≤ 26），否则会
# 误杀"第一根键需要 ≥7d 加长键绕行"的基座（(2,2,3) 最后的 22 个骨架）。
DISTANCES = tuple(range(1, 27))
MAX_EDGE = 2.8
MIN_GAP = 0.9
CLEARANCE = 0.45
CLEARANCE_OVERRIDE = {
    (2, 2, 2): 0.30,   # 休眠组合：弦式风筝形总成功，星形不会被用到
    (3, 3, 3): 0.30,   # 晶格上净空上限 0.33，无更优解
}

ROOF = {
    2: [(0.5, SQ3_2)],
    3: [(0.5, SQ3_2), (1.5, SQ3_2)],
    4: [(0.5, SQ3_2), (1.0, 2 * SQ3_2), (1.5, SQ3_2)],
}


def _orientation(p, q, r):
    return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])


def _on_segment(p, q, r):
    return (
        min(p[0], q[0]) - EPS <= r[0] <= max(p[0], q[0]) + EPS
        and min(p[1], q[1]) - EPS <= r[1] <= max(p[1], q[1]) + EPS
    )


def cross(p1, p2, q1, q2):
    if p1 == q1 or p1 == q2 or p2 == q1 or p2 == q2:
        return False
    o1 = _orientation(p1, p2, q1)
    o2 = _orientation(p1, p2, q2)
    o3 = _orientation(q1, q2, p1)
    o4 = _orientation(q1, q2, p2)
    if o1 * o2 < -EPS and o3 * o4 < -EPS:
        return True
    if abs(o1) <= EPS and _on_segment(p1, p2, q1):
        return True
    if abs(o2) <= EPS and _on_segment(p1, p2, q2):
        return True
    if abs(o3) <= EPS and _on_segment(q1, q2, p1):
        return True
    if abs(o4) <= EPS and _on_segment(q1, q2, p2):
        return True
    return False


def _dist2(p, q):
    dx = p[0] - q[0]
    dy = p[1] - q[1]
    return dx * dx + dy * dy


def _atom_on_segment(a, b, c):
    """原子 ``c`` 是否落在线段 ``ab`` 上（端点不算）。"""
    if c == a or c == b:
        return False
    if abs(_orientation(a, b, c)) > EPS:
        return False
    return _on_segment(a, b, c)


def _point_segment_dist(p, a, b):
    dx = b[0] - a[0]
    dy = b[1] - a[1]
    length2 = dx * dx + dy * dy
    if length2 < EPS:
        return math.hypot(p[0] - a[0], p[1] - a[1])
    t = ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / length2
    t = max(0.0, min(1.0, t))
    return math.hypot(p[0] - a[0] - t * dx, p[1] - a[1] - t * dy)


POOL = []
for a in range(-5, 9):
    for b in range(-7, 8):
        x = a + b / 2.0
        y = b * SQ3_2
        if -4.0 <= x <= 7.0 and -5.0 <= y <= 4.5:
            POOL.append((x, y))

# 放宽重试用：更大的搜索池 + 更小的净空（(2,2,3) 的 22 个骨架在 0.45d
# 净空下无解）。验收仍然跑真正的 _attach_pendants，不会放行坏基座。
WIDE_POOL = []
for a in range(-8, 12):
    for b in range(-10, 11):
        x = a + b / 2.0
        y = b * SQ3_2
        if -7.5 <= x <= 9.5 and -7.0 <= y <= 7.0:
            WIDE_POOL.append((x, y))

RELAX_CLEARANCE = 0.32


def outward(anchor, neighbors):
    """与 :func:`isomer.layout._outward_direction` 相同的方向公式（单位 d）。"""
    sx = sy = 0.0
    for npos in neighbors:
        dx = anchor[0] - npos[0]
        dy = anchor[1] - npos[1]
        length = math.hypot(dx, dy)
        if length > EPS:
            sx += dx / length
            sy += dy / length
    if math.hypot(sx, sy) > EPS:
        return (sx / math.hypot(sx, sy), sy / math.hypot(sx, sy))
    if len(neighbors) >= 2:
        dx = neighbors[0][0] - neighbors[1][0]
        dy = neighbors[0][1] - neighbors[1][1]
        length = math.hypot(dx, dy)
        if length > EPS:
            perpendicular = (dy / length, -dx / length)
            if perpendicular[1] < 0:
                perpendicular = (-perpendicular[0], -perpendicular[1])
            return perpendicular
    return (0.0, 1.0)


class Corridor:
    """单原子精确走廊：真实挂链第一根键的可行落点集合。

    与 :func:`isomer.layout._attach_pendants` 的冲突语义一致：端点离所有已放
    原子 ≥ d；键长 > d 时只查端点（软冲突放松）；挂链键不与任何已放键相交。
    """

    def __init__(self, anchor, neighbors):
        self.anchor = anchor
        out = outward(anchor, neighbors)
        self.basis = _basis_for(math.atan2(out[1], out[0]))
        self.cands = []
        for direction in DIRECTIONS:
            for dist in DISTANCES:
                self.cands.append((direction, dist))

    def _endpoint(self, direction, dist):
        ux, uy = self.basis[0]
        vx, vy = self.basis[1]
        a = direction[0] * dist
        b = direction[1] * dist
        return (
            self.anchor[0] + a * ux + b * vx,
            self.anchor[1] + a * uy + b * vy,
        )

    def _ok(self, direction, dist, atoms, segments):
        end = self._endpoint(direction, dist)
        for atom in atoms:
            if _dist2(atom, end) < 1.0 - EPS:
                return False
        for s in segments:
            if cross(self.anchor, end, s[0], s[1]):
                return False
        return True

    def init_filter(self, atoms, segments):
        self.cands = [
            (direction, dist)
            for direction, dist in self.cands
            if self._ok(direction, dist, atoms, segments)
        ]
        return bool(self.cands)

    def filter_new(self, new_atom, new_segments):
        self.cands = [
            (direction, dist)
            for direction, dist in self.cands
            if self._ok(direction, dist, (new_atom,), new_segments)
        ]
        return bool(self.cands)


class BudgetExceeded(Exception):
    pass


def neighbor_positions(role, coords, p1, p2, p3):
    if role == "u":
        return [coords["roof0"], coords["left0"], coords["right0"]]
    if role == "v":
        return [
            coords["roof{}".format(p1 - 2)],
            coords["left{}".format(p2 - 2)],
            coords["right{}".format(p3 - 2)],
        ]
    side, index = role[:-1], int(role[-1])
    length = {"roof": p1, "left": p2, "right": p3}[side]
    prev = "u" if index == 0 else "{}{}".format(side, index - 1)
    nxt = "v" if index == length - 2 else "{}{}".format(side, index + 1)
    return [coords[prev], coords[nxt]]


def collect_star_needed():
    """按模式收集 n ≤ 12 的全部"弦式失败"双环骨架（弦式摆不下才轮到星形）。"""
    cases = defaultdict(list)
    for n in range(4, 13):
        for skel in bicyclics(n):
            adjacency = skel.adjacency()
            core, alive = _peel_core(adjacency)
            deg3 = [u for u in core if sum(1 for nb, _ in adjacency[u] if alive[nb]) == 3]
            if len(deg3) != 2:
                continue
            paths = _theta_paths(adjacency, alive, tuple(deg3))
            if paths is None:
                continue
            key = tuple(sorted(x[0] for x in paths))
            core_edges = frozenset(
                (min(u, v), max(u, v))
                for u in core
                for v, _ in adjacency[u]
                if alive[v] and u < v
            )
            straight = _sp_vertices(skel)
            chord_ok = False
            for variant in (_theta_positions(paths, long_below=b) for b in (False, True)):
                for order in (core, tuple(reversed(core))):
                    try:
                        _attach_pendants(
                            skel, variant, core_edges, alive, order, straight=straight,
                        )
                        chord_ok = True
                        break
                    except GraphError:
                        pass
                if chord_ok:
                    break
            if not chord_ok:
                cases[key].append((skel, core, alive, paths, core_edges, straight))
    return cases


def pendant_roles_of(case):
    skel, core, alive, paths, _, _ = case
    roles = {}
    u = paths[0][1][0]
    v = paths[0][1][-1]
    for index, (length, seq) in enumerate(paths):
        prefix = ("roof", "left", "right")[index]
        for i, vertex in enumerate(seq[1:-1]):
            roles[vertex] = "{}{}".format(prefix, i)
    roles[u] = "u"
    roles[v] = "v"
    adjacency = skel.adjacency()
    return frozenset(
        roles[x] for x in core if any(not alive[nb] for nb, _ in adjacency[x])
    )


def attach_with_base(case, coords):
    """基座坐标对某个真实骨架跑真正的 _attach_pendants（4 镜像 × 2 顺序）。"""
    skel, core, alive, paths, core_edges, straight = case
    d = BOND_LENGTH
    roof = [coords["roof{}".format(i)] for i in range(len(paths[0][1]) - 2)]
    left = [coords["left{}".format(i)] for i in range(len(paths[1][1]) - 2)]
    right = [coords["right{}".format(i)] for i in range(len(paths[2][1]) - 2)]
    u, v = paths[0][1][0], paths[0][1][-1]
    v_xy = coords.get("v", (1.0, 0.0))
    positions = {u: (0.0, 0.0), v: (v_xy[0] * d, v_xy[1] * d)}
    for vertex, (x, y) in zip(paths[0][1][1:-1], roof):
        positions[vertex] = (x * d, y * d)
    for vertex, (x, y) in zip(paths[1][1][1:-1], left):
        positions[vertex] = (x * d, y * d)
    for vertex, (x, y) in zip(paths[2][1][1:-1], right):
        positions[vertex] = (x * d, y * d)
    variants = []
    for flip_x, flip_y in ((False, False), (False, True), (True, False), (True, True)):
        variant = {}
        for vertex, (x, y) in positions.items():
            if flip_x:
                x = v_xy[0] * d - x
            if flip_y:
                y = -y
            variant[vertex] = (x, y)
        variants.append(variant)
    for order in (core, tuple(reversed(core))):
        for variant in variants:
            try:
                _attach_pendants(skel, variant, core_edges, alive, order, straight=straight)
                return True
            except GraphError:
                pass
    return False


def verify(coords, required, key, clearance):
    """全量复核几何约束 + 所需角色的单原子走廊。"""
    p1, p2, p3 = key
    u = coords["u"]
    v = coords["v"]
    seq = [u] + [coords["roof{}".format(i)] for i in range(p1 - 1)] + [v]
    atoms = [u, v] + [coords["roof{}".format(i)] for i in range(p1 - 1)]
    segments = [(a, b) for a, b in zip(seq, seq[1:])]
    for side, length in (("left", p2), ("right", p3)):
        path = [u] + [coords["{}{}".format(side, i)] for i in range(length - 1)] + [v]
        atoms.extend(path[1:-1])
        segments.extend((a, b) for a, b in zip(path, path[1:]))
    problems = []
    for i, (a, b) in enumerate(segments):
        if not (1.0 - EPS <= math.hypot(a[0] - b[0], a[1] - b[1]) <= MAX_EDGE + EPS):
            problems.append("edge {} length".format(i))
    for i in range(len(segments)):
        for j in range(i + 1, len(segments)):
            if cross(segments[i][0], segments[i][1], segments[j][0], segments[j][1]):
                problems.append("cross {} {}".format(i, j))
    for s in segments:
        for a in atoms:
            if _atom_on_segment(s[0], s[1], a):
                problems.append("atom on bond")
            elif a != s[0] and a != s[1] and (
                _point_segment_dist(a, s[0], s[1]) < clearance - EPS
            ):
                problems.append("clearance")
    for i in range(len(atoms)):
        for j in range(i + 1, len(atoms)):
            if _dist2(atoms[i], atoms[j]) < MIN_GAP * MIN_GAP - EPS:
                problems.append("gap {} {}".format(i, j))
    for role in sorted(required):
        cor = Corridor(coords[role], neighbor_positions(role, coords, p1, p2, p3))
        if not cor.init_filter(atoms, segments):
            problems.append("corridor {}".format(role))
    return problems


def _search_once(key, cases, required, clearance, budget, pool, roof=None, v_x=1.0):
    """找第一个几何合法、且能让 ≥1 个剩余骨架真实挂链成功的基座。

    ``v_x`` 是桥头间距（单位 d）：默认 1.0，需要时可在晶格长度
    （1、√3、2、√7…，≤ 2.8）之间放宽，让 v 桥头挂链有更多空间。
    """
    p1, p2, p3 = key
    u = (0.0, 0.0)
    v = (v_x, 0.0)
    if roof is None:
        roof = ROOF[p1]
    atoms = [u, v] + list(roof)
    segments = []
    seq = [u] + list(roof) + [v]
    for a, b in zip(seq, seq[1:]):
        segments.append((a, b))
    coords = {"u": u, "v": v}
    for i, point in enumerate(roof):
        coords["roof{}".format(i)] = point
    slots = []
    for i in range(p2 - 1):
        prev = "u" if i == 0 else "left{}".format(i - 1)
        slots.append(("left{}".format(i), prev))
    for i in range(p3 - 1):
        prev = "u" if i == 0 else "right{}".format(i - 1)
        slots.append(("right{}".format(i), prev))
    last_left = "left{}".format(p2 - 2)
    last_right = "right{}".format(p3 - 2)

    # 走廊创建时刻：角色全部核心邻居就位的那次落子之后。
    schedule = {}
    for i in range(p2 - 1):
        schedule["left{}".format(i)] = i + 1 if i < p2 - 2 else i
    for i in range(p3 - 1):
        index = (p2 - 1) + i
        schedule["right{}".format(i)] = index + 1 if i < p3 - 2 else index
    schedule["u"] = p2 - 1
    schedule["v"] = p2 + p3 - 3

    corridors = {}
    for i in range(p1 - 1):
        role = "roof{}".format(i)
        if role in required:
            cor = Corridor(coords[role], neighbor_positions(role, coords, p1, p2, p3))
            if not cor.init_filter(atoms, segments):
                return None, "initial corridor fail: " + role
            corridors[role] = cor

    nodes = [0]
    found = [None]

    def dfs(index):
        nodes[0] += 1
        if nodes[0] > budget:
            raise BudgetExceeded()
        if index == len(slots):
            problems = verify(coords, required, key, clearance)
            if problems:
                return False
            covered = [case for case in cases if attach_with_base(case, coords)]
            if covered:
                found[0] = (dict(coords), covered)
                return True
            return False
        role, prev_role = slots[index]
        prev = coords[prev_role]
        cands = []
        for pt in pool:
            d = math.hypot(pt[0] - prev[0], pt[1] - prev[1])
            if 1.0 - EPS <= d <= MAX_EDGE + EPS:
                mind = min(_dist2(a, pt) for a in atoms)
                if mind >= MIN_GAP * MIN_GAP - EPS:
                    cands.append((d, -mind, pt))
        cands.sort()
        for _, _, pt in cands:
            new_segments = [(prev, pt)]
            if role == last_left or role == last_right:
                dv = math.hypot(pt[0] - v[0], pt[1] - v[1])
                if not (1.0 - EPS <= dv <= MAX_EDGE + EPS):
                    continue
                new_segments.append((pt, v))
            if any(
                cross(s[0], s[1], t[0], t[1])
                for s in new_segments
                for t in segments
            ):
                continue
            if any(
                _atom_on_segment(s[0], s[1], a)
                for s in new_segments
                for a in atoms
            ):
                continue
            if any(
                a != s[0] and a != s[1]
                and _point_segment_dist(a, s[0], s[1]) < clearance - EPS
                for s in new_segments
                for a in atoms
            ):
                continue
            if any(
                _point_segment_dist(pt, s[0], s[1]) < clearance - EPS
                for s in segments
            ):
                continue
            atoms.append(pt)
            segments.extend(new_segments)
            saved = {}
            ok = True
            for r, cor in corridors.items():
                saved[r] = cor.cands
                if not cor.filter_new(pt, new_segments):
                    ok = False
                    break
            created = {}
            if ok:
                coords[role] = pt
                for r, when in schedule.items():
                    if when == index and r in required and r not in corridors:
                        cor = Corridor(
                            coords[r], neighbor_positions(r, coords, p1, p2, p3)
                        )
                        if not cor.init_filter(atoms, segments):
                            ok = False
                            break
                        corridors[r] = cor
                        created[r] = cor
                if ok:
                    if dfs(index + 1):
                        return True
                for r in created:
                    del corridors[r]
                del coords[role]
            atoms.pop()
            del segments[-len(new_segments):]
            for r, cands_old in saved.items():
                corridors[r].cands = cands_old
        return False

    start = time.time()
    try:
        dfs(0)
    except BudgetExceeded:
        return None, "budget exceeded ({} nodes, {:.1f}s)".format(
            nodes[0], time.time() - start)
    if found[0] is None:
        return None, "no solution ({} nodes, {:.1f}s)".format(
            nodes[0], time.time() - start)
    coords_found, covered = found[0]
    return (coords_found, covered), "ok ({} nodes, {:.1f}s, covers {})".format(
        nodes[0], time.time() - start, len(covered))


def solve_combo(key, cases, budget, clearance=None, pool=None, roof=None, v_x=1.0):
    """贪心覆盖：每次搜一个基座，扣掉它覆盖的骨架，直到全部覆盖。

    返回 ``(bases, msg, partial)``：成功时 ``bases`` 为全部基座、
    ``partial=None``；失败时 ``bases=None``、``partial`` 为已找到的部分
    基座（每个都真实覆盖 ≥1 个骨架，可供后续放宽重试当种子）。
    """
    p1, p2, p3 = key
    if clearance is None:
        clearance = CLEARANCE_OVERRIDE.get(key, CLEARANCE)
    if pool is None:
        pool = POOL
    bases = []
    remaining = list(cases)
    while remaining:
        required = set()
        for case in remaining:
            required |= pendant_roles_of(case)
        result, msg = _search_once(key, remaining, required, clearance, budget, pool, roof, v_x)
        if result is None:
            return None, "还剩 {} 个骨架无法覆盖：{}".format(len(remaining), msg), bases
        coords_found, covered = result
        bases.append(coords_found)
        covered_ids = {id(case) for case in covered}
        remaining = [case for case in remaining if id(case) not in covered_ids]
        print(
            "      base #{} covers {} skeletons, {} left; {}".format(
                len(bases), len(covered), len(remaining), msg,
            ),
            flush=True,
        )
        print(
            "        coords: {}".format(
                {r: (round(x, 3), round(y, 3)) for r, (x, y) in coords_found.items()}
            ),
            flush=True,
        )
    return bases, "全部 {} 个骨架由 {} 个基座覆盖".format(len(cases), len(bases)), None


def _format_base(key, coords):
    p1, p2, p3 = key

    def pack(side, length):
        return tuple(
            (round(coords["{}{}".format(side, i)][0], 3),
             round(coords["{}{}".format(side, i)][1], 3))
            for i in range(length - 1)
        )

    packed = (
        pack("roof", p1), pack("left", p2), pack("right", p3),
    )
    v = coords.get("v", (1.0, 0.0))
    if abs(v[0] - 1.0) > 1e-9 or abs(v[1]) > 1e-9:
        packed += ((round(v[0], 3), round(v[1], 3)),)
    return packed


def _coords_from_base(key, base):
    roof, left, right = base[:3]
    v = base[3] if len(base) == 4 else (1.0, 0.0)
    coords = {"u": (0.0, 0.0), "v": v}
    for side, seq in (("roof", roof), ("left", left), ("right", right)):
        for i, pt in enumerate(seq):
            coords["{}{}".format(side, i)] = pt
    return coords


RESUME_LOG = Path(__file__).with_name("star_search_new_out.txt")


def _log_state(log_path):
    """从旧运行日志恢复各模式的基座与终态；坐标反推回精确晶格点。"""
    import ast
    import re

    state = {}
    key = None
    for line in log_path.read_text(encoding="utf-8").splitlines():
        m = re.search(r"\((\d+),\s*(\d+),\s*(\d+)\)", line)
        if m and line.startswith(("SEARCH ", "OK ", "FAIL ", "KEEP ")):
            key = tuple(int(g) for g in m.groups())
            entry = state.setdefault(key, {"bases": [], "status": "progress"})
            if line.startswith(("OK ", "KEEP ")):
                entry["status"] = "ok"
            elif line.startswith("FAIL "):
                entry["status"] = "fail"
        elif key is not None and "        coords: " in line:
            raw = line.split("        coords: ", 1)[1]
            coords = {}
            for role, (x, y) in ast.literal_eval(raw).items():
                if role in ("u", "v"):
                    coords[role] = (x, y)
                else:
                    b = round(y / SQ3_2)
                    a = round(x - b / 2.0)
                    coords[role] = (a + b / 2.0, b * SQ3_2)
            state.setdefault(key, {"bases": [], "status": "progress"})["bases"].append(coords)
    return state


def _uncovered(cases, bases):
    return [c for c in cases if not any(attach_with_base(c, b) for b in bases)]


def main():
    from isomer.layout import _STAR_BASES

    import re

    argv_keys = []
    out_name = "star_bases_block.txt"
    no_standard = False
    args = list(sys.argv[1:])
    while args:
        arg = args.pop(0)
        if arg == "--out":
            out_name = args.pop(0)
            continue
        if arg == "--no-standard":
            no_standard = True
            continue
        m = re.fullmatch(r"\((\d+),(\d+),(\d+)\)", arg)
        if m:
            argv_keys.append(tuple(int(g) for g in m.groups()))
    partial = bool(argv_keys)

    cases = collect_star_needed()
    print(
        "star-needed skeletons:",
        {k: len(v) for k, v in sorted(cases.items())},
        flush=True,
    )
    keys = argv_keys or sorted(cases)
    log = _log_state(RESUME_LOG) if RESUME_LOG.exists() else {}
    new_bases = {}
    for key in keys:
        entry = log.get(key)
        if entry and entry["status"] == "ok":
            if entry["bases"]:
                keep = entry["bases"]
            elif key in _STAR_BASES:
                keep = [_coords_from_base(key, _STAR_BASES[key])]
            else:
                keep = []
            print(
                "SKIP {}  旧日志已完成（{} 个基座）".format(key, len(keep)),
                flush=True,
            )
            new_bases[key] = keep
            continue
        seeded = []
        current = _STAR_BASES.get(key)
        if current is not None:
            seeded.append(_coords_from_base(key, current))
        if entry and entry["bases"]:
            seeded.extend(entry["bases"])
        search_cases = cases[key]
        if seeded:
            uncovered = _uncovered(search_cases, seeded)
            if not uncovered:
                print(
                    "KEEP {}  基座已覆盖全部 {} 个骨架".format(key, len(search_cases)),
                    flush=True,
                )
                new_bases[key] = seeded
                continue
            search_cases = uncovered
            print(
                "SEARCH {}  基座漏 {} 个骨架".format(key, len(uncovered)),
                flush=True,
            )
        else:
            print("SEARCH {}  （无现有基座）".format(key), flush=True)
        start = time.time()
        found = []
        result = None
        msg = ""
        if not no_standard:
            result, msg, partial = solve_combo(key, search_cases, budget=10_000_000)
            print(
                "{} {}  {:.1f}s  {}".format(
                    "OK " if result else "FAIL", key, time.time() - start, msg,
                ),
                flush=True,
            )
            found = list(partial or [])
        # 失败时按顺序升级策略：严格净空下放宽桥头间距（v_x 取晶格长度
        # √3/2/√7，几何更开阔），再不行才放宽净空 + 加宽搜索池，最后
        # 两者叠加。验收始终是真实 _attach_pendants。
        strategies = [
            ("VX √3", dict(v_x=math.sqrt(3.0))),
            ("VX 2", dict(v_x=2.0)),
            ("VX √7", dict(v_x=math.sqrt(7.0))),
            ("RELAXED", dict(clearance=RELAX_CLEARANCE, pool=WIDE_POOL)),
            ("RELAXED VX √3", dict(clearance=RELAX_CLEARANCE, pool=WIDE_POOL, v_x=math.sqrt(3.0))),
            ("RELAXED VX 2", dict(clearance=RELAX_CLEARANCE, pool=WIDE_POOL, v_x=2.0)),
            ("RELAXED VX √7", dict(clearance=RELAX_CLEARANCE, pool=WIDE_POOL, v_x=math.sqrt(7.0))),
        ]
        for label, kwargs in strategies:
            if result is not None:
                break
            remaining = _uncovered(search_cases, found)
            print(
                "{} {}  剩 {} 个骨架".format(label, key, len(remaining)),
                flush=True,
            )
            start = time.time()
            result, msg, partial = solve_combo(
                key, remaining, budget=10_000_000, **kwargs
            )
            print(
                "{} {}  {:.1f}s  {}".format(
                    "OK " if result else "FAIL", key, time.time() - start, msg,
                ),
                flush=True,
            )
            found.extend(partial or [])
        if result is None:
            print("!!! 该模式仍有骨架无法布局", flush=True)
            new_bases[key] = seeded + found
        else:
            new_bases[key] = seeded + found
    if partial:
        # 只输出本次处理的模式（多进程并行时各写各的，最后由
        # tools/combine_bases.py 合并回完整的 _STAR_BASES 块）
        merged = {
            key: tuple(_format_base(key, coords) for coords in new_bases[key])
            for key in sorted(new_bases)
        }
    else:
        merged = {}
        for key in sorted(set(_STAR_BASES) | set(new_bases)):
            if key in new_bases:
                merged[key] = tuple(_format_base(key, coords) for coords in new_bases[key])
            else:
                merged[key] = (_STAR_BASES[key],)
    lines = []
    for key in sorted(merged):
        lines.append("    {}: (".format(key))
        for base in merged[key]:
            sides = [repr(tuple(tuple(p) for p in side)) for side in base[:3]]
            if len(base) == 4:
                sides.append(repr(base[3]))
            lines.append("        ({}),".format(", ".join(sides)))
        lines.append("    ),")
    Path(__file__).with_name(out_name).write_text(
        "\n".join(lines) + "\n", encoding="utf-8"
    )
    print("wrote tools/{} with {} patterns".format(out_name, len(merged)))


if __name__ == "__main__":
    main()
