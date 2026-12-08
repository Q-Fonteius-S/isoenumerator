"""统计 θ 核心骨架：弦式/星形使用情况、交叉数、最小原子间距、挂链顶点集。"""
import math
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from isomer.bicyclic import bicyclics
from isomer.graph import GraphError
from isomer.layout import (
    BOND_LENGTH,
    _peel_core,
    _segments_cross,
    _theta_paths,
    _theta_positions,
    _theta_star_positions,
    bicyclic_layout,
)


def close(a, b):
    return abs(a[0] - b[0]) < 0.01 and abs(a[1] - b[1]) < 0.01


def analyze(skel):
    adjacency = skel.adjacency()
    core, alive = _peel_core(adjacency)
    deg3 = [u for u in core if sum(1 for nb, _ in adjacency[u] if alive[nb]) == 3]
    if len(deg3) != 2:
        return None
    paths = _theta_paths(adjacency, alive, tuple(deg3))
    if paths is None:
        return None
    pattern = tuple(sorted(x[0] for x in paths))
    chord = [_theta_positions(paths, long_below=b) for b in (False, True)]
    try:
        star = _theta_star_positions(paths)
    except GraphError:
        star = []
    try:
        pos = bicyclic_layout(skel)
    except GraphError:
        return pattern, chord, star, None, "fail"
    core_pos = {v: pos[v] for v in core}
    used = None
    for kind, variants in (("chord", chord), ("star", star)):
        for idx, var in enumerate(variants):
            if all(close(core_pos[v], var[v]) for v in core):
                used = (kind, idx)
                break
        if used:
            break
    if used is None:
        used = ("unknown", -1)
    bonds = [(u, v) for u, v, _ in skel.bonds]
    segments = [(pos[u], pos[v]) for u, v in bonds]
    crossings = 0
    for i in range(len(segments)):
        for j in range(i + 1, len(segments)):
            if _segments_cross(segments[i][0], segments[i][1],
                               segments[j][0], segments[j][1]):
                crossings += 1
    mind = float("inf")
    values = list(pos.values())
    for i in range(len(values)):
        for j in range(i + 1, len(values)):
            dx = values[i][0] - values[j][0]
            dy = values[i][1] - values[j][1]
            mind = min(mind, math.hypot(dx, dy))
    pend = tuple(sorted(
        v for v in core
        if any(not alive[nb] for nb, _ in adjacency[v])
    ))
    roles = {}
    u = paths[0][1][0]
    v = paths[0][1][-1]
    for index, (length, seq) in enumerate(paths):
        prefix = ("roof", "left", "right")[index]
        for i, vertex in enumerate(seq[1:-1]):
            roles[vertex] = "{}{}".format(prefix, i)
    roles[u] = "u"
    roles[v] = "v"
    pend_roles = tuple(sorted(roles[x] for x in pend))
    return pattern, chord, star, used, (crossings, mind / BOND_LENGTH, pend_roles)


def main():
    stats = defaultdict(lambda: {
        "total": 0, "chord": 0, "star": 0, "fail": 0, "unknown": 0,
        "cross": 0, "minds": [], "pend": set(),
    })
    for n in range(4, 13):
        for skel in bicyclics(n):
            result = analyze(skel)
            if result is None:
                continue
            pattern, chord, star, used, detail = result
            entry = stats[pattern]
            entry["total"] += 1
            if used is None:
                entry["fail"] += 1
                continue
            kind, idx = used
            if kind == "unknown":
                entry["unknown"] += 1
                continue
            if kind == "chord":
                entry["chord"] += 1
            else:
                entry["star"] += 1
                crossings, mind, pend_roles = detail
                entry["cross"] += crossings
                entry["minds"].append(mind)
                entry["pend"].update(pend_roles)
    print("pattern  total  chord  star  fail  cross  minmind  pendant_vertices")
    for pattern in sorted(stats):
        e = stats[pattern]
        mind = min(e["minds"]) if e["minds"] else float("nan")
        print(
            "{}  {}  {}  {}  {}  {}  {:.3f}  {}".format(
                pattern, e["total"], e["chord"], e["star"], e["fail"],
                e["cross"], mind, ",".join(map(str, sorted(e["pend"]))),
            )
        )


if __name__ == "__main__":
    main()
