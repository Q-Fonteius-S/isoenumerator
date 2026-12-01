"""调试：θ p=(2,2,2) 核心 + 悬挂的布局失败原因。"""
import sys
sys.path.insert(0, "src")

from isomer.graph import Skeleton
from isomer.layout import (
    _peel_core, _theta_paths, _theta_positions, _outward_direction,
    _basis_for, _lattice_to_xy, BOND_LENGTH, DIRECTIONS, _rotate,
    _span_points, _squared_distance, _segments_cross,
)

CASES = [
    ("C6 pend mid-p3", [(0, 1, 1), (0, 2, 1), (0, 3, 1), (1, 4, 1), (2, 4, 1), (3, 4, 1), (3, 5, 1)]),
    ("C7 pend mid-p3 + bridgehead", [(0, 1, 1), (0, 2, 1), (0, 3, 1), (1, 4, 1), (2, 4, 1), (3, 4, 1), (3, 5, 1), (0, 6, 1)]),
    ("C7 chain pend mid-p3", [(0, 1, 1), (0, 2, 1), (0, 3, 1), (1, 4, 1), (2, 4, 1), (3, 4, 1), (3, 5, 1), (5, 6, 1)]),
    ("C7 branch pend mid-p3", [(0, 1, 1), (0, 2, 1), (0, 3, 1), (1, 4, 1), (2, 4, 1), (3, 4, 1), (3, 5, 1), (5, 6, 1), (5, 7, 1)]),
    ("C7 pend mid-p2 + mid-p3", [(0, 1, 1), (0, 2, 1), (0, 3, 1), (1, 4, 1), (2, 4, 1), (3, 4, 1), (2, 5, 1), (3, 6, 1)]),
    ("C7 pend mid-p2, p=(2,2,3)", [(0, 1, 1), (0, 2, 1), (0, 3, 1), (1, 4, 1), (2, 4, 1), (3, 4, 1), (3, 5, 1), (5, 6, 1)]),
]


def diagnose(name, bonds):
    skeleton = Skeleton(len({v for b in bonds for v in b[:2]}), bonds)
    adjacency = skeleton.adjacency()
    core, alive = _peel_core(adjacency)
    core_edges = frozenset(
        (min(u, v), max(u, v))
        for u in core
        for v, _ in adjacency[u]
        if alive[v] and u < v
    )
    deg3 = [u for u in core if sum(1 for v, _ in adjacency[u] if alive[v]) == 3]
    paths = _theta_paths(adjacency, alive, deg3)
    if paths is None:
        print("== {} : not theta!".format(name))
        return
    print("== {} core={} paths={}".format(name, core, [(p, vs) for p, vs in paths]))
    positions = _theta_positions(paths)
    for v in sorted(positions):
        print("   pos[{}] = {:.2f},{:.2f}".format(v, positions[v][0] / BOND_LENGTH, positions[v][1] / BOND_LENGTH))

    atoms = [positions[v] for v in positions]
    segments = [(positions[u], positions[v]) for u, v in core_edges]

    pendants = [
        v for v in core
        if any(not alive[w] for w, _ in adjacency[v])
    ]
    print("   pendants:", pendants)
    for vertex in pendants:
        outward = _outward_direction(positions, vertex, adjacency, alive)
        basis = _basis_for(__import__("math").atan2(outward[1], outward[0]))
        print("   pendant on {} outward=({:.2f},{:.2f})".format(
            vertex, outward[0], outward[1]))

        def to_world(point):
            x, y = _lattice_to_xy(point, basis)
            return (positions[vertex][0] + x, positions[vertex][1] + y)

        children = [w for w, _ in adjacency[vertex]
                    if not alive[w] or (min(vertex, w), max(vertex, w)) not in core_edges]
        print("      children:", children)
        for step in range(6):
            direction = DIRECTIONS[step]
            for distance in range(1, 5):
                span = _span_points((0, 0), direction, distance)
                end = to_world(span[-1])
                reasons = []
                for index, point in enumerate(span):
                    if distance != 1 and index < len(span) - 1:
                        continue
                    px, py = to_world(point)
                    for atom in atoms:
                        if _squared_distance(atom, (px, py)) < BOND_LENGTH * BOND_LENGTH - 1e-9:
                            reasons.append("close-to-atom@{}".format(index))
                start = to_world((0, 0))
                for other in segments:
                    if _segments_cross(start, end, other[0], other[1]):
                        reasons.append("cross")
                if not reasons:
                    print("      step={} dist={} OK -> world ({:.2f},{:.2f})".format(
                        step, distance, end[0] / BOND_LENGTH, end[1] / BOND_LENGTH))
                    break
            else:
                continue
            break


for name, bonds in CASES:
    diagnose(name, bonds)
