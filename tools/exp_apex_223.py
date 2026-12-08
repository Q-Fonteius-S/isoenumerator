"""实验：对 (2,2,3) 剩余 22 个骨架，尝试把 roof0 放到非默认晶格顶点。"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import star_search
from isomer.layout import _STAR_BASES as SB

SQ3_2 = star_search.SQ3_2

cases = star_search.collect_star_needed()[(2, 2, 3)]
bases = [star_search._coords_from_base((2, 2, 3), SB[(2, 2, 3)])]
entry = star_search._log_state(
    Path(__file__).parent / "star_search_new_out.txt"
).get((2, 2, 3), {"bases": []})
bases.extend(entry["bases"])
remaining = [
    c for c in cases if not any(star_search.attach_with_base(c, b) for b in bases)
]
print("remaining:", len(remaining), flush=True)

for apex in (
    (0.5, SQ3_2),
    (0.5, 2 * SQ3_2),
    (1.5, SQ3_2),
    (1.0, 2 * SQ3_2),
):
    print("=== apex", (round(apex[0], 3), round(apex[1], 3)), flush=True)
    result, msg = star_search.solve_combo(
        (2, 2, 3), remaining, budget=10_000_000, roof=[apex],
    )
    print("apex ->", "OK" if result else "FAIL", msg, flush=True)
    if result:
        for b in result:
            print(
                "    base:",
                {r: (round(x, 3), round(y, 3)) for r, (x, y) in b.items()},
                flush=True,
            )
