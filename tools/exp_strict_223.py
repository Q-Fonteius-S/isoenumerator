"""实验：v_x=2 桥头间距 + 严格净空 0.45 能否覆盖 (2,2,3) 剩余的 22 个骨架。

若成功则测试的 0.45 净空要求不必放宽；若只覆盖一部分，报告剩余数，
再对剩余部分试 v_x=√7。最终验收始终是真实 _attach_pendants。
"""
import math
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import star_search
from isomer.layout import _STAR_BASES as SB
from isomer.smiles import to_smiles

KEY = (2, 2, 3)


def main():
    print("collecting (2,2,3) cases...", flush=True)
    cases = star_search.collect_star_needed()[KEY]
    bases = [star_search._coords_from_base(KEY, SB[KEY])]
    entry = star_search._log_state(
        Path(__file__).parent / "star_search_new_out.txt"
    ).get(KEY)
    if entry:
        bases.extend(entry["bases"])
    remaining = star_search._uncovered(cases, bases)
    print("seed bases:", len(bases), " remaining:", len(remaining), flush=True)
    for skel, core, alive, paths, _, _ in remaining:
        roles = star_search.pendant_roles_of((skel, core, alive, paths, None, None))
        print("  ", to_smiles(skel), "| needs:", sorted(roles), flush=True)

    found = []
    for v_x in (2.0, math.sqrt(7.0)):
        print("=== v_x = {:.3f}  clearance 0.45".format(v_x), flush=True)
        start = time.time()
        result, msg, partial = star_search.solve_combo(
            KEY, remaining, budget=10_000_000,
            clearance=star_search.CLEARANCE, pool=star_search.POOL, v_x=v_x,
        )
        print(
            "    {}  {:.1f}s  {}".format(
                "OK" if result else "FAIL", time.time() - start, msg
            ),
            flush=True,
        )
        found.extend(result or partial or [])
        if result:
            for coords in found:
                print("    base:", star_search._format_base(KEY, coords), flush=True)
            return
        remaining = star_search._uncovered(cases, bases + found)
        print("    remaining:", len(remaining), flush=True)
    print("no strict-0.45 solution; bases found cover",
          len(cases) - len(remaining), "of 227", flush=True)
    for coords in found:
        print("    base:", star_search._format_base(KEY, coords), flush=True)


if __name__ == "__main__":
    main()
